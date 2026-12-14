# Run A' separately from A, B and C with Rscript run.R ring-prime.
# An empty OUTPUT_ROOT triggers all comparator calculations.
ROOT <- normalizePath(".", winslash = "/")
source("R/common.R")
source("R/inputs.R")
source("R/distances.R")
source("R/plots.R")

s <- readRDS("simulation/copula_samples.rds")[[1L]]$settings
stopifnot(s$design == "ring", s$n == 100L, s$N == 200L, s$reference_N == 2000L,
          s$input_seed == 101L, s$d == 2L, s$rep == 1L, s$M == 100L)
s$design <- "ring_prime"
checkpoint <- copula_checkpoint("ring_prime_d2.rds")
figures <- output_dir("copula", "figures")
grid <- expand.grid(shape = seq(2, 20, length.out = 10),
                    mean_radius = seq(8, 12, length.out = 10))
grid$scale <- grid$mean_radius / grid$shape
methods <- names(method_names)
all_methods <- c("NPT", "NPTMarginal", setdiff(methods, "NPT"), "GWass2000")
tablefigures <- "--tablefigures" %in% commandArgs(trailingOnly = TRUE)

load_prime <- function() {
  if (!file.exists(checkpoint)) return(list())
  record <- readRDS(checkpoint)
  x <- record$distances
  valid <- function(a) {
    is.matrix(a) && is.numeric(a) && identical(dim(a), c(s$n, s$n)) &&
      all(is.finite(a)) && all(diag(a) == 0) && isSymmetric(unname(a)) && min(a) >= -1e-12
  }
  if (!identical(record$settings, s) || !identical(record$grid, grid) ||
      !is.list(x) || is.null(names(x)) || anyDuplicated(names(x)) ||
      !all(names(x) %in% all_methods) || !all(vapply(x, valid, logical(1)))) {
    stop("Incompatible A' checkpoint: ", checkpoint, ". Use a new OUTPUT_ROOT.")
  }
  if (!all(all_methods %in% names(x)) && !identical(record$code, runner_hash())) {
    stop("The computation changed during a partial run. Use a new OUTPUT_ROOT.")
  }
  x
}

runner_hash <- function() c(computation_hash(), file_hash("simulation/ring_prime.R"))

draw_rings <- function(size) {
  samples <- lapply(seq_len(nrow(grid)), function(i) {
    angle <- runif(size, 0, 2*pi)
    radius <- rgamma(size, shape = grid$shape[i], scale = grid$scale[i])
    cbind(radius*cos(angle), radius*sin(angle))
  })
  standardize_collection(samples)
}

# Each worker owns its Python interpreter. Only R data cross the socket.
evaluate_pairs <- function(ids, method) {
  data <- if (method == "GWass2000") large else small
  vapply(ids, function(h) {
    seed <- if (uses_projection_seeds(method)) seeds[[h]] else NULL
    distance_one(data[[pairs$i[h]]], data[[pairs$j[h]]], method, seed)
  }, numeric(1))
}

run_prime <- function(matrices) {
  if (packageVersion("NonparaTransport") < "1.1.2") stop("Run Rscript setup.R --r-only first.")
  Sys.setenv(OMP_NUM_THREADS = 1, OPENBLAS_NUM_THREADS = 1, MKL_NUM_THREADS = 1,
             BLIS_NUM_THREADS = 1, VECLIB_MAXIMUM_THREADS = 1, NUMEXPR_NUM_THREADS = 1)
  set.seed(s$input_seed, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
  small <- draw_rings(s$N)
  todo <- setdiff(all_methods, c("NPT", "NPTMarginal", names(matrices)))
  # The large sample follows the small one in the same RNG stream.
  large <- if ("GWass2000" %in% todo) draw_rings(s$reference_N)
  message("Computing A' NPT for ", s$n, " distributions.")
  fit <- NonparaTransport::as_nonparanormal(small, M = s$M, standardize = FALSE)
  parts <- NonparaTransport::pairwise_npt_distance(fit, decompose = TRUE)
  matrices$NPT <- parts$total
  matrices$NPTMarginal <- parts$marginal
  if (!length(todo)) return(matrices)

  code <- runner_hash()
  save_matrices <- function() {
    record <- list(settings = s, grid = grid, distances = matrices)
    if (!all(all_methods %in% names(matrices))) record$code <- code
    save_result(record, checkpoint, overwrite = TRUE)
  }
  pairs <- pair_index(s$n)
  count <- min(10L, env_int("NPT_WORKERS", 4L))
  message("Starting ", count, " single-threaded workers")
  cl <- parallel::makePSOCKcluster(count)
  on.exit(parallel::stopCluster(cl))
  parallel::clusterExport(cl, c("ROOT", "small", "large", "pairs", "evaluate_pairs"), envir = environment())
  info <- parallel::clusterEvalQ(cl, {
    source(file.path(ROOT, "R", "common.R"))
    source(file.path(ROOT, "R", "distances.R"))
    init_python()
    c(NonparaTransport = as.character(packageVersion("NonparaTransport")),
      numpy = np$`__version__`, POT = ot$`__version__`)
  })
  stopifnot(all(vapply(info, identical, logical(1), info[[1L]])))
  message("NonparaTransport ", info[[1L]][["NonparaTransport"]], ", POT ", info[[1L]][["POT"]])
  for (m in todo) {
    seeds <- parallel::clusterCall(cl[1L], "replication_seeds", nrow(pairs), s$rep, m,
                                  dimension = s$d, scope = "study", study = "simulation")[[1L]]
    parallel::clusterExport(cl, "seeds", envir = environment())
    values <- numeric(nrow(pairs))
    batch <- if (m == "GWass2000") 250L else nrow(pairs)
    for (first in seq(1L, nrow(pairs), by = batch)) {
      ids <- first:min(first+batch-1L, nrow(pairs))
      values[ids] <- unlist(parallel::parLapplyLB(cl, ids, evaluate_pairs, method = m,
                                                chunk.size = if (m == "GWass2000") 3L else 40L))
      message(m, "  ", max(ids), "/", nrow(pairs))
    }
    a <- matrix(0, s$n, s$n)
    a[cbind(pairs$i, pairs$j)] <- values
    matrices[[m]] <- a + t(a)
    save_matrices()
  }
  matrices
}

matrices <- load_prime()
if (!tablefigures) matrices <- run_prime(matrices)
missing <- setdiff(all_methods, names(matrices))
if (length(missing)) stop("Missing matrices in ", checkpoint, ": ", paste(missing, collapse = ", "))
labels <- method_names
labels["GWass200"] <- sprintf("Wasserstein (%d)", s$N)
for (omit in c(FALSE, TRUE)) {
  shown <- if (omit) setdiff(methods, "Sinkhorn10") else methods
  dat <- plot_data(matrices, d = s$d, methods = shown, labels = labels[shown])
  stopifnot(nrow(dat) == length(shown) * choose(s$n, 2), all(table(dat$Method) == choose(s$n, 2)))
  fig <- scatter_plot(dat, placed_width = supplement_text_width, lower_right = TRUE)
  if (omit) fig <- fig + theme(panel.spacing.x = grid::unit(15, "pt"))
  suffix <- if (omit) "_without_sinkhorn10" else ""
  pdf_path <- file.path(figures, paste0("ring_prime_distance_agreement_d2", suffix, ".pdf"))
  ggsave(pdf_path, fig, width = scatter_width, height = scatter_height, device = cairo_pdf)
  record_export(pdf_path, detail = "A' with empirical Wasserstein (2000)")
}

