# ==============================================================================
# Copula Misspecification Study: NPT refresh and publication figures
# ==============================================================================
# Designs from simulation/copula_samples.rds:
#   (A) ring      (d = 2)
#   (B) t         (d = 2, 5)
#   (C) quadratic (d = 2)
#
# By default, refreshes NPT checkpoints from simulation/copula_samples.rds using
# NonparaTransport (>= 1.1.1, midpoint quantile grid), computes any missing
# comparator checkpoints in outputs/copula/results/ (using POT via Python and
# simulation/generate_copula_samples.R for the N = 2000 reference samples), and
# exports supplement-ready agreement and signed-error PDFs to
# outputs/copula/figures/.
#
# Usage:
#   Rscript simulation/copula.R                 # compute missing + figures
#   Rscript simulation/copula.R --tablefigures # figures from checkpoints

script_argument <- grep("^--file=", commandArgs(), value = TRUE)
ROOT <- if (length(script_argument)) {
  normalizePath(file.path(dirname(sub("^--file=", "", script_argument[1])), ".."), mustWork = TRUE)
} else {
  normalizePath(".", mustWork = TRUE)
}
source(file.path(ROOT, "R", "common.R"))
source(file.path(ROOT, "R", "inputs.R"))
source(file.path(ROOT, "R", "distances.R"))
source(file.path(ROOT, "R", "plots.R"))
source(file.path(ROOT, "simulation", "generate_copula_samples.R"))

tablefigures <- "--tablefigures" %in% commandArgs(trailingOnly = TRUE)
study <- "copula"
figures_dir <- output_dir(study, "figures")
input_path <- file.path(ROOT, "simulation", "copula_samples.rds")

cases <- readRDS(input_path)
for (case in cases) {
  stopifnot(identical(names(case$settings),
                      c("design", "d", "rep", "n", "N", "reference_N", "M", "input_seed")))
}
comparators <- names(method_names)

# One file per design and dimension. Only simulation settings and distance
# matrices belong in these files. Projection seeds follow replication_seeds().
checkpoint_path <- function(s) {
  copula_checkpoint(sprintf("%s_d%d.rds", s$design, s$d))
}

all_methods <- c("NPT", "NPTMarginal", setdiff(comparators, "NPT"), "GWass2000")

valid_distance <- function(a, n) {
  is.matrix(a) && is.numeric(a) && identical(dim(a), c(n, n)) &&
    all(is.finite(a)) && all(diag(a) == 0) && isSymmetric(unname(a))
}

load_matrices <- function(s) {
  path <- checkpoint_path(s)
  if (!file.exists(path)) return(list())
  record <- readRDS(path)
  x <- record$distances
  if (!identical(record$settings, s) || !is.list(x) || is.null(names(x)) ||
      anyDuplicated(names(x)) || !all(names(x) %in% all_methods) ||
      !all(vapply(x, valid_distance, logical(1), n = s$n))) {
    stop("Invalid copula checkpoint: ", path)
  }
  x
}

refresh_case <- function(case, matrices) {
  s <- case$settings
  path <- checkpoint_path(s)
  save_matrices <- function() {
    save_result(list(settings = s, distances = matrices), path, overwrite = TRUE)
  }

  message(sprintf("Refreshing NPT for %s (d = %d)", s$design, s$d))
  fit <- NonparaTransport::as_nonparanormal(case$samples, M = s$M, standardize = FALSE)
  parts <- NonparaTransport::pairwise_npt_distance(fit, decompose = TRUE)
  # Use the new NPT values for plotting. Keep complete reference files unchanged.
  complete <- all(all_methods %in% names(matrices))
  matrices$NPT <- parts$total
  matrices$NPTMarginal <- parts$marginal
  if (!complete) save_matrices()

  missing <- setdiff(all_methods, names(matrices))
  for (method in missing) {
    message("Computing ", method, " for ", s$design, " (d = ", s$d, ")")
    samples <- case$samples
    if (method == "GWass2000") {
      maker <- switch(s$design, ring = make_ring_distributions,
                      t = make_t_distributions, quadratic = make_quadratic_distributions)
      set.seed(s$input_seed, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
      # The small sample precedes the reference sample in the original RNG stream.
      invisible(maker(s$n, s$N, s$d))
      samples <- maker(s$n, s$reference_N, s$d)
    }
    seeds <- replication_seeds(choose(s$n, 2L), s$rep, method, dimension = s$d,
                               scope = "study", study = "simulation")
    matrices[[method]] <- compute_matrix(samples, method, seeds)
    save_matrices()
  }
  matrices
}

export_copula_figures <- function(results) {
  values_by_design <- list()

  for (i in seq_along(cases)) {
    s <- cases[[i]]$settings
    matrices <- results[[i]]
    missing <- setdiff(all_methods, names(matrices))
    if (length(missing)) {
      stop("Missing matrices in ", checkpoint_path(s), ": ", paste(missing, collapse = ", "))
    }

    labels <- method_names[comparators]
    labels["GWass200"] <- sprintf("Wasserstein (%d)", s$N)
    plot_values <- plot_data(matrices, d = s$d, methods = comparators, labels = labels)

    # Use the full-width agreement layout from Figures S1 and S2.
    scatter_fig <- scatter_plot(plot_values, placed_width = supplement_text_width)
    scatter_path <- file.path(
      figures_dir,
      sprintf("%s_distance_agreement_d%d.pdf", s$design, s$d)
    )
    ggsave(scatter_path, scatter_fig, width = scatter_width, height = scatter_height, device = cairo_pdf)
    record_export(scatter_path, detail = sprintf("Copula %s (d=%d); N(N-1)/2 pairs; SW x d.", s$design, s$d))

    values_by_design[[s$design]][[as.character(s$d)]] <- plot_values
  }

  for (design in names(values_by_design)) {
    # Single panels follow Figure S3. The paired t panels follow Figure 1.
    values <- values_by_design[[design]]
    single <- length(values) == 1L
    width <- if (single) single_boxplot_width else copula_pair_width
    panels <- lapply(values, manuscript_boxplot, placed_width = width)
    for (i in seq_along(panels)[-1]) panels[[i]] <- panels[[i]] + labs(y = NULL)
    error_path <- file.path(figures_dir, sprintf("%s_absolute_error.pdf", design))
    ggsave(
      error_path,
      wrap_plots(panels, ncol = length(panels)),
      width = width, height = if (single) single_boxplot_height else copula_pair_height,
      device = cairo_pdf
    )
    record_export(error_path, detail = sprintf("Copula %s signed-error boxplot; %d panel(s).", design, length(panels)))
  }
}

results <- lapply(cases, function(case) load_matrices(case$settings))
if (!tablefigures) {
  if (utils::packageVersion("NonparaTransport") < "1.1.1") {
    stop("Install NonparaTransport 1.1.1 or later for the midpoint quantile grid.")
  }
  needed <- setdiff(all_methods, c("NPT", "NPTMarginal"))
  if (any(vapply(results, function(x) !all(needed %in% names(x)), logical(1)))) init_python()
  results <- Map(refresh_case, cases, results)
}
export_copula_figures(results)
