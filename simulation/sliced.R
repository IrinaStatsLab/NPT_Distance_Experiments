# ==============================================================================
# Sliced Wasserstein projection variability study
# ==============================================================================
# Hold the samples fixed and vary the projection directions over 100 draws.
# For each draw, compare two ways to estimate the sliced Wasserstein matrix.
#   1. Use one set of directions for all distribution pairs.
#   2. Draw directions independently for each pair.
# Both use the same reference matrix, computed with 2,000 independent
# directions per pair in a separate random stream.
#
# Usage: Rscript simulation/sliced.R [DIMENSION [REPLICATION]]
# Use up to 10 local workers and skip datasets with existing checkpoints.
# The shared and independent matrices have one row per pair and one column per draw.

script_argument <- grep("^--file=", commandArgs(), value = TRUE)
ROOT <- if (length(script_argument)) {
  normalizePath(file.path(dirname(sub("^--file=", "", script_argument[1])), ".."), mustWork = TRUE)
} else {
  normalizePath(".", mustWork = TRUE)
}
source(file.path(ROOT, "R", "common.R"))
source(file.path(ROOT, "R", "inputs.R"))
source(file.path(ROOT, "R", "distances.R"))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 2L) {
  stop("Usage: Rscript simulation/sliced.R [DIMENSION [REPLICATION]]")
}
dimensions <- if (length(args) >= 1L) {
  as.integer(args[1L])
} else {
  as.integer(env_list("DIMENSIONS", "2,5"))
}
replication <- if (length(args) == 2L) {
  as.integer(args[2L])
} else {
  env_int("FIGURE_REP", 1L)
}
if (anyNA(dimensions) || any(!dimensions %in% c(2L, 5L, 20L, 50L)) ||
    is.na(replication) || replication < 1L || replication > 5L) {
  stop("Supported dimensions: 2, 5, 20, 50; replication: 1 to 5.")
}

reference_block <- function(rows) {
  vapply(rows, function(k) {
    sliced_wasserstein_squared(
      samples[[pairs$i[k]]], samples[[pairs$j[k]]],
      projections = 2000L, seed = reference_seeds[[k]]
    )
  }, numeric(1))
}

calculate_draw <- function(b) {
  pair_seeds <- if (b == 1L) {
    first_draw_pair_seeds
  } else {
    projection_seeds(nrow(pairs), seed = independent_keys[[b - 1L]])
  }
  list(
    shared = shared_sliced_distances(samples, pairs, slices, shared_seeds[[b]]),
    independent = if (b == 1L && !is.null(reused_first_draw)) {
      reused_first_draw
    } else {
      compute_matrix(samples, method, pair_seeds)[indices]
    }
  )
}

run_dataset <- function(cluster, d, replication) {
  output <- Sys.getenv("OUTPUT_ROOT", file.path(ROOT, "outputs"))
  stem <- sprintf("d%d_rep%02d", d, replication)
  destination <- file.path(output, "sliced", "results", paste0(stem, ".rds"))
  if (file.exists(destination)) {
    message("Already saved: ", stem)
    return(invisible(destination))
  }

  benchmark_dir <- file.path(output, simulation_folder(d))
  benchmark_paths <- file.path(benchmark_dir, "results", paste0(stem, "_SW", c(10, 100), ".rds"))
  has_benchmarks <- all(file.exists(benchmark_paths))
  benchmarks <- if (has_benchmarks) lapply(benchmark_paths, readRDS) else NULL

  fields <- c("d", "rep", "n", "N", "reference_N", "input_seed")
  if (has_benchmarks) {
    settings <- benchmarks[[1L]]$settings[fields]
    stopifnot(
      identical(settings, benchmarks[[2L]]$settings[fields]),
      settings$d == d, settings$rep == replication,
      settings$input_seed == simulation_seed(d, replication)
    )
  } else {
    settings <- list(
      d = d, rep = replication,
      n = env_int("N_DISTRIBUTIONS", 100L, minimum = 2L),
      N = env_int("N_OBSERVATIONS", 200L, minimum = 2L),
      reference_N = env_int("REFERENCE_OBSERVATIONS", 2000L, minimum = 2L),
      input_seed = simulation_seed(d, replication)
    )
  }

  samples <- simulation_inputs(d, replication, settings$n, settings$N, settings$reference_N)$small
  pairs <- pair_index(length(samples))
  indices <- as.matrix(pairs)
  draws <- 100L

  # Independent 2,000-slice per-pair baseline (separate seed stream from small-L draws)
  reference_seeds <- projection_seeds(nrow(pairs), seed = c(2000L, d, replication, 2L))
  parallel::clusterExport(cluster, c("samples", "pairs", "indices", "reference_seeds"), envir = environment())
  blocks <- parallel::splitIndices(nrow(pairs), length(cluster))
  message(sprintf("d=%d: computing independent SW2000 for %d pairs.", d, nrow(pairs)))
  reference <- unlist(parallel::parLapply(cluster, blocks, reference_block), use.names = FALSE)
  stopifnot(length(reference) == nrow(pairs), all(is.finite(reference)))

  results <- list()
  summaries <- list()
  for (k in seq_along(c(10L, 100L))) {
    slices <- c(10L, 100L)[k]
    method <- paste0("SW", slices)
    shared_seeds <- projection_seeds(draws, seed = c(slices, d, replication, 1L))
    independent_keys <- projection_seeds(draws - 1L, seed = c(slices, d, replication, 2L))

    reused_first_draw <- NULL
    reuse <- FALSE
    if (has_benchmarks) {
      benchmark <- benchmarks[[k]]
      first_draw_pair_seeds <- benchmark$seeds
      first <- distance_one(samples[[2L]], samples[[1L]], method, first_draw_pair_seeds[[1L]])
      reuse <- isTRUE(all.equal(first, as.numeric(benchmark$distances[2L, 1L])))
      if (reuse) {
        reused_first_draw <- benchmark$distances[indices]
      } else {
        message("First pair differs from ", basename(benchmark_paths[k]), "; recomputing draw 1.")
      }
    } else {
      first_draw_pair_seeds <- replication_seeds(nrow(pairs), replication, method, dimension = d)
    }

    shared <- independent <- matrix(NA_real_, nrow(pairs), draws)
    parallel::clusterExport(
      cluster,
      c("method", "slices", "shared_seeds", "independent_keys",
        "first_draw_pair_seeds", "reused_first_draw"),
      envir = environment()
    )
    draw_indices <- seq_len(draws)
    for (batch in split(draw_indices, (draw_indices - 1L) %/% (2L * length(cluster)))) {
      values <- parallel::parLapply(cluster, batch, calculate_draw)
      shared[, batch] <- do.call(cbind, lapply(values, `[[`, "shared"))
      independent[, batch] <- do.call(cbind, lapply(values, `[[`, "independent"))
      message(sprintf("d=%d: %s draw %d/%d complete.", d, method, max(batch), draws))
    }

    correlations <- cbind(
      shared = as.vector(cor(reference, shared, method = "spearman")),
      independent = as.vector(cor(reference, independent, method = "spearman"))
    )
    stopifnot(all(is.finite(correlations)))
    results[[method]] <- list(
      shared = shared,
      independent = independent,
      spearman = correlations,
      shared_seeds = shared_seeds,
      first_draw_pair_seeds = first_draw_pair_seeds,
      reused_benchmark = reuse,
      independent_keys = independent_keys
    )
    summaries[[method]] <- data.frame(
      slices = slices,
      directions = colnames(correlations),
      mean = colMeans(correlations),
      sd = apply(correlations, 2L, sd)
    )
  }

  save_result(
    list(
      settings = settings,
      pairs = pairs,
      samples = samples,
      reference_slices = 2000L,
      reference = reference,
      reference_seeds = reference_seeds,
      reference_directions = "independent_by_pair",
      results = results,
      summary = do.call(rbind, summaries)
    ),
    destination
  )
  message("Saved ", destination)
  invisible(destination)
}

output <- Sys.getenv("OUTPUT_ROOT", file.path(ROOT, "outputs"))
pending <- vapply(dimensions, function(d) {
  !file.exists(file.path(output, "sliced", "results", sprintf("d%d_rep%02d.rds", d, replication)))
}, logical(1))

if (any(pending)) {
  init_python()
  cluster <- parallel::makePSOCKcluster(min(10L, env_int("WORKERS", 10L)))
  on.exit(parallel::stopCluster(cluster), add = TRUE)
  parallel::clusterExport(cluster, "ROOT", envir = environment())
  parallel::clusterEvalQ(cluster, {
    source(file.path(ROOT, "R", "common.R"))
    source(file.path(ROOT, "R", "distances.R"))
    init_python()
    NULL
  })
  for (d in dimensions) run_dataset(cluster, d, replication)
} else {
  for (d in dimensions) {
    message("Already saved: ", sprintf("d%d_rep%02d", d, replication))
  }
}
