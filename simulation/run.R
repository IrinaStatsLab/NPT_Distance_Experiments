# ==============================================================================
# Simulation Study: Distance matrix computation runner
# ==============================================================================
# Evaluates distances across synthetic distribution collections under varying
# correlation (rho) and marginal transformations (lambda).
# Each comparison evaluates the methods sequentially.

# Locate repository root relative to this script
script_argument <- grep("^--file=", commandArgs(), value = TRUE)
script_path <- sub("^--file=", "", script_argument[1])
ROOT <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)

# Source shared modules
source(file.path(ROOT, "R", "common.R"))
source(file.path(ROOT, "R", "inputs.R"))
source(file.path(ROOT, "R", "distances.R"))

init_python()

# ------------------------------------------------------------------------------
# 1. Experiment Configuration & Settings
# ------------------------------------------------------------------------------

dimensions   <- as.integer(env_list("DIMENSIONS", "2,5"))
replications <- seq_len(env_int("REPS", 5L))
methods      <- env_list("METHODS", "NPT,SW10,SW100,Sinkhorn1,Sinkhorn10,GWass200,GWass2000")

require_npt_timing_api(methods)

distribution_count <- env_int("N_DISTRIBUTIONS", 100L, minimum = 2L)
observation_count  <- env_int("N_OBSERVATIONS", 200L, minimum = 2L)
reference_count    <- env_int("REFERENCE_OBSERVATIONS", 2000L, minimum = 2L)
quantile_count     <- env_int("M", 100L)

# ------------------------------------------------------------------------------
# 2. Matrix settings and checkpoint paths
# ------------------------------------------------------------------------------

results_dir <- output_dir("simulation", "results")
grid <- expand.grid(method = methods, d = dimensions, rep = replications,
                    stringsAsFactors = FALSE)
settings <- lapply(seq_len(nrow(grid)), function(i) {
  list(
    design      = "nonparanormal",
    d           = grid$d[i],
    rep         = grid$rep[i],
    method      = grid$method[i],
    n           = distribution_count,
    N           = observation_count,
    reference_N = reference_count,
    M           = quantile_count,
    input_seed  = simulation_seed(grid$d[i], grid$rep[i])
  )
})

result_path <- function(s) {
  file.path(results_dir, sprintf("d%d_rep%02d_%s.rds", s$d, s$rep, s$method))
}

# Validate every saved matrix before starting any new computation.
for (expected in settings) {
  prepare_comparison(result_path(expected), complete = function(x) {
    if (is.null(x$settings$design)) x$settings$design <- "nonparanormal"
    identical(x$settings[names(expected)], expected)
  })
}

# ------------------------------------------------------------------------------
# 3. Compute missing matrices
# ------------------------------------------------------------------------------

run_replication <- function(s) {
  dimension   <- s$d
  replication <- s$rep
  method      <- s$method
  path        <- result_path(s)

  # prepare_comparison() kept this file, so it matches the current settings.
  if (file.exists(path)) {
    message("Reusing saved matrix: ", basename(path))
    return(path)
  }

  # Load or generate inputs
  inputs <- simulation_inputs(
    dimension   = dimension,
    replication = replication,
    n           = s$n,
    N           = s$N,
    reference_N = s$reference_N,
    include_reference = method == "GWass2000"
  )

  # Allocate reproducible seeds for stochastic comparators (SW10/SW100)
  pair_count <- length(inputs$small) * (length(inputs$small) - 1L) / 2L
  seeds <- replication_seeds(pair_count, replication, method, dimension = dimension)

  # GWass2000 uses the high-sample collection (N=2000); all others use small (N=200)
  samples <- if (method == "GWass2000") inputs$large else inputs$small

  # Compute the full matrix once and retain both timing stages.
  if (method == "NPT") check_sample_values(samples)
  measured <- time_matrix(samples, method, seeds, M = s$M, validate = FALSE)

  # Atomically save result checkpoint
  save_result(
    list(
      settings        = c(s, code_md5 = computation_hash()),
      distances       = measured$distances,
      seeds           = seeds,
      elapsed_seconds = measured$elapsed_seconds,
      compute_seconds = measured$compute_seconds,
      preprocess_seconds = measured$preprocess_seconds,
      cpu_seconds     = measured$cpu_seconds,
      worker_pid      = Sys.getpid(),
      timing          = "microbenchmark_on_prestandardized_data",
      execution_workers = 1L,
      versions        = versions()
    ),
    path
  )

  message("Saved: ", basename(path))
  path
}

invisible(lapply(settings, run_replication))
