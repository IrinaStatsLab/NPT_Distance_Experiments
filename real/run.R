# ==============================================================================
# Real Data (SHHS): Distance matrix computation runner
# ==============================================================================
# Computes pairwise distance matrices across all eligible sleep subjects.
# Each replication evaluates the methods sequentially.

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
# 1. Configuration & Task Setup
# ------------------------------------------------------------------------------

methods <- env_list("METHODS", "NPT,SW10,SW100,Sinkhorn1,Sinkhorn10,GWass200")
require_npt_timing_api(methods)
input_path <- real_input_path()
inputs     <- load_real_inputs(input_path, require_variation = "NPT" %in% methods)
input_md5  <- file_hash(input_path)
quantile_count <- env_int("M", 100L)

replications <- seq_len(env_int("REAL_REPS", 5L))
results_dir <- output_dir("real", "results")

# ------------------------------------------------------------------------------
# 2. Method Execution Function
# ------------------------------------------------------------------------------

run_method <- function(method, replication) {
  result_path <- file.path(results_dir, real_result_name(method, replication))

  # prepare_comparison() kept this file, so it used the current input and M.
  if (file.exists(result_path)) {
    message("Reusing saved matrix: ", basename(result_path))
    return(result_path)
  }

  subject_count <- length(inputs$samples)
  pair_count    <- subject_count * (subject_count - 1L) / 2L
  seeds         <- replication_seeds(pair_count, replication = replication, method = method,
                                     dimension = 2L, study = "real")

  # Repeat preparation for every replication; its time belongs to the total.
  measured <- time_matrix(inputs$samples, method, seeds, M = quantile_count, validate = FALSE)
  distances <- measured$distances

  dimnames(distances) <- list(inputs$ids, inputs$ids)

  save_result(
    list(
      method          = method,
      rep             = replication,
      M               = quantile_count,
      distances       = distances,
      seeds           = seeds,
      elapsed_seconds = measured$elapsed_seconds,
      compute_seconds = measured$compute_seconds,
      preprocess_seconds = measured$preprocess_seconds,
      cpu_seconds     = measured$cpu_seconds,
      worker_pid      = Sys.getpid(),
      timing          = "microbenchmark_on_prestandardized_data",
      execution_workers = 1L,
      versions        = versions(),
      input_md5       = input_md5,
      code_md5        = computation_hash()
    ),
    result_path
  )

  message("Saved: ", basename(result_path))
  result_path
}

# ------------------------------------------------------------------------------
# 3. Validate saved matrices before computing any missing results
# ------------------------------------------------------------------------------

for (replication in replications) {
  paths <- file.path(results_dir, real_result_name(methods, replication))
  prepare_comparison(paths, complete = function(x) {
    identical(x$input_md5, input_md5) && identical(x$M, quantile_count)
  })
}

for (replication in replications) {
  for (method in methods) run_method(method, replication)
}
