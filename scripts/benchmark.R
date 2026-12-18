# ==============================================================================
# Single-distance benchmark: evaluate methods and repetitions sequentially
# ==============================================================================

script_argument <- grep("^--file=", commandArgs(), value = TRUE)
script_path <- sub("^--file=", "", script_argument[1])
ROOT <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)

source(file.path(ROOT, "R", "common.R"))
source(file.path(ROOT, "R", "inputs.R"))
source(file.path(ROOT, "R", "distances.R"))

init_python()

# ------------------------------------------------------------------------------
# 1. Benchmark Configuration & Settings
# ------------------------------------------------------------------------------

study <- Sys.getenv("STUDY", "simulation")
if (!study %in% c("simulation", "real")) {
  stop("STUDY must be either 'simulation' or 'real'.")
}

methods <- env_list("METHODS", "NPT,SW10,SW100,Sinkhorn1,Sinkhorn10,GWass200,GWass2000")

require_npt_timing_api(methods)

pair_repetitions   <- env_int("PAIR_REPS", 100L)
quantile_count     <- env_int("M", 100L)
dataset_repetitions<- env_int("REPS", 5L)
dimensions         <- if (study == "simulation") as.integer(env_list("DIMENSIONS", "2,5")) else 2L
n_distributions    <- env_int("N_DISTRIBUTIONS", 100L, minimum = 2L)
n_observations     <- env_int("N_OBSERVATIONS", 200L, minimum = 2L)
n_reference        <- env_int("REFERENCE_OBSERVATIONS", 2000L, minimum = 2L)
workers            <- 1L # One R process runs all repetitions.
scope              <- Sys.getenv("SCOPES", "pair")

#' Checksum of the input file, or NA for freshly generated simulation data
input_md5_for <- function(d) {
  if (study == "real") return(file_hash(real_input_path()))
  NA_character_
}

# Stable study paths let reruns resume.
# scripts/summarize.R builds runtime tables from the timing files.
if (!identical(scope, "pair")) {
  stop("scripts/benchmark.R times single pairs only (SCOPES=pair). Matrix timings come from simulation/run.R and real/run.R.")
}
timing_directory <- output_dir(study, "timings")

# Real-data study adjustments
if (study == "real") {
  real_inputs <- load_real_inputs(require_variation = "NPT" %in% methods)
  methods <- setdiff(methods, "GWass2000")  # Real data uses all observations for GWass200
}

# Validate each saved timing file before reusing it.
groups <- expand.grid(d = dimensions, method = methods, stringsAsFactors = FALSE)
group_paths <- file.path(timing_directory, sprintf("d%d_%s_%s.rds", groups$d, groups$method, scope))
same_setting <- function(x) {
  s <- x$settings
  design <- s$input$design
  if (is.null(design)) design <- "nonparanormal"
  same_sizes <- study == "real" || (identical(design, "nonparanormal") &&
    identical(s$input$n, n_distributions) &&
    all(s$input$N == n_observations) && identical(s$input$reference_N, n_reference))
  repetitions <- seq_len(pair_repetitions)
  same_pairs <- if (study == "real") {
    indices <- as.integer(env_list("REAL_PAIR", "219,446"))
    length(indices) == 2L && all(x$observations$pair_i == indices[1]) &&
      all(x$observations$pair_j == indices[2])
  } else {
    identical(x$observations$dataset_rep, 1L + (repetitions - 1L) %% dataset_repetitions)
  }
  identical(x$observations$rep, repetitions) && length(x$repetitions) == pair_repetitions && same_pairs &&
    identical(s$M, quantile_count) && identical(s$input$input_md5, input_md5_for(s$d)) && same_sizes
}
prepare_comparison(group_paths,
  records = function(x) x$repetitions,
  complete = same_setting)

# ------------------------------------------------------------------------------
# 2. Timing Execution
# ------------------------------------------------------------------------------

input_records <- list()

# Times one repetition. All task inputs and seeds are plain R objects;
# setup, warm-up and output writing are outside the measured expressions.
benchmark_repetition <- function(task) {
  samples <- task$samples
  method <- task$method
  seeds <- task$seeds
  quantile_count <- task$M

  # Warm each process once per dimension/method/scope.
  warm_key <- paste(task$d, method, task$scope)
  need_warmup <- !identical(get0(".benchmark_warm_key", envir = .GlobalEnv), warm_key)
  if (need_warmup) {
    assign(".benchmark_warm_key", warm_key, envir = .GlobalEnv)
  }

  # CPU accounting includes the timer's calibration/GC; microbenchmark wall
  # measurements below contain only the requested computation expressions.
  measured <- time_matrix(
    samples, method, seeds,
    M = quantile_count, validate = FALSE, warm_up = need_warmup
  )

  observation <- data.frame(
    d = task$d, method = method, scope = task$scope, rep = task$rep,
    dataset_rep = task$dataset_rep,
    first_projection_seed = if (length(seeds)) paste(seeds[[1]], collapse = ":") else NA_character_,
    pair_i = task$indices[1], pair_j = task$indices[2],
    workers = task$workers, worker_pid = Sys.getpid(),
    node = unname(Sys.info()["nodename"]),
    cpu_ms = measured$cpu_seconds * 1000,
    compute_ms = measured$compute_seconds * 1000,
    preprocess_ms = measured$preprocess_seconds * 1000,
    total_ms = measured$elapsed_seconds * 1000
  )
  # One repetition record; the caller saves all repetitions of a group in one file.
  list(
    observation = observation,
    distances = NULL,
    seeds = seeds, settings = task[setdiff(names(task), c("samples", "seeds"))],
    versions = versions(), code_md5 = computation_hash(),
    timing_code_md5 = setNames(
      file_hash(c(file.path(ROOT, "R", "common.R"), file.path(ROOT, "scripts", "benchmark.R"))),
      c("common.R", "benchmark.R")
    )
  )
}

# Save each group of repetitions before advancing to the next method.
for (dimension in dimensions) {
  pending <- methods[!file.exists(group_paths[groups$d == dimension])]
  if (!length(pending)) {
    message("Reusing all pair timings for d=", dimension)
    next
  }
  # Prepare sample datasets prior to timing
  datasets <- if (study == "simulation") {
    lapply(seq_len(dataset_repetitions), function(rep_idx) {
      dataset <- simulation_inputs(
        dimension = dimension,
        replication = rep_idx,
        n = n_distributions,
        N = n_observations,
        reference_N = n_reference,
        include_reference = "GWass2000" %in% pending
      )
      if ("NPT" %in% methods) check_sample_values(dataset$small)
      dataset
    })
  } else {
    list(list(small = real_inputs$samples))
  }
  input_records[[as.character(dimension)]] <- list(
    n = length(datasets[[1]]$small),
    N = vapply(datasets[[1]]$small, nrow, integer(1)),
    reference_N = if (study == "simulation") n_reference else NULL,
    input_md5 = input_md5_for(dimension)
  )
  if (study == "simulation") input_records[[as.character(dimension)]]$design <- "nonparanormal"

  for (method in pending) {
    tasks <- lapply(seq_len(pair_repetitions), function(repetition) {
      # Cycle through prepared datasets across repetitions
      dataset_idx <- 1L + (repetition - 1L) %% length(datasets)
      dataset <- datasets[[dataset_idx]]
      samples <- if (method == "GWass2000") dataset$large else dataset$small

      # Simulations use the same randomly selected pair across methods in each repetition.
      # For SHHS, the default positions identify the two subjects with the most events
      # in the study cohort.
      set.seed(100L + repetition, kind = "Mersenne-Twister", sample.kind = "Rejection")
      indices <- if (study == "real") {
        as.integer(env_list("REAL_PAIR", "219,446"))
      } else {
        sample(seq_along(samples), 2L)
      }

      if (length(indices) != 2L || anyNA(indices) || anyDuplicated(indices) || any(indices < 1L | indices > length(samples))) {
        stop("REAL_PAIR must contain two distinct valid subject positions.")
      }
      samples <- samples[indices]

      # Deterministic seeds allocated for stochastic comparators
      n_pairs <- length(samples) * (length(samples) - 1L) / 2L
      seeds <- replication_seeds(n_pairs, repetition, method, dimension, scope, study)

      list(
        d = dimension, method = method, scope = scope, rep = repetition,
        dataset_rep = dataset_idx, samples = samples, seeds = seeds,
        M = quantile_count, indices = indices, workers = 1L,
        study = study,
        input = input_records[[as.character(dimension)]],
        input_seed = if (study == "simulation") simulation_seed(dimension, dataset_idx) else NA_integer_,
        input_md5 = input_records[[as.character(dimension)]]$input_md5
      )
    })

    group_path <- file.path(timing_directory, sprintf("d%d_%s_%s.rds", dimension, method, scope))
    message("Timing d=", dimension, " ", method, " ", scope, ": computing ", pair_repetitions, " repetitions.")
    records <- lapply(tasks, benchmark_repetition)
    per_repetition <- c("samples", "seeds", "rep", "dataset_rep", "indices", "input_seed")
    save_result(list(
      settings = tasks[[1]][setdiff(names(tasks[[1]]), per_repetition)],
      observations = do.call(rbind, lapply(records, `[[`, "observation")),
      repetitions = records
    ), group_path)
  }
}
