# Run from the repository root with Rscript, or source this file in R.
run_experiment <- function(experiment, tablefigures = FALSE, wass2000 = FALSE) {
  choices <- c("simulation", "high-dim", "copula", "ring-prime", "sliced", "scaling", "shhs", "shhs-scaling")
  if (length(experiment) != 1L || !experiment %in% choices) {
    stop("Choose one experiment: ", paste(choices, collapse = ", "), call. = FALSE)
  }
  if (!is.logical(tablefigures) || length(tablefigures) != 1L || is.na(tablefigures)) {
    stop("tablefigures must be TRUE or FALSE.")
  }
  if (!is.logical(wass2000) || length(wass2000) != 1L || is.na(wass2000)) {
    stop("wass2000 must be TRUE or FALSE.")
  }
  if (wass2000 && !experiment %in% c("simulation", "high-dim")) {
    stop("Only simulation and high-dim support --wass2000.")
  }
  if (tablefigures && wass2000) stop("Choose either tablefigures or wass2000.")
  if (!file.exists("scripts/benchmark.R")) stop("Run from the repository root.")

  rscript <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
  run_step <- function(script, ...) {
    message("Running ", script)
    status <- system2(rscript, c(script, ..., if (tablefigures) "--tablefigures"))
    if (status != 0L) stop(script, " exited with status ", status, call. = FALSE)
    invisible(NULL)
  }

  # Restore the caller's settings even if a step fails.
  threads <- c("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
               "BLIS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS")
  selectors <- c("DIMENSIONS", "METHODS", "REAL_REPS")
  previous <- Sys.getenv(c(threads, selectors, "STUDY"), unset = NA_character_)
  on.exit({
    Sys.unsetenv(names(previous)[is.na(previous)])
    if (any(!is.na(previous))) do.call(Sys.setenv, as.list(previous[!is.na(previous)]))
  })
  do.call(Sys.setenv, as.list(setNames(rep("1", length(threads)), threads)))
  Sys.unsetenv(selectors)

  study <- if (experiment %in% c("shhs", "shhs-scaling")) "real" else "simulation"
  Sys.setenv(STUDY = study)
  if (study == "simulation") Sys.setenv(REAL_REPS = 0)

  if (experiment %in% c("copula", "ring-prime")) {
    script <- if (experiment == "copula") "simulation/copula.R" else "simulation/ring_prime.R"
    run_step(script)
  } else if (experiment == "sliced") {
    if (!tablefigures) run_step("simulation/sliced.R")
    run_step("simulation/summarize_sliced.R")
  } else if (experiment %in% c("scaling", "shhs-scaling")) {
    if (!tablefigures && study == "real") {
      checkpoint <- file.path(Sys.getenv("OUTPUT_ROOT", "outputs"), "scaling",
                              "results", "simulation_sweep.rds")
      if (!file.exists(checkpoint)) stop("Run scaling first. Missing ", checkpoint)
    }
    if (!tablefigures) run_step(file.path(study, "scaling_sensitivity.R"))
    run_step("scripts/summarize_scaling.R")
  } else {
    if (study == "simulation") {
      methods <- c("NPT", "SW10", "SW100", "Sinkhorn1", "Sinkhorn10", "GWass200")
      if (experiment == "high-dim") {
        methods <- setdiff(methods, "Sinkhorn1")
        Sys.setenv(DIMENSIONS = "20,50")
      }
      if (wass2000) methods <- c(methods, "GWass2000")
      Sys.setenv(METHODS = paste(methods, collapse = ","))
    }
    if (!tablefigures) {
      run_step(file.path(study, "run.R"))
      run_step("scripts/benchmark.R")
    }
    run_step("scripts/summarize.R", if (study == "real") "--real-only")
  }
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) == 2L && args[2L] %in% c("--tablefigures", "--wass2000")) {
    run_experiment(args[1L], tablefigures = args[2L] == "--tablefigures",
                   wass2000 = args[2L] == "--wass2000")
  } else {
    run_experiment(args)
  }
}
