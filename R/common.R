# ==============================================================================
# Shared execution and environment support for simulation and real-data studies
# ==============================================================================

# ------------------------------------------------------------------------------
# 1. Environment Variable Parsing
# ------------------------------------------------------------------------------

#' Read an Integer Environment Variable
#'
#' @param name Name of the environment variable.
#' @param default Default integer value if the variable is unset.
#' @param minimum Minimum allowed value (default: 1).
#' @return An integer value.
env_int <- function(name, default, minimum = 1L) {
  raw_val <- Sys.getenv(name, as.character(default))
  value <- suppressWarnings(as.numeric(raw_val))

  is_valid <- length(value) == 1L &&
    is.finite(value) &&
    value == floor(value) &&
    value >= minimum

  if (!is_valid) {
    stop(name, " must be an integer >= ", minimum, call. = FALSE)
  }
  as.integer(value)
}

#' Read a Comma-Separated List Environment Variable
#'
#' @param name Name of the environment variable.
#' @param default Default comma-separated string if unset.
#' @return Character vector of trimmed, non-empty values.
env_list <- function(name, default) {
  raw_val <- Sys.getenv(name, default)
  values <- trimws(strsplit(raw_val, ",", fixed = TRUE)[[1]])

  if (!length(values) || any(!nzchar(values)) || anyDuplicated(values)) {
    stop(name, " must be a comma-separated list without empty or repeated values.")
  }
  values
}

# ------------------------------------------------------------------------------
# 2. Python & Reticulate Initialization
# ------------------------------------------------------------------------------

cran_packages <- c(
  "reticulate", "MASS", "mvtnorm", "ggplot2", "ggrastr", "patchwork",
  "haven", "microbenchmark", "scales", "remotes"
)

project_python <- function() {
  executable <- if (.Platform$OS.type == "windows") "Scripts/python.exe" else "bin/python"
  file.path(ROOT, ".venv", executable)
}

# An explicit interpreter takes precedence over the project environment.
init_python <- function() {
  python_path <- Sys.getenv("RETICULATE_PYTHON", unset = "")
  if (!nzchar(python_path)) python_path <- project_python()
  if (!nzchar(Sys.getenv("RETICULATE_PYTHON")) && !file.exists(python_path) && nzchar(Sys.getenv("CONDA_PREFIX"))) {
    executable <- if (.Platform$OS.type == "windows") "python.exe" else "bin/python"
    python_path <- file.path(Sys.getenv("CONDA_PREFIX"), executable)
  }
  if (!file.exists(python_path) || dir.exists(python_path)) {
    stop("Python executable not found: ", python_path, ". Run setup.R or set RETICULATE_PYTHON.")
  }


  # Restrict underlying BLAS/OpenMP libraries to 1 thread per R worker.
  # Disable unused deep learning frameworks in POT to save memory.
  Sys.setenv(
    RETICULATE_PYTHON = python_path,
    OMP_NUM_THREADS = "1",
    MKL_NUM_THREADS = "1",
    OPENBLAS_NUM_THREADS = "1",
    BLIS_NUM_THREADS = "1",
    VECLIB_MAXIMUM_THREADS = "1",
    POT_BACKEND_DISABLE_TENSORFLOW = "1",
    POT_BACKEND_DISABLE_PYTORCH = "1",
    POT_BACKEND_DISABLE_JAX = "1"
  )

  reticulate::use_python(python_path, required = TRUE)
  assign("np", reticulate::import("numpy"), envir = .GlobalEnv)
  assign("ot", reticulate::import("ot"), envir = .GlobalEnv)
}

# ------------------------------------------------------------------------------
# 3. Directories, Hashing & Atomic Checkpoints
# ------------------------------------------------------------------------------

# Keep the two simulation benchmarks separate under the same OUTPUT_ROOT.
simulation_folder <- function(dimensions = as.integer(env_list("DIMENSIONS", "2,5"))) {
  if (all(dimensions %in% c(20L, 50L))) "high_dim" else "simulation_main"
}

#' Resolve and Create Output Directory
#'
#' @param study Study name, such as 'simulation', 'real', or 'scaling'.
#' @param kind Output subfolder ('results', 'timings', 'tables', 'figures').
#' @return Path to the created directory (relative if OUTPUT_ROOT is relative).
output_dir <- function(study, kind) {
  output_root <- Sys.getenv("OUTPUT_ROOT", file.path(ROOT, "outputs"))
  if (study == "simulation") study <- simulation_folder()
  directory <- file.path(output_root, study, kind)
  dir.create(directory, recursive = TRUE, showWarnings = FALSE)
  directory
}

# Use the supplied summaries only when re-exporting without local checkpoints.
saved_results <- function() {
  readRDS(file.path(ROOT, "simulation", "saved_results.rds"))
}

copula_checkpoint <- function(filename) {
  path <- file.path(output_dir("copula", "results"), filename)
  if ("--tablefigures" %in% commandArgs(trailingOnly = TRUE) && !file.exists(path)) {
    path <- file.path(ROOT, "outputs", "copula", "results", filename)
  }
  path
}

#' Path of a Diagnostic File
#'
#' Ancillary files support debugging and checks. Tables and figures never need them.
ancillary_path <- function(name) {
  output_root <- Sys.getenv("OUTPUT_ROOT", file.path(ROOT, "outputs"))
  if (simulation_folder() == "high_dim") output_root <- file.path(output_root, "high_dim")
  directory <- file.path(output_root, "ancillary")
  dir.create(directory, recursive = TRUE, showWarnings = FALSE)
  file.path(directory, name)
}

#' Compute MD5 Hash of a File
file_hash <- function(path) {
  unname(tools::md5sum(path))
}

#' Checksum of Computation Scripts
#'
#' Recorded in every checkpoint as provenance. Nothing compares it: after a change
#' to the computation code, use a new OUTPUT_ROOT.
computation_hash <- function() {
  # Normalize CRLF so identical source files have the same checksum across platforms.
  paths <- file.path(ROOT, "R", c("inputs.R", "distances.R"))
  vapply(paths, function(path) {
    contents <- readChar(path, file.info(path)$size, useBytes = TRUE)
    if (!grepl("\r\n", contents, fixed = TRUE)) return(file_hash(path))
    temporary <- tempfile("npt-source-")
    on.exit(unlink(temporary))
    writeBin(charToRaw(gsub("\r\n", "\n", contents, fixed = TRUE)), temporary)
    file_hash(temporary)
  }, character(1), USE.NAMES = FALSE)
}

#' Atomically Save an RDS Result
#'
#' Writes to a temporary file first, then renames to the destination path.
#' This guarantees that interrupted or killed tasks do not leave corrupt files.
#'
#' @param result Object to serialize.
#' @param path Destination RDS path.
#' @param overwrite Replace an existing checkpoint after the new file is written.
save_result <- function(result, path, overwrite = FALSE) {
  if (!overwrite && file.exists(path)) {
    stop("Result checkpoint already exists: ", path)
  }

  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  temporary_path <- tempfile(".writing-", tmpdir = dirname(path))
  on.exit(unlink(temporary_path), add = TRUE)

  saveRDS(result, temporary_path)
  if (!file.rename(temporary_path, path)) {
    stop("Could not finalize result checkpoint: ", path)
  }
}

#' Record Environment and Package Versions
versions <- function() {
  list(
    R = R.version.string,
    R_executable = unname(Sys.which("Rscript")),
    BLAS = unname(extSoftVersion()["BLAS"]),
    NonparaTransport = as.character(utils::packageVersion("NonparaTransport")),
    python = reticulate::py_config()$python,
    numpy = np$`__version__`,
    POT = ot$`__version__`,
    node = unname(Sys.info()["nodename"])
  )
}

# ------------------------------------------------------------------------------
# 4. Result Names and Comparison Reuse
# ------------------------------------------------------------------------------

# Replication 1 retains the historical filename used by figures and saved results.
real_result_name <- function(method, rep) {
  n <- max(length(method), length(rep))
  method <- rep_len(method, n)
  rep <- rep_len(rep, n)
  ifelse(rep == 1L, paste0(method, ".rds"), sprintf("%s_rep%02d.rds", method, rep))
}

# Keep completed local work when another method is missing. Never silently
# overwrite a timing from another machine, software environment or setting.
prepare_comparison <- function(paths, records = function(x) list(x), complete = function(x) TRUE) {
  existing <- paths[file.exists(paths)]
  if (!length(existing)) return(invisible(FALSE))

  fields <- c("R", "NonparaTransport", "numpy", "POT", "BLAS", "node")
  current <- versions()[fields]
  compatible <- function(record) identical(record$versions[fields], current)
  for (path in existing) {
    saved <- readRDS(path)
    measurements <- records(saved)
    if (!complete(saved) || !length(measurements) ||
        !all(vapply(measurements, compatible, logical(1)))) {
      stop("Incompatible checkpoint: ", path, ". Set OUTPUT_ROOT to a new directory.")
    }
  }
  invisible(length(existing) == length(paths))
}

# ------------------------------------------------------------------------------
# 5. Export Status
# ------------------------------------------------------------------------------

#' Record One Exported Artifact for ancillary/export_status.csv
#'
#' Rows collect in the global list export_status. scripts/summarize.R reads it
#' after each export script, so a later failure keeps the earlier records.
record_export <- function(path, status = "generated", detail = "") {
  saved <- status %in% c("generated", "partial")
  if (saved && any(!file.exists(path) | file.info(path)$size == 0)) {
    stop("Export was not written: ", paste(path, collapse = ", "))
  }
  row <- data.frame(path = path, status = status, detail = detail,
                    md5 = if (saved) unname(tools::md5sum(path)) else NA_character_)
  previous <- get0("export_status", envir = globalenv(), ifnotfound = list())
  assign("export_status", c(previous, list(row)), envir = globalenv())
  message(status, ": ", paste(basename(path), collapse = ", "),
          if (nzchar(detail)) paste0(" — ", detail) else "")
}
