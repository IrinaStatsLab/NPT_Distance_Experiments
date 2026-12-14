# Run from the repository root with source("setup.R") or Rscript setup.R --r-only.
local({
  ROOT <- normalizePath(".", winslash = "/")
  if (!file.exists("R/common.R") || !file.exists("requirements.txt")) {
    stop("Run setup.R from the repository root.")
  }
  source("R/common.R", local = TRUE)
  r_only <- "--r-only" %in% commandArgs(trailingOnly = TRUE)
  override <- Sys.getenv("RETICULATE_PYTHON")

  if (r_only) {
    message("Setting up R packages only. Skipping Python and POT.")
  } else if (nzchar(override)) {
    if (!file.exists(override) || dir.exists(override)) {
      stop("RETICULATE_PYTHON must point to a Python executable: ", override)
    }
    message("Checking existing Python without installing Python packages: ", override)
  } else {
    python <- project_python()
    if (!file.exists(python)) {
      if (file.exists(".venv")) {
        stop("Incomplete .venv. Inspect it before retrying, or set RETICULATE_PYTHON.")
      }
      candidates <- if (.Platform$OS.type == "windows") c("python", "python3") else c("python3", "python")
      available <- Sys.which(candidates)
      if (!any(nzchar(available))) stop("Python was not found. Add Python to PATH or set RETICULATE_PYTHON.")
      base_python <- unname(available[nzchar(available)][1])
      if (system2(base_python, c("-m", "venv", ".venv")) != 0L) {
        stop("Could not create .venv. Check that Python includes venv and pip.")
      }
    }
    # Check the target before allowing pip to change anything.
    check <- "import sys, pathlib; sys.exit(sys.prefix == sys.base_prefix or pathlib.Path(sys.prefix).resolve() != pathlib.Path('.venv').resolve())"
    if (!file.exists(".venv/pyvenv.cfg") || system2(python, c("-c", shQuote(check))) != 0L) {
      stop("The selected Python does not belong to this project's .venv.")
    }
    if (system2(python, c("-m", "pip", "install", "--disable-pip-version-check", "-r", "requirements.txt")) != 0L) {
      stop("Could not install the Python packages listed in requirements.txt.")
    }
  }

  installed <- rownames(installed.packages(noCache = TRUE))
  missing <- setdiff(cran_packages, installed)
  if (length(missing)) {
    install.packages(missing, repos = "https://cloud.r-project.org")
  }
  if (!"NonparaTransport" %in% installed || utils::packageVersion("NonparaTransport") < "1.1.2") {
    remotes::install_github("IrinaStatsLab/NonparaTransport@65ff41a41ec7b6cd29f5b53cd21d86bf990a7190",
                            repos = "https://cloud.r-project.org", upgrade = "never")
  }

  # Check in a fresh R process so setup does not bind the caller to Python.
  rscript <- if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript"
  args <- c("scripts/check_environment.R", if (r_only) "--r-only")
  if (system2(file.path(R.home("bin"), rscript), args) != 0L) {
    stop("Environment check failed. See the messages above.")
  }
})
