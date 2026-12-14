# ==============================================================================
# Environment validation script (checks R dependencies and Python/POT setup)
# ==============================================================================

# Locate repository root relative to this script
script_argument <- grep("^--file=", commandArgs(), value = TRUE)
script_path <- sub("^--file=", "", script_argument[1])
ROOT <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)

# Source shared modules
source(file.path(ROOT, "R", "common.R"))
source(file.path(ROOT, "R", "distances.R"))

# 1. Verify required R packages
required_packages <- c("NonparaTransport", cran_packages)
is_installed <- vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
if (!all(is_installed)) {
  missing_pkgs <- required_packages[!is_installed]
  stop("Missing required R packages: ", paste(missing_pkgs, collapse = ", "),
       "\nRun source(\"setup.R\") from the repository root.")
}
if (utils::packageVersion("NonparaTransport") < "1.1.2") {
  stop("The benchmarks require NonparaTransport 1.1.2 or later. Run source(\"setup.R\") in a fresh R session.")
}

require_npt_timing_api("NPT")

if ("--r-only" %in% commandArgs(trailingOnly = TRUE)) {
  message("R dependencies are ready. You can run ring-prime, copula and scaling with the supplied matrices.")
  quit(status = 0L)
}

# 2. Verify Python, NumPy, and POT bindings
init_python()
invisible(reticulate::import("scipy"))

cat("Active software environment:\n")
env_info <- versions()
for (pkg_name in names(env_info)) {
  cat(sprintf("  %-25s : %s\n", pkg_name, env_info[[pkg_name]]))
}

cat("\nEnvironment verification successful. All R and Python dependencies are ready.\n")
