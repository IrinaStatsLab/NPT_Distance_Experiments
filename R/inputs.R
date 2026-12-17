# ==============================================================================
# Data generation, standardization, and input loading routines
# ==============================================================================

# ------------------------------------------------------------------------------
# 1. Collection Standardization
# ------------------------------------------------------------------------------

# Check the two value assumptions skipped by timed NPT calls.
check_sample_values <- function(samples, require_variation = TRUE) {
  for (i in seq_along(samples)) {
    for (j in seq_len(ncol(samples[[i]]))) {
      limits <- range(samples[[i]][, j])
      if (!all(is.finite(limits))) {
        stop(sprintf("Sample %d, column %d contains nonfinite values.", i, j))
      }
      if (require_variation && limits[1L] == limits[2L]) {
        stop(sprintf("Sample %d, column %d is constant.", i, j))
      }
    }
  }
  invisible(NULL)
}

#' Standardize all distributions together before benchmarking any distance method.
standardize_collection <- function(distributions) {
  variables <- colnames(distributions[[1L]])
  if (is.null(variables)) variables <- paste0("V", seq_len(ncol(distributions[[1L]])))
  NonparaTransport:::.standardize_pooled_median_mad(distributions, variables)$data
}

# ------------------------------------------------------------------------------
# 2. Synthetic Nonparanormal Distribution Generation
# ------------------------------------------------------------------------------

#' Generate Synthetic Nonparanormal Distributions
#'
#' Simulates n multivariate distributions with varying Gaussian dependence
#' (parameterized by AR(1) correlation rho) and marginal skewness/kurtosis
#' (parameterized by monotone transformation index lambda).
#'
#' Model:
#'   Z ~ N(0, Sigma(rho)), where Sigma_{jk} = rho^|j - k|
#'   X = (1 - lambda) * exp(0.6 * Z) + lambda * 0.8 * log(1 + 0.8 * exp(Z))
#'
#' @param n Number of distributions to generate.
#' @param N Number of observations per distribution.
#' @param d Dimension of each observation vector.
#' @return A list of n standardized N x d matrices.
make_distributions <- function(n, N, d) {
  grid_size <- ceiling(sqrt(n))

  # Construct a 2D parameter grid spanning correlation and marginal transformation
  param_grid <- expand.grid(
    rho = seq(-0.8, 0.8, length.out = grid_size),
    lambda = seq(0, 1, length.out = grid_size)
  )
  parameters <- param_grid[seq_len(n), ]

  # Generate each distribution according to its (rho, lambda) parameters
  distributions <- lapply(seq_len(n), function(dist_idx) {
    rho <- parameters$rho[dist_idx]
    lambda <- parameters$lambda[dist_idx]

    # AR(1) correlation matrix: Sigma_{jk} = rho^|j - k|
    correlation <- outer(seq_len(d), seq_len(d), function(j, k) rho^abs(j - k))

    # Draw multivariate Gaussian samples
    gaussian_samples <- MASS::mvrnorm(N, rep(0, d), correlation)

    # Apply nonparanormal marginal transformation
    (1 - lambda) * exp(0.6 * gaussian_samples) +
      lambda * 0.8 * log(1 + 0.8 * exp(gaussian_samples))
  })

  # Use the same pooled scale for every distribution in this collection.
  standardize_collection(distributions)
}

# ------------------------------------------------------------------------------
# 3. Simulation Input Loader
# ------------------------------------------------------------------------------

if (Sys.getenv("SIMULATION_DESIGN", "nonparanormal") != "nonparanormal") {
  stop("Unset SIMULATION_DESIGN for the main study. Run Rscript run.R copula for the copula study.")
}

#' Dataset Seed, Preserving the Original First 100 Replications per Dimension
simulation_seed <- function(dimension, replication) {
  # Separate the new dimensions from the positive seeds of the original study.
  if (dimension %in% c(20L, 50L)) {
    return(as.integer(-(2 * (replication - 1) + match(dimension, c(20L, 50L)))))
  }
  dimension_id <- match(dimension, c(2L, 5L)) - 1L
  # Alternate 100-replication blocks between dimensions to prevent overlap
  # when REPS exceeds 100 (the original 100+rep / 200+rep schedule overlapped).
  block <- (replication - 1) %/% 100
  position <- (replication - 1) %% 100 + 1
  seed <- 100 + 100 * (2 * block + dimension_id) + position
  if (is.na(seed) || seed > .Machine$integer.max) stop("Unsupported dimension or replication seed.")
  as.integer(seed)
}

#' Generate the Simulation Inputs of One Dimension and Replication
#'
#' @param dimension Simulation dimension (2, 5, 20 or 50).
#' @param replication Replication index (1-based integer).
#' @param n Number of distributions (default: 100).
#' @param N Number of observations per distribution (default: 200).
#' @param reference_N Observations for ground-truth reference (default: 2000).
#' @param include_reference Generate the large sample only for methods that need it.
#' @return Small samples and, when requested, large reference samples.
simulation_inputs <- function(dimension, replication, n = 100L, N = 200L, reference_N = 2000L,
                              include_reference = TRUE) {
  # Reproducible dataset seed schedule: 101-105 for 2D, 201-205 for 5D
  seed <- simulation_seed(dimension, replication)
  set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")

  # Generate small and reference collections independently
  small <- make_distributions(n, N, dimension)
  large <- if (include_reference) make_distributions(n, reference_N, dimension)

  list(small = small, large = large)
}

# Figures use the requested source. Scaling can reuse a compatible local matrix
# or run independently with the supplied replication.
wasserstein_reference <- function(dimension, replication, source = c("auto", "local", "supplied"),
                                  n = 100L, N = 200L, reference_N = 2000L) {
  source <- match.arg(source)
  expected <- list(design = "nonparanormal", d = dimension, rep = replication,
                   method = "GWass2000", n = n, N = N, reference_N = reference_N,
                   input_seed = simulation_seed(dimension, replication))
  compatible <- function(record) {
    settings <- record$settings
    # The original manuscript checkpoints predate the design field.
    if (is.null(settings$design)) settings$design <- "nonparanormal"
    x <- record$distances
    identical(settings[names(expected)], expected) && is.numeric(x) &&
      identical(dim(x), c(n, n)) && all(is.finite(x)) && all(x >= 0) &&
      all(diag(x) == 0) && isSymmetric(x)
  }

  if (source != "supplied") {
    path <- file.path(output_dir("simulation", "results"),
                      sprintf("d%d_rep%02d_GWass2000.rds", dimension, replication))
    if (file.exists(path)) {
      local <- readRDS(path)
      if (compatible(local)) {
        message("Using local reference: ", basename(path))
        return(local$distances)
      }
      message("Incompatible reference: ", path)
    }
    if (source == "local") stop("A compatible reference is required: ", path)
  }

  path <- file.path(ROOT, "simulation", "wasserstein_reference.rds")
  supplied <- readRDS(path)[[as.character(dimension)]]
  if (!compatible(supplied)) {
    stop("No supplied reference matches d=", dimension, ", replication ", replication,
         " and the requested sample sizes. Run the simulation with wass2000 = TRUE.")
  }
  message("Using supplied reference for d=", dimension)
  supplied$distances
}

# ------------------------------------------------------------------------------
# 4. Real-Data (SHHS) Input Loader & Alignment
# ------------------------------------------------------------------------------

#' Normalize Subject IDs (Replaces Underscores with Hyphens)
normalize_subject_ids <- function(ids) {
  gsub("_", "-", as.character(ids))
}

#' Resolve Real Data File Path (default: the input written by real/prepare.R)
real_input_path <- function() {
  Sys.getenv("REAL_DATA", file.path(ROOT, "real", "distributions.rds"))
}

#' Load and Validate Real-Data Inputs (SHHS)
#'
#' Loads subject desaturation distributions and clinical metadata, ensuring:
#' - Each subject matrix is 2-column numeric (depth, duration) with at least 2 events.
#' - Subject IDs in sample matrices match metadata exactly.
#'
#' @param path Path to the prepared RDS file.
#' @param require_variation Check that every column varies within each subject for NPT.
#' @return List containing `samples` (standardized matrices), `raw_samples` (optional),
#'   `metadata` (data frame with `id` and `odi`), and `ids` (normalized subject IDs).
load_real_inputs <- function(path = real_input_path(), require_variation = FALSE) {
  if (!file.exists(path)) {
    stop("Missing real-data input file: ", path,
         ". Run Rscript real/prepare.R with the CSV inputs described in real/README.md, or set REAL_DATA.")
  }
  inputs <- readRDS(path)

  if (is.null(inputs$samples) || is.null(inputs$metadata)) {
    stop("Input data must contain 'samples' and 'metadata'.")
  }

  # Ensure matrices and normalized ID alignment
  inputs$samples <- lapply(inputs$samples, as.matrix)
  inputs$ids <- normalize_subject_ids(names(inputs$samples))

  if (length(inputs$ids) != length(inputs$samples) || anyDuplicated(inputs$ids)) {
    stop("Each subject distribution must have a unique subject ID as its list name.")
  }

  # Check matrix structure before scanning the standardized values.
  valid_samples <- vapply(inputs$samples, function(mat) {
    is.numeric(mat) && ncol(mat) == 2L && nrow(mat) >= 2L
  }, logical(1))

  if (length(inputs$samples) < 3L || !all(valid_samples)) {
    stop("Dataset must contain at least 3 subjects with valid 2-column numeric matrices (>= 2 rows).")
  }

  check_sample_values(inputs$samples, require_variation = require_variation)

  if (anyNA(inputs$ids) || any(!nzchar(inputs$ids))) {
    stop("Subject IDs must be non-missing and non-empty.")
  }
  names(inputs$samples) <- inputs$ids

  # Validate and align metadata
  metadata <- inputs$metadata
  if (!all(c("id", "odi") %in% names(metadata))) {
    stop("Metadata must contain 'id' and 'odi' columns.")
  }
  metadata$id <- normalize_subject_ids(metadata$id)

  if (anyDuplicated(metadata$id)) {
    stop("Duplicate subject IDs in metadata.")
  }

  # Align metadata rows to match samples order
  inputs$metadata <- metadata[match(inputs$ids, metadata$id), , drop = FALSE]
  if (anyNA(inputs$metadata$id) || anyNA(inputs$metadata$odi)) {
    stop("Missing subject ID or ODI value in metadata after alignment.")
  }

  if (!is.null(inputs$raw_samples)) {
    names(inputs$raw_samples) <- normalize_subject_ids(names(inputs$raw_samples))
  }

  inputs
}

#' Add Age Metadata from External Demographic Sources
#'
#' Joins optional subject age from `real/metadata.csv` or SAS dataset `real/shhs1.sas7bdat`.
#'
#' @param inputs Inputs list returned by `load_real_inputs()`.
#' @return Updated inputs list with `inputs$metadata$age`.
add_age_metadata <- function(inputs) {
  csv_path <- file.path(ROOT, "real", "metadata.csv")
  sas_path <- file.path(ROOT, "real", "shhs1.sas7bdat")

  if (file.exists(csv_path)) {
    demographic <- read.csv(csv_path, colClasses = c(id = "character"))
    if (!all(c("id", "age") %in% names(demographic))) {
      stop("metadata.csv must contain 'id' and 'age' columns.")
    }
  } else if (!"age" %in% names(inputs$metadata) && file.exists(sas_path)) {
    sas_data <- haven::read_sas(sas_path)
    demographic <- data.frame(id = as.character(sas_data$pptid), age = sas_data$age_s1)
  } else {
    return(inputs)
  }

  demographic$id <- normalize_subject_ids(demographic$id)
  if (anyDuplicated(demographic$id)) {
    stop("Duplicate subject IDs in demographic age source.")
  }

  # Join age by subject ID
  inputs$metadata$age <- demographic$age[match(inputs$ids, demographic$id)]
  inputs
}
