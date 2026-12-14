# ==============================================================================
# Distance computation engine: NPT and POT-based comparator wrappers
# ==============================================================================

# ------------------------------------------------------------------------------
# 1. Pair Indexing & Deterministic Seed Scheduling
# ------------------------------------------------------------------------------

#' Generate Lower-Triangular Indices for All Unordered Pairs
#'
#' Enumerates unique pairs (i, j) with 1 <= j < i <= n in canonical order:
#' (2,1), (3,1), (3,2), ..., (n, n-1).
#'
#' @param n Number of distributions (integer >= 2).
#' @return Data frame with columns `i` and `j` containing n(n-1)/2 rows.
pair_index <- function(n) {
  if (n < 2L) {
    stop("At least two distributions are needed to form pairs.")
  }
  do.call(rbind, lapply(2:n, function(i) {
    data.frame(i = i, j = seq_len(i - 1L))
  }))
}

#' Draw Reproducible Four-Integer Projection Seeds
#'
#' NumPy SeedSequence initializes PCG64 from the supplied integer key. Each pair
#' receives four nonnegative 31-bit integers accepted by POT's RandomState.
#' This avoids the frequent collisions possible with a million scalar seed values.
#'
#' @param n Number of seeds to return.
#' @param offset Offset in the master stream to start drawing from.
#' @param seed Integer seed or integer task key (default: 123).
#' @return List of n integer vectors, each of length four.
projection_seeds <- function(n, offset = 0L, seed = 123L) {
  rng <- np$random$default_rng(as.integer(seed))
  draws <- rng$integers(0L, .Machine$integer.max,
                       size = reticulate::tuple(as.integer(offset + n), 4L))
  lapply(seq_len(n), function(i) as.integer(draws[offset + i, ]))
}

#' Whether a Method Uses Stochastic Projection Seeds
uses_projection_seeds <- function(method) {
  method %in% c("SW10", "SW100")
}

#' Allocate Deterministic Projection Seeds for Sliced Wasserstein
#'
#' The stream key includes study, dimension, scope, replication and method.
#' It never includes the worker ID or scheduling order. All four integers per
#' pair are saved so the actual projections can be reproduced directly.
#'
#' @param pair_count Number of unordered pairs n(n-1)/2.
#' @param replication Replication index (1-based integer).
#' @param method Method name; only SW methods consume projection randomness.
#' @return List of four-integer seed vectors, one per pair, or NULL for deterministic methods.
replication_seeds <- function(pair_count, replication, method, dimension = 0L,
                              scope = "study", study = "simulation") {
  method_id <- match(method, c("NPT", "SW10", "SW100", "Sinkhorn1", "Sinkhorn10", "GWass200", "GWass2000"))
  scope_id <- match(scope, c("study", "pair", "matrix"))
  study_id <- match(study, c("simulation", "real"))
  key <- c(study_id, dimension, scope_id, replication, method_id, 123L)
  if (anyNA(key)) stop("Unknown study, scope or method for projection seeds.")
  if (!uses_projection_seeds(method)) return(NULL)
  projection_seeds(pair_count, seed = key)
}

# ------------------------------------------------------------------------------
# 2. Python / POT Data Conversion
# ------------------------------------------------------------------------------

#' Convert R Sample Matrix to Continuous Double NumPy Array
#'
#' @param samples Numeric matrix of observations (N x d).
#' @return 2D float64 NumPy array.
as_python_samples <- function(samples) {
  samples <- as.matrix(samples)
  storage.mode(samples) <- "double"
  np$array(samples, dtype = "float64")
}

# ------------------------------------------------------------------------------
# 3. Comparator Wrappers (Python POT)
# ------------------------------------------------------------------------------

#' Construct Uniform-Weight Squared-Euclidean POT Inputs
#'
#' @param a Numeric matrix of observations (N_a x d).
#' @param b Numeric matrix of observations (N_b x d).
#' @return List with `first_weights`, `second_weights`, and `cost`.
pot_problem <- function(a, b) {
  first <- as_python_samples(a)
  second <- as_python_samples(b)

  # Uniform empirical observation weights
  n_a <- nrow(a)
  n_b <- nrow(b)
  first_weights <- np$ones(as.integer(n_a), dtype = "float64") / as.double(n_a)
  second_weights <- np$ones(as.integer(n_b), dtype = "float64") / as.double(n_b)

  # Squared Euclidean ground cost matrix
  cost <- ot$dist(first, second, metric = "sqeuclidean")

  list(first_weights = first_weights, second_weights = second_weights, cost = cost)
}

#' Exact Squared 2-Wasserstein Distance (W_2^2)
#'
#' Computes empirical W_2^2 between samples a and b using POT's exact network
#' simplex solver (`ot.emd2`). Observations are weighted uniformly (1/N), and
#' ground costs are squared Euclidean distances C_ij = ||a_i - b_j||_2^2.
#'
#' @param a Numeric matrix of observations (N_a x d).
#' @param b Numeric matrix of observations (N_b x d).
#' @return Numeric scalar representing W_2^2.
wasserstein_squared <- function(a, b) {
  prob <- pot_problem(a, b)
  as.numeric(ot$emd2(prob$first_weights, prob$second_weights, prob$cost))
}

#' Entropic Regularized Optimal Transport Cost (Sinkhorn)
#'
#' Computes the transport cost of the entropic regularized coupling plan via
#' POT's `ot.sinkhorn2`. Evaluated with equal weights and squared Euclidean costs.
#' Returns the un-debiased transport cost, matching the paper's specification.
#'
#' @param a Numeric matrix of observations (N_a x d).
#' @param b Numeric matrix of observations (N_b x d).
#' @param regularization Entropic regularization coefficient (epsilon).
#' @param max_iterations Maximum Sinkhorn scaling iterations (default: 1000).
#' @return Numeric scalar representing regularized transport cost.
sinkhorn_cost <- function(a, b, regularization = 1, max_iterations = 1000L) {
  prob <- pot_problem(a, b)
  as.numeric(ot$sinkhorn2(
    prob$first_weights, prob$second_weights, prob$cost, regularization,
    numItermax = as.integer(max_iterations)
  ))
}

#' Squared Sliced 2-Wasserstein Distance (SW_2^2)
#'
#' Projects multivariate samples onto P random unit vectors drawn uniformly on
#' the unit sphere S^{d-1}. POT solves each 1D optimal transport problem by sorting
#' and takes the root mean squared 1D distance. Squaring the result returns SW_2^2.
#'
#' @param a Numeric matrix of observations (N_a x d).
#' @param b Numeric matrix of observations (N_b x d).
#' @param projections Number of 1D projection directions P (e.g. 10 or 100).
#' @param seed Seed for drawing random unit directions.
#' @return Numeric scalar representing SW_2^2.
sliced_wasserstein_squared <- function(a, b, projections = 100L, seed = 123L) {
  first <- as_python_samples(a)
  second <- as_python_samples(b)

  rng <- np$random$RandomState(as.integer(seed))

  sw_dist <- as.numeric(ot$sliced_wasserstein_distance(
    first, second, n_projections = as.integer(projections), seed = rng
  ))

  sw_dist^2
}

# Equal sample sizes and weights let us sort the projections once per distribution.
# The Gram matrix gives the mean squared difference for each requested pair.
shared_sliced_distances <- function(samples, pairs, slices, seed) {
  d <- ncol(samples[[1L]])
  directions <- ot$sliced$get_random_projections(d, slices, seed = np$random$RandomState(seed))
  profiles <- vapply(samples, function(x) {
    as.vector(apply(x %*% directions, 2L, sort.int))
  }, numeric(nrow(samples[[1L]]) * slices))
  gram <- crossprod(profiles) / nrow(profiles)
  pmax(0, diag(gram)[pairs$i] + diag(gram)[pairs$j] - 2 * gram[as.matrix(pairs)])
}

# ------------------------------------------------------------------------------
# 4. Single-Pair Dispatch & Distance Matrix Construction
# ------------------------------------------------------------------------------

#' Compute Distance Between Two Distributions for a Specified Method
#'
#' @param a First sample matrix (N_a x d).
#' @param b Second sample matrix (N_b x d).
#' @param method Runner label ('GWass200', 'GWass2000', 'Sinkhorn1', 'Sinkhorn10', 'SW10', 'SW100').
#' @param seed Integer seed or seed vector for stochastic methods (SW10/SW100).
#' @return Numeric scalar distance (squared transport cost).
distance_one <- function(a, b, method, seed = 123L) {
  if (ncol(a) != ncol(b)) {
    stop("Distributions have different dimensions: ", ncol(a), " vs ", ncol(b))
  }

  value <- switch(method,
    GWass200   = wasserstein_squared(a, b),
    GWass2000  = wasserstein_squared(a, b),
    Sinkhorn1  = sinkhorn_cost(a, b, regularization = 1),
    Sinkhorn10 = sinkhorn_cost(a, b, regularization = 10),
    SW10       = sliced_wasserstein_squared(a, b, projections = 10L, seed = seed),
    SW100      = sliced_wasserstein_squared(a, b, projections = 100L, seed = seed),
    stop("Unknown method label: ", method)
  )

  if (length(value) != 1L || !is.finite(value)) {
    stop("Non-finite distance computed for method: ", method)
  }
  value
}

#' Compute Symmetric Pairwise Distance Matrix
#'
#' Constructs an n x n symmetric matrix of squared costs with zero diagonal.
#' - NPT: Computed in batch natively in R/C++ across the entire collection.
#' - Comparators: Computed pairwise across all unordered pairs i > j.
#'
#' @param data List of n sample matrices.
#' @param method Method label ('NPT', 'GWass200', 'GWass2000', 'Sinkhorn1', 'Sinkhorn10', 'SW10', 'SW100').
#' @param seeds Optional list of seed vectors (one per unordered pair).
#' @param M Number of quantile points for NPT interpolation (default: 100).
#' @return Symmetric n x n numeric matrix of squared distances.
compute_matrix <- function(data, method, seeds = NULL, M = 100L) {
  n <- length(data)

  # NPT batch execution via NonparaTransport package
  if (method == "NPT") {
    summaries <- NonparaTransport::as_nonparanormal(data, M = M, standardize = FALSE)
    npt_matrix <- NonparaTransport::pairwise_npt_distance(summaries, bw_weight = 1)
    return(as.matrix(npt_matrix))
  }

  # Pairwise evaluation for POT comparators
  pairs <- pair_index(n)
  n_pairs <- nrow(pairs)

  if (uses_projection_seeds(method)) {
    if (is.null(seeds)) {
      seeds <- projection_seeds(n_pairs)
    }
    if (length(seeds) != n_pairs) {
      stop("Supply exactly one seed per unordered pair (expected ", n_pairs, ").")
    }
  }

  distances <- matrix(0, nrow = n, ncol = n)
  for (pair_idx in seq_len(n_pairs)) {
    i <- pairs$i[pair_idx]
    j <- pairs$j[pair_idx]

    pair_seed <- if (uses_projection_seeds(method)) seeds[[pair_idx]] else NULL
    val <- distance_one(data[[i]], data[[j]], method, pair_seed)
    distances[i, j] <- val
    distances[j, i] <- val
  }

  distances
}

# Check the timing API before running the benchmarks.
require_npt_timing_api <- function(methods) {
  if ("NPT" %in% methods && !"validate" %in% names(formals(NonparaTransport::as_nonparanormal))) {
    stop("Install a NonparaTransport build with the as_nonparanormal(validate = ...) argument for NPT timings.")
  }
}

#' Compute and Time One Complete Matrix on One Numerical Thread
#'
#' Warm up on two distributions, then measure the full matrix once. NPT's
#' preprocessing and distance stages are recorded separately for the paper.
#' Data generation, warm-up and saving are outside these timings.
#' Set validate = FALSE for samples already checked by the study runner.
time_matrix <- function(data, method, seeds, M = 100L, validate = TRUE, warm_up = TRUE) {
  if (warm_up) {
    warm_seed <- if (uses_projection_seeds(method)) seeds[1] else NULL
    invisible(compute_matrix(data[1:2], method, warm_seed, M = M))
  }
  cpu_start <- proc.time()
  preprocess_seconds <- 0
  if (method == "NPT") {
    preparation <- microbenchmark::microbenchmark(
      summaries <- NonparaTransport::as_nonparanormal(
        data, M = M, standardize = FALSE, validate = validate
      ),
      times = 1L
    )
    preprocess_seconds <- preparation$time / 1e9
  }
  computation <- microbenchmark::microbenchmark({
    distances <- if (method == "NPT") {
      NonparaTransport::pairwise_npt_distance(summaries, bw_weight = 1)
    } else {
      compute_matrix(data, method, seeds, M = M)
    }
  }, times = 1L)
  cpu <- proc.time() - cpu_start
  compute_seconds <- computation$time / 1e9
  list(distances = as.matrix(distances), compute_seconds = compute_seconds,
       preprocess_seconds = preprocess_seconds,
       elapsed_seconds = preprocess_seconds + compute_seconds,
       cpu_seconds = unname(cpu["user.self"] + cpu["sys.self"]))
}
