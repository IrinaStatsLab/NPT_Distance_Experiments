# The ring and t designs are adapted from
# IrinaStatsLab/MultivariateWassersteinDistanceRelaxation at d46f7fd.
# Each row of the parameter grid identifies the same distribution in both samples.

make_ring_distributions <- function(n, N, d) {
  if (d != 2L) stop("The ring design requires dimension 2.")
  grid_size <- ceiling(sqrt(n))
  parameters <- expand.grid(shape = seq(2, 20, length.out = grid_size),
                            scale = seq(0.5, 1.5, length.out = grid_size))
  distributions <- lapply(seq_len(n), function(i) {
    angle <- runif(N, 0, 2 * pi)
    radius <- rgamma(N, shape = parameters$shape[i], scale = parameters$scale[i])
    cbind(radius * cos(angle), radius * sin(angle))
  })
  standardize_collection(distributions)
}

sample_t_distributions <- function(n, N, d) {
  grid_size <- ceiling(sqrt(n))
  parameters <- expand.grid(rho = seq(-0.8, 0.8, length.out = grid_size),
                            nu = seq(3, 30, length.out = grid_size))
  lag <- abs(outer(seq_len(d), seq_len(d), "-"))
  lapply(seq_len(n), function(i) {
    # Changing nu changes both the marginal tails and the t copula.
    mvtnorm::rmvt(N, sigma = parameters$rho[i]^lag, df = parameters$nu[i])
  })
}

make_t_distributions <- function(n, N, d) {
  standardize_collection(sample_t_distributions(n, N, d))
}

# Setting C: vary quadratic dependence at fixed marginals and noise level.
make_quadratic_distributions <- function(n, N, d) {
  if (d != 2L) stop("The quadratic design requires dimension 2.")
  probabilities <- seq(0, 1, length.out = n)
  distributions <- lapply(probabilities, function(p) {
    x <- rnorm(N)
    z <- rnorm(N)
    # Each observation independently uses its own first coordinate or a fresh draw.
    shared <- runif(N) < p
    y <- ifelse(shared, x^2, z^2) + 0.25 * rnorm(N)
    cbind(X1 = x, X2 = y)
  })
  standardize_collection(distributions)
}
