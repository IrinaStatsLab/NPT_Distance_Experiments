# ==============================================================================
# Real Data (SHHS): Scaling sensitivity sweep & pooled MAD stability
# ==============================================================================
# Evaluates two scaling questions on the 723 SHHS severe-apnea subjects:
#   1. Sensitivity of NPT agreement with the 2-Wasserstein reference as the
#      default pooled scale (1.4826 * MAD via stats::mad()) is multiplied by
#      2^c for c in {-1, -0.5, 0, 0.5, 1}.
#   2. Stability of pooled coordinatewise MADs and pairwise NPT distance
#      matrices under repeated subject subsampling (500 of 723 subjects without
#      replacement, B = 1,000 repetitions).
#
# Saves the checkpoint under outputs/scaling/results/shhs_stability.rds.
#
# Run from the repository root:
#   Rscript real/scaling_sensitivity.R

script_argument <- grep("^--file=", commandArgs(), value = TRUE)
ROOT <- if (length(script_argument)) {
  normalizePath(file.path(dirname(sub("^--file=", "", script_argument[1])), ".."), mustWork = TRUE)
} else {
  normalizePath(".", mustWork = TRUE)
}

source(file.path(ROOT, "R", "common.R"))

source(file.path(ROOT, "R", "inputs.R"))

real_data_path <- real_input_path()
wass_path <- file.path(output_dir("real", "results"), "GWass200.rds")
results_dir <- output_dir("scaling", "results")
out_path <- file.path(results_dir, "shhs_stability.rds")

if (!file.exists(real_data_path)) stop("Missing prepared SHHS data: ", real_data_path)
if (!file.exists(wass_path)) stop("Missing SHHS Wasserstein matrix: ", wass_path)

shhs <- readRDS(real_data_path)
wass_base <- readRDS(wass_path)$distances

raw_samples <- shhs$raw_samples
std_samples <- shhs$samples
N <- length(raw_samples)
stopifnot(identical(dim(wass_base), c(N, N)))

# Approximate each marginal squared L^2 distance on a grid of 100 midpoints.
# Compute the components once so we can try different scales without refitting.
raw_summaries <- NonparaTransport::as_nonparanormal(
  raw_samples, M = 100L, standardize = FALSE, validate = TRUE
)
raw_decomp <- NonparaTransport::pairwise_npt_distance(raw_summaries, decompose = TRUE)

marginal_by_var <- lapply(seq_along(raw_summaries$quantiles), function(j) {
  # Each row of Q contains one subject's quantiles for this variable.
  # The grid approximation is the mean squared difference between two rows.
  # Centering each column preserves those differences and reduces cancellation.
  Q <- raw_summaries$quantiles[[j]]
  Q_centered <- sweep(Q, 2L, colMeans(Q), "-")
  step <- 1 / ncol(Q)
  sq <- step * rowSums(Q_centered^2)
  D <- outer(sq, sq, "+") - 2 * step * tcrossprod(Q_centered)
  D <- (D + t(D)) / 2
  D[D < 0] <- 0
  diag(D) <- 0
  D
})
names(marginal_by_var) <- names(shhs$standardization$scale)
corr_mat <- unname(raw_decomp$correlation)

# Check the decomposition against NPT computed on the standardized samples.
s_base <- shhs$standardization$scale
center <- shhs$standardization$center
base_summaries <- NonparaTransport::as_nonparanormal(
  std_samples, M = 100L, standardize = FALSE, validate = TRUE
)
npt_base_direct <- as.matrix(NonparaTransport::pairwise_npt_distance(base_summaries))
M_base <- marginal_by_var[["depth"]] / s_base[["depth"]]^2 +
  marginal_by_var[["duration"]] / s_base[["duration"]]^2
npt_base <- M_base + corr_mat
stopifnot(max(abs(npt_base - npt_base_direct)) < 1e-11)

# At c = 1, doubling the scales divides the marginal term by four.
# Check this against a direct computation with the doubled scales.
s_c2 <- 2 * s_base
c2_samples <- lapply(raw_samples, function(m) {
  sweep(sweep(m, 2L, center, "-"), 2L, s_c2, "/")
})
npt_c2_direct <- as.matrix(NonparaTransport::pairwise_npt_distance(
  NonparaTransport::as_nonparanormal(c2_samples, M = 100L, standardize = FALSE)
))
stopifnot(max(abs((0.25 * M_base + corr_mat) - npt_c2_direct)) < 1e-10)

# ------------------------------------------------------------------------------
# 1. Scaling sensitivity sweep: 2^c for c in {-1, -0.5, 0, 0.5, 1}
# ------------------------------------------------------------------------------
c_grid <- c(-1, -0.5, 0, 0.5, 1)
keep <- upper.tri(npt_base)

mds_coords <- function(D2) {
  n_obs <- nrow(D2)
  H <- diag(n_obs) - matrix(1 / n_obs, n_obs, n_obs)
  B <- -0.5 * H %*% D2 %*% H
  eig <- eigen(0.5 * (B + t(B)), symmetric = TRUE)
  vals <- pmax(eig$values[1:2], 0)
  eig$vectors[, 1:2, drop = FALSE] %*% diag(sqrt(vals), 2L)
}

procrustes_cor <- function(X, Y) {
  Xc <- scale(X, center = TRUE, scale = FALSE)
  Yc <- scale(Y, center = TRUE, scale = FALSE)
  sv <- svd(crossprod(Yc, Xc))
  Y_rot <- Yc %*% (sv$u %*% t(sv$v))
  cor(as.vector(Xc), as.vector(Y_rot))
}

mds_wass <- mds_coords(wass_base)

sweep_table <- do.call(rbind, lapply(c_grid, function(cc) {
  mult <- 2^cc
  w_marg <- 1 / mult^2
  wass_c <- w_marg * wass_base
  npt_c <- w_marg * M_base + corr_mat
  mds_c <- mds_coords(npt_c)
  data.frame(
    d = 2L,
    c = cc,
    scale_mult = mult,
    marginal_weight = w_marg,
    pearson = cor(wass_c[keep], npt_c[keep]),
    spearman = cor(wass_c[keep], npt_c[keep], method = "spearman"),
    mds_procrustes_vs_wass = procrustes_cor(mds_c, mds_wass),
    grid = base_summaries$grid,
    npt_version = as.character(packageVersion("NonparaTransport")),
    stringsAsFactors = FALSE
  )
}))

sensitivity <- list(
  c_grid = c_grid,
  scales = s_base,
  sweep = sweep_table
)

# ------------------------------------------------------------------------------
# 2. Pooled MAD subsampling stability (500 of 723 subjects, B = 1,000)
# ------------------------------------------------------------------------------
set.seed(2026L, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
B <- 1000L
sub_n <- 500L

depth_list <- lapply(raw_samples, function(m) m[, 1L])
dur_list <- lapply(raw_samples, function(m) m[, 2L])

mad_depth <- numeric(B)
mad_dur <- numeric(B)
dist_pearson <- numeric(B)
dist_spearman <- numeric(B)
dist_rel_frob <- numeric(B)

D_depth <- marginal_by_var[["depth"]]
D_dur <- marginal_by_var[["duration"]]
keep_sub <- upper.tri(matrix(0, sub_n, sub_n))

for (b in seq_len(B)) {
  idx <- sample.int(N, size = sub_n, replace = FALSE)
  p_depth <- unlist(depth_list[idx], use.names = FALSE)
  p_dur <- unlist(dur_list[idx], use.names = FALSE)

  mad_depth[b] <- stats::mad(p_depth)
  mad_dur[b] <- stats::mad(p_dur)

  d_sub <- D_depth[idx, idx] / mad_depth[b]^2 +
    D_dur[idx, idx] / mad_dur[b]^2 +
    corr_mat[idx, idx]
  d_full <- npt_base[idx, idx]

  v_sub <- d_sub[keep_sub]
  v_full <- d_full[keep_sub]
  dist_pearson[b] <- cor(v_full, v_sub)
  dist_spearman[b] <- cor(v_full, v_sub, method = "spearman")
  dist_rel_frob[b] <- sqrt(sum((v_sub - v_full)^2) / sum(v_full^2))
}

stat_row <- function(name, full_val, draws) {
  data.frame(
    quantity = name,
    full_cohort = full_val,
    mean = mean(draws),
    sd = sd(draws),
    min = min(draws),
    max = max(draws),
    stringsAsFactors = FALSE
  )
}

stability_table <- rbind(
  stat_row("mad_depth", unname(s_base[["depth"]]), mad_depth),
  stat_row("mad_duration", unname(s_base[["duration"]]), mad_dur)
)

stability <- list(
  seed = 2026L,
  B = B,
  sub_n = sub_n,
  total_n = N,
  summary_table = stability_table,
  distance_matrix_stability = list(
    pearson_mean = mean(dist_pearson),
    pearson_sd = sd(dist_pearson),
    pearson_min = min(dist_pearson),
    spearman_mean = mean(dist_spearman),
    spearman_sd = sd(dist_spearman),
    spearman_min = min(dist_spearman),
    rel_frob_pct_mean = 100 * mean(dist_rel_frob),
    rel_frob_pct_sd = 100 * sd(dist_rel_frob),
    rel_frob_pct_max = 100 * max(dist_rel_frob)
  )
)

record <- list(sensitivity = sensitivity, stability = stability)
save_result(record, out_path, overwrite = TRUE)

cat("=== SHHS Scaling Sensitivity Sweep ===\n")
print(sweep_table, row.names = FALSE)
cat("\n=== SHHS Subsampling Stability (500 of 723 subjects, B = 1,000) ===\n")
print(stability$summary_table, row.names = FALSE)
cat(sprintf("  Pearson  : mean = %.6f (SD = %.6f, min = %.6f)\n",
            stability$distance_matrix_stability$pearson_mean,
            stability$distance_matrix_stability$pearson_sd,
            stability$distance_matrix_stability$pearson_min))
cat(sprintf("  Spearman : mean = %.6f (SD = %.6f, min = %.6f)\n",
            stability$distance_matrix_stability$spearman_mean,
            stability$distance_matrix_stability$spearman_sd,
            stability$distance_matrix_stability$spearman_min))
cat(sprintf("  Rel Frob : mean = %.2f%% (SD = %.2f%%, max = %.2f%%)\n",
            stability$distance_matrix_stability$rel_frob_pct_mean,
            stability$distance_matrix_stability$rel_frob_pct_sd,
            stability$distance_matrix_stability$rel_frob_pct_max))
