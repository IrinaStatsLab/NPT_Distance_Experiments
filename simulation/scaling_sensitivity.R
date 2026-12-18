# ==============================================================================
# Simulation Study: Scaling sensitivity sweep
# ==============================================================================
# Evaluates multiplying the default pooled scale (1.4826 * MAD via stats::mad())
# by 2^c for c in {-1, -0.5, 0, 0.5, 1} on replication 1 of the Section 3
# simulation study (d = 2, 5). Saves the checkpoint under
# outputs/scaling/results/simulation_sweep.rds.
#
# Run from the repository root:
#   Rscript simulation/scaling_sensitivity.R

script_argument <- grep("^--file=", commandArgs(), value = TRUE)
ROOT <- if (length(script_argument)) {
  normalizePath(file.path(dirname(sub("^--file=", "", script_argument[1])), ".."), mustWork = TRUE)
} else {
  normalizePath(".", mustWork = TRUE)
}

source(file.path(ROOT, "R", "common.R"))
source(file.path(ROOT, "R", "inputs.R"))

replication <- env_int("FIGURE_REP", 1L)
results_dir <- output_dir("scaling", "results")
out_path <- file.path(results_dir, "simulation_sweep.rds")

c_grid <- c(-1, -0.5, 0, 0.5, 1)

rows <- lapply(c(2L, 5L), function(d) {
  wass_base <- wasserstein_reference(d, replication)
  sim <- simulation_inputs(dimension = d, replication = replication, include_reference = FALSE)

  sum_base <- NonparaTransport::as_nonparanormal(sim$small, M = 100L, standardize = FALSE)
  dec_base <- NonparaTransport::pairwise_npt_distance(sum_base, decompose = TRUE)
  M_base <- as.matrix(dec_base$marginal)
  B_base <- as.matrix(dec_base$correlation)
  keep <- upper.tri(M_base)

  # At c = 1, check the formula against NPT computed directly on samples divided by 2.
  npt_c2 <- (1 / 2^2) * M_base + B_base
  npt_c2_direct <- as.matrix(NonparaTransport::pairwise_npt_distance(
    NonparaTransport::as_nonparanormal(
      lapply(sim$small, `/`, 2), M = 100L, standardize = FALSE
    )
  ))
  stopifnot(max(abs(npt_c2 - npt_c2_direct)) < 1e-10)

  do.call(rbind, lapply(c_grid, function(cc) {
    mult <- 2^cc
    w_marg <- 1 / mult^2
    # Dividing all observations by 2^c scales both squared Wasserstein distances
    # and the marginal NPT component by 2^(-2c). Positive rescaling preserves
    # ranks, so the dependence component stays fixed.
    wass_c <- w_marg * wass_base
    npt_c <- w_marg * M_base + B_base
    data.frame(
      d = d,
      replication = replication,
      c = cc,
      scale_mult = mult,
      marginal_weight = w_marg,
      pearson = cor(wass_c[keep], npt_c[keep]),
      spearman = cor(wass_c[keep], npt_c[keep], method = "spearman"),
      grid = sum_base$grid,
      npt_version = as.character(packageVersion("NonparaTransport")),
      stringsAsFactors = FALSE
    )
  }))
})

sweep_table <- do.call(rbind, rows)
record <- list(
  replication = replication,
  c_grid = c_grid,
  sweep = sweep_table
)
save_result(record, out_path, overwrite = TRUE)
print(sweep_table, row.names = FALSE)
