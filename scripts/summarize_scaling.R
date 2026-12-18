# ==============================================================================
# Scaling sensitivity & SHHS stability: LaTeX tables
# ==============================================================================
# Exports ready-to-paste LaTeX tables from saved scaling RDS checkpoints
# to outputs/scaling/tables/.
#
# Run from the repository root:
#   Rscript scripts/summarize_scaling.R

script_argument <- grep("^--file=", commandArgs(), value = TRUE)
ROOT <- if (length(script_argument)) {
  normalizePath(file.path(dirname(sub("^--file=", "", script_argument[1])), ".."), mustWork = TRUE)
} else {
  normalizePath(".", mustWork = TRUE)
}
source(file.path(ROOT, "R", "common.R"))

fmt_c <- function(cc) {
  if (abs(cc) < 1e-12) "$0$ (default)" else sprintf("$%s$", format(cc, trim = TRUE))
}

fmt_val <- function(x, is_maximum) {
  s <- sprintf("%.4f", x)
  if (is_maximum) sprintf("$\\mathbf{%s}$", s) else sprintf("$%s$", s)
}

summarize_scaling <- function() {
  results_dir <- output_dir("scaling", "results")
  sim_path <- file.path(results_dir, "simulation_sweep.rds")
  real_path <- file.path(results_dir, "shhs_stability.rds")
  tablefigures <- "--tablefigures" %in% commandArgs(trailingOnly = TRUE)
  if (file.exists(sim_path)) {
    sim_rec <- readRDS(sim_path)
  } else if (tablefigures) {
    sim_rec <- saved_results()$scaling
  } else {
    stop("Missing simulation scaling checkpoint: ", sim_path)
  }
  sim_df <- sim_rec$sweep
  c_grid <- sim_rec$c_grid
  local_shhs <- file.exists(real_path)
  if (local_shhs) {
    real_rec <- readRDS(real_path)
    real_df <- real_rec$sensitivity$sweep
    stopifnot(identical(c_grid, real_rec$sensitivity$c_grid))
  } else if (tablefigures) {
    # Only the rounded correlations already shown in the distributed table.
    real_df <- saved_results()$shhs_columns
    message("Using the supplied SHHS table columns.")
  } else {
    cat("SHHS checkpoint missing. Skipping combined table export.\n")
    print(sim_df[, c("d", "c", "pearson", "spearman")], row.names = FALSE)
    return(invisible(NULL))
  }

  # Compare before rounding. The supplied SHHS values round to a tie for
  # Pearson, so retain the published maximum at c = 0 for those columns.
  format_pair <- function(df, cc, rounded = FALSE) {
    row <- which(abs(df$c - cc) < 1e-12)
    stopifnot(length(row) == 1L)
    vapply(c("pearson", "spearman"), function(stat) {
      values <- df[[stat]]
      best <- if (rounded) abs(cc) < 1e-12 else values[row] == max(values)
      fmt_val(values[row], best)
    }, character(1))
  }

  # 1. Scaling multiplier sweep table
  sweep_rows <- vapply(c_grid, function(cc) {
    cells <- c(fmt_c(cc), format_pair(sim_df[sim_df$d == 2L, ], cc),
               format_pair(sim_df[sim_df$d == 5L, ], cc),
               format_pair(real_df, cc, rounded = !local_shhs))
    paste0(paste(cells, collapse = " & "), " \\\\")
  }, character(1))

  sweep_lines <- c(
    "\\begin{table}[H]",
    "\\centering",
    "\\caption{Pearson and Spearman correlations between squared NPT and squared 2-Wasserstein distances ($n = 2{,}000$ in the simulations; observed samples in SHHS) over all $\\binom{N}{2}$ distinct pairs as the default scale $1.4826\\,\\mathrm{MAD}$ is multiplied by $2^c$. The maximum value in each column (before rounding) is boldfaced.}",
    "\\label{tab:scaling-sensitivity}",
    "\\vspace{3mm}",
    "\\begin{tabular}{lcccccc}",
    "\\toprule",
    "& \\multicolumn{2}{c}{Simulation ($d=2$)} & \\multicolumn{2}{c}{Simulation ($d=5$)} & \\multicolumn{2}{c}{SHHS ($d=2$)} \\\\",
    "\\cmidrule(lr){2-3} \\cmidrule(lr){4-5} \\cmidrule(lr){6-7}",
    "$c$ & Pearson & Spearman & Pearson & Spearman & Pearson & Spearman \\\\",
    "\\midrule",
    sweep_rows,
    "\\bottomrule",
    "\\end{tabular}",
    "\\end{table}"
  )

  tables_dir <- output_dir("scaling", "tables")
  sweep_tex_path <- file.path(tables_dir, "scaling_sweep.tex")
  writeLines(sweep_lines, sweep_tex_path)
  record_export(
    sweep_tex_path,
    detail = sprintf(
      "Scaling sensitivity sweep (2^c, c in {%s}); simulation rep %d (d=2,5) and SHHS (d=2).",
      paste(c_grid, collapse = ","), sim_rec$replication
    )
  )

  # 2. SHHS subsampling stability summary (reported in prose in Section S7.2)
  if (tablefigures) return(invisible(NULL))
  cat("Exported:\n  ", sweep_tex_path, "\n")
  stab <- real_rec$stability
  st_tab <- stab$summary_table
  dm <- stab$distance_matrix_stability

  row_depth <- st_tab[st_tab$quantity == "mad_depth", ]
  row_dur <- st_tab[st_tab$quantity == "mad_duration", ]

  cat(sprintf(
    "SHHS stability (%d of %d subjects, B = %d, seed = %d):\n",
    stab$sub_n, stab$total_n, stab$B, stab$seed
  ))
  cat(sprintf("  Depth MAD   : full = %.2f, mean = %.2f, sd = %.2f\n",
              row_depth$full_cohort, row_depth$mean, row_depth$sd))
  cat(sprintf("  Duration MAD: full = %.2f, mean = %.2f, sd = %.2f\n",
              row_dur$full_cohort, row_dur$mean, row_dur$sd))
  cat(sprintf("  Pearson     : mean = %.4f (sd = %.4f, min = %.4f)\n",
              dm$pearson_mean, dm$pearson_sd, dm$pearson_min))
  cat(sprintf("  Spearman    : mean = %.4f (sd = %.4f, min = %.4f)\n",
              dm$spearman_mean, dm$spearman_sd, dm$spearman_min))
}

summarize_scaling()
