# Shared and independent projection directions in the supplementary simulation study.
# Run Rscript simulation/summarize_sliced.R after simulation/sliced.R.

script_argument <- grep("^--file=", commandArgs(), value = TRUE)
script_path <- sub("^--file=", "", script_argument[1])
ROOT <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
source(file.path(ROOT, "R", "common.R"))

replication <- env_int("FIGURE_REP", 1L)
study <- "sliced"
results_dir <- output_dir(study, "results")
tables_dir <- output_dir(study, "tables")

# Each column is one draw. Symmetry cancels the factor of two in the ratio.
relative_errors <- function(estimates, reference) {
  stopifnot(nrow(estimates) == length(reference), ncol(estimates) == 100L)
  100 * colMeans((estimates - reference)^2) / mean(reference^2)
}

dimensions <- c(2L, 5L)
paths <- file.path(results_dir, sprintf("d%d_rep%02d.rds", dimensions, replication))
if ("--tablefigures" %in% commandArgs(trailingOnly = TRUE) &&
    replication == 1L && !any(file.exists(paths))) {
  errors <- saved_results()$sliced
} else {
  if (!all(file.exists(paths))) stop("Missing sliced results for replication ", replication)
  errors <- Map(function(path, d) {
    x <- readRDS(path)
    stopifnot(x$settings$d == d, x$settings$rep == replication,
              identical(x$reference_directions, "independent_by_pair"), x$reference_slices == 2000L)
    estimates <- list(x$results$SW10$shared, x$results$SW10$independent,
                      x$results$SW100$shared, x$results$SW100$independent)
    lapply(estimates, relative_errors, reference = x$reference)
  }, paths, dimensions)
}
dir_rows <- vapply(seq_along(dimensions), function(i) {
  cells <- vapply(errors[[i]], function(x) sprintf("%.2f (%.2f)", mean(x), sd(x)), character(1))
  sprintf("$d = %d$ & %s \\\\", dimensions[i], paste(cells, collapse = " & "))
}, character(1))

dir_lines <- c(
  "\\begin{table}[H]",
  "\\centering",
  "\\caption{Mean relative squared Frobenius error ($\\mathcal{R}_b^2$, in \\%) over 100 draws of $L \\in \\{10, 100\\}$ projection directions relative to the 2,000-slice baseline $D_{2000}$. Standard deviations are shown in parentheses.}",
  "\\label{tab:sliced-directions-error}",
  "\\vspace{3mm}",
  "\\begin{tabular}{lcccc}",
  "\\toprule",
  "& \\multicolumn{2}{c}{$L = 10$} & \\multicolumn{2}{c}{$L = 100$} \\\\",
  "\\cmidrule(lr){2-3} \\cmidrule(lr){4-5}",
  "Dimension & Shared & Independent & Shared & Independent \\\\",
  "\\midrule",
  dir_rows,
  "\\bottomrule",
  "\\end{tabular}",
  "\\end{table}"
)
dir_path <- file.path(tables_dir, "sliced_error_directions.tex")
writeLines(dir_lines, dir_path)
record_export(dir_path, detail = sprintf("Dataset replication %d; relative squared Frobenius error (%%), shared vs independent, d=2,5.", replication))
