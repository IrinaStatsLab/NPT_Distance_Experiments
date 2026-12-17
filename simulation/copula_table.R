# Compute correlations in figure order. Each setting contributes two adjacent
# columns. The table selects the same results by method name in its own order.
copula_summary <- function(values_by_design, cases) {
  # The caption describes the sample sizes in the published design.
  for (case in cases) {
    s <- case$settings
    if (s$design %in% c("quadratic", "t")) {
      stopifnot(s$n == 100, s$N == 200, s$reference_N == 2000)
    }
  }

  settings <- list(
    "Quadratic, d = 2" = values_by_design$quadratic[["2"]],
    "Student t, d = 2" = values_by_design$t[["2"]],
    "Student t, d = 5" = values_by_design$t[["5"]]
  )
  correlations <- function(values) {
    if (is.null(values)) stop("Missing a copula setting.")
    stopifnot(identical(levels(values$Method), levels(settings[[1]]$Method)))
    t(vapply(split(values, values$Method), function(x) {
      stopifnot(nrow(x) == choose(100, 2))
      c(cor(x$GroundTruth, x$Approximation),
        cor(x$GroundTruth, x$Approximation, method = "spearman"))
    }, numeric(2)))
  }

  scores <- do.call(cbind, lapply(settings, correlations))
  if (any(!is.finite(scores))) stop("Undefined correlation in the copula table.")
  best <- sweep(scores, 2, apply(scores, 2, max), FUN = "==")
  list(settings = settings, scores = scores, best = best)
}

export_copula_table <- function(results, study) {
  # Match the names and row order in the manuscript's simulation runtime table.
  table_labels <- c(
    NPT = "NPT",
    GWass200 = "Wasserstein (200 samples)",
    SW10 = "Sliced Wasserstein (10 slices)",
    SW100 = "Sliced Wasserstein (100 slices)",
    Sinkhorn1 = "Sinkhorn ($\\epsilon = 1$)",
    Sinkhorn10 = "Sinkhorn ($\\epsilon = 10$)"
  )
  plot_labels <- method_names[names(table_labels)]
  plot_labels["GWass200"] <- "Wasserstein (200)"
  stopifnot(setequal(rownames(results$scores), plot_labels))
  rows <- vapply(seq_along(table_labels), function(i) {
    best <- results$best[plot_labels[i], ]
    cells <- sprintf("%.3f", results$scores[plot_labels[i], ])
    cells[best] <- sprintf("\\textbf{%s}", cells[best])
    sprintf("%s & %s \\\\", table_labels[i], paste(cells, collapse = " & "))
  }, character(1))

  lines <- c(
    "\\begin{table}[H]",
    "\\centering",
    "\\caption{Pearson and Spearman correlations between",
    "estimated squared distances ($n=200$) and reference squared",
    "Wasserstein distances ($n=2{,}000$) across all 4,950 distribution pairs.",
    "Boldface indicates the maximum in each column before rounding.}",
    "\\vspace{3mm}",
    "\\label{tab:copula-correlations}",
    "\\setlength{\\tabcolsep}{4pt}",
    "\\begin{tabular}{@{}lcccccc@{}}",
    "\\toprule",
    "& \\multicolumn{2}{c}{(A) Quadratic}",
    "& \\multicolumn{2}{c}{(B) Tail, $d=2$}",
    "& \\multicolumn{2}{c}{(B) Tail, $d=5$} \\\\",
    "\\cmidrule(lr){2-3}\\cmidrule(lr){4-5}\\cmidrule(lr){6-7}",
    "Method & Pearson & Spearman & Pearson & Spearman & Pearson & Spearman \\\\",
    "\\midrule",
    rows,
    "\\bottomrule",
    "\\end{tabular}",
    "\\end{table}"
  )
  path <- file.path(output_dir(study, "tables"), "copula_correlations.tex")
  if (!file.exists(path) || !identical(readLines(path), lines)) writeLines(lines, path)
  record_export(path, detail = "Pearson and Spearman correlations with squared Wasserstein distances.")
}
