# ==============================================================================
# Simulation Study: agreement and signed-error figures
# ==============================================================================
# Reads computed distance matrices and the selected reference and draws correlation
# scatterplots and signed-error boxplots. scripts/summarize.R writes the runtime table.
# Does not recompute any distance matrices.

# Locate repository root relative to this script
script_argument <- grep("^--file=", commandArgs(), value = TRUE)
script_path <- sub("^--file=", "", script_argument[1])
ROOT <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)

# Source shared modules
source(file.path(ROOT, "R", "common.R"))
source(file.path(ROOT, "R", "inputs.R"))
source(file.path(ROOT, "R", "plots.R"))

# ------------------------------------------------------------------------------
# 1. Summarization Settings
# ------------------------------------------------------------------------------

dimensions         <- as.integer(env_list("DIMENSIONS", "2,5"))
figure_replication <- env_int("FIGURE_REP", 1L)

# Figure provenance, recorded beside each figure in ancillary/export_status.csv.
figure_detail <- sprintf(
  "Replication %d; N(N-1)/2 distinct pairs; error = reference - approximation; SW x d.",
  figure_replication
)

error_panels <- list()
requested_methods <- env_list("METHODS", paste(c(names(method_names), "GWass2000"), collapse = ","))
comparators <- intersect(names(method_names), requested_methods)
if (!exists("saved_matrices", inherits = FALSE)) saved_matrices <- NULL
reference_source <- if (is.null(saved_matrices) && "GWass2000" %in% requested_methods) "local" else "supplied"
figure_detail <- paste(figure_detail, "Wasserstein reference:", reference_source)

# ------------------------------------------------------------------------------
# 2. Generate Agreement & Error Plots per Dimension
# ------------------------------------------------------------------------------

for (dimension in dimensions) {
  paths <- file.path(
    output_dir("simulation", "results"),
    sprintf("d%d_rep%02d_%s.rds", dimension, figure_replication, comparators)
  )

  if (!is.null(saved_matrices)) {
    results <- saved_matrices[[as.character(dimension)]][comparators]
  } else if (all(file.exists(paths))) {
    results <- lapply(paths, readRDS)
  } else {
    missing_paths <- paths[!file.exists(paths)]
    if ("--tablefigures" %in% commandArgs(trailingOnly = TRUE)) {
      stop("Missing figure inputs: ", paste(basename(missing_paths), collapse = ", "))
    }
    record_export(file.path(output_dir("simulation", "figures"), sprintf("distance_agreement_d%d.pdf", dimension)),
                  "blocked", paste("Missing figure inputs:", paste(basename(missing_paths), collapse = ", ")))
    next
  }
  settings <- results[[1]]$settings
  sample_size <- settings$N
  matrices <- setNames(lapply(results, `[[`, "distances"), comparators)
  matrices$GWass2000 <- wasserstein_reference(
    dimension, figure_replication, reference_source,
    n = settings$n, N = sample_size, reference_N = settings$reference_N
  )

  # Assemble tidy comparison data frame
  labels <- method_names[comparators]
  if ("GWass200" %in% comparators) labels["GWass200"] <- sprintf("Wasserstein (%d)", sample_size)
  plot_values <- plot_data(matrices, d = dimension, methods = comparators, labels = labels)

  # Save distance correlation scatter plot
  scatter_fig <- scatter_plot(plot_values, placed_width = supplement_text_width)
  ggsave(
    file.path(output_dir("simulation", "figures"), sprintf("distance_agreement_d%d.pdf", dimension)),
    scatter_fig,
    # Use cairo_pdf to preserve the Greek letter rho in correlation labels.
    width = scatter_width, height = scatter_height, device = cairo_pdf
  )

  record_export(file.path(output_dir("simulation", "figures"), sprintf("distance_agreement_d%d.pdf", dimension)),
                detail = figure_detail)

  # Prepare signed-error panel
  panel <- manuscript_boxplot(plot_values, simulation_placed_width, simulation_boxplot_width)
  if (dimension != dimensions[1]) panel <- panel + labs(y = NULL)
  error_panels[[as.character(dimension)]] <- panel
}

# Publish the joint panel only when every requested dimension is available.
error_path <- file.path(output_dir("simulation", "figures"), "absolute_error.pdf")
if (length(error_panels) == length(dimensions)) {
  ggsave(error_path, wrap_plots(error_panels, ncol = length(dimensions)),
         width = simulation_boxplot_width * length(dimensions) / 2,
         height = simulation_boxplot_height, device = cairo_pdf)
  record_export(error_path, detail = paste0(figure_detail, " Dimensions: ",
                                            paste(names(error_panels), collapse = ", "), "."))
} else {
  record_export(error_path, "blocked", "Requires complete figure inputs for every requested dimension.")
}
