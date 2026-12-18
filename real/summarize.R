# ==============================================================================
# Real Data (SHHS): Agreement and Classical MDS Visualization
# ==============================================================================
# Evaluates agreement between NPT/comparators against exact Wasserstein (GWass200),
# and generates 2D Classical Multidimensional Scaling (MDS) projections colored by
# clinical severity (ODI) and demographics (Age). scripts/summarize.R writes the runtime table.

# Locate repository root relative to this script
script_argument <- grep("^--file=", commandArgs(), value = TRUE)
script_path <- sub("^--file=", "", script_argument[1])
ROOT <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)

# Source shared modules
source(file.path(ROOT, "R", "common.R"))
source(file.path(ROOT, "R", "inputs.R"))
source(file.path(ROOT, "R", "plots.R"))

# ------------------------------------------------------------------------------
# 1. Load Data & Align Clinical Metadata
# ------------------------------------------------------------------------------

inputs      <- add_age_metadata(load_real_inputs())
metadata    <- inputs$metadata
subject_ids <- inputs$ids

# ------------------------------------------------------------------------------
# 2. Gather the Replication-1 Distance Matrices
# ------------------------------------------------------------------------------

# Figures consistently use replication 1. scripts/summarize.R reads all replications for the runtime table.
methods <- setdiff(env_list("METHODS", paste(names(method_names), collapse = ",")), "GWass2000")
paths <- file.path(output_dir("real", "results"), real_result_name(methods, 1L))
methods <- methods[file.exists(paths)]
results <- setNames(lapply(paths[file.exists(paths)], readRDS), methods)
if (!length(results)) stop("No replication-1 matrices are available for figures.")
matrices <- lapply(results, `[[`, "distances")

# Verify row and column ID alignment across all loaded matrices
for (m in names(matrices)) {
  if (!identical(rownames(matrices[[m]]), subject_ids) || !identical(colnames(matrices[[m]]), subject_ids)) {
    stop("Result matrix subject IDs differ from input order for method: ", m)
  }
}

if (is.null(matrices$NPT) || is.null(matrices$GWass200)) {
  stop("Compute NPT and GWass200 (exact Wasserstein, the reference) before summarizing.")
}

# Figure provenance, recorded beside each figure in ancillary/export_status.csv.
figure_detail <- "Replication 1; Wasserstein computed; N(N-1)/2 distinct pairs; error = Wasserstein - approximation; SW x 2."

# ------------------------------------------------------------------------------
# 3. Agreement & Error Plots (when all 6 methods are available)
# ------------------------------------------------------------------------------

if (all(names(method_names) %in% names(matrices))) {
  # In real data, exact Wasserstein (GWass200) uses all observations and is the reference
  comparisons <- setdiff(names(method_names), "GWass200")
  plot_values <- plot_data(matrices, d = 2L, reference = "GWass200", methods = comparisons)

  ggsave(
    file.path(output_dir("real", "figures"), "distance_agreement.pdf"),
    # Keep the panel widths when reducing the height of Figure 3.
    scatter_plot(plot_values, placed_width = shhs_scatter_placed_width, panel_ratio = 0.9105),
    # Use cairo_pdf to preserve the Greek letter rho in correlation labels.
    width = scatter_width, height = shhs_scatter_height, device = cairo_pdf
  )

  # Rasterize the dense outlier marks and preserve box fills with Cairo PNG.
  error_figure <- ggrastr::rasterise(
    manuscript_boxplot(plot_values, single_boxplot_width),
    layers = "Boxplot", dpi = plot_dpi, dev = "cairo_png"
  )
  ggsave(
    file.path(output_dir("real", "figures"), "absolute_error.pdf"),
    error_figure,
    width = single_boxplot_width, height = single_boxplot_height, device = cairo_pdf
  )
  record_export(file.path(output_dir("real", "figures"), c("distance_agreement.pdf", "absolute_error.pdf")),
                detail = figure_detail)
} else {
  record_export(file.path(output_dir("real", "figures"), c("distance_agreement.pdf", "absolute_error.pdf")),
                "blocked", paste("Missing methods:", paste(setdiff(names(method_names), names(matrices)), collapse = ", ")))
}

# ------------------------------------------------------------------------------
# 4. Classical Multidimensional Scaling (MDS) Visualizations
# ------------------------------------------------------------------------------

# Use the stored squared costs directly and reuse each embedding for both plots.
embeddings <- lapply(matrices[c("NPT", "GWass200")], function(costs) {
  xy <- cmdscale(as.dist(costs), k = 2)
  # Eigenvector signs are arbitrary. In the paper, the points farthest from
  # zero on axes 1 and 2 lie to the right and below the origin, respectively.
  if (abs(min(xy[, 1])) > max(xy[, 1])) xy[, 1] <- -xy[, 1]
  if (abs(min(xy[, 2])) < max(xy[, 2])) xy[, 2] <- -xy[, 2]
  xy
})

for (variable in intersect(c("odi", "age"), names(metadata))) {
  path <- file.path(output_dir("real", "figures"), paste0("mds_", variable, ".pdf"))
  values <- metadata[[variable]]
  if (anyNA(values)) {
    record_export(path, "blocked", paste("Missing", variable, "metadata."))
    next
  }

  placed_width <- if (variable == "age") narrow_fraction * supplement_text_width else odi_placed_width
  figure <- mds_plot(embeddings, values, variable, placed_width = placed_width)
  ggsave(path, figure, width = mds_width, height = mds_height, device = cairo_pdf)
  record_export(path, detail = paste("Replication 1; NPT and Wasserstein; cmdscale() of the stored squared costs.",
                                     "Coordinate signs follow the manuscript convention."))
}

if (!"age" %in% names(metadata)) {
  record_export(file.path(output_dir("real", "figures"), "mds_age.pdf"), "omitted",
                "Optional age metadata absent; supply age in input metadata or real/metadata.csv (id,age).")
}
