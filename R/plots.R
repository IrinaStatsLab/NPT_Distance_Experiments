# ==============================================================================
# Figure helpers: method labels, plot data, and plots
# ==============================================================================

library(ggplot2)
library(patchwork)

# Printed widths in inches. The main article adds one inch to 390 TeX points.
# The supplement uses US Letter with one-inch margins.
main_text_width <- 390 / 72.27 + 1
supplement_text_width <- 6.5
narrow_fraction <- 0.8

# Target sizes in points after the PDF is placed in the manuscript.
title_pt <- 10
tick_pt <- 8.5
age_title_pt <- 9.5
plot_dpi <- 600

font_scale <- function(pdf_width, placed_width) {
  # Cairo truncates the PDF width to whole points.
  floor(72 * pdf_width) / (72 * placed_width)
}

# PDF dimensions in inches. Keep Figure 1's approved 437 x 211 point canvas.
simulation_boxplot_width <- 437 / 72
simulation_boxplot_height <- 211 / 72
simulation_placed_width <- 0.9 * main_text_width
scatter_width <- 8
scatter_height <- 4.75
# Match the main manuscript widths. Figure 3 uses a shorter canvas than the simulation panels.
shhs_scatter_placed_width <- 0.90 * main_text_width
shhs_scatter_height <- 325 / 72
odi_placed_width <- 0.78 * main_text_width
subject_width <- 8
subject_height <- 4
mds_width <- 8
mds_height <- 4.52
single_boxplot_width <- narrow_fraction * supplement_text_width
single_boxplot_height <- 3.25

# ------------------------------------------------------------------------------
# 1. Method Display Labels
# ------------------------------------------------------------------------------

method_names <- c(
  NPT       = "NPT",
  Sinkhorn1 = "Sinkhorn (1)",
  Sinkhorn10= "Sinkhorn (10)",
  SW10      = "Sliced (10)",
  SW100     = "Sliced (100)",
  GWass200  = "Wasserstein"
)

# ------------------------------------------------------------------------------
# 2. Data Assembly for Comparison Plots
# ------------------------------------------------------------------------------

#' Assemble Distance Matrices into a Tidy Comparison Data Frame
#'
#' Extracts pairwise values against the reference matrix (default: GWass2000 in
#' simulation, GWass200 in real data). Multiplies squared Sliced Wasserstein
#' by spatial dimension d exclusively for presentation, matching the paper.
#'
#' @param matrices Named list of symmetric distance matrices.
#' @param d Spatial dimension (integer).
#' @param reference Name of the reference method matrix.
#' @param methods Character vector of methods to compare.
#' @param labels Display names indexed by method.
#' @return Data frame with columns `GroundTruth`, `Approximation`, and `Method`.
plot_data <- function(matrices, d,
                      reference = "GWass2000", methods = names(method_names), labels = method_names) {
  ref <- matrices[[reference]]
  if (is.null(ref)) {
    stop("Missing reference matrix: ", reference)
  }

  # Each unordered pair contributes once; omit self-distances and mirrored entries.
  keep <- upper.tri(ref)

  do.call(rbind, lapply(methods, function(method) {
    val_mat <- matrices[[method]]
    if (is.null(val_mat)) {
      stop("Missing distance matrix for method: ", method)
    }
    if (!identical(dim(val_mat), dim(ref))) {
      stop("Distance matrix dimensions differ for method: ", method)
    }

    # Sliced Wasserstein display scaling: d * SW_2^2
    if (method %in% c("SW10", "SW100")) {
      val_mat <- val_mat * d
    }

    data.frame(
      GroundTruth = ref[keep],
      Approximation = val_mat[keep],
      Method = factor(labels[[method]], levels = unname(labels))
    )
  }))
}

# ------------------------------------------------------------------------------
# 3. Scatter Plot with Pearson and Spearman Correlation
# ------------------------------------------------------------------------------

#' Generate Correlation Scatter Plot
#'
#' Compare squared distances with the reference. Each panel reports Pearson's
#' correlation (r) and Spearman's rank correlation (rho).
#'
#' @param dat Tidy comparison data frame from `plot_data()`.
#' @param placed_width Printed width in inches for manuscript figures.
#' @param panel_ratio Height per y unit relative to the width per x unit.
#' @return A ggplot object.
scatter_plot <- function(dat, placed_width, panel_ratio = 0.975) {
  scale <- font_scale(scatter_width, placed_width)
  labels <- do.call(rbind, lapply(split(dat, dat$Method, drop = TRUE), function(subset_df) {
    p_cor <- round(cor(subset_df$GroundTruth, subset_df$Approximation), 3)
    s_cor <- round(cor(subset_df$GroundTruth, subset_df$Approximation, method = "spearman"), 3)

    data.frame(
      Method = subset_df$Method[1],
      label = paste0("r = ", p_cor, "\n\u03c1 = ", s_cor)
    )
  }))

  lim <- max(dat$GroundTruth, dat$Approximation)

  ggplot(dat, aes(x = GroundTruth, y = Approximation)) +
    # Rasterize the dense point cloud while keeping text and guides as vectors.
    ggrastr::rasterise(geom_point(alpha = 0.3, size = 0.6), dpi = plot_dpi) +
    geom_abline(slope = 1, intercept = 0, color = "dodgerblue3", linetype = "dashed") +
    facet_wrap(~Method, ncol = 3) +
    geom_label(
      data = labels, aes(x = -0.01 * lim, y = 1.01 * lim, label = label),
      inherit.aes = FALSE, hjust = 0, vjust = 1,
      size = title_pt * scale, size.unit = "pt", lineheight = 1.2,
      fill = "white", linewidth = 0,
      label.padding = grid::unit(0.05, "lines")
    ) +
    coord_fixed(ratio = panel_ratio, xlim = c(0, lim), ylim = c(0, lim)) +
    theme_minimal(base_size = 12) +
    theme(
      strip.background = element_rect(fill = "grey85", color = "black"),
      panel.border = element_rect(color = "black", fill = NA),
      panel.grid.minor = element_blank(),
      strip.text = element_text(size = title_pt * scale, face = "plain", margin = margin(t = 3.64, b = 3.64)),
      axis.title = element_text(size = title_pt * scale),
      axis.text = element_text(size = tick_pt * scale, colour = "#242424"),
      plot.margin = margin(2.72, 6, 2.72, 6)
    ) +
    labs(x = "Squared Wasserstein distance", y = "Method")
}

# ------------------------------------------------------------------------------
# 4. Signed Error Boxplot
# ------------------------------------------------------------------------------

#' Generate Signed Error Boxplot
#'
#' Displays signed approximation errors: GroundTruth - Approximation.
#' Positive values mean underestimation; negative values mean overestimation.
#'
#' @param dat Tidy comparison data frame from `plot_data()`.
#' @param placed_width Printed width of the complete figure in inches.
#' @param pdf_width Width of the complete PDF in inches before placement.
#' @return A ggplot object.
manuscript_boxplot <- function(dat, placed_width, pdf_width = placed_width) {
  scale <- font_scale(pdf_width, placed_width)
  dat$Error <- dat$GroundTruth - dat$Approximation
  dat$Family <- factor(
    sub(" .*", "", as.character(dat$Method)),
    levels = c("Sinkhorn", "Sliced", "Wasserstein", "NPT")
  )

  ggplot(dat, aes(x = Method, y = Error, fill = Family)) +
    geom_boxplot(alpha = 0.85, linewidth = 0.32, outlier.size = 0.45, outlier.stroke = 0.2) +
    scale_y_continuous(limits = function(rng) c(-max(abs(rng)), max(abs(rng)))) +
    labs(x = NULL, y = "Wasserstein \u2212 Method") +
    theme_bw(base_size = 13, base_family = "Arial") +
    theme(
      legend.position = "none",
      panel.grid.minor = element_blank(),
      panel.grid.major.x = element_blank(),
      axis.title.y = element_text(size = title_pt * scale, margin = margin(r = 3)),
      axis.text = element_text(size = tick_pt * scale, colour = "#242424"),
      axis.text.x = element_text(face = "plain", angle = 52, hjust = 1, vjust = 1),
      axis.ticks.length = unit(2, "pt"),
      panel.grid.major.y = element_line(linewidth = 0.3),
      panel.border = element_rect(colour = "#383838", fill = NA, linewidth = 0.4),
      plot.margin = margin(4, 4, 3, 3)
    )
}

# ------------------------------------------------------------------------------
# 5. Classical MDS panels
# ------------------------------------------------------------------------------

#' Plot the same MDS coordinates with a shared color scale for both methods.
#'
#' @param embeddings Named list of two-column coordinate matrices.
#' @param values One measurement per subject, in the row order of both matrices.
#' @param variable Either "odi" or "age".
#' @param placed_width Printed width in inches.
#' @return A ggplot object.
mds_plot <- function(embeddings, values, variable, placed_width) {
  age <- variable == "age"
  scale <- font_scale(mds_width, placed_width)
  title_size <- (if (age) age_title_pt else title_pt) * scale

  # Both methods share axes and a color scale. Keep the same subject order in each panel.
  mds_data <- do.call(rbind, lapply(names(embeddings), function(method) {
    xy <- embeddings[[method]]
    data.frame(x = xy[, 1], y = xy[, 2], method = method_names[[method]], value = values)
  }))

  # Darker shades represent larger values, including in grayscale.
  blues <- colorRampPalette(c("#b9dfec", "#6bb6d3", "#277daa", "#154773", "#071c35"),
                            space = "Lab")(256)

  # Expand the SHHS display ranges if additional observations fall outside them.
  limits <- range(values, if (age) c(39, 92) else c(30, 160))
  ggplot(mds_data, aes(x, y, colour = value)) +
    geom_point(shape = 16, size = 1.72) +
    facet_wrap(~method, ncol = 1, axes = "all_x") +
    scale_colour_gradientn(
      name = if (age) "Age" else "ODI",
      colours = blues, limits = limits,
      breaks = if (age) seq(40, 90, 10) else c(30, 45, 70, 100, 160),
      transform = if (age || min(values) <= 0) "identity" else "log10",
      guide = guide_colourbar(display = "rectangles", nbin = 256, theme = theme(
        legend.key.height = grid::unit(2.1, "in"), legend.key.width = grid::unit(0.13, "in")
      ))
    ) +
    scale_x_continuous(breaks = seq(0, 40, 10)) +
    scale_y_continuous(breaks = seq(-10, 5, 5)) +
    coord_fixed(ratio = 0.6, expand = FALSE,
                xlim = range(mds_data$x, -7.4, 43.5), ylim = range(mds_data$y, -11.5, 7.15)) +
    labs(x = "Coordinate 1", y = "Coordinate 2") +
    theme_minimal(base_family = "Arial", base_size = title_size) +
    theme(
      panel.grid = element_blank(),
      axis.line = element_line(colour = "#404040", linewidth = 0.32),
      axis.ticks = element_line(colour = "#404040", linewidth = 0.25),
      axis.ticks.length = grid::unit(2, "pt"),
      axis.text = element_text(size = tick_pt * scale, colour = "#242424"),
      legend.text = element_text(size = tick_pt * scale),
      strip.text = element_text(size = title_size, face = "bold", margin = margin(b = 4, t = 3)),
      panel.spacing = grid::unit(13, "pt"),
      legend.title = element_text(margin = margin(b = 9)),
      legend.margin = margin(0, 0, 0, 0),
      legend.box.spacing = grid::unit(10, "pt"),
      plot.margin = margin(4, 9, 4, 4)
    )
}
