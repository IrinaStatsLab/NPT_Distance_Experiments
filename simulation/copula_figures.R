# Both S4.3 figures inherit the main simulation's method order from plot_data().
copula_title <- function(setting) {
  if (startsWith(setting, "Quadratic")) return(paste("(A)", setting))
  suffix <- sub("^Student t", "", setting)
  bquote("(B) Student " * italic(t) * .(suffix))
}

copula_boxplots <- function(settings) {
  panels <- lapply(names(settings), function(title) {
    manuscript_boxplot(settings[[title]], placed_width = supplement_text_width) +
      labs(title = copula_title(title)) +
      theme(plot.title = element_text(size = title_pt, hjust = 0.5, margin = margin(b = 5)),
            plot.margin = margin(2, 3, 1, 2))
  })
  for (i in seq_along(panels)[-1]) panels[[i]] <- panels[[i]] + labs(y = NULL)
  wrap_plots(panels, nrow = 1)
}

# Each column uses the same limits for both axes and all six methods.
copula_panel <- function(values, limits, ticks) {
  ggplot(values, aes(GroundTruth, Approximation)) +
    ggrastr::rasterise(geom_point(alpha = 0.3, size = 0.36, stroke = 0.15), dpi = plot_dpi) +
    geom_abline(slope = 1, intercept = 0, colour = "dodgerblue3",
                linetype = "dashed", linewidth = 0.38) +
    scale_x_continuous(breaks = ticks) +
    scale_y_continuous(breaks = ticks) +
    coord_fixed(xlim = limits, ylim = limits, expand = FALSE) +
    theme_void() +
    theme(panel.grid.major = element_line(colour = "grey88", linewidth = 0.28),
          panel.border = element_rect(fill = NA, colour = "black", linewidth = 0.31))
}

# Dimensions are PDF points measured from the top left.
save_copula_agreement <- function(results, path) {
  cairo_pdf(path, width = supplement_text_width, height = 7.72, family = "Arial")
  on.exit(dev.off())
  grid::grid.newpage()
  pt <- function(x) grid::unit(x, "bigpts")
  top <- function(y) grid::unit(1, "npc") - pt(y)
  label <- function(x, y, text, size = tick_pt, align = "centre", bold = FALSE) {
    grid::grid.text(text, pt(x), top(y), just = c(align, "centre"),
                    gp = grid::gpar(fontsize = size, fontface = ifelse(bold, "bold", "plain")))
  }

  methods <- rownames(results$scores)
  width <- supplement_text_width * 72
  side <- 81
  column_width <- side + 26
  # Centre the square panels together with the method names and tick labels.
  margin <- (width - 66 - column_width * length(results$settings)) / 2
  left <- margin + 66
  row_top <- 21 + (side + 3) * (seq_along(methods) - 1)
  for (j in seq_along(methods)) {
    name <- sub("Wasserstein ", "Wasserstein\n", methods[j])
    label(left - 3, row_top[j] + side / 2, name, 9, "right")
  }

  panel_left <- left + (seq_along(results$settings) - 1) * column_width + 16
  for (i in seq_along(results$settings)) {
    values <- results$settings[[i]]
    groups <- split(values, values$Method)
    x <- panel_left[i]
    centre <- x + side / 2
    grid::grid.rect(pt(centre), top(9), pt(column_width - 5), pt(17),
                    gp = grid::gpar(fill = "grey85", lwd = 0.7))
    label(centre, 9, copula_title(names(results$settings)[i]), title_pt)

    maximum <- max(values$GroundTruth, values$Approximation)
    # The extra upper margin leaves room for both coefficients.
    limits <- c(-0.05, 1.12) * maximum
    ticks <- pretty(c(0, maximum), n = 3)
    ticks <- ticks[ticks >= 0 & ticks <= maximum]
    positions <- (ticks - limits[1]) / diff(limits)
    columns <- c(2 * i - 1, 2 * i)  # Pearson, then Spearman
    label(x + side * positions, max(row_top) + side + 8, ticks)

    for (j in seq_along(methods)) {
      y <- row_top[j]
      label(x - 3, y + side * (1 - positions), ticks, align = "right")
      panel <- copula_panel(groups[[j]], limits, ticks)
      area <- grid::viewport(x = pt(x), y = top(y), just = c("left", "top"),
                             width = pt(side), height = pt(side))
      print(panel, vp = area, newpage = FALSE)

      text <- sprintf("%s = %.3f", c("r", "\u03c1"), results$scores[j, columns])
      # A white background keeps the diagonal from crossing the coefficients.
      right <- x + side
      grid::grid.rect(pt(right - 1), top(y + 1), pt(38), pt(18),
                      just = c("right", "top"), gp = grid::gpar(fill = "white", col = NA))
      label(right - 2, y + c(5.5, 14.5), text,
            align = "right", bold = results$best[j, columns])
    }
  }
  label(mean(panel_left) + side / 2, max(row_top) + side + 26,
        "Reference squared Wasserstein distance", title_pt)
}

export_copula_figures <- function(results, figures_dir) {
  boxes <- file.path(figures_dir, "copula_pairwise_differences.pdf")
  ggsave(boxes, copula_boxplots(results$settings), width = supplement_text_width,
         height = 2.95, device = cairo_pdf)
  record_export(boxes, detail = "Signed differences in squared distances across the three settings.")

  agreement <- file.path(figures_dir, "copula_distance_agreement.pdf")
  save_copula_agreement(results, agreement)
  record_export(agreement, detail = "Maximum Pearson and Spearman correlations in bold per setting.")
}
