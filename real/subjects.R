# ==============================================================================
# Real Data (SHHS): Individual subject event distribution visualization
# ==============================================================================
# Visualizes raw 2D empirical distributions (event depth vs. duration) for
# representative clinical subjects, overlaying 2D kernel density estimation
# with discrete desaturation event points.

# Locate repository root relative to this script
script_argument <- grep("^--file=", commandArgs(), value = TRUE)
script_path <- sub("^--file=", "", script_argument[1])
ROOT <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)

# Source shared modules
source(file.path(ROOT, "R", "common.R"))
source(file.path(ROOT, "R", "inputs.R"))

source(file.path(ROOT, "R", "plots.R"))

# ------------------------------------------------------------------------------
# 1. Subject Selection & Clinical Metadata
# ------------------------------------------------------------------------------

inputs <- load_real_inputs()
if (is.null(inputs$raw_samples)) {
  stop("Prepared real inputs must include raw_samples. Check inputs preparation.")
}

# Select representative subjects either by explicit SUBJECT_IDS or by nearest TARGET_ODI.
# Default target ODIs match the manuscript figure labels without embedding participant IDs.
explicit_ids <- Sys.getenv("SUBJECT_IDS", "")
if (nzchar(explicit_ids)) {
  selected_ids <- normalize_subject_ids(env_list("SUBJECT_IDS", ""))
  if (!all(selected_ids %in% names(inputs$raw_samples))) {
    stop("Selected SUBJECT_IDS must be present in raw_samples. Check inputs preparation.")
  }
  odi <- inputs$metadata$odi[match(selected_ids, inputs$metadata$id)]
} else {
  target_odi <- as.numeric(env_list("TARGET_ODI", "30.1,68.3,103.9"))
  if (anyNA(target_odi) || !length(target_odi)) {
    stop("TARGET_ODI must be a comma-separated list of numeric ODI values.")
  }
  available <- inputs$metadata[
    inputs$metadata$id %in% names(inputs$raw_samples) & !is.na(inputs$metadata$odi),
    , drop = FALSE
  ]
  if (!nrow(available)) {
    stop("No eligible subjects with both raw_samples and ODI metadata.")
  }
  picked <- integer(length(target_odi))
  used <- logical(nrow(available))
  for (idx in seq_along(target_odi)) {
    dists <- abs(available$odi - target_odi[idx])
    dists[used] <- Inf
    chosen <- which.min(dists)
    if (!is.finite(dists[chosen])) {
      stop("Not enough distinct subjects to match TARGET_ODI.")
    }
    picked[idx] <- chosen
    used[chosen] <- TRUE
  }
  selected_ids <- available$id[picked]
  odi <- available$odi[picked]
}

if (anyNA(odi)) {
  stop("Missing ODI metadata for selected subjects.")
}

# Construct informative facet labels without exposing participant identifiers.
labels <- if (!nzchar(explicit_ids) && length(selected_ids) == 3L) {
  paste0(c("Low", "Moderate", "High"), " ODI\n(", sprintf("%.1f", odi), ")")
} else {
  paste0("Subject ", seq_along(selected_ids), "\n(ODI ", sprintf("%.1f", odi), ")")
}

plot_df <- do.call(rbind, lapply(seq_along(selected_ids), function(idx) {
  raw_mat <- inputs$raw_samples[[selected_ids[idx]]]
  data.frame(
    pptid    = factor(labels[idx], levels = labels),
    depth    = raw_mat[, 1],
    duration = raw_mat[, 2]
  )
}))

# ------------------------------------------------------------------------------
# 2. 2D Density Plotting & Visualization
# ------------------------------------------------------------------------------
# Preserves the 2D bandwidth h = (25, 15) and color ramp palette from the paper.

scale <- font_scale(subject_width, narrow_fraction * main_text_width)

plot_fig <- ggplot(plot_df, aes(x = duration, y = depth)) +
  stat_density_2d(
    aes(fill = after_stat(density)),
    geom    = "raster",
    contour = FALSE,
    # Keep the density raster above 600 dpi in each panel.
    n       = c(1250, 2500),
    h       = c(25, 15),
    alpha   = 0.7
  ) +
  geom_point(
    shape  = 21,
    fill   = "white",
    color  = "black",
    size   = 1.2,
    stroke = 0.3,
    alpha  = 0.7
  ) +
  scale_fill_gradientn(
    colors = c(
      "white", "#f7fbff", "#eff3ff", "#deebf7", "#c6dbef",
      "#9ecae1", "#6baed6", "#4292c6", "#2171b5", "#08519c",
      "#084594", "#08306b", "#051b3d"
    ),
    values = scales::rescale(c(
      0, 0.00002, 0.00005, 0.0001, 0.0002, 0.0004,
      0.0007, 0.001, 0.0014, 0.0018, 0.0022, 0.0026, 0.003
    )),
    limits = c(0, 0.003),
    oob    = scales::squish,
    guide  = guide_colourbar(display = "rectangles"),
    name   = "Density"
  ) +
  facet_wrap(~pptid, nrow = 1) +
  labs(
    x = "Duration (seconds)",
    y = "Desaturation Depth (%)"
  ) +
  theme_minimal() +
  theme(
    panel.grid = element_blank(),
    panel.spacing.x = unit(10, "pt"),
    strip.text = element_text(size = title_pt * scale, face = "plain", lineheight = 1),
    axis.title = element_text(size = title_pt * scale),
    axis.title.x = element_text(margin = margin(t = 7)),
    axis.title.y = element_text(margin = margin(r = 7)),
    axis.text = element_text(size = tick_pt * scale),
    legend.title = element_text(size = title_pt * scale, margin = margin(b = 12)),
    legend.text = element_text(size = tick_pt * scale),
    legend.key.height = unit(0.43, "in")
  )

out_file <- file.path(output_dir("real", "figures"), "subject_distributions.pdf")
# Measure the panel labels on the same PDF device used for the manuscript layout.
pdf(NULL)
panels <- tryCatch(ggplotGrob(plot_fig), finally = dev.off())
ggsave(out_file, panels, width = subject_width, height = subject_height, device = cairo_pdf)

message("Saved subject distribution plot to: ", out_file)

record_export(out_file)
