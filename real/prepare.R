# ==============================================================================
# Real Data (SHHS): Subject desaturation distribution preparation
# ==============================================================================
# Prepares 2D empirical distributions (depth, duration) from raw event detections
# and clinical metadata:
# 1. Retains subjects with supplied ODI >= 30.
# 2. Extracts event coordinates and applies pooled median/MAD standardization.
# 3. Saves structured input list to real/distributions.rds.

# Locate repository root relative to this script
script_argument <- grep("^--file=", commandArgs(), value = TRUE)
script_path <- sub("^--file=", "", script_argument[1])
ROOT <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)

# Source shared modules
source(file.path(ROOT, "R", "common.R"))
source(file.path(ROOT, "R", "inputs.R"))

# ------------------------------------------------------------------------------
# 1. Path Resolution & Guard Checks
# ------------------------------------------------------------------------------

if (length(commandArgs(trailingOnly = TRUE))) stop("Usage: Rscript real/prepare.R")

event_path    <- Sys.getenv("REAL_EVENTS", file.path(ROOT, "real", "events.csv"))
metadata_path <- Sys.getenv("REAL_METADATA", file.path(ROOT, "real", "subject_metadata.csv"))
destination   <- Sys.getenv("REAL_DATA", file.path(ROOT, "real", "distributions.rds"))

if (file.exists(destination)) {
  stop("Prepared input file already exists: ", destination,
       "\nDelete it or set REAL_DATA to a new path to re-prepare.")
}

# ------------------------------------------------------------------------------
# 2. Load and Filter Clinical Events & Metadata
# ------------------------------------------------------------------------------

events   <- read.csv(event_path, colClasses = c(id = "character"))
metadata <- read.csv(metadata_path, colClasses = c(id = "character"))

if (!all(c("id", "depth", "duration") %in% names(events))) {
  stop("events.csv must contain 'id', 'depth', and 'duration' columns.")
}
if (!all(c("id", "odi") %in% names(metadata))) {
  stop("subject_metadata.csv must contain 'id' and 'odi' columns.")
}

events$id   <- normalize_subject_ids(events$id)
metadata$id <- normalize_subject_ids(metadata$id)

if (anyDuplicated(metadata$id) || anyNA(metadata$id)) {
  stop("Metadata IDs must be unique and non-missing.")
}

# Filter for eligible subjects: non-missing ODI >= 30
metadata <- metadata[!is.na(metadata$odi) & metadata$odi >= 30, , drop = FALSE]
if (nrow(metadata) < 3L) {
  stop("At least 3 eligible subjects (ODI >= 30) are needed for the analysis.")
}

# Remove rows with missing event attributes
events <- events[complete.cases(events[, c("id", "depth", "duration")]), ]
grouped_events <- split(events[, c("depth", "duration")], events$id)

raw_samples <- setNames(lapply(metadata$id, function(subj_id) {
  subj_data <- grouped_events[[subj_id]]
  mat <- as.matrix(subj_data)

  if (!is.numeric(mat) || nrow(mat) < 2L || any(!is.finite(mat))) {
    stop("Invalid or insufficient desaturation events for subject: ", subj_id)
  }
  mat
}), metadata$id)

# Save the package's transformation alongside the data supplied to every method.
prepared <- NonparaTransport:::.standardize_pooled_median_mad(raw_samples, c("depth", "duration"))
save_result(
  list(samples = prepared$data, raw_samples = raw_samples, metadata = metadata,
       standardization = list(method = "pooled_median_mad", center = prepared$center, scale = prepared$scale)),
  destination
)

message("Successfully prepared and saved ", length(raw_samples), " subject distributions to: ", destination)
