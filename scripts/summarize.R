# ==============================================================================
# Exports: runtime tables, figures, and the export status file
# ==============================================================================
# By default, check for missing matrices, generate figures and summarize timings.
# The ancillary directory contains the export status and full-precision timings.
# With --tables-only, skip figure generation and verify recorded figure checksums.
#
# To regenerate tables and figures, run the experiment through run.R so it
# selects the methods and dimensions (e.g., Rscript run.R simulation --tablefigures).
# This mode uses the supplied simulation summaries only if the selected study
# has no local matrices or timings. All modes skip benchmark computations.

script_argument <- grep("^--file=", commandArgs(), value = TRUE)
script_path <- sub("^--file=", "", script_argument[1])
ROOT <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
source(file.path(ROOT, "R", "common.R"))

# ------------------------------------------------------------------------------
# 1. Runtime tables for the main studies and the high-dimensional simulation
# ------------------------------------------------------------------------------
# The saved RDS checkpoints are the only inputs.

#' Methods, Dimensions and Expected Replications of One Study, in Manuscript Order
runtime_settings <- function(study) {
  order <- c("NPT", "GWass200", "GWass2000", "SW10", "SW100", "Sinkhorn1", "Sinkhorn10")
  methods <- order[order %in% env_list("METHODS", paste(order, collapse = ","))]
  if (study == "real") methods <- setdiff(methods, "GWass2000")
  dimensions <- if (study == "simulation") as.integer(env_list("DIMENSIONS", "2,5")) else 2L
  list(
    methods = methods,
    dimensions = dimensions,
    high_dim = simulation_folder(dimensions) == "high_dim",
    expected = c(pair = env_int("PAIR_REPS", 100L),
                 matrix = if (study == "simulation") env_int("REPS", 5L) else env_int("REAL_REPS", 5L))
  )
}

#' Collect Every Measured Replication of One Study
#'
#' Returns the timing rows and the simulation sample sizes used in the table labels.
#' total_ms = preprocess_ms + compute_ms is the reported time of one replication.
collect_runtimes <- function(study) {
  settings <- runtime_settings(study)
  one <- function(x) if (length(x)) x[[1]] else NA
  record <- function(scope, d, method, rep, preprocess_ms, compute_ms, cpu_ms, worker_pid, versions,
                     dataset_rep = NA_integer_, pair = c(NA_integer_, NA_integer_), seed = NA_character_) {
    data.frame(
      study = study, scope = scope, d = d, method = method, rep = rep,
      total_ms = preprocess_ms + compute_ms, preprocess_ms = preprocess_ms,
      compute_ms = compute_ms, cpu_ms = cpu_ms,
      dataset_rep = dataset_rep, pair_i = pair[1], pair_j = pair[2], first_projection_seed = seed,
      node = one(versions$node),
      worker_pid = one(worker_pid), stringsAsFactors = FALSE
    )
  }
  rows <- list()
  # Label the Wasserstein rows with the sample sizes recorded in the checkpoints,
  # not with the settings of the shell that runs the export.
  sizes <- NULL

  # Matrix scope: one checkpoint per dimension, method and replication.
  grid <- expand.grid(rep = seq_len(settings$expected[["matrix"]]), method = settings$methods,
                      d = settings$dimensions, stringsAsFactors = FALSE)
  names <- if (study == "simulation") sprintf("d%d_rep%02d_%s.rds", grid$d, grid$rep, grid$method) else
    real_result_name(grid$method, grid$rep)
  paths <- file.path(output_dir(study, "results"), names)
  for (i in which(file.exists(paths))) {
    x <- readRDS(paths[i])
    if (study == "simulation" && is.null(sizes)) {
      sizes <- c(small = x$settings$N, reference = x$settings$reference_N)
    }
    rows[[length(rows) + 1L]] <- record("matrix", grid$d[i], grid$method[i], grid$rep[i],
      x$preprocess_seconds * 1000, x$compute_seconds * 1000, x$cpu_seconds * 1000,
      x$worker_pid, x$versions)
  }

  # Pair scope: one combined timing file per dimension and method.
  for (d in settings$dimensions) for (method in settings$methods) {
    path <- file.path(output_dir(study, "timings"), sprintf("d%d_%s_pair.rds", d, method))
    if (!file.exists(path)) next
    for (x in readRDS(path)$repetitions) {
      o <- x$observation
      if (study == "simulation" && is.null(sizes)) {
        sizes <- c(small = x$settings$input$N[[1]], reference = x$settings$input$reference_N)
      }
      rows[[length(rows) + 1L]] <- record("pair", d, method, o$rep,
        o$preprocess_ms, o$compute_ms, o$cpu_ms, o$worker_pid, x$versions,
        dataset_rep = o$dataset_rep, pair = c(o$pair_i, o$pair_j), seed = o$first_projection_seed)
    }
  }
  list(rows = do.call(rbind, rows), sizes = sizes)
}

#' Mean and SD of the Per-Replication Totals for Every Requested Setting
#'
#' Settings without any measurement keep a row with zero replications.
summarize_runtimes <- function(study, observations) {
  settings <- runtime_settings(study)
  if (is.null(observations)) {
    observations <- data.frame(scope = character(), d = integer(), method = character(), rep = integer(),
                               total_ms = numeric(), preprocess_ms = numeric(), compute_ms = numeric(),
                               cpu_ms = numeric())
  }
  grid <- expand.grid(method = settings$methods, d = settings$dimensions, scope = c("pair", "matrix"),
                      stringsAsFactors = FALSE)
  rows <- lapply(seq_len(nrow(grid)), function(i) {
    x <- observations[observations$scope == grid$scope[i] & observations$d == grid$d[i] &
                        observations$method == grid$method[i], , drop = FALSE]
    expected <- settings$expected[[grid$scope[i]]]
    data.frame(
      study = study, scope = grid$scope[i], d = grid$d[i], method = grid$method[i],
      replications = nrow(x), expected = expected,
      complete = nrow(x) == expected && all(sort(x$rep) == seq_len(expected)),
      mean_ms = mean(x$total_ms), sd_ms = sd(x$total_ms),
      preprocess_mean_ms = mean(x$preprocess_ms), compute_mean_ms = mean(x$compute_ms),
      cpu_mean_ms = mean(x$cpu_ms), stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

runtime_table_path <- function(study) {
  reduced <- study == "simulation" && !"GWass2000" %in% runtime_settings(study)$methods
  filename <- if (reduced) "runtime_without_wass2000.tex" else "runtime.tex"
  file.path(output_dir(study, "tables"), filename)
}

#' Write the Runtime Table in the Manuscript Layout
write_runtime_table <- function(study, summary, sizes) {
  settings <- runtime_settings(study)
  methods <- settings$methods
  dimensions <- settings$dimensions
  labels <- c(NPT = "NPT", GWass200 = "Wasserstein", GWass2000 = "Wasserstein",
              SW10 = "Sliced Wasserstein (10 slices)", SW100 = "Sliced Wasserstein (100 slices)",
              Sinkhorn1 = "Sinkhorn ($\\epsilon = 1$)", Sinkhorn10 = "Sinkhorn ($\\epsilon = 10$)")
  if (study == "simulation") {
    labels[c("GWass200", "GWass2000")] <- if (is.null(sizes)) {
      c("Wasserstein (study sample)", "Wasserstein (reference sample)")
    } else sprintf("Wasserstein (%d samples)", sizes[c("small", "reference")])
  }
  issues <- character()
  partial <- FALSE
  no_sd <- FALSE
  high_dim <- settings$high_dim
  if (high_dim) labels["Sinkhorn10"] <- "Sinkhorn ($\\varepsilon = 10$)"
  number <- function(x) {
    if (!is.finite(x)) return("--")
    if (x > 0 && x < 1) return("$<1$")
    sprintf("%.0f", x)
  }
  # Each cell shows the mean (SD) of the per-replication totals, in milliseconds.
  cell <- function(method, d, scope) {
    row <- summary[summary$method == method & summary$d == d & summary$scope == scope, , drop = FALSE]
    if (!row$complete) {
      partial <<- TRUE
      issues <<- c(issues, sprintf("d=%d %s %s: %d/%d", d, method, scope, row$replications, row$expected))
    }
    value <- "--"
    if (row$replications > 0) {
      if (!is.finite(row$mean_ms)) { partial <<- TRUE; issues <<- unique(c(issues, "Some timing values are unavailable.")) }
      if (!is.finite(row$sd_ms)) no_sd <<- TRUE
      value <- paste0(number(row$mean_ms), " (", number(row$sd_ms), ")")
    }
    if (!row$complete) value <- paste0(value, "$^{\\dagger}$")
    # Rank unrounded means. Only complete timings qualify for emphasis.
    eligible <- summary$complete & is.finite(summary$mean_ms) & summary$d == d & summary$scope == scope
    fastest <- row$complete && any(eligible) && isTRUE(row$mean_ms == min(summary$mean_ms[eligible]))
    paste0("{", if (fastest) "\\bfseries " else "", value, "}")
  }
  rows <- vapply(methods, function(method) {
    cells <- unlist(lapply(dimensions, function(d) c(cell(method, d, "pair"), cell(method, d, "matrix"))))
    paste0(paste(c(labels[method], cells), collapse = " & "), " \\\\")
  }, character(1))
  if (study == "simulation") {
    caption <- "Mean computation times (milliseconds) for single and matrix distance computations across dimensions in the simulation study. Standard deviations are shown in parentheses."
    spec <- c("l", rep(c("S[table-format=4.0]", "S[table-format=7.0]"), length(dimensions)))
    group_header <- sprintf("& \\multicolumn{2}{c}{$d = %d$}", dimensions)
    column_header <- rep("& \\textbf{Single} & \\textbf{Matrix}", length(dimensions))
    rules <- sprintf("\\cmidrule(lr){%d-%d}", 2L * seq_along(dimensions), 2L * seq_along(dimensions) + 1L)
    header <- c("\\toprule",
                paste0(paste(group_header, collapse = "\n"), " \\\\"),
                paste(rules, collapse = " "),
                "\\textbf{Method}",
                paste0(paste(column_header, collapse = "\n"), " \\\\"),
                "\\midrule")
    width <- "0.95"
    label <- "tab:benchmark_all_dimensions"
    if (high_dim) {
      width <- "0.9"
      label <- "tab:benchmark_high_dim"
      caption <- paste("Mean computation times (milliseconds) for single and matrix distance computations for $d=20$ and $d=50$.",
                       "All other settings follow Section~3 of the manuscript.",
                       "Standard deviations are shown in parentheses, and the fastest method in each column is in bold.")
    }
  } else {
    # Read only one existing matrix for the actual subject count in the caption.
    paths <- file.path(output_dir("real", "results"), paste0(methods, ".rds"))
    paths <- paths[file.exists(paths)]
    population <- if (length(paths)) sprintf(" ($d=2$, $N=%d$)", nrow(readRDS(paths[1])$distances)) else " ($d=2$)"
    caption <- paste0("Mean computation times (milliseconds) for single and matrix distance computations", population,
                      " on the SHHS data. Standard deviations are shown in parentheses.")
    spec <- c("l", "S[table-format=3.0(2)]", "S[table-format=8.0(6)]")
    header <- c("\\toprule", "\\textbf{Method} &", "{\\textbf{Single Distance}} &",
                "{\\textbf{Distance Matrix}} \\\\", "\\hline")
    width <- "0.8"
    label <- "tab:benchmark_time"
  }
  notes <- c(if (partial) "$\\dagger$: incomplete replication count; entries use available results.",
             if (no_sd) "A standard deviation shown as -- is unavailable from a single observation.")
  lines <- c(if (length(issues)) paste0("% ", issues),
             if (high_dim) "\\begin{table}[H]" else "\\begin{table}[!t]", "\\centering",
             if (!high_dim) "\\linespread{1}\\selectfont",
             paste0("\\caption{", caption, "}"),
             if (high_dim) c(paste0("\\label{", label, "}"), "\\vspace{3mm}"),
             paste0("\\resizebox{", width, "\\columnwidth}{!}{%"),
             "\\begin{tabular}{", spec, "}", header, rows, "\\bottomrule", "\\end{tabular}%", "}",
             if (length(notes)) c("\\par\\smallskip", paste0("{\\footnotesize ", paste(notes, collapse = " "), "\\par}")),
             if (!high_dim) paste0("\\label{", label, "}"), "\\end{table}")
  path <- runtime_table_path(study)
  writeLines(lines, path)
  data.frame(path = path, status = if (partial) "partial" else "generated",
             detail = paste(c("Single and matrix timings (ms).", issues,
                              if (no_sd) "SD unavailable for a single observation."), collapse = " "),
             md5 = unname(tools::md5sum(path)))
}

# ------------------------------------------------------------------------------
# 2. Export Run
# ------------------------------------------------------------------------------

args <- commandArgs(trailingOnly = TRUE)
tables_only <- "--tables-only" %in% args
real_only <- "--real-only" %in% args

# Keep saved simulation summaries separate from partial or newly timed runs.
if ("--tablefigures" %in% args) {
  study <- if (real_only) "real" else "simulation"
  files <- c(list.files(output_dir(study, "results"), pattern = "[.]rds$"),
             list.files(output_dir(study, "timings"), pattern = "[.]rds$"))
  supplied <- !real_only && !length(files)
  if (!real_only && (supplied || any(grepl("_GWass2000[_.]", files)))) {
    Sys.setenv(METHODS = paste(Sys.getenv("METHODS"), "GWass2000", sep = ","))
  }
  settings <- runtime_settings(study)
  plots <- new.env(parent = globalenv())
  if (supplied) {
    if (!settings$high_dim && env_int("FIGURE_REP", 1L) != 1L) {
      stop("The supplied figures use replication 1. Select a local run for other replications.")
    }
    saved <- saved_results()
    summary_rows <- saved$runtime[saved$runtime$d %in% settings$dimensions, ]
    sizes <- saved$sizes
    plots$saved_matrices <- saved$matrices
    message("Using supplied simulation results.")
  } else {
    data <- collect_runtimes(study)
    summary_rows <- summarize_runtimes(study, data$rows)
    if (!all(summary_rows$complete)) {
      stop("Incomplete local timings. Use the original replication settings or finish the run first.")
    }
    sizes <- data$sizes
  }
  if (real_only) {
    sys.source(file.path(ROOT, "real", "summarize.R"), envir = plots)
    sys.source(file.path(ROOT, "real", "subjects.R"), envir = new.env(parent = globalenv()))
  } else if (!settings$high_dim) {
    sys.source(file.path(ROOT, "simulation", "summarize.R"), envir = plots)
  }
  result <- write_runtime_table(study, summary_rows, sizes)
  message("Generated ", result$path)
  quit(status = 0L)
}

output_root <- Sys.getenv("OUTPUT_ROOT", file.path(ROOT, "outputs"))
dir.create(output_root, recursive = TRUE, showWarnings = FALSE)
output_root <- normalizePath(output_root, winslash = "/", mustWork = TRUE)
status_path <- ancillary_path("export_status.csv")

# Expected matrix checkpoints for each study.
inventory <- NULL
figure_scripts <- character()
if (!real_only) {
  simulation <- runtime_settings("simulation")
  dimensions <- simulation$dimensions
  sim <- expand.grid(d = dimensions, rep = seq_len(simulation$expected[["matrix"]]),
                     method = simulation$methods, stringsAsFactors = FALSE)
  sim$study <- "simulation"
  sim$path <- file.path(simulation_folder(dimensions), "results",
                        sprintf("d%d_rep%02d_%s.rds", sim$d, sim$rep, sim$method))
  inventory <- sim
  # The high-dimensional study reports runtimes only.
  if (!simulation$high_dim && any(simulation$methods != "GWass2000")) {
    figure_scripts <- "simulation/summarize.R"
  }
}

real_reps <- env_int("REAL_REPS", 5L, minimum = if (real_only) 1L else 0L)
if (real_reps > 0L) {
  real <- expand.grid(rep = seq_len(real_reps), method = runtime_settings("real")$methods,
                      stringsAsFactors = FALSE)
  real$d <- 2L
  real$study <- "real"
  real$path <- file.path("real", "results", real_result_name(real$method, real$rep))
  inventory <- rbind(inventory, real)
  figure_scripts <- c(figure_scripts, "real/summarize.R", "real/subjects.R")
}
# Report each missing file so readers can identify the incomplete replication.
statuses <- list()
missing <- inventory[!file.exists(file.path(output_root, inventory$path)), , drop = FALSE]
if (nrow(missing)) {
  statuses[[1L]] <- data.frame(
    path = missing$path, status = "missing",
    detail = sprintf("d=%d, replication %d: %s", missing$d, missing$rep, missing$method),
    md5 = NA_character_)
}

if (tables_only && length(figure_scripts) > 0L && file.exists(status_path)) {
  previous <- read.csv(status_path, stringsAsFactors = FALSE)
  figure_studies <- dirname(figure_scripts)
  figure_studies[figure_studies == "simulation"] <- simulation_folder()
  figure_dirs <- file.path(figure_studies, "figures")
  previous <- previous[dirname(previous$path) %in% figure_dirs & endsWith(previous$path, ".pdf"), ]
  # Only retain figures that still match the last export's checksums.
  for (i in seq_len(nrow(previous))) {
    if (previous$status[i] %in% c("generated", "partial")) {
      path <- file.path(output_root, previous$path[i])
      if (!file.exists(path) || is.na(previous$md5[i]) || unname(tools::md5sum(path)) != previous$md5[i]) {
        previous$status[i] <- "blocked"
        previous$detail[i] <- "Figure changed since its last export. Rerun the experiment to regenerate it."
        previous$md5[i] <- NA_character_
      }
    }
  }
  if (nrow(previous)) statuses[[length(statuses) + 1L]] <- previous
}

# Run each figure script in its own environment so a failure leaves the other exports available.
if (tables_only) figure_scripts <- character()
for (script in figure_scripts) {
  message("\nExporting ", script)
  export_status <- list()  # record_export() in R/common.R appends to this list
  failure <- tryCatch({
    sys.source(file.path(ROOT, script), envir = new.env(parent = globalenv()))
    NULL
  }, error = function(e) conditionMessage(e))
  statuses <- c(statuses, export_status)
  if (!is.null(failure)) {
    message("FAILED: ", failure)
    statuses[[length(statuses) + 1L]] <- data.frame(
      path = script, status = "failed", detail = failure, md5 = NA_character_
    )
  }
}

# Runtime tables come directly from the saved matrix and pair checkpoints.
observations <- list()
summaries <- list()
for (study in unique(inventory$study)) {
  runtime <- tryCatch({
    data <- collect_runtimes(study)
    study_summary <- summarize_runtimes(study, data$rows)
    list(observations = data$rows, summary = study_summary,
         status = write_runtime_table(study, study_summary, data$sizes))
  }, error = function(e) list(status = data.frame(
    path = runtime_table_path(study),
    status = "failed", detail = conditionMessage(e), md5 = NA_character_)))
  statuses[[length(statuses) + 1L]] <- runtime$status
  observations[[study]] <- runtime$observations
  summaries[[study]] <- runtime$summary
}

# Full-precision runtime records for checks. Tables and figures do not read them.
write_ancillary <- function(rows, name) {
  path <- ancillary_path(name)
  rows <- do.call(rbind, rows)
  if (is.null(rows)) unlink(path) else write.csv(rows, path, row.names = FALSE)
}
write_ancillary(summaries, "runtime_summary.csv")
write_ancillary(observations, "runtime_observations.csv")

# The status file is the export report: open issues first, then each table and figure.
status <- do.call(rbind, statuses)
relative_path <- function(path) {
  full <- normalizePath(path, winslash = "/", mustWork = FALSE)
  prefix <- paste0(output_root, "/")
  if (startsWith(full, prefix)) substring(full, nchar(prefix) + 1L) else path
}
status$path <- vapply(status$path, relative_path, character(1))
status <- status[order(status$status == "generated"), ]
write.csv(status, status_path, row.names = FALSE)

incomplete <- any(status$status %in% c("missing", "failed", "blocked", "partial"))
message("\nExport status (", status_path, "):")
for (i in seq_len(nrow(status))) {
  message(sprintf("  %-9s %s %s", status$status[i], status$path[i],
                  if (nzchar(status$detail[i])) paste0("- ", status$detail[i]) else ""))
}
message(if (incomplete) "Exports incomplete. See export_status.csv for missing checkpoints." else "All requested study exports completed.")
# Nonzero signals an incomplete export while preserving generated outputs.
if (incomplete) quit(status = 1L)
