# =============================================================================
# pipeline/R/cli.R — shared CLI / dep-sourcing helpers
#
# Sourced by every 0N-*.R analysis script. The goal is to keep each analysis
# script focused on its actual logic; boilerplate (arg parsing, dep sourcing,
# subset extraction) lives here.
# =============================================================================

`%||%` <- function(x, y) if (is.null(x)) y else x

# Parse "key=value" CLI args (e.g. from commandArgs(trailingOnly = TRUE)) into
# a named list. Positional args (no "=") are ignored. The first positional arg
# is typically the config path and is handled separately by the caller.
parse_key_value_args <- function(args) {
  out <- list()
  for (a in args) {
    if (!grepl("=", a, fixed = TRUE)) next
    parts <- strsplit(a, "=", fixed = TRUE)[[1L]]
    if (length(parts) < 2L) next
    key <- trimws(parts[1L])
    val <- trimws(paste(parts[-1L], collapse = "="))
    if (nzchar(key)) out[[key]] <- val
  }
  out
}

# Find the config path from a raw commandArgs vector. Accepts either the first
# positional arg or an explicit "config=<path>". Returns the path (or NULL).
extract_config_path <- function(args) {
  if (length(args) == 0L) return(NULL)
  if (!grepl("=", args[1L], fixed = TRUE)) return(args[1L])
  parsed <- parse_key_value_args(args)
  parsed$config
}

# Source pipeline dependencies (harmonize, model_utils, window helper) from
# an explicit pipeline directory (defaults to env var RSCRIPT_PIPELINE_DIR or
# the directory containing this cli.R). Everything is sourced into globalenv
# so every analysis script has the helpers at top level.
source_pipeline_deps <- function(pipe_dir = NULL) {
  if (is.null(pipe_dir) || !nzchar(pipe_dir)) {
    pipe_dir <- Sys.getenv("RSCRIPT_PIPELINE_DIR", unset = "")
  }
  if (!nzchar(pipe_dir)) {
    # Fall back: assume cli.R lives in <pipe_dir>/R/cli.R
    this_file <- sys.frame(1L)$ofile %||%
                 utils::getSrcFilename(sys.call(0L), full.names = TRUE)
    if (!is.null(this_file) && nzchar(this_file)) {
      pipe_dir <- dirname(dirname(normalizePath(this_file)))
    } else {
      pipe_dir <- getwd()
    }
  }
  pipe_dir <- normalizePath(pipe_dir, mustWork = TRUE)
  source(file.path(pipe_dir, "R", "windowed_exposure.R"),
         local = globalenv())
  source(file.path(pipe_dir, "R", "model_utils.R"), local = globalenv())
  source(file.path(pipe_dir, "00-harmonize.R"), local = globalenv())
  assign(".PIPELINE_DIR", pipe_dir, envir = globalenv())
  invisible(pipe_dir)
}

# Helper for analysis scripts to auto-detect their own pipeline dir (where
# they live, typically <repo>/pipeline/). Returns a normalized path.
detect_pipeline_dir <- function() {
  f <- grep("^--file=", commandArgs(), value = TRUE)
  if (length(f)) {
    p <- normalizePath(dirname(sub("^--file=", "", f[1L])), mustWork = FALSE)
    if (nzchar(p) && dir.exists(p)) return(p)
  }
  env <- Sys.getenv("RSCRIPT_PIPELINE_DIR", unset = "")
  if (nzchar(env) && dir.exists(env)) return(normalizePath(env))
  getwd()
}

# Standard pipeline arg set extracted from raw args. Returns a list with:
#   config_path       — path to YAML
#   outcome           — "egfr" (default) or "kras"
#   window            — window name from config.exposure_windows (default "all_years")
#   covar_set         — optional override; otherwise script picks
#   exposure          — for scripts that accept exposure= (e.g. subtype)
#   plot_format       — png|jpg|pdf (default jpg); propagated via global PLOT_FORMAT
#   subset_criteria   — named list of remaining key=value args (after stripping
#                       the known keys above), used for subsetting the data
parse_pipeline_args <- function(args = commandArgs(trailingOnly = TRUE),
                                reserved = character()) {
  config_path <- extract_config_path(args)
  if (length(args) > 0L && !grepl("=", args[1L], fixed = TRUE)) {
    args <- args[-1L]
  }
  parsed <- parse_key_value_args(args)

  # Propagate plot format globally so downstream get_plot_ext() picks it up.
  plot_format <- tolower(parsed$plot_format %||% "jpg")
  assign("PLOT_FORMAT", plot_format, envir = globalenv())

  known <- c("config", "outcome", "window", "covar_set", "exposure",
             "plot_format", reserved)
  subset_criteria <- parsed[setdiff(names(parsed), known)]
  subset_criteria <- subset_criteria[nzchar(names(subset_criteria))]

  list(
    config_path     = config_path,
    outcome         = parsed$outcome   %||% "egfr",
    window          = parsed$window    %||% "all_years",
    covar_set       = parsed$covar_set,
    exposure        = parsed$exposure,
    plot_format     = plot_format,
    subset_criteria = subset_criteria,
    raw             = parsed
  )
}

# Emit a manifest row describing a single output file. Appends to
# <output_dir>/manifest.tsv with tab-separated columns. Safe to call from
# every script; opens/closes the file per call (low volume so cheap).
#
# Fields: run_date, script, cohort, section, outcome, window, strata,
#         covar_set, exposure, n, output_file, notes
append_manifest <- function(output_dir, row) {
  stopifnot(is.list(row))
  path <- file.path(output_dir, "manifest.tsv")
  cols <- c("run_date", "script", "cohort", "section", "outcome",
            "window", "strata", "covar_set", "exposure", "n",
            "output_file", "notes")
  if (is.null(row$run_date) || !nzchar(as.character(row$run_date)[1L]))
    row$run_date <- format(Sys.Date(), "%Y-%m-%d")
  row <- lapply(cols, function(k) {
    v <- row[[k]]
    if (is.null(v) || (is.atomic(v) && length(v) == 0L)) return("")
    as.character(v)[1L]
  })
  names(row) <- cols
  header_needed <- !file.exists(path)
  con <- file(path, open = "a")
  on.exit(close(con), add = TRUE)
  if (header_needed) writeLines(paste(cols, collapse = "\t"), con)
  writeLines(paste(unlist(row), collapse = "\t"), con)
  invisible(path)
}
