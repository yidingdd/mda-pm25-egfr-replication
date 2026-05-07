#!/usr/bin/env Rscript
# =============================================================================
# Section 2 (delta): geographic-confounding test via delta decomposition
#
# For one window (non-all_years) and one smoking stratum, fit two logistic
# models on the SAME window-censored sample and report ORs:
#
#   Model A (primary):  egfr ~ pm_all_year + covariates
#                       → OR for the ZIP's long-term (all-years) PM2.5
#
#   Model B (delta):    egfr ~ pm_all_year + delta_window + covariates
#                       → OR for the year-anchored deviation delta, holding
#                         the ZIP's long-term level fixed
#
#   pm_all_year = the `pm25` column in harmonized.rds
#               = ZIP-level mean PM2.5 across 2000–2019 (ZIP-constant)
#   delta       = pm25__<window> − pm_all_year
#
# Interpretation: if OR_A is elevated but OR_delta ≈ 1, the primary signal is
# geographic confounding. If OR_delta retains magnitude, a within-ZIP temporal
# effect survives after the ZIP's long-term level is absorbed.
#
# See pipeline/DELTA_DEFINITION.md for the full specification.
#
# Usage:
#   Rscript 06-delta.R <config_path> \
#     window=yt_0_2 [outcome=egfr] [covar_set=baseline_tmb_ses] \
#     [smoking=TRUE|FALSE] [<subset_key>=<value> ...]
#
# window=all_years is a no-op (no delta defined); the script exits cleanly so
# run.sh can loop every window uniformly.
# =============================================================================

suppressWarnings(suppressPackageStartupMessages({
  library(dplyr)
  library(purrr)
  library(readr)
  library(tibble)
}))

# --- Source shared helpers ---------------------------------------------------
.pipe_dir <- local({
  f <- grep("^--file=", commandArgs(), value = TRUE)
  if (length(f)) dirname(normalizePath(sub("^--file=", "", f[1L])))
  else Sys.getenv("RSCRIPT_PIPELINE_DIR", unset = getwd())
})
source(file.path(.pipe_dir, "R", "cli.R"), local = globalenv())
source_pipeline_deps(.pipe_dir)

# --- Main --------------------------------------------------------------------

EGFR_SUBTYPES <- c("egfr_l858r", "egfr_del19", "egfr_ins20", "egfr_other")

run_delta_analysis <- function(config_path,
                               outcome = "egfr",
                               window  = "yt_0_2",
                               covar_set_name = NULL,
                               subset_criteria = list()) {
  if (identical(window, "all_years")) {
    message("06-delta: window=all_years has no delta defined; skipping.")
    return(invisible(NULL))
  }

  cfg        <- load_cohort_config(config_path)
  cohort_cfg <- get_cohort_cfg(cfg)
  schema     <- cfg$covariate_schema
  output_dir <- cohort_cfg$paths$output
  cohort_id  <- cohort_cfg$id %||% "cohort"
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  data <- load_harmonized(cohort_cfg)

  windowed_col <- paste0("pm25__", window)
  if (!windowed_col %in% names(data)) {
    stop("Windowed column '", windowed_col, "' not in harmonized.rds. ",
         "Ensure cohort.exposure_windows in the YAML includes window='",
         window, "' and rerun 00-harmonize.R.")
  }

  # pm_all_year = the ZIP-constant all-years PM2.5 already in `pm25`.
  # Restrict to the shared sample: both pm_all_year AND the windowed exposure
  # must be non-NA. This is the key fairness condition — Model A and Model B
  # are fit on the identical rows so their ORs are directly comparable.
  data$pm_all_year  <- data$pm25
  data$delta_window <- data[[windowed_col]] - data$pm25
  data <- data[!is.na(data$pm_all_year) & !is.na(data$delta_window), ,
               drop = FALSE]

  subset_vars <- names(subset_criteria)
  data <- apply_subset_criteria(data, subset_criteria)

  # When the primary outcome is egfr, also fit every available subtype on the
  # same window-censored sample. Meta will pool them separately.
  outcomes <- outcome
  if (identical(outcome, "egfr")) {
    outcomes <- c(outcome, intersect(EGFR_SUBTYPES, names(data)))
  }

  secondary_mut <- if (outcome == "egfr") "kras" else "egfr"
  covar_sets <- build_covar_sets(cohort_cfg, schema,
                                 exclude_vars = subset_vars,
                                 secondary_mut_var = secondary_mut)
  covar_sets <- lapply(covar_sets, function(v) intersect(v, names(data)))

  # Drop the unadjusted set — meaningless as a comparison rung for Model B and
  # just clutters the output. Keep the adjusted ladder.
  covar_sets$unadjusted <- NULL

  # Complete-case filter on every variable that enters ANY model, so Model A
  # and Model B operate on the same rows for every covar set. Subtype rows are
  # 0/1 indicators with no missingness that isn't already caught by the primary
  # outcome; complete-case on the primary outcome is sufficient for all.
  all_vars <- unique(c(outcomes, "pm_all_year", "delta_window",
                       unlist(covar_sets, use.names = FALSE)))
  all_vars <- intersect(all_vars[nzchar(all_vars)], names(data))
  data <- data %>% filter(complete.cases(pick(all_of(all_vars))))

  n_total <- nrow(data)
  if (n_total < 30L) {
    message(sprintf(
      "06-delta: insufficient sample (n=%d) for %s/%s; skipping.",
      n_total, window, strata_description(subset_criteria)))
    return(invisible(NULL))
  }

  # ---- Fit the grid: outcomes × covar_sets × {Model A, Model B} ------------
  stratum_label <- strata_description(subset_criteria)

  fit_one <- function(outcome_i, term, other_terms, covars, covar_id, model_kind) {
    exp_label <- if (identical(term, "pm_all_year"))
      "PM2.5 (all-years, continuous)"
    else paste0("delta PM2.5 (", window, ")")
    fit_logistic(
      data,
      outcome       = outcome_i,
      exposure      = term,
      covars        = c(other_terms, covars),
      label_exposure  = exp_label,
      label_covar_set = covar_id,
      label_stratum   = stratum_label,
      cohort_id       = cohort_id
    ) %>%
      mutate(model_kind = model_kind, term = term)
  }

  # Fit only when the outcome has both classes present in the censored sample.
  # Tiny subtype strata (e.g. egfr_ins20 in never-smokers) would otherwise
  # throw; we emit a skip notice and move on.
  fit_outcome <- function(outcome_i) {
    y <- data[[outcome_i]]
    n_pos_i <- sum(y == 1, na.rm = TRUE)
    if (length(unique(na.omit(y))) < 2L || n_pos_i < 5L) {
      message(sprintf(
        "  skip %s (n_cases=%d, levels=%d)",
        outcome_i, n_pos_i, length(unique(na.omit(y)))))
      return(NULL)
    }
    map_dfr(names(covar_sets), function(covar_id) {
      covars <- covar_sets[[covar_id]]
      rA <- tryCatch(
        fit_one(outcome_i, "pm_all_year", character(), covars, covar_id, "A_primary"),
        error = function(e) { message("  A fit error (", outcome_i, "/", covar_id, "): ", conditionMessage(e)); NULL })
      rB <- tryCatch(
        fit_one(outcome_i, "delta_window", "pm_all_year", covars, covar_id, "B_delta"),
        error = function(e) { message("  B fit error (", outcome_i, "/", covar_id, "): ", conditionMessage(e)); NULL })
      bind_rows(rA, rB)
    }) %>%
      mutate(n_cases = n_pos_i, n_controls = n_total - n_pos_i)
  }

  results <- map_dfr(outcomes, fit_outcome)

  if (nrow(results) == 0L) {
    message("06-delta: no outcomes fit for ", window, "/", stratum_label, "; skipping output.")
    return(invisible(NULL))
  }

  results <- results %>%
    mutate(
      window = window,
      strata = stratum_label,
      test   = test_label(.data$exposure, .data$covar_set, secondary_mut)
    )

  n_pos <- sum(data[[outcome]] == 1, na.rm = TRUE)

  strata_fname <- strata_label_for_file(subset_criteria)
  date_str     <- format(Sys.Date(), "%Y%m%d")
  base_name    <- paste0("06-delta_", outcome, "_", window, "_",
                         strata_fname, "_", date_str)

  write_pipeline_outputs(output_dir, base_name, results,
    manifest_meta = list(
      script    = "06-delta.R",
      section   = "delta_decomposition",
      cohort    = cohort_id,
      outcome   = outcome,
      window    = window,
      strata    = stratum_label,
      covar_set = covar_set_name %||% "grid",
      exposure  = "pm_all_year + delta_window",
      n         = n_total,
      notes     = "Model A: pm_all_year only; Model B: pm_all_year + delta_window"
    ))

  message(sprintf("Wrote %s (window=%s, strata=%s, n=%d, cases=%d)",
                  base_name, window, stratum_label, n_total, n_pos))
  invisible(results)
}

# --- CLI ---------------------------------------------------------------------

main <- function() {
  a <- parse_pipeline_args()
  if (is.null(a$config_path) || !nzchar(a$config_path)) {
    message("Usage: Rscript 06-delta.R <config_path> ",
            "window=<name> [outcome=egfr] [key=value ...]")
    quit(save = "no", status = 1L)
  }
  run_delta_analysis(
    config_path     = a$config_path,
    outcome         = a$outcome,
    window          = a$window,
    covar_set_name  = a$covar_set,
    subset_criteria = a$subset_criteria
  )
}

if (!interactive()) main()
