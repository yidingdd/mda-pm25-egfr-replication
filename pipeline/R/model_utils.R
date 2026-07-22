# Shared model fitting and analysis utilities for PM2.5-EGFR pipeline.
# Sourced by: 02-primary_association.R, 03-subtype.R, 05-components.R

suppressPackageStartupMessages({
  library(dplyr)
  library(purrr)
  library(tibble)
  library(rlang)
})

`%||%` <- function(x, y) if (is.null(x)) y else x

# --- Model fitting --------------------------------------------------------

# Strip a fitted glm object to a small aggregate-only summary suitable for
# writing into the per-cohort RDS. Removes every patient-level slot
# (residuals, fitted.values, linear.predictors, weights, qr matrix, model
# frame, y vector, data ref, term env). What remains: coefficient table,
# formula, family, deviance/AIC, dfs, nobs, converged. ~5 KB per model —
# safe to ship across institutions.
#
# Critical: the formula returned by stats::formula(fit) retains its
# .Environment attribute, which captures the calling scope of glm() —
# typically including a reference to the patient-level `data` argument.
# Serialization (saveRDS) walks that env and pulls the entire dataset
# into the file. We replace .Environment with emptyenv() to break the
# capture and store only the formula expression.
strip_glm_to_summary <- function(fit) {
  s <- tryCatch(summary(fit), error = function(e) NULL)
  fmla <- stats::formula(fit)
  attr(fmla, ".Environment") <- emptyenv()

  coefs <- if (!is.null(s)) s$coefficients else NULL
  # Derived per-coefficient OR + 95% Wald CI on the OR scale (only meaningful
  # for logistic/Poisson; for identity-link models OR = exp(beta) is just the
  # log-link analog and may not be the user's intended scale).
  or_ci <- NULL
  if (!is.null(coefs) && all(c("Estimate", "Std. Error") %in% colnames(coefs))) {
    est <- coefs[, "Estimate"]; se <- coefs[, "Std. Error"]
    or_ci <- cbind(
      OR          = exp(est),
      OR_CI_lower = exp(est - stats::qnorm(0.975) * se),
      OR_CI_upper = exp(est + stats::qnorm(0.975) * se)
    )
    rownames(or_ci) <- rownames(coefs)
  }

  list(
    class            = class(fit),
    coefficients     = coefs,                      # Estimate / SE / z / p
    coefficients_or  = or_ci,                      # OR / CI_lower / CI_upper (Wald 95%)
    formula          = fmla,
    formula_text     = paste(deparse(fmla), collapse = " "),
    family_name      = fit$family$family %||% NA_character_,
    family_link      = fit$family$link   %||% NA_character_,
    deviance         = fit$deviance,
    null_deviance    = fit$null.deviance,
    df_residual      = fit$df.residual,
    df_null          = fit$df.null,
    aic              = fit$aic,
    nobs             = tryCatch(stats::nobs(fit), error = function(e) NA_integer_),
    converged        = isTRUE(fit$converged),
    iter             = fit$iter
  )
}

summary_logistic_effect <- function(model, param, digits = 4L) {
  sm <- summary(model)
  n  <- stats::nobs(model)
  # If the requested parameter isn't in the coefficient table, the
  # exposure was rank-deficient in this subset (e.g. constant
  # pm25_cat9 because every patient's ZIP has all-years mean PM2.5 > 9
  # — the case for any Houston-only stratification given the Yaguang
  # exposure panel). Return an NA row instead of stopping, so the GLM
  # grid completes and the meta side can detect the missing cell.
  if (!param %in% rownames(sm$coefficients)) {
    return(tibble(
      param = param, n = n,
      beta = NA_real_, OR = NA_real_,
      se = NA_real_, pval = NA_real_,
      OR_CI_lower = NA_real_, OR_CI_upper = NA_real_
    ))
  }
  beta <- sm$coefficients[param, "Estimate"]
  se   <- sm$coefficients[param, "Std. Error"]
  pval <- sm$coefficients[param, "Pr(>|z|)"]
  ci   <- tryCatch(
    suppressMessages(stats::confint.default(model, level = 0.95)[param, ]),
    error = function(e) c(NA_real_, NA_real_)
  )
  tibble(
    param = param, n = n,
    beta = round(beta, digits), OR = round(exp(beta), digits),
    se = round(se, digits), pval = round(pval, digits),
    OR_CI_lower = round(exp(ci[1L]), digits),
    OR_CI_upper = round(exp(ci[2L]), digits)
  )
}

fit_logistic <- function(data, outcome, exposure, covars = character(),
                         family = stats::binomial(),
                         label_exposure = NULL, label_covar_set = NULL,
                         label_stratum = NULL, cohort_id = NULL) {
  # Drop covariates that are constant in this subset (only 1 unique non-NA value),
  # as they cause GLM to fail with "contrasts can be applied only to factors with 2+ levels".
  if (length(covars) > 0L) {
    keep <- vapply(covars, function(v) {
      if (!v %in% names(data)) return(FALSE)
      length(unique(stats::na.omit(data[[v]]))) > 1L
    }, logical(1L))
    covars <- covars[keep]
  }
  rhs <- c(exposure, covars)
  formula_txt <- paste(outcome, "~", paste(rhs, collapse = " + "))
  fit <- stats::glm(stats::as.formula(formula_txt), data = data, family = family)
  eff <- summary_logistic_effect(fit, param = exposure)
  eff %>%
    mutate(
      cohort   = cohort_id %||% NA_character_,
      outcome  = outcome,
      exposure = label_exposure %||% exposure,
      covar_set = label_covar_set %||% paste(covars, collapse = "+"),
      stratum  = label_stratum %||% "all",
      formula  = formula_txt,
      # Aggregate-only fit summary (no patient-level data); kept in RDS,
      # dropped from the standardized TSV by write_pipeline_outputs.
      fit_summary = list(strip_glm_to_summary(fit))
    ) %>%
    relocate(cohort, outcome, exposure, covar_set, stratum, everything())
}

run_glm_grid <- function(data, outcome, exposure_defs, covar_sets,
                         strata = NULL, cohort_id = NULL) {
  strata <- strata %||% list(list(label = "all", filter = NULL))
  empty_row <- function(exp_label, covar_id, s_label) {
    tibble(
      cohort = cohort_id, outcome = outcome, exposure = exp_label,
      covar_set = covar_id, stratum = s_label,
      param = NA_character_, n = 0L, beta = NA_real_, OR = NA_real_,
      se = NA_real_, pval = NA_real_, OR_CI_lower = NA_real_,
      OR_CI_upper = NA_real_, formula = NA_character_
    )
  }
  map_dfr(exposure_defs, function(exp_def) {
    exp_var   <- exp_def$var
    exp_label <- exp_def$label %||% exp_def$name
    map_dfr(names(covar_sets), function(covar_id) {
      covars <- covar_sets[[covar_id]]
      map_dfr(strata, function(s) {
        df_s <- data
        if (!is.null(s$filter))
          df_s <- filter(df_s, !!parse_expr(s$filter))
        if (nrow(df_s) == 0L) return(empty_row(exp_label, covar_id, s$label))
        fit_logistic(df_s, outcome, exp_var, covars,
                     label_exposure = exp_label, label_covar_set = covar_id,
                     label_stratum = s$label, cohort_id = cohort_id)
      })
    })
  })
}

# --- Data helpers ----------------------------------------------------------

add_pm25_derived <- function(data) {
  data %>% mutate(
    pm25_cat9     = (.data$pm25 > 9) - 0.5,
    pm25_quartile = (.data$pm25 >= stats::quantile(.data$pm25, 0.75, na.rm = TRUE)) - 0.5,
    pm25_median   = (.data$pm25 > stats::median(.data$pm25, na.rm = TRUE)) - 0.5
  )
}

# Derive binary/quartile/median indicators for a *windowed* PM2.5 column.
# Called after set_active_window() swaps a windowed column into `pm25`.
# The bare call (no args) stays back-compatible.
add_pm25_window_derived <- function(data, var = "pm25") {
  if (!var %in% names(data)) return(data)
  x <- data[[var]]
  data[[paste0(var, "_cat9")]]     <- (x > 9) - 0.5
  data[[paste0(var, "_quartile")]] <- (x >= stats::quantile(x, 0.75, na.rm = TRUE)) - 0.5
  data[[paste0(var, "_median")]]   <- (x >  stats::median(x,        na.rm = TRUE)) - 0.5
  data
}

load_harmonized <- function(cohort_cfg) {
  harm_path <- file.path(cohort_cfg$paths$output, "harmonized.rds")
  readRDS(harm_path) %>% add_pm25_derived()
}

# Default list of PM2.5 speciation components whose canonical column names
# (`oc`, `br`, `ec`, ...) should be swapped to their windowed counterparts
# when set_active_window() is called with a non-all_years window.  This
# matches the components listed in every cohort's YAML under
# cohort.components.all and is used as a fallback when the caller does not
# pass an explicit `components=` vector.
DEFAULT_COMPONENT_VARS <- c("br", "ca", "cu", "ec", "fe", "k", "nh4",
                            "ni", "no3", "oc", "pb", "si", "so4", "v", "z")

# Make the chosen window's exposure the "active" exposure for analysis.
# At non-"all_years" windows this:
#   1. copies pm25__<window> into pm25 (shadowing the all-years column) and
#      regenerates pm25_cat9 / pm25_quartile / pm25_median from it;
#   2. for every component <c> in `components` whose windowed column
#      <c>__<window> exists in data, copies it into the bare <c> column so
#      downstream code (05-components.R) reads windowed values without any
#      change to its variable names;
#   3. drops rows censored at this window for pm25 (component-only
#      censoring is left as NA — components are aggregated within each
#      regression's complete.cases pass).
# At "all_years" this is a no-op — the bare columns already hold all-years
# means.
#
# Returns the data and metadata attributes so downstream scripts can report
# which window they're operating on.
set_active_window <- function(data, window_name = "all_years",
                              variable = "pm25",
                              components = DEFAULT_COMPONENT_VARS) {
  if (identical(window_name, "all_years")) {
    attr(data, "active_window") <- "all_years"
    attr(data, "active_variable") <- variable
    return(add_pm25_derived(data))
  }
  src <- paste0(variable, "__", window_name)
  if (!src %in% names(data))
    stop("Windowed column '", src, "' not found in harmonized data. ",
         "Did you run harmonize with exposure_windows including '",
         window_name, "' for variable '", variable, "'?")
  data[[variable]] <- data[[src]]
  # Drop rows censored for this window so downstream complete-cases work.
  data <- data[!is.na(data[[variable]]), , drop = FALSE]
  data <- add_pm25_derived(data)

  # Swap component columns: <c>__<window> -> <c> for every available comp.
  # Strict: if the bare component column exists but its windowed counterpart
  # is missing, error out. Silent fall-through to all-years components is the
  # bug that motivated this code path; we refuse to repeat it.
  swapped <- character()
  for (comp in components) {
    src_c <- paste0(comp, "__", window_name)
    if (comp %in% names(data) && !src_c %in% names(data)) {
      stop("set_active_window(window='", window_name, "'): bare component ",
           "column '", comp, "' is in harmonized data but its windowed ",
           "counterpart '", src_c, "' is not. The harmonized RDS appears to ",
           "have been built before windowed-component support was added — ",
           "re-run pipeline/00-harmonize.R to attach windowed components.")
    }
    if (src_c %in% names(data) && comp %in% names(data)) {
      data[[comp]] <- data[[src_c]]
      swapped <- c(swapped, comp)
    }
  }
  attr(data, "active_components") <- swapped
  if (length(components) > 0L && length(swapped) == 0L) {
    stop("set_active_window(window='", window_name,
         "'): caller requested ", length(components), " components but ",
         "none could be swapped — the harmonized data has neither the bare ",
         "component columns nor their windowed counterparts. Check that ",
         "cohort.components.all is correctly populated and that ",
         "pipeline/00-harmonize.R was re-run for this window.")
  }
  attr(data, "active_window")   <- window_name
  attr(data, "active_variable") <- variable
  data
}

default_exposure_defs <- function() {
  list(
    list(name = "pm25_cat9",     var = "pm25_cat9",     label = "PM2.5 > 9 \u00b5g/m\u00b3"),
    list(name = "pm25",          var = "pm25",          label = "PM2.5 (continuous)"),
    list(name = "pm25_quartile", var = "pm25_quartile", label = "PM2.5 quartile"),
    list(name = "pm25_median",   var = "pm25_median",   label = "PM2.5 median")
  )
}

# --- Cohort geography -----------------------------------------------------

# Count patients per 5-digit ZIP.  Produces a data frame with columns
#   zip (character, 5 digits), n (integer), cohort (character)
# matching the format of analysis/ucsf/v2/cohort_zip_counts.csv so the same
# plotting scripts work across cohorts (see scripts/plot_cohort_map.R).
# ZIP values that cannot be coerced to 5 digits are collapsed into "000NA".
zip_count_summary <- function(data, cohort_id,
                              zip_col = "zip",
                              patient_id_col = NULL) {
  if (!zip_col %in% names(data))
    stop("zip_count_summary(): column '", zip_col, "' not in data.")
  # Dedupe on patient ID when provided so we count unique patients per ZIP.
  if (!is.null(patient_id_col) && patient_id_col %in% names(data)) {
    data <- data[!duplicated(data[[patient_id_col]]), , drop = FALSE]
  }
  z <- suppressWarnings(as.integer(data[[zip_col]]))
  zip_fmt <- ifelse(is.na(z), "000NA", sprintf("%05d", z))
  # Stratified per-ZIP counts (added 2026-07 for geographic referral/selection
  # maps): total, EGFR+, never-smoker, and their intersection. Emitted whenever
  # the source columns exist; NA when a cohort lacks them (e.g. summary-only).
  has_egfr <- "egfr" %in% names(data)
  has_smk  <- "smoking" %in% names(data)
  df <- data.frame(
    zip       = zip_fmt,
    egfr_pos  = if (has_egfr) as.integer(data[["egfr"]] == 1)       else NA_integer_,
    never_pos = if (has_smk)  as.integer(data[["smoking"]] == FALSE) else NA_integer_,
    stringsAsFactors = FALSE)
  out <- df |>
    dplyr::group_by(.data$zip) |>
    dplyr::summarise(
      n            = dplyr::n(),
      n_egfr       = sum(.data$egfr_pos, na.rm = TRUE),
      n_never      = sum(.data$never_pos, na.rm = TRUE),
      n_egfr_never = sum(.data$egfr_pos == 1 & .data$never_pos == 1, na.rm = TRUE),
      .groups = "drop") |>
    dplyr::mutate(cohort = as.character(cohort_id)) |>
    dplyr::arrange(.data$zip)
  if (!has_egfr) out$n_egfr <- NA_integer_
  if (!has_smk)  out$n_never <- NA_integer_
  if (!has_egfr || !has_smk) out$n_egfr_never <- NA_integer_
  as.data.frame(out)
}

# --- Subsetting and labels ------------------------------------------------

apply_subset_criteria <- function(data, criteria) {
  if (length(criteria) == 0L) return(data)
  for (var in names(criteria)) {
    if (!var %in% names(data)) stop("Subset variable '", var, "' not in data.")
    val <- criteria[[var]]
    if (is.logical(data[[var]])) {
      val_lgl <- switch(toupper(val), "TRUE" = TRUE, "FALSE" = FALSE,
                        stop("Subset value for '", var, "' must be TRUE/FALSE."))
      data <- filter(data, .data[[var]] == val_lgl)
    } else {
      data <- filter(data, .data[[var]] == val)
    }
  }
  data
}

strata_label_for_file <- function(criteria) {
  if (length(criteria) == 0L) return("all")
  paste(names(criteria), as.character(criteria), sep = "_", collapse = "_")
}

strata_description <- function(criteria) {
  if (length(criteria) == 0L) return("all")
  paste(names(criteria), "=", as.character(criteria), sep = "", collapse = "; ")
}

test_label <- function(exposure_label, covar_set_id, secondary_mut_var) {
  suffix <- c(
    unadjusted           = "",
    baseline             = " + COVAR_BASELINE",
    baseline_tmb         = " + COVAR_BASELINE + TMB",
    baseline_tmb_ses     = " + COVAR_BASELINE + TMB + SES",
    baseline_tmb_ses_sec = paste0(" + COVAR_BASELINE + TMB + SES + ", secondary_mut_var),
    baseline_tmb_sec     = paste0(" + COVAR_BASELINE + TMB + ", secondary_mut_var),
    baseline_sec         = paste0(" + COVAR_BASELINE + ", secondary_mut_var)
  )
  idx <- match(covar_set_id, names(suffix))
  out <- paste0(exposure_label, ifelse(is.na(idx), "", suffix[idx]))
  out[is.na(idx)] <- paste(exposure_label[is.na(idx)], "+", covar_set_id[is.na(idx)])
  out
}

# --- Plot format helper -----------------------------------------------------

# Returns the plot file extension based on the global PLOT_FORMAT variable.
# Defaults to "jpg" per project-wide replication standard (high-res raster,
# easily embedded in manuscripts; change to pdf for vector output if needed).
get_plot_ext <- function() {
  fmt <- get0("PLOT_FORMAT", envir = globalenv(), ifnotfound = "jpg")
  match.arg(tolower(fmt), c("png", "jpg", "pdf"))
}

# Default ggsave dpi for the pipeline (high-res JPG).
get_plot_dpi <- function() {
  as.integer(get0("PLOT_DPI", envir = globalenv(), ifnotfound = 600L))
}

# Save a ggplot (or gtable) with pipeline defaults: JPG + high DPI unless
# overridden. Width/height in inches.
save_pipeline_plot <- function(path, plot, width = 8, height = 6, dpi = NULL) {
  if (is.null(dpi)) dpi <- get_plot_dpi()
  # ggsave auto-detects device from extension; don't pass device= explicitly
  # because "jpg" isn't a valid device name (ggsave wants "jpeg").
  ggplot2::ggsave(path, plot = plot, width = width, height = height, dpi = dpi)
}

# Parse plot_format from command-line args and set it globally.
set_plot_format <- function(args) {
  for (a in args) {
    if (grepl("^plot_format=", a, ignore.case = TRUE)) {
      fmt <- sub("^plot_format=", "", a, ignore.case = TRUE)
      assign("PLOT_FORMAT", tolower(fmt), envir = globalenv())
      return(invisible(fmt))
    }
  }
  invisible("png")
}

standard_output_cols <- function() {
  c("strata", "test", "cohort", "window", "outcome", "exposure", "covar_set",
    "n", "n_cases", "n_controls", "beta", "OR", "se", "pval", "qval",
    "OR_CI_lower", "OR_CI_upper", "formula")
}

# Write an analysis-results table as both .rds and .tsv with a manifest row.
# Keeps all three artifacts consistent in one place so no script forgets one.
#
#   output_dir    — absolute path (usually cohort_cfg$paths$output)
#   base_name     — filename stem (without extension)
#   results       — tibble / data.frame (will be filtered to standard cols
#                   where present, extras preserved in RDS only)
#   manifest_meta — named list passed to append_manifest(); expected keys:
#                   section, script, cohort, outcome, window, strata,
#                   covar_set, exposure, n, notes
write_pipeline_outputs <- function(output_dir, base_name, results,
                                   manifest_meta = list()) {
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  rds_path <- file.path(output_dir, paste0(base_name, ".rds"))
  tsv_path <- file.path(output_dir, paste0(base_name, ".tsv"))
  saveRDS(results, rds_path)
  # TSV cannot represent list-columns (e.g. fit_summary); drop them. The
  # full RDS keeps them for audit. Then narrow to standard columns first
  # with extras after.
  list_cols <- vapply(results, is.list, logical(1L))
  results_flat <- if (any(list_cols)) results[, !list_cols, drop = FALSE] else results
  out_cols <- intersect(standard_output_cols(), names(results_flat))
  tsv_df <- if (length(out_cols) > 0L) results_flat[, c(out_cols,
                 setdiff(names(results_flat), out_cols))] else results_flat
  readr::write_tsv(tsv_df, tsv_path)
  manifest_meta$run_date    <- manifest_meta$run_date    %||% format(Sys.Date(), "%Y-%m-%d")
  manifest_meta$output_file <- basename(rds_path)
  append_manifest(output_dir, manifest_meta)
  invisible(list(rds = rds_path, tsv = tsv_path))
}

# Pick the fullest available covariate set, or a user-specified one.
pick_covar_set <- function(covar_sets, requested = NULL) {
  if (!is.null(requested) && requested %in% names(covar_sets))
    return(requested)
  pref <- c("baseline_tmb_ses", "baseline_tmb", "baseline")
  pick <- intersect(pref, names(covar_sets))
  if (length(pick) > 0) pick[1] else names(covar_sets)[1]
}
