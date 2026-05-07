#!/usr/bin/env Rscript
# Section 2: Primary EGFR/KRAS ~ PM2.5 association (logistic GLM grid)
#
# Usage:
#   Rscript 02-primary_association.R <config_path> \
#     [outcome=egfr|kras] [window=all_years|yt_5_10|...] \
#     [covar_set=baseline_tmb_ses] [plot_format=jpg|pdf] \
#     [<subset_key>=<value> ...]
#
# Any unknown key=value pairs are treated as data-subset criteria, e.g.
# `ancestry=EUR smoking=FALSE all_clear=TRUE`.

suppressWarnings(suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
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

run_primary_association <- function(config_path,
                                    outcome = "egfr",
                                    window  = "all_years",
                                    covar_set_name = NULL,
                                    subset_criteria = list()) {
  cfg        <- load_cohort_config(config_path)
  cohort_cfg <- get_cohort_cfg(cfg)
  schema     <- cfg$covariate_schema
  output_dir <- cohort_cfg$paths$output
  cohort_id  <- cohort_cfg$id %||% "cohort"
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  data <- load_harmonized(cohort_cfg)
  data <- set_active_window(data, window)
  subset_vars <- names(subset_criteria)
  data <- apply_subset_criteria(data, subset_criteria)

  secondary_mut <- if (outcome == "egfr") "kras" else "egfr"
  covar_sets <- build_covar_sets(cohort_cfg, schema,
                                 exclude_vars = subset_vars,
                                 secondary_mut_var = secondary_mut)
  covar_sets <- lapply(covar_sets, function(v) intersect(v, names(data)))

  exposure_defs <- default_exposure_defs()
  all_vars <- unique(c(outcome, "pm25", "pm25_cat9", unlist(covar_sets)))
  all_vars <- intersect(all_vars[nzchar(all_vars)], names(data))
  data <- data %>% filter(complete.cases(pick(all_of(all_vars))))

  results <- run_glm_grid(
    data = data, outcome = outcome,
    exposure_defs = exposure_defs, covar_sets = covar_sets,
    cohort_id = cohort_id
  ) %>%
    mutate(
      window = window,
      test = test_label(.data$exposure, .data$covar_set, secondary_mut),
      strata = strata_description(subset_criteria)
    )

  strata_fname <- strata_label_for_file(subset_criteria)
  date_str     <- format(Sys.Date(), "%Y%m%d")
  base_name    <- paste0("02-", outcome, "_glm_", window, "_",
                         strata_fname, "_", date_str)

  write_pipeline_outputs(output_dir, base_name, results,
    manifest_meta = list(
      script   = "02-primary_association.R",
      section  = "primary_association",
      cohort   = cohort_id,
      outcome  = outcome,
      window   = window,
      strata   = strata_description(subset_criteria),
      covar_set = covar_set_name %||% "grid",
      exposure  = "pm25 + pm25_cat9 (grid)",
      n        = nrow(data),
      notes    = ""
    ))

  message(sprintf("Wrote %s (window=%s, strata=%s, n=%d)",
                  base_name, window, strata_description(subset_criteria), nrow(data)))
  invisible(results)
}

# --- CLI ---------------------------------------------------------------------

main <- function() {
  a <- parse_pipeline_args()
  if (is.null(a$config_path) || !nzchar(a$config_path)) {
    message("Usage: Rscript 02-primary_association.R <config_path> ",
            "[outcome=egfr] [window=all_years] [key=value ...]")
    quit(save = "no", status = 1L)
  }
  run_primary_association(
    config_path     = a$config_path,
    outcome         = a$outcome,
    window          = a$window,
    covar_set_name  = a$covar_set,
    subset_criteria = a$subset_criteria
  )
}

if (!interactive()) main()
