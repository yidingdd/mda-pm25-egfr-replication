#!/usr/bin/env Rscript
# Section 3: EGFR mutation subtype analysis
#
# Iterates over EGFR subtypes (primary EGFR + L858R/del19/ins20/other) x
# smoking strata (all / never / ever) and produces a structured results table
# plus a subtype x smoking OR heatmap.
#
# For subtype rows, controls are EGFR-negative patients (egfr == 0);
# other EGFR subtypes are excluded from the analysis set for that row.
#
# Usage:
#   Rscript 03-subtype.R <config_path> \
#     [window=all_years] [exposure=pm25_cat9|pm25] \
#     [covar_set=baseline_tmb_ses] [plot_format=jpg|pdf] \
#     [key=value ...]

suppressWarnings(suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(ggplot2)
}))

# --- Source shared helpers ---------------------------------------------------
.pipe_dir <- local({
  f <- grep("^--file=", commandArgs(), value = TRUE)
  if (length(f)) dirname(normalizePath(sub("^--file=", "", f[1L])))
  else Sys.getenv("RSCRIPT_PIPELINE_DIR", unset = getwd())
})
source(file.path(.pipe_dir, "R", "cli.R"), local = globalenv())
source_pipeline_deps(.pipe_dir)

# --- Subtype labels & plot ---------------------------------------------------

exposure_display_label <- function(var_name) {
  labels <- c(
    pm25_cat9     = "PM2.5 > 9 \u00b5g/m\u00b3",
    pm25          = "PM2.5 (continuous)",
    pm25_quartile = "PM2.5 top quartile",
    pm25_median   = "PM2.5 above median"
  )
  labels[[var_name]] %||% var_name
}

SUBTYPE_LABELS <- c(
  egfr = "EGFR", egfr_canonical = "canonical", egfr_atypical = "atypical",
  egfr_canonical_atypical = "canon+atyp", egfr_l858r = "L858R",
  egfr_del19 = "del19", egfr_ins20 = "ins20",
  egfr_other_excl_atypical = "other (excl atyp)"
)

plot_subtype_heatmap <- function(results, title = "") {
  df <- results %>%
    mutate(
      log_OR = log(.data$OR),
      OR_label = ifelse(!is.na(.data$OR), sprintf("%.2f", .data$OR), ""),
      pval_fdr = stats::p.adjust(.data$pval, method = "fdr"),
      sig = case_when(
        .data$pval_fdr < 0.05 ~ "**",
        .data$pval     < 0.05 ~ "*",
        TRUE ~ ""
      ),
      cell_label = paste0(.data$OR_label, .data$sig, "\n(", .data$n_cases, ")")
    )

  present <- intersect(names(SUBTYPE_LABELS), unique(df$outcome))
  df$outcome <- factor(df$outcome, levels = rev(present),
                       labels = rev(SUBTYPE_LABELS[present]))

  gc <- df %>%
    group_by(.data$group) %>%
    summarize(nc = max(.data$n_controls, na.rm = TRUE), .groups = "drop") %>%
    mutate(gl = paste0(.data$group, "\n(", .data$nc, ")"))
  lbl_map <- setNames(gc$gl, gc$group)
  group_ord <- intersect(c("All", "Never smoker", "Smoker"), unique(df$group))
  df$group <- factor(df$group, levels = group_ord,
                     labels = lbl_map[group_ord])

  ggplot(df, aes(x = .data$group, y = .data$outcome, fill = .data$log_OR)) +
    geom_tile(color = "white") +
    geom_text(aes(label = .data$cell_label), size = 5, color = "black") +
    scale_fill_gradient2(
      low = "#2166AC", mid = "white", high = "#E08214",
      midpoint = 0, na.value = "white", name = "log(OR)"
    ) +
    theme_minimal(base_size = 16) +
    labs(x = NULL, y = NULL, title = title,
         caption = "* p < 0.05, ** FDR-adjusted p < 0.05") +
    scale_x_discrete(position = "top") +
    theme(legend.position = "none",
          plot.caption = element_text(size = 12, hjust = 0),
          plot.title = element_text(hjust = 0.5))
}

# --- Main --------------------------------------------------------------------

run_egfr_subtype <- function(config_path,
                             window = "all_years",
                             subset_criteria = list(),
                             exposure_var = "pm25_cat9",
                             covar_set_name = NULL,
                             min_cases = 10L) {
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

  # Canonical EGFR subtype: carriers of any recurrent activating alteration
  # (L858R, exon-19 deletion, or exon-20 insertion). Analysed as an additional
  # subtype row alongside the individual subtypes. Controls remain EGFR-negative
  # (egfr == 0); EGFR-positive patients whose only alteration is "other" (or whose
  # subtype is undetermined) are excluded from this row, exactly as for the
  # individual-subtype rows. Derived with %in% 1 so NA subtype flags never count
  # as canonical and the column carries no NA (does not alter the complete-case N).
  if (all(c("egfr_l858r", "egfr_del19", "egfr_ins20") %in% names(data))) {
    data$egfr_canonical <- as.integer(
      data$egfr_l858r %in% 1 | data$egfr_del19 %in% 1 | data$egfr_ins20 %in% 1
    )
  }

  # --- Atypical EGFR sensitivity subtypes ------------------------------------
  # egfr_atypical is precomputed in the augmented harmonized (NA -> 0). Derive
  # the canonical-or-atypical union and an "other excluding atypical" category.
  if (!"egfr_atypical" %in% names(data)) data$egfr_atypical <- 0L
  data$egfr_atypical <- as.integer(data$egfr_atypical %in% 1)
  data$egfr_canonical_atypical <- as.integer(
    data$egfr_canonical == 1 | data$egfr_atypical %in% 1
  )
  data$egfr_other_excl_atypical <- as.integer(
    data$egfr_other %in% 1 & !(data$egfr_atypical %in% 1)
  )

  covar_sets <- build_covar_sets(cohort_cfg, schema,
                                 exclude_vars = subset_vars,
                                 secondary_mut_var = "kras")
  covar_sets <- lapply(covar_sets, function(v) intersect(v, names(data)))
  covar_set_name <- pick_covar_set(covar_sets, covar_set_name)
  covars <- covar_sets[[covar_set_name]]
  message("window=", window, "  covar_set=", covar_set_name, "  exposure=", exposure_var)

  subtypes <- c("egfr", "egfr_canonical", "egfr_atypical", "egfr_canonical_atypical",
                "egfr_l858r", "egfr_del19", "egfr_ins20", "egfr_other_excl_atypical")
  subtypes <- intersect(subtypes, names(data))

  if ("smoking" %in% names(subset_criteria)) {
    smoking_groups <- list(list(label = "All", filter = NULL))
  } else {
    smoking_groups <- list(
      list(label = "All",          filter = NULL),
      list(label = "Never smoker", filter = "!smoking"),
      list(label = "Smoker",       filter = "smoking")
    )
  }

  cc_vars <- unique(c(exposure_var, covars, subtypes, "egfr", "smoking"))
  cc_vars <- intersect(cc_vars[nzchar(cc_vars)], names(data))
  data <- data %>% filter(complete.cases(pick(all_of(cc_vars))))
  message("Complete-case sample: n = ", nrow(data))

  results <- list()
  for (sg in smoking_groups) {
    df_g <- data
    if (!is.null(sg$filter))
      df_g <- filter(df_g, !!rlang::parse_expr(sg$filter))
    n_controls_group <- sum(df_g[["egfr"]] == 0, na.rm = TRUE)
    covars_use <- if (!is.null(sg$filter)) setdiff(covars, "smoking") else covars

    for (sub_var in subtypes) {
      if (sub_var == "egfr") {
        df_sub <- df_g
      } else {
        df_sub <- df_g %>% filter(.data[["egfr"]] == 0 | .data[[sub_var]] == 1)
      }
      n_cases <- sum(df_sub[[sub_var]] == 1, na.rm = TRUE)

      if (n_cases < min_cases) {
        results[[length(results) + 1L]] <- tibble(
          cohort = cohort_id, outcome = sub_var, group = sg$label,
          window = window, exposure = exposure_var,
          covar_set = covar_set_name,
          n = nrow(df_sub), n_cases = n_cases, n_controls = n_controls_group,
          param = exposure_var,
          beta = NA_real_, OR = NA_real_, se = NA_real_,
          pval = NA_real_, OR_CI_lower = NA_real_, OR_CI_upper = NA_real_,
          formula = NA_character_
        )
        next
      }

      r <- fit_logistic(
        data = df_sub, outcome = sub_var, exposure = exposure_var,
        covars = covars_use,
        label_exposure = exposure_display_label(exposure_var),
        label_covar_set = covar_set_name,
        label_stratum = sg$label,
        cohort_id = cohort_id
      )
      r$group <- sg$label
      r$window <- window
      r$n_cases <- n_cases
      r$n_controls <- n_controls_group
      results[[length(results) + 1L]] <- r
    }
  }

  results_df <- bind_rows(results)
  results_df$strata <- strata_description(subset_criteria)

  strata_fname <- strata_label_for_file(subset_criteria)
  date_str     <- format(Sys.Date(), "%Y%m%d")
  base_name    <- paste0("03-subtype_", exposure_var, "_", covar_set_name,
                         "_", window, "_", strata_fname, "_", date_str)

  write_pipeline_outputs(output_dir, base_name, results_df,
    manifest_meta = list(
      script = "03-subtype.R", section = "egfr_subtype",
      cohort = cohort_id, outcome = "egfr_subtype", window = window,
      strata = strata_description(subset_criteria),
      covar_set = covar_set_name, exposure = exposure_var,
      n = nrow(data), notes = ""
    ))

  heatmap_title <- sprintf("EGFR subtype: %s [%s]",
                           exposure_display_label(exposure_var), window)
  p <- plot_subtype_heatmap(results_df, title = heatmap_title)
  plot_file <- file.path(output_dir, paste0(base_name, ".", get_plot_ext()))
  save_pipeline_plot(plot_file, p, width = 8, height = 6)

  message(sprintf("Wrote %s (.tsv, .rds, .%s)", base_name, get_plot_ext()))
  invisible(results_df)
}

# --- CLI ---------------------------------------------------------------------

main <- function() {
  a <- parse_pipeline_args(reserved = "exposure")
  if (is.null(a$config_path) || !nzchar(a$config_path)) {
    message("Usage: Rscript 03-subtype.R <config_path> ",
            "[window=all_years] [exposure=pm25_cat9] [covar_set=baseline_tmb_ses]")
    quit(save = "no", status = 1L)
  }
  run_egfr_subtype(
    config_path     = a$config_path,
    window          = a$window,
    subset_criteria = a$subset_criteria,
    exposure_var    = a$exposure %||% "pm25_cat9",
    covar_set_name  = a$covar_set
  )
}

if (!interactive()) main()
