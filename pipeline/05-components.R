#!/usr/bin/env Rscript
# Section 4: PM2.5 component fine-mapping and marginal association
#
# Runs three complementary analyses on PM2.5 speciation components:
#   1. Marginal logistic regression for each component (scaled, with covariates)
#   2. SuSiE fine-mapping with covariate residualization (requires susieR)
#   3. Stepwise model selection (AIC/BIC) for component subset
# Also saves the component correlation matrix.
#
# Usage:
#   Rscript 05-components.R <config_path> outcome=egfr [ancestry=EUR] [smoking=TRUE|FALSE] \
#     [components=all|major] [include_pm25=TRUE|FALSE] [covar_set=baseline_tmb_ses]

suppressWarnings(suppressPackageStartupMessages({
  library(MASS)
  library(dplyr)
  library(readr)
  library(ggplot2)
  library(corrplot)
  library(cowplot)
  library(grid)
  library(gridGraphics)
  library(patchwork)
}))

# --- Source shared helpers ---------------------------------------------------
.pipe_dir <- local({
  f <- grep("^--file=", commandArgs(), value = TRUE)
  if (length(f)) dirname(normalizePath(sub("^--file=", "", f[1L])))
  else Sys.getenv("RSCRIPT_PIPELINE_DIR", unset = getwd())
})
source(file.path(.pipe_dir, "R", "cli.R"), local = globalenv())
source_pipeline_deps(.pipe_dir)

# OLS residualization: remove linear effect of Z from X and y.
# Scales non-intercept columns of Z to unit variance before solving
# to avoid numerical singularity from extreme scale differences
# (e.g. avg_med_income ~100k vs avg_pct_poverty ~0.1).
remove_covariate_effects <- function(X, Z, y) {
  if (any(Z[, 1] != 1)) Z <- cbind(1, Z)
  sds <- apply(Z[, -1, drop = FALSE], 2, sd)
  sds[sds == 0] <- 1
  Z[, -1] <- scale(Z[, -1, drop = FALSE], center = FALSE, scale = sds)
  A <- crossprod(Z)
  SZy <- as.vector(solve(A, c(y %*% Z)))
  SZX <- as.matrix(solve(A, t(Z) %*% X))
  y <- y - c(Z %*% SZy)
  X <- X - Z %*% SZX
  list(X = X, y = y)
}

get_component_vars <- function(cohort_cfg, group = "all", include_pm25 = FALSE) {
  comp_cfg <- cohort_cfg$components
  if (is.null(comp_cfg))
    stop("Config must contain cohort.components with 'all' and/or 'major' groups.")
  vars <- comp_cfg[[group]]
  if (is.null(vars))
    stop("Component group '", group, "' not found in config.")
  if (include_pm25) vars <- unique(c("pm25", vars))
  vars
}

plot_component_results <- function(marginal, susie_result, data,
                                   comp_vars, output_path) {
  param_labels <- c(
    pm25 = expression(PM[2.5]),
    br = expression(Br), ca = expression(Ca), cu = expression(Cu),
    ec = expression(EC), fe = expression(Fe), k = expression(K),
    nh4 = expression(NH[4]^"+"), ni = expression(Ni),
    no3 = expression(NO[3]^"-"), oc = expression(OC),
    pb = expression(Pb), si = expression(Si),
    so4 = expression(SO[4]^"2-"), v = expression(V), z = expression(Zn)
  )
  corrplot_labels <- c(
    pm25 = "PM2.5",
    br = "Br", ca = "Ca", cu = "Cu", ec = "EC", fe = "Fe", k = "K",
    nh4 = "NH4+", ni = "Ni", no3 = "NO3-",
    oc = "OC", pb = "Pb", si = "Si", so4 = "SO42-",
    v = "V", z = "Zn"
  )
  theme_clean <- function(base_size = 16) {
    theme(
      text = element_text(size = base_size),
      axis.title = element_text(size = base_size + 2),
      plot.background = element_blank(),
      panel.background = element_blank(),
      panel.grid = element_blank(),
      legend.background = element_blank(),
      legend.key = element_blank(),
      axis.line = element_line(),
      axis.ticks = element_line(),
      axis.text = element_text(size = base_size),
      axis.text.x = element_text(angle = 45, hjust = 1)
    )
  }

  # Order components by descending PIP. PM2.5 (if present in marginal but not
  # in susie) is pinned at the leftmost position as a reference row.
  pip_df <- susie_result$pip %>%
    dplyr::arrange(dplyr::desc(.data$pip)) %>%
    dplyr::mutate(component = factor(.data$component, levels = .data$component))
  susie_order <- as.character(pip_df$component)
  has_pm25_marginal <- "pm25" %in% marginal$exposure &&
                       !"pm25" %in% susie_order
  forest_order <- if (has_pm25_marginal) c("pm25", susie_order) else susie_order

  cs_vars <- character()
  if (length(susie_result$credible_sets) > 0) {
    cs_idx <- unlist(susie_result$credible_sets)
    cs_vars <- susie_result$component_names[cs_idx]
  }


  # Panel 1: Marginal OR forest plot. PM2.5 reference row rendered in the same
  # orange (#E08214) used by credible-set highlights in panel 2 for visual
  # cross-panel consistency; the 15 speciation components stay blue (#2166AC).
  # Y-axis auto-scales to the data (with OR=1 always visible) and uses 0.2
  # breaks so PM2.5's wider CI is not truncated.
  or_df <- marginal %>%
    dplyr::mutate(
      param = factor(.data$exposure, levels = forest_order),
      is_pm25 = .data$exposure == "pm25"
    )
  y_min_auto <- min(0.6, min(or_df$OR_CI_lower, na.rm = TRUE) - 0.05)
  y_max_auto <- max(1.4, max(or_df$OR_CI_upper, na.rm = TRUE) + 0.05)
  y_breaks   <- seq(floor(y_min_auto * 5) / 5,
                    ceiling(y_max_auto * 5) / 5, by = 0.2)
  label_y    <- y_min_auto + 0.02
  p1 <- ggplot(or_df, aes(x = param, y = OR)) +
    geom_point(aes(color = is_pm25), size = 2, show.legend = FALSE) +
    geom_errorbar(aes(ymin = OR_CI_lower, ymax = OR_CI_upper,
                      color = is_pm25),
                  width = 0, linewidth = 0.6, show.legend = FALSE) +
    geom_hline(yintercept = 1, linetype = "dashed", color = "grey",
               linewidth = 1) +
    geom_text(aes(label = significant), y = label_y,
              vjust = 0, color = "black", fontface = "bold", size = 7) +
    scale_color_manual(values = c("FALSE" = "#2166AC", "TRUE" = "#E08214")) +
    scale_y_continuous(limits = c(y_min_auto, y_max_auto),
                       breaks = y_breaks) +
    scale_x_discrete(labels = param_labels) +
    labs(y = "EGFR mutation OR\nper one SD increase", x = "") +
    theme_clean()

  # Panel 2: SuSiE PIP plot. X-axis is shared with Panel 1 via forest_order so
  # the two panels align column-for-column; PM2.5 (if present in the forest)
  # renders as a blank position below since it is not part of the SuSiE family.
  pip_df_aligned <- pip_df %>%
    dplyr::mutate(component = factor(as.character(.data$component),
                                     levels = forest_order))
  p2 <- ggplot(pip_df_aligned, aes(x = component, y = pip)) +
    geom_point(size = 2, color = "#2166AC")
  if (length(cs_vars) > 0) {
    p2 <- p2 +
      geom_point(data = pip_df_aligned[
                   as.character(pip_df_aligned$component) %in% cs_vars, ],
                 aes(x = component, y = pip),
                 size = 4, shape = 21, stroke = 1.5,
                 color = "#E08214", fill = NA)
  }
  # Suppress the PM2.5 x-axis tick label on panel 2 since it is intentionally
  # blank (PM2.5 excluded from SuSiE) — keeps the column alignment with panel 1
  # without repeating the "PM2.5" label where no data appears.
  p2_labels <- param_labels
  p2_labels[["pm25"]] <- ""
  # PIP y-axis ceiling rounded up to next 0.1 above the maximum PIP, so the
  # axis adapts to each stratum (e.g., max 0.22 -> 0.3; max 0.34 -> 0.4).
  pip_ymax   <- ceiling(max(pip_df_aligned$pip, na.rm = TRUE) * 10) / 10
  pip_breaks <- seq(0, pip_ymax, by = 0.1)
  p2 <- p2 +
    scale_y_continuous(limits = c(0, pip_ymax), breaks = pip_breaks) +
    scale_x_discrete(limits = forest_order, labels = p2_labels, drop = FALSE) +
    labs(x = expression(PM[2.5] ~ "components"),
         y = "Posterior inclusion\nprobability") +
    theme_clean()

  # Panel 3: Correlation matrix (always include pm25 for context)
  corr_vars <- if ("pm25" %in% names(data) && !"pm25" %in% forest_order)
    c("pm25", forest_order) else forest_order
  corr_vars <- intersect(corr_vars, names(data))
  cor_mat <- stats::cor(data[, corr_vars, drop = FALSE],
                        use = "pairwise.complete.obs")
  corr_labs <- vapply(corr_vars, function(v)
    if (v %in% names(corrplot_labels)) corrplot_labels[[v]] else toupper(v),
    character(1))
  colnames(cor_mat) <- rownames(cor_mat) <- corr_labs

  # Panel 3: Correlation matrix (legacy corrplot style).
  p3_grob <- grid::grid.grabExpr({
    gridGraphics::grid.echo(function() {
      par(mar = c(0, 0, 0, 0))
      corrplot::corrplot(cor_mat,
        method = "color",
        col = colorRampPalette(c("#2166AC", "white", "#E08214"))(200),
        type = "lower", order = "original",
        tl.col = "black", tl.srt = 45,
        addCoef.col = "black",
        tl.cex = 1, cl.cex = 0.9, cl.ratio = 0.1,
        number.cex = 0.9)
    })
  })
  p3_plot <- cowplot::ggdraw() + cowplot::draw_grob(p3_grob)

  # Assemble: (p1 / p2) | p3
  left_col <- p1 / p2 + plot_spacer() +
    plot_layout(ncol = 1, heights = c(1, 1, 0))
  final_plot <- left_col | p3_plot

  save_pipeline_plot(output_path, plot = final_plot, width = 15, height = 7)
  message("Saved component plot: ", output_path)
  invisible(final_plot)
}

run_component_analysis <- function(config_path,
                                   outcome = "egfr",
                                   window = "all_years",
                                   subset_criteria = list(),
                                   component_group = "all",
                                   include_pm25 = FALSE,
                                   covar_set_name = NULL,
                                   susie_L = 2L) {
  # SuSiE is a hard dependency for this script — fine-mapping is the
  # reason the component analysis exists. Fail fast if missing rather than
  # silently dropping the SuSiE block (same principle as the strict-mode
  # windowed-component checks in 00-harmonize.R / set_active_window).
  if (!requireNamespace("susieR", quietly = TRUE)) {
    stop("Package 'susieR' is required by 05-components.R but not installed. ",
         "Install with `install.packages('susieR')` or rebuild the conda env ",
         "from scripts/environment-r.yml (which lists r-susieR).")
  }
  cfg <- load_cohort_config(config_path)
  cohort_cfg <- get_cohort_cfg(cfg)
  schema <- cfg$covariate_schema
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

  covar_set_name <- pick_covar_set(covar_sets, covar_set_name)
  covar_names <- covar_sets[[covar_set_name]]
  message("Using covariate set: ", covar_set_name,
          " (", length(covar_names), " covariates)")

  comp_vars <- get_component_vars(cohort_cfg, component_group, include_pm25)
  comp_vars <- intersect(comp_vars, names(data))
  if (length(comp_vars) == 0) stop("No component variables found in harmonized data.")

  # SuSiE fine-mapping and stepwise selection operate on the 15 speciation
  # components only. PM2.5 total mass (if included) appears in the marginal
  # forest and in the correlation matrix as a reference but is excluded from
  # fine-mapping — otherwise SuSiE trivially assigns posterior mass to PM2.5
  # as a linear combination of its components, which answers a different
  # question than "which speciation component ranks highest?"
  susie_vars <- setdiff(comp_vars, "pm25")

  all_vars <- unique(c(outcome, covar_names, comp_vars))
  all_vars <- intersect(all_vars[nzchar(all_vars)], names(data))
  data <- data %>% filter(complete.cases(pick(all_of(all_vars))))

  # Drop constant covariates in this subset (e.g. SAMPLE_CLASS all-Tumor in primary strata)
  if (length(covar_names) > 0L) {
    const_vars <- covar_names[vapply(covar_names, function(v) {
      length(unique(stats::na.omit(data[[v]]))) <= 1L
    }, logical(1L))]
    if (length(const_vars) > 0L)
      message("Dropping constant covariates in this stratum: ", paste(const_vars, collapse = ", "))
    covar_names <- setdiff(covar_names, const_vars)
  }

  message("Analysis sample: n = ", nrow(data),
          ", components: ", paste(comp_vars, collapse = ", "))

  # --- 1. Marginal logistic regression (each component scaled) ---
  scaled_data <- data %>% mutate(across(all_of(comp_vars), ~ as.numeric(scale(.x))))

  marginal_results <- purrr::map_dfr(comp_vars, function(comp) {
    fit_logistic(
      data = scaled_data,
      outcome = outcome,
      exposure = comp,
      covars = covar_names,
      label_exposure = comp,
      label_covar_set = covar_set_name,
      cohort_id = cohort_cfg$id %||% "cohort"
    )
  }) %>%
    mutate(
      strata = strata_description(subset_criteria),
      window = window,
      component_group = component_group
    )

  # FDR control restricted to the 15 speciation components (same family as
  # SuSiE/stepwise). PM2.5 is a reference row, excluded from the primary
  # inferential family; its BH q is set to NA and its significance stars
  # follow raw p only.
  is_spec <- marginal_results$exposure %in% susie_vars
  m_fam <- length(susie_vars)
  marginal_results$qval <- NA_real_
  marginal_results$qval[is_spec] <- stats::p.adjust(
    marginal_results$pval[is_spec], method = "BH")
  # Significance stars apply only to the 15 speciation components; PM2.5 is
  # outside the primary inferential family and its row is intentionally
  # unlabelled in panel (a).
  marginal_results$significant <- dplyr::case_when(
    is_spec & marginal_results$pval < 0.05 / m_fam ~ "***",
    is_spec & marginal_results$qval < 0.05         ~ "**",
    is_spec & marginal_results$pval < 0.05          ~ "*",
    TRUE                                            ~ ""
  )

  # --- 2. Component correlation matrix ---
  cor_matrix <- stats::cor(
    data %>% select(all_of(comp_vars)),
    use = "pairwise.complete.obs"
  )

  # --- 3. SuSiE fine-mapping (on the 15 speciation components; PM2.5 excluded) ---
  # susieR availability is enforced at the top of run_component_analysis().
  message("Running SuSiE fine-mapping (L = ", susie_L, ") on ",
          length(susie_vars), " speciation components ...")
  X <- scaled_data %>% select(all_of(susie_vars)) %>% as.matrix()
  y <- data[[outcome]]

  Z_df <- data %>% select(all_of(covar_names))
  cat_vars <- names(Z_df)[vapply(Z_df,
    function(x) is.factor(x) || is.character(x) || is.logical(x), logical(1))]
  if (length(cat_vars) > 0)
    Z_df <- Z_df %>% mutate(across(all_of(cat_vars), as.factor))
  Z <- model.matrix(~ ., data = Z_df)

  residualized <- remove_covariate_effects(X, Z, y)
  fitted <- susieR::susie(residualized$X, residualized$y, L = susie_L)
  pip <- susieR::susie_get_pip(fitted)
  names(pip) <- susie_vars
  cs <- tryCatch(susieR::susie_get_cs(fitted),
                 error = function(e) list(cs = list()))
  # Strip per-patient slots from the SuSiE object before saving (Xr and
  # fitted are length-n vectors over patients; the rest of the object is
  # aggregate over the L credible sets × p components).
  fitted$Xr     <- NULL
  fitted$fitted <- NULL
  susie_result <- list(
    fitted = fitted,
    pip = tibble::tibble(component = susie_vars, pip = pip) %>% arrange(desc(.data$pip)),
    credible_sets = cs$cs,
    component_names = susie_vars
  )
  message("SuSiE PIPs: ",
          paste(susie_result$pip$component, "=",
                round(susie_result$pip$pip, 3), collapse = ", "))

  # --- 4. Stepwise model selection (AIC/BIC) on the 15 speciation components
  #        only; PM2.5 excluded for the same reason as SuSiE (below).
  form_base <- stats::as.formula(
    paste(outcome, "~", paste(covar_names, collapse = " + "))
  )
  form_full <- stats::as.formula(
    paste(outcome, "~", paste(c(covar_names, susie_vars), collapse = " + "))
  )
  base_model <- stats::glm(form_base, data = scaled_data, family = stats::binomial())

  step_aic <- MASS::stepAIC(base_model,
    scope = list(lower = form_base, upper = form_full),
    direction = "both", trace = FALSE)
  sel_aic <- setdiff(attr(stats::terms(step_aic), "term.labels"), covar_names)

  step_bic <- MASS::stepAIC(base_model,
    scope = list(lower = form_base, upper = form_full),
    direction = "both", k = log(nrow(scaled_data)), trace = FALSE)
  sel_bic <- setdiff(attr(stats::terms(step_bic), "term.labels"), covar_names)

  stepwise_result <- list(
    aic_selected = sel_aic,
    bic_selected = sel_bic,
    # Aggregate-only summaries (coefficients, family, deviance, AIC, dfs,
    # nobs); patient-level slots stripped before saving.
    aic_model = strip_glm_to_summary(step_aic),
    bic_model = strip_glm_to_summary(step_bic)
  )
  message("Stepwise AIC selected: ",
          if (length(sel_aic) > 0) paste(sel_aic, collapse = ", ") else "(none)")
  message("Stepwise BIC selected: ",
          if (length(sel_bic) > 0) paste(sel_bic, collapse = ", ") else "(none)")

  # --- Output naming ---
  # Filename includes the component_group (all / major / trace / ...) when it
  # is not the default "all", so major-only and trace-only runs do not
  # overwrite the full-15 outputs at the same cohort × window × stratum × date.
  strata_fname <- strata_label_for_file(subset_criteria)
  date_str <- format(Sys.Date(), "%Y%m%d")
  group_suffix <- if (!identical(component_group, "all"))
    paste0("_", component_group) else ""
  base_name <- paste0("05-component_", covar_set_name, "_", window, "_",
                      strata_fname, group_suffix, "_", date_str)
  output_base <- file.path(output_dir, base_name)

  # --- Plot three-panel figure (JPG by default; PDF only if plot_format=pdf)
  plot_component_results(
    marginal = marginal_results,
    susie_result = susie_result,
    data = data,
    comp_vars = comp_vars,
    output_path = paste0(output_base, "_plot.", get_plot_ext())
  )

  # --- Write outputs (standardized: marginal TSV + full RDS + manifest row)
  readr::write_tsv(marginal_results, paste0(output_base, "_marginal.tsv"))
  saveRDS(list(
    marginal       = marginal_results,
    correlation    = cor_matrix,
    susie          = susie_result,
    stepwise       = stepwise_result,
    component_vars = comp_vars,
    covar_set      = covar_set_name,
    window         = window,
    strata         = subset_criteria,
    n              = nrow(data)
  ), paste0(output_base, ".rds"))
  append_manifest(output_dir, list(
    script = "05-components.R", section = "component_analysis",
    cohort = cohort_id, outcome = outcome, window = window,
    strata = strata_description(subset_criteria),
    covar_set = covar_set_name, exposure = paste(comp_vars, collapse = ","),
    n = nrow(data), output_file = paste0(base_name, ".rds"),
    notes = paste0("susie_L=", susie_L)
  ))

  message("Wrote ", base_name, " outputs (n = ", nrow(data), ")")
  invisible(marginal_results)
}

main <- function() {
  a <- parse_pipeline_args(reserved = c("components", "include_pm25"))
  if (is.null(a$config_path) || !nzchar(a$config_path)) {
    message("Usage: Rscript 05-components.R <config_path> outcome=egfr ",
            "[window=all_years] [components=all|major] [include_pm25=TRUE|FALSE] ",
            "[covar_set=baseline_tmb_ses] [key=value ...]")
    quit(save = "no", status = 1L)
  }
  component_group <- a$raw$components %||% "all"
  include_pm25    <- identical(toupper(a$raw$include_pm25 %||% "FALSE"), "TRUE")

  run_component_analysis(
    config_path     = a$config_path,
    outcome         = a$outcome,
    window          = a$window,
    subset_criteria = a$subset_criteria,
    component_group = component_group,
    include_pm25    = include_pm25,
    covar_set_name  = a$covar_set
  )
}

if (!interactive()) main()
