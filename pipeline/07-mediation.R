#!/usr/bin/env Rscript
# =============================================================================
# Section: EUR vs EAS mediation analysis
#
# Treatment T : ancestry recoded as 1 = EAS, 0 = EUR (cohort filtered to these
#               two groups). Other ancestries are dropped.
# Mediator  M : PM2.5 (continuous) or PM2.5 > 9 (binary). Selectable.
# Outcome   Y : EGFR (probit GLM, matches legacy 060-*mediation.r).
# Covariates  : schema's baseline_tmb_ses minus ancestry (and minus any
#               subset variable such as smoking when stratified).
#
# We replicate Imai/Keele/Tingley 2010 "quasi-Bayesian" Monte-Carlo mediation
# (i.e. what mediation::mediate() does by default) in base R:
#   1. Fit mediator model (lm for PM25, glm/probit for PM25_cat9) and outcome
#      probit GLM on the real data.
#   2. Draw K coefficient vectors from N(hat{theta}, Vcov(hat{theta})) for
#      each model.
#   3. For each draw, compute E[Y | T=t, M = E[M | T=t', X_i]] averaged over
#      patients i, for every (t,t') in {0,1}^2.
#   4. ACME_t = mean(Y(t, M(1)) - Y(t, M(0)))
#      ADE_t  = mean(Y(1, M(t)) - Y(0, M(t)))
#      TE     = mean(Y(1, M(1)) - Y(0, M(0)))
#      Proportion mediated = ACME / TE.
#   5. 95% CI = [2.5, 97.5]% quantiles across draws; p = 2*min(P(eff<=0), P(eff>=0)).
#
# Also includes a "smoking-as-mediator" variant (M = smoking, glm/logit) mirrored
# from the legacy script.
#
# Usage:
#   Rscript 07-mediation.R <config.yml> \
#     [window=all_years] [mediator=pm25|pm25_cat9|smoking] \
#     [sims=1000] [seed=42] [smoking=TRUE|FALSE] \
#     [<subset_key>=<value> ...]
#
# Output: 07-mediation_<window>_<mediator>_<strata>_<date>.{rds,tsv}.
# =============================================================================

suppressWarnings(suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(tibble)
  library(MASS)     # mvrnorm for coefficient draws
}))

# --- Source shared helpers ---------------------------------------------------
.pipe_dir <- local({
  f <- grep("^--file=", commandArgs(), value = TRUE)
  if (length(f)) dirname(normalizePath(sub("^--file=", "", f[1L])))
  else Sys.getenv("RSCRIPT_PIPELINE_DIR", unset = getwd())
})
source(file.path(.pipe_dir, "R", "cli.R"), local = globalenv())
source_pipeline_deps(.pipe_dir)

# -----------------------------------------------------------------------------
# Core mediation engine (quasi-Bayesian MC; base R)
# -----------------------------------------------------------------------------

# Predict on the mean scale:
#   family = gaussian(identity) -> X %*% beta
#   family = binomial(probit)   -> pnorm(X %*% beta)
#   family = binomial(logit)    -> plogis(X %*% beta)
predict_mean <- function(X, beta, family) {
  eta <- as.numeric(X %*% beta)
  if (identical(family$family, "gaussian")) return(eta)
  if (identical(family$family, "binomial")) {
    if (identical(family$link, "probit")) return(pnorm(eta))
    if (identical(family$link, "logit"))  return(plogis(eta))
  }
  stop("Unsupported family/link: ", family$family, "/", family$link)
}

# Build a model matrix row-set for a fixed value of `treat` (scalar) by
# substituting treat into the data and re-generating the model frame.
mm_with_treat <- function(fit, data, treat_var, treat_value) {
  data_sub <- data
  data_sub[[treat_var]] <- treat_value
  stats::model.matrix(stats::delete.response(stats::terms(fit)), data = data_sub)
}

# Main mediation simulator. Returns a tibble of effects with CIs.
#
#   data         : complete-case data (all model vars present, no NAs)
#   treat_var    : name of the 0/1 treatment column (integer)
#   mediator_var : name of the mediator column
#   outcome_var  : name of the outcome column (0/1)
#   mediator_fit : fitted lm or glm on data
#   outcome_fit  : fitted glm on data (probit family)
#   sims         : number of Monte-Carlo draws
#   seed         : RNG seed
simulate_mediation <- function(data, treat_var, mediator_var, outcome_var,
                               mediator_fit, outcome_fit,
                               sims = 1000, seed = 42) {
  set.seed(seed)
  n <- nrow(data)

  # Sanity: both models must be fit on the same rows.
  stopifnot(nobs(mediator_fit) == n, nobs(outcome_fit) == n)

  # Draw K coefficient vectors from N(hat{theta}, Vcov(hat{theta})).
  # Uses analytic vcov (what mediate() does by default).
  beta_m_hat <- stats::coef(mediator_fit)
  V_m        <- stats::vcov(mediator_fit)
  beta_y_hat <- stats::coef(outcome_fit)
  V_y        <- stats::vcov(outcome_fit)

  draws_m <- MASS::mvrnorm(sims, mu = beta_m_hat, Sigma = V_m)
  draws_y <- MASS::mvrnorm(sims, mu = beta_y_hat, Sigma = V_y)

  fam_m <- stats::family(mediator_fit)
  fam_y <- stats::family(outcome_fit)

  # Pre-build design matrices for mediator under T=0 and T=1.
  X_m_t0 <- mm_with_treat(mediator_fit, data, treat_var, 0L)
  X_m_t1 <- mm_with_treat(mediator_fit, data, treat_var, 1L)

  # Pre-build outcome model matrices under T=0 and T=1 (mediator column will
  # be overwritten before predict).
  X_y_t0_template <- mm_with_treat(outcome_fit, data, treat_var, 0L)
  X_y_t1_template <- mm_with_treat(outcome_fit, data, treat_var, 1L)
  med_col <- which(colnames(X_y_t0_template) == mediator_var)
  if (length(med_col) != 1L)
    stop("Mediator column '", mediator_var,
         "' not found in outcome model matrix.")

  ACME_0 <- ACME_1 <- ADE_0 <- ADE_1 <- TE <- numeric(sims)

  for (k in seq_len(sims)) {
    bm <- draws_m[k, ]
    by <- draws_y[k, ]

    # E[M | T=t, X_i] under draw k.
    M0 <- predict_mean(X_m_t0, bm, fam_m)
    M1 <- predict_mean(X_m_t1, bm, fam_m)

    # Insert counterfactual mediator values into outcome design matrices.
    X_y_00 <- X_y_t0_template; X_y_00[, med_col] <- M0
    X_y_10 <- X_y_t1_template; X_y_10[, med_col] <- M0
    X_y_11 <- X_y_t1_template; X_y_11[, med_col] <- M1
    X_y_01 <- X_y_t0_template; X_y_01[, med_col] <- M1

    Y00 <- predict_mean(X_y_00, by, fam_y)
    Y10 <- predict_mean(X_y_10, by, fam_y)
    Y11 <- predict_mean(X_y_11, by, fam_y)
    Y01 <- predict_mean(X_y_01, by, fam_y)

    ACME_0[k] <- mean(Y01 - Y00)
    ACME_1[k] <- mean(Y11 - Y10)
    ADE_0[k]  <- mean(Y10 - Y00)
    ADE_1[k]  <- mean(Y11 - Y01)
    TE[k]     <- mean(Y11 - Y00)
  }

  # Averaged (over t) effects, matching mediate()'s ACME/ADE outputs.
  ACME <- (ACME_0 + ACME_1) / 2
  ADE  <- (ADE_0  + ADE_1)  / 2
  PROP <- ACME / TE
  # Trim absurd proportions that arise when TE ~ 0.
  PROP[is.infinite(PROP)] <- NA_real_

  pctl <- function(x) stats::quantile(x, c(0.025, 0.5, 0.975),
                                      na.rm = TRUE, names = FALSE)
  pval <- function(x) {
    x <- x[!is.na(x)]
    if (length(x) == 0L) return(NA_real_)
    p <- 2 * min(mean(x <= 0), mean(x >= 0))
    min(p, 1)
  }

  mk_row <- function(name, draws) {
    q <- pctl(draws)
    tibble(
      effect   = name,
      estimate = mean(draws, na.rm = TRUE),
      ci_lower = q[1L],
      median   = q[2L],
      ci_upper = q[3L],
      pval     = pval(draws)
    )
  }

  bind_rows(
    mk_row("ACME (control, T=0)", ACME_0),
    mk_row("ACME (treated, T=1)", ACME_1),
    mk_row("ACME (average)",      ACME),
    mk_row("ADE (control, T=0)",  ADE_0),
    mk_row("ADE (treated, T=1)",  ADE_1),
    mk_row("ADE (average)",       ADE),
    mk_row("Total Effect",        TE),
    mk_row("Prop. Mediated",      PROP)
  )
}

# -----------------------------------------------------------------------------
# Driver
# -----------------------------------------------------------------------------

# Legacy mediation covariate set (Section: 060-*mediation.r). This mirrors
# baseline_tmb_ses from the schema but always drops:
#   * ancestry  — it is the treatment, cannot be both treat and covariate.
#   * race      — collinear with ancestry; not used in legacy.
#   * pc1..pc5  — principal components encode ancestry, so including them as
#                 covariates partials out the very effect we are trying to
#                 decompose (makes EAS vs EUR direct effect ~ 0).
mediation_covar_set <- function(cohort_cfg, schema, exclude_vars = character()) {
  pcs <- schema$covariate_sets$pc %||% character()
  exclude_vars <- unique(c(exclude_vars, "ancestry", "race", pcs))
  sets <- build_covar_sets(cohort_cfg, schema,
                           exclude_vars = exclude_vars,
                           secondary_mut_var = "")
  pick <- sets$baseline_tmb_ses %||% sets$baseline_tmb %||% sets$baseline
  pick
}

# Decide which mediator variable to use and its family. Adds the variable to
# the data frame if it is a derived (pm25_cat9) column.
prepare_mediator <- function(data, mediator) {
  if (mediator == "pm25") {
    return(list(data = data, var = "pm25", family = gaussian()))
  }
  if (mediator == "pm25_cat9") {
    # pm25_cat9 is centered at 0 (-0.5/+0.5 in the pipeline). For a binomial
    # mediator we want 0/1; rebuild it directly.
    data[["pm25_cat9_bin"]] <- as.integer(data[["pm25"]] > 9)
    return(list(data = data, var = "pm25_cat9_bin",
                family = binomial(link = "probit")))
  }
  if (mediator == "smoking") {
    data[["smoking_bin"]] <- as.integer(as.logical(data[["smoking"]]))
    return(list(data = data, var = "smoking_bin",
                family = binomial(link = "logit")))
  }
  stop("Unknown mediator: ", mediator,
       " (expected one of pm25, pm25_cat9, smoking)")
}

run_mediation <- function(config_path,
                          window = "all_years",
                          mediator = "pm25",
                          sims = 1000L,
                          seed = 42L,
                          subset_criteria = list(),
                          harmonized_path = NULL,
                          output_dir_override = NULL) {
  cfg        <- load_cohort_config(config_path)
  cohort_cfg <- get_cohort_cfg(cfg)
  schema     <- cfg$covariate_schema
  output_dir <- output_dir_override %||% cohort_cfg$paths$output
  cohort_id  <- cohort_cfg$id %||% "cohort"
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  # Load harmonized data. If a harmonized_path is supplied, read from that
  # explicit file — lets the caller point the script at a read-only dataset
  # (e.g. manuscript/*/output/harmonized.rds) without touching the config.
  if (!is.null(harmonized_path) && nzchar(harmonized_path)) {
    data <- readRDS(harmonized_path)
    data <- add_pm25_derived(data)
  } else {
    data <- load_harmonized(cohort_cfg)
  }
  data <- set_active_window(data, window)

  # Restrict to EUR / EAS only. Ancestry is the treatment.
  if (!"ancestry" %in% names(data))
    stop("`ancestry` column not found in harmonized data; cannot run EUR/EAS mediation.")
  data <- data[data[["ancestry"]] %in% c("EUR", "EAS"), , drop = FALSE]
  data[["treat_eas"]] <- as.integer(data[["ancestry"]] == "EAS")

  subset_vars <- names(subset_criteria)
  data <- apply_subset_criteria(data, subset_criteria)

  # When smoking is the mediator, it must be removed from the adjustment set.
  extra_exclude <- if (mediator == "smoking") "smoking" else character()

  # Covariates (ancestry always dropped; subset vars dropped; mediator dropped).
  covars <- mediation_covar_set(cohort_cfg, schema,
                                exclude_vars = c(subset_vars, extra_exclude))
  covars <- intersect(covars, names(data))

  # Prepare mediator column + family.
  mprep <- prepare_mediator(data, mediator)
  data  <- mprep$data
  m_var <- mprep$var
  m_fam <- mprep$family

  outcome_var <- "egfr"
  treat_var   <- "treat_eas"
  all_vars <- unique(c(outcome_var, treat_var, m_var, covars))
  all_vars <- intersect(all_vars, names(data))
  data <- data[complete.cases(data[, all_vars, drop = FALSE]), , drop = FALSE]

  # Drop constant covariates (cause GLM contrast errors in small strata).
  keep <- vapply(covars, function(v)
    length(unique(stats::na.omit(data[[v]]))) > 1L, logical(1L))
  covars <- covars[keep]

  n_total <- nrow(data)
  n_eas   <- sum(data[[treat_var]] == 1L)
  n_eur   <- sum(data[[treat_var]] == 0L)
  if (n_eas < 10L || n_eur < 10L) {
    warning(sprintf(
      "Too few patients after filtering (EUR=%d, EAS=%d); skipping mediation.",
      n_eur, n_eas))
    return(invisible(NULL))
  }

  # Fit models.
  rhs_m <- paste(c(treat_var, covars), collapse = " + ")
  rhs_y <- paste(c(m_var, treat_var, covars), collapse = " + ")
  fm_m <- stats::as.formula(paste(m_var, "~", rhs_m))
  fm_y <- stats::as.formula(paste(outcome_var, "~", rhs_y))

  med_fit <- if (identical(m_fam$family, "gaussian")) {
    stats::lm(fm_m, data = data)
  } else {
    stats::glm(fm_m, data = data, family = m_fam)
  }
  out_fit <- stats::glm(fm_y, data = data, family = binomial(link = "probit"))

  # Coefficient-level summaries (treatment effect on mediator; mediator effect
  # on outcome; direct effect of treatment on outcome controlling for mediator).
  coef_tbl <- function(fit, param, label) {
    sm <- summary(fit)$coefficients
    if (!param %in% rownames(sm)) return(NULL)
    est <- sm[param, 1L]; se <- sm[param, 2L]
    pv <- sm[param, ncol(sm)]
    tibble(effect = label, estimate = est,
           ci_lower = est - 1.96 * se, median = NA_real_,
           ci_upper = est + 1.96 * se, pval = pv)
  }
  coefs <- dplyr::bind_rows(
    coef_tbl(med_fit, treat_var, sprintf("alpha_T  [%s ~ treat]", m_var)),
    coef_tbl(out_fit, m_var,     sprintf("beta_M   [egfr ~ %s]",   m_var)),
    coef_tbl(out_fit, treat_var, "gamma_T [egfr ~ treat | M]")
  )

  # Monte-Carlo mediation effects.
  eff <- simulate_mediation(
    data         = data,
    treat_var    = treat_var,
    mediator_var = m_var,
    outcome_var  = outcome_var,
    mediator_fit = med_fit,
    outcome_fit  = out_fit,
    sims         = sims,
    seed         = seed
  )

  results <- dplyr::bind_rows(eff, coefs) %>%
    mutate(
      cohort   = cohort_id,
      window   = window,
      outcome  = outcome_var,
      mediator = m_var,
      treat    = "ancestry (EAS vs EUR)",
      strata   = strata_description(subset_criteria),
      covar_set = "baseline_tmb_ses (legacy 060-mediation, ancestry/race excluded)",
      sims     = sims,
      n        = n_total,
      n_eur    = n_eur,
      n_eas    = n_eas,
      formula_mediator = paste(deparse(fm_m), collapse = " "),
      formula_outcome  = paste(deparse(fm_y), collapse = " ")
    ) %>%
    dplyr::relocate(cohort, window, outcome, mediator, treat, strata, effect,
                    estimate, ci_lower, ci_upper, pval, median,
                    covar_set, sims, n, n_eur, n_eas,
                    formula_mediator, formula_outcome)

  strata_fname <- strata_label_for_file(subset_criteria)
  date_str     <- format(Sys.Date(), "%Y%m%d")
  base_name    <- paste0("07-mediation_", window, "_", mediator, "_",
                         strata_fname, "_", date_str)

  write_pipeline_outputs(output_dir, base_name, results,
    manifest_meta = list(
      script   = "07-mediation.R",
      section  = "mediation",
      cohort   = cohort_id,
      outcome  = outcome_var,
      window   = window,
      strata   = strata_description(subset_criteria),
      covar_set = "baseline_tmb_ses (ancestry/race excluded)",
      exposure  = m_var,
      n        = n_total,
      notes    = sprintf("sims=%d; treat=EAS vs EUR", sims)
    ))

  message(sprintf(
    "Mediation done: %s (window=%s, mediator=%s, strata=%s, n=%d, EUR=%d, EAS=%d)",
    base_name, window, mediator,
    strata_description(subset_criteria), n_total, n_eur, n_eas))

  invisible(results)
}

# -----------------------------------------------------------------------------
# CLI
# -----------------------------------------------------------------------------

main <- function() {
  a <- parse_pipeline_args(reserved = c("mediator", "sims", "seed",
                                        "harmonized", "output_dir"))
  if (is.null(a$config_path) || !nzchar(a$config_path)) {
    message("Usage: Rscript 07-mediation.R <config_path> ",
            "[mediator=pm25|pm25_cat9|smoking] [window=all_years] ",
            "[harmonized=<path>] [output_dir=<path>] [key=value ...]")
    quit(save = "no", status = 1L)
  }
  mediator <- a$raw$mediator %||% "pm25"
  sims     <- as.integer(a$raw$sims %||% 1000L)
  seed     <- as.integer(a$raw$seed %||% 42L)
  run_mediation(
    config_path         = a$config_path,
    window              = a$window,
    mediator            = mediator,
    sims                = sims,
    seed                = seed,
    subset_criteria     = a$subset_criteria,
    harmonized_path     = a$raw$harmonized,
    output_dir_override = a$raw$output_dir
  )
}

if (!interactive()) main()
