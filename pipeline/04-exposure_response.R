#!/usr/bin/env Rscript
# Section 2 (continued): Nonparametric exposure-response curve for PM2.5 - mutation
#
# Doubly-robust causal framework (Josey et al.):
#   Stage 1 – GPS + calibration weights (confounding adjustment for continuous exposure)
#   Stage 2 – GAM outcome model → doubly-robust pseudo-outcomes
#   Stage 3 – Kernel-smoothed exposure-response function with analytic SE
#
# Usage:
#   Rscript 04-exposure_response.R <config_path> [outcome=egfr] [ancestry=EUR] [smoking=TRUE|FALSE] [bw=2]

suppressWarnings(suppressPackageStartupMessages({
	library(dplyr)
	library(data.table)
	library(splines)
	library(gam)
	library(KernSmooth)
	library(ggplot2)
	library(glue)
}))

# ---- shared plot helpers ----------------------------------------------------
cohort_display <- function(cohort_id) toupper(gsub("_", "-", cohort_id))

# X-axis / reference / theme helpers shared across all ERF plots in this file.
erf_xref_layers <- function(pm25_q025, pm25_q975, naaqs = 9) list(
	geom_vline(xintercept = naaqs,
	           linetype = "solid",  color = "firebrick", linewidth = 0.5),
	geom_vline(xintercept = c(pm25_q025, pm25_q975),
	           linetype = "dashed", color = "grey55",    linewidth = 0.4))

erf_xscale <- function() scale_x_continuous(
	name   = expression(PM[2.5] ~ (mu * g / m^3)),
	expand = expansion(mult = c(0.01, 0.01)))

erf_theme <- function() theme_minimal(base_size = 11) +
	theme(panel.grid.minor    = element_blank(),
	      panel.grid.major.x  = element_blank(),
	      plot.title          = element_text(face = "bold", size = 12),
	      plot.title.position = "plot",
	      legend.position     = "bottom",
	      legend.title        = element_blank())

# --- Source shared helpers ---------------------------------------------------
.pipe_dir <- local({
	f <- grep("^--file=", commandArgs(), value = TRUE)
	if (length(f)) dirname(normalizePath(sub("^--file=", "", f[1L])))
	else Sys.getenv("RSCRIPT_PIPELINE_DIR", unset = getwd())
})
source(file.path(.pipe_dir, "R", "cli.R"), local = globalenv())
source_pipeline_deps(.pipe_dir)
source(file.path(.pipe_dir, "R", "gam_models.R"), local = globalenv())
source(file.path(.pipe_dir, "R", "erf_models.R"), local = globalenv())
source(file.path(.pipe_dir, "R", "calibrate.R"), local = globalenv())

# Covariates appropriate for the GPS / outcome model.
# Uses PCs (not ancestry factor) for continuous-treatment framework.
# Excludes post-treatment variables (TMB, secondary mutations) that would
# introduce collider or mediator bias.
erf_covar_vars <- function(cohort_cfg, schema, subset_criteria = list()) {
	avail <- cohort_cfg$covariate_availability
	sets  <- schema$covariate_sets

	include_set <- function(name) {
		v <- avail[[name]]
		if (is.null(v)) return(FALSE)
		if (is.logical(v)) return(v)
		TRUE
	}

	vars <- character()
	if (include_set("demographics")) {
		vars <- c(vars, setdiff(sets$demographics, c("ancestry", "race")))
	}
	if (include_set("pc"))      vars <- c(vars, sets$pc)
	if (include_set("smoking")) vars <- c(vars, sets$smoking)
	if (include_set("tumor"))   vars <- c(vars, sets$tumor)
	if (include_set("ses"))     vars <- c(vars, sets$ses)
	vars <- c(vars, as.character(cohort_cfg$technical_variables %||% character()))

	for (v in vars) {
		a <- avail[[v]]
		if (!is.null(a) && is.logical(a) && !a) vars <- setdiff(vars, v)
	}

	setdiff(unique(vars), names(subset_criteria))
}

# -----------------------------------------------------------------------------
# Main analysis function
# -----------------------------------------------------------------------------

run_exposure_response <- function(config_path,
                                  outcome = "egfr",
                                  window  = "all_years",
                                  subset_criteria = list(),
                                  n_grid = 100,
                                  bw = NULL,
                                  a.vals = NULL,
                                  plot = TRUE) {
	cfg        <- load_cohort_config(config_path)
	cohort_cfg <- get_cohort_cfg(cfg)
	schema     <- cfg$covariate_schema
	output_dir <- cohort_cfg$paths$output
	id_var     <- cohort_cfg$patient_id %||% "id"
	cohort_id  <- cohort_cfg$id %||% "cohort"
	dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
	set.seed(42)

	# ---- Load & subset -------------------------------------------------------
	data <- load_harmonized(cohort_cfg)
	data <- set_active_window(data, window)
	data <- apply_subset_criteria(data, subset_criteria)

	covar_vars <- erf_covar_vars(cohort_cfg, schema, subset_criteria)
	covar_vars <- intersect(covar_vars, names(data))
	message("Covariates: ", paste(covar_vars, collapse = ", "))

	needed <- c(id_var, outcome, "pm25", covar_vars)
	data <- data[complete.cases(data[, intersect(needed, names(data))]), ]
	stopifnot("Duplicate patient IDs" = !anyDuplicated(data[[id_var]]))
	message("N = ", nrow(data))

	# Exposure evaluation grid (full observed range)
	pm25_q025   <- quantile(data$pm25, 0.025, na.rm = TRUE)
	pm25_q975   <- quantile(data$pm25, 0.975, na.rm = TRUE)
	pm25_median <- median(data$pm25, na.rm = TRUE)
	if (is.null(a.vals)) {
		a.vals <- seq(
			min(data$pm25, na.rm = TRUE),
			max(data$pm25, na.rm = TRUE),
			length.out = n_grid
		)
	}

	# ---- Model matrix (shared by Stages 1 & 2) -------------------------------
	# Drop covariates that are constant in this subset (single unique non-NA value)
	# to avoid "contrasts can be applied only to factors with 2+ levels" in model.matrix.
	if (length(covar_vars) > 0L) {
		const <- vapply(covar_vars, function(v)
			length(unique(stats::na.omit(data[[v]]))) <= 1L, logical(1L))
		if (any(const))
			message("Dropping constant covariates: ", paste(covar_vars[const], collapse = ", "))
		covar_vars <- covar_vars[!const]
	}

	covar_df <- data[, covar_vars, drop = FALSE] %>%
		mutate(across(where(is.character), as.factor))
	mm <- model.matrix(~ ., data = covar_df)[, -1, drop = FALSE]
	colnames(mm) <- make.names(colnames(mm), unique = TRUE)

	ids <- data[[id_var]]
	y   <- data[[outcome]]
	a   <- data$pm25

	# ---- Stage 1: GPS + calibration weights ----------------------------------
	message("Stage 1: GPS + calibration weights")

	x.sc <- as.data.frame(mm) %>% mutate(across(everything(), scale))

	pimod      <- lm(a ~ ., data = data.frame(a = a, x.sc))
	pimod.vals <- fitted(pimod)
	pimod.sd   <- sigma(pimod)

	a.std <- (a - pimod.vals) / pimod.sd
	dens  <- density(a.std)
	pihat <- approx(dens$x, dens$y, xout = a.std)$y / pimod.sd

	pihat.mat <- sapply(a.vals, function(a0) {
		std <- (a0 - pimod.vals) / pimod.sd
		approx(dens$x, dens$y, xout = std)$y / pimod.sd
	})
	phat.vals <- colMeans(pihat.mat, na.rm = TRUE)
	# Drop any (a.vals, phat.vals) pairs where phat.vals is NA/NaN —
	# smooth.spline errors on NA inputs (seen in sparse windowed data).
	keep_phat <- is.finite(a.vals) & is.finite(phat.vals)
	if (sum(keep_phat) < 4) {
		warning("ERF: <4 finite (a.vals, phat.vals) pairs in window/stratum; ",
		        "skipping ERF for this cell.")
		return(invisible(NULL))
	}
	phat      <- predict(smooth.spline(a.vals[keep_phat], phat.vals[keep_phat]), x = a)$y
	phat[phat < 0] <- .Machine$double.eps

	ipw <- phat / pihat
	trunc0 <- quantile(ipw, 0.005); trunc1 <- quantile(ipw, 0.995)
	ipw <- pmin(pmax(ipw, trunc0), trunc1)

	x.mat  <- model.matrix(~ ., data = data.frame(x.sc))
	astar  <- (a - mean(a)) / var(a)
	astar2 <- ((a - mean(a))^2 / var(a) - 1)
	cal_fit <- calibrate(
		cmat   = cbind(1, x.mat * astar, astar2),
		target = c(length(a), rep(0, ncol(x.mat) + 1))
	)
	cal <- cal_fit$weights

	cal_trunc <- cal
	trunc0 <- quantile(cal, 0.005); trunc1 <- quantile(cal, 0.995)
	cal_trunc <- pmin(pmax(cal_trunc, trunc0), trunc1)

	message("  GPS R-squared = ", round(summary(pimod)$r.squared, 3),
	        "  Calibration converged: ", cal_fit$converged)

	# ---- Stage 2: GAM outcome model ------------------------------------------
	message("Stage 2: GAM outcome model")

	model_data <- gam_models(
		y = y, a = a, w = as.data.frame(mm),
		id = ids, ipw = ipw, cal = cal, cal_trunc = cal_trunc,
		a.vals = a.vals
	)

	# ---- Stage 3: Kernel-smoothed ERF ----------------------------------------
	message("Stage 3: Kernel-smoothed ERF")

	if (is.null(bw)) bw <- c(2, 2, 2)
	if (length(bw) == 1) bw <- rep(bw, 3)
	message("  Bandwidth: ", paste(round(bw, 2), collapse = ", "))

	erf <- count_erf(
		resid.lm        = model_data$resid.lm,
		resid.cal        = model_data$resid.cal,
		resid.cal_trunc  = model_data$resid.cal_trunc,
		muhat.mat        = model_data$muhat.mat,
		w.id             = model_data$id,
		a                = a,
		x.id             = ids,
		bw               = bw,
		a.vals           = a.vals,
		phat.vals        = phat.vals,
		se.fit           = TRUE
	)

	# ---- Compile & save ------------------------------------------------------
	est_data <- data.frame(
		a.vals             = a.vals,
		estimate.ipw       = erf$estimate.lm,
		se.ipw             = sqrt(erf$variance.lm),
		estimate.cal       = erf$estimate.cal,
		se.cal             = sqrt(erf$variance.cal),
		estimate.cal_trunc = erf$estimate.cal_trunc,
		se.cal_trunc       = sqrt(erf$variance.cal_trunc)
	)

	strata_tag  <- strata_label_for_file(subset_criteria)
	strata_desc <- strata_description(subset_criteria)
	date_str    <- format(Sys.Date(), "%Y%m%d")
	base_name   <- paste0("04-", outcome, "_erf_", window, "_", strata_tag, "_", date_str)
	out_path    <- file.path(output_dir, base_name)

	results <- list(
		est_data   = est_data,
		a.vals     = a.vals,
		bw         = bw,
		n          = nrow(data),
		outcome    = outcome,
		window     = window,
		strata     = strata_desc,
		covar_vars = covar_vars,
		cohort      = cohort_id,
		pm25_q025   = pm25_q025,
		pm25_q975   = pm25_q975,
		pm25_median = pm25_median
	)
	saveRDS(results, paste0(out_path, ".rds"))
	# Also emit a long-form tidy TSV of the estimate grid for replotting.
	tsv_df <- data.frame(
		cohort = cohort_id, outcome = outcome, window = window,
		strata = strata_desc, a_vals = a.vals,
		est_ipw = erf$estimate.lm,       se_ipw = sqrt(erf$variance.lm),
		est_cal = erf$estimate.cal,      se_cal = sqrt(erf$variance.cal),
		est_cal_trunc = erf$estimate.cal_trunc,
		se_cal_trunc  = sqrt(erf$variance.cal_trunc)
	)
	readr::write_tsv(tsv_df, paste0(out_path, ".tsv"))
	append_manifest(output_dir, list(
		script = "04-exposure_response.R", section = "exposure_response",
		cohort = cohort_id, outcome = outcome, window = window,
		strata = strata_desc,
		covar_set = "erf (doubly-robust)", exposure = "pm25 (continuous)",
		n = nrow(data), output_file = basename(paste0(out_path, ".rds")),
		notes = paste0("bw=", paste(round(bw, 2), collapse = ","))
	))

	if (plot) {
		p <- ggplot(est_data, aes(x = a.vals, y = estimate.cal_trunc)) +
			erf_xref_layers(pm25_q025, pm25_q975) +
			geom_ribbon(
				aes(ymin = estimate.cal_trunc - 1.96 * se.cal_trunc,
				    ymax = estimate.cal_trunc + 1.96 * se.cal_trunc),
				alpha = 0.2, color = NA
			) +
			geom_line(linewidth = 1) +
			erf_xscale() +
			coord_cartesian(ylim = c(0, 1)) +
			labs(
				title    = cohort_display(cohort_cfg$id),
				subtitle = glue("{strata_desc}, n = {nrow(data)}"),
				y        = glue("P({toupper(outcome)} = 1)")
			) +
			erf_theme()
		save_pipeline_plot(paste0(out_path, ".", get_plot_ext()), p, width = 7, height = 6)
	}

	message("Wrote ", base_name, " (strata: ", strata_desc, ", n = ", nrow(data), ")")
	invisible(results)
}

# -----------------------------------------------------------------------------
# Run all three smoking strata + combined overlay plot
# -----------------------------------------------------------------------------

run_smoking_strata <- function(config_path,
                               outcome = "egfr",
                               window  = "all_years",
                               subset_criteria = list(),
                               n_grid = 100,
                               bw = NULL) {
	cfg        <- load_cohort_config(config_path)
	cohort_cfg <- get_cohort_cfg(cfg)
	output_dir <- cohort_cfg$paths$output

	# Run "all" first to establish a common exposure grid
	res_all <- run_exposure_response(
		config_path, outcome, window, subset_criteria, n_grid, bw, plot = FALSE
	)
	common_a.vals <- res_all$a.vals

	# Run smoker / never smoker with the same grid
	res_smoker <- run_exposure_response(
		config_path, outcome, window,
		c(subset_criteria, list(smoking = "TRUE")),
		n_grid, bw, a.vals = common_a.vals, plot = FALSE
	)
	res_never <- run_exposure_response(
		config_path, outcome, window,
		c(subset_criteria, list(smoking = "FALSE")),
		n_grid, bw, a.vals = common_a.vals, plot = FALSE
	)

	# Combined overlay plot. Strata labels match Fig. 2 ("All" / "Ever smoked"
	# / "Never smoked"); factor order is All, Never smoked, Ever smoked so the
	# legend entries read left→right matching the manuscript's strata columns.
	STRATA_LEVELS <- c("All", "Never smoked", "Ever smoked")
	STRATA_COLORS <- c("All"          = "grey45",
	                   "Never smoked" = "#1c6394",
	                   "Ever smoked"  = "#faa31b")
	relabel <- function(df, lab) mutate(df, scenario = lab)
	combined <- bind_rows(
		relabel(res_all$est_data,    "All"),
		relabel(res_smoker$est_data, "Ever smoked"),
		relabel(res_never$est_data,  "Never smoked")
	) %>% mutate(scenario = factor(scenario, levels = STRATA_LEVELS))

	strata_tag  <- strata_label_for_file(subset_criteria)
	date_str    <- format(Sys.Date(), "%Y%m%d")
	base_name   <- paste0("04-", outcome, "_erf_smoking_combined_", window, "_",
	                      strata_tag, "_", date_str)
	out_path    <- file.path(output_dir, base_name)

	p <- ggplot(combined, aes(x = a.vals, y = estimate.cal_trunc)) +
		erf_xref_layers(res_all$pm25_q025, res_all$pm25_q975) +
		geom_ribbon(
			aes(ymin = estimate.cal_trunc - 1.96 * se.cal_trunc,
			    ymax = estimate.cal_trunc + 1.96 * se.cal_trunc,
			    fill = scenario),
			alpha = 0.2, color = NA
		) +
		geom_line(aes(color = scenario), linewidth = 1) +
		scale_color_manual(values = STRATA_COLORS, breaks = STRATA_LEVELS) +
		scale_fill_manual( values = STRATA_COLORS, breaks = STRATA_LEVELS) +
		erf_xscale() +
		coord_cartesian(ylim = c(0, 1)) +
		labs(
			title = cohort_display(cohort_cfg$id),
			y     = glue("P({toupper(outcome)} = 1)"),
			color = NULL, fill = NULL
		) +
		erf_theme()
	save_pipeline_plot(paste0(out_path, ".", get_plot_ext()), p, width = 7, height = 6)
	message("Wrote combined plot: ", base_name, ".", get_plot_ext())

	invisible(list(all = res_all, smoker = res_smoker, never_smoker = res_never))
}

# -----------------------------------------------------------------------------
# CLI entry point
# -----------------------------------------------------------------------------

main <- function() {
	a <- parse_pipeline_args(reserved = "bw")
	if (is.null(a$config_path) || !nzchar(a$config_path)) {
		message("Usage: Rscript 04-exposure_response.R <config_path> ",
		        "[outcome=egfr] [window=all_years] [bw=2] [key=value ...]")
		quit(save = "no", status = 1L)
	}
	bw <- if (!is.null(a$raw$bw)) as.numeric(a$raw$bw) else NULL

	# If smoking is not specified, run all three strata + combined plot.
	if ("smoking" %in% names(a$subset_criteria)) {
		run_exposure_response(a$config_path, a$outcome, a$window,
		                      a$subset_criteria, bw = bw)
	} else {
		run_smoking_strata(a$config_path, a$outcome, a$window,
		                   a$subset_criteria, bw = bw)
	}
}

if (!interactive()) main()
