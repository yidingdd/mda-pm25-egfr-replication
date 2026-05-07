#!/usr/bin/env Rscript
# Table 1: Demographics stratified by PM2.5 exposure group (>9 vs <=9 ug/m3).
#
# Produces a table with columns: Variable, All, PM2.5_high (>9), PM2.5_low (<=9), p_value
# P-values: Wilcoxon rank-sum for continuous, chi-squared for categorical.
#
# Usage:
#   Rscript pipeline/01-table1.R <config.yml> [key=value ...]
#
# Outputs: table1_stratified_<strata>_<date>.tsv and .rds in the config's output directory.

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

args_parsed <- parse_pipeline_args()
config_path <- args_parsed$config_path
if (is.null(config_path) || !nzchar(config_path))
  stop("Usage: Rscript 01-table1.R <config.yml> [window=all_years] [key=value ...]")
cfg <- load_cohort_config(config_path)
cohort_cfg <- get_cohort_cfg(cfg)
schema     <- cfg$covariate_schema
window <- args_parsed$window
subset_criteria <- args_parsed$subset_criteria

# --- Load data ---------------------------------------------------------------
harm_path <- file.path(cohort_cfg$paths$output, "harmonized.rds")
if (!file.exists(harm_path)) run_harmonize(config_path)
data <- readRDS(harm_path)
data <- set_active_window(data, window)
subset_vars <- names(subset_criteria)
data <- apply_subset_criteria(data, subset_criteria)
message("After subsetting: n = ", nrow(data))

# --- Complete-case on primary-model covariates (matches 02-primary_association) ---
covar_sets  <- build_covar_sets(cohort_cfg, schema,
                                exclude_vars = subset_vars,
                                secondary_mut_var = "kras")
covar_sets  <- lapply(covar_sets, function(v) intersect(v, names(data)))
all_vars    <- unique(c("egfr", "pm25", "pm25_cat9", unlist(covar_sets)))
all_vars    <- intersect(all_vars[nzchar(all_vars)], names(data))
n_before_cc <- nrow(data)
data        <- data[complete.cases(data[, all_vars, drop = FALSE]), ]
message("Complete-case on [", paste(all_vars, collapse = ", "), "]: ",
        n_before_cc, " -> ", nrow(data))

# --- Split by PM2.5 group ---
data$pm25_group <- ifelse(data$pm25 > 9, "high", "low")
data <- data[!is.na(data$pm25_group), ]

data_all  <- data
data_high <- data[data$pm25_group == "high", ]
data_low  <- data[data$pm25_group == "low", ]

message("N total = ", nrow(data_all),
        ", PM2.5 > 9 = ", nrow(data_high),
        ", PM2.5 <= 9 = ", nrow(data_low))

# --- Formatting helpers ---
fmt_median_iqr <- function(x) {
  x <- x[!is.na(x)]
  if (length(x) == 0) return("")
  q <- quantile(x, probs = c(0.25, 0.5, 0.75))
  sprintf("%.1f (%.1f, %.1f)", q[2], q[1], q[3])
}

fmt_n_pct <- function(k, n) {
  if (n == 0) return("")
  sprintf("%d (%.1f%%)", k, k / n * 100)
}

fmt_year_median_iqr <- function(x) {
  x <- x[!is.na(x)]
  if (length(x) == 0) return("")
  q <- quantile(x, probs = c(0.25, 0.5, 0.75))
  sprintf("%d (%d, %d)", as.integer(round(q[2])), as.integer(round(q[1])), as.integer(round(q[3])))
}

fmt_year_range <- function(x) {
  x <- x[!is.na(x)]
  if (length(x) == 0) return("")
  sprintf("%d–%d", as.integer(min(x)), as.integer(max(x)))
}

# Four non-breaking spaces — survives Google Docs paste (regular spaces get
# stripped from leading positions in a cell).
INDENT <- paste(rep(" ", 4), collapse = "")

# --- P-value helpers ---
p_continuous <- function(var) {
  x_h <- data_high[[var]][!is.na(data_high[[var]])]
  x_l <- data_low[[var]][!is.na(data_low[[var]])]
  if (length(x_h) < 2 || length(x_l) < 2) return(NA_real_)
  suppressWarnings(wilcox.test(x_h, x_l)$p.value)
}

p_categorical <- function(var, level) {
  tbl <- table(
    factor(data$pm25_group, levels = c("high", "low")),
    factor(data[[var]] == level, levels = c(TRUE, FALSE))
  )
  if (any(dim(tbl) < 2)) return(NA_real_)
  suppressWarnings(chisq.test(tbl)$p.value)
}

p_categorical_multi <- function(var) {
  vals <- data[[var]][!is.na(data[[var]])]
  if (length(unique(vals)) < 2) return(NA_real_)
  tbl <- table(data$pm25_group[!is.na(data[[var]])], data[[var]][!is.na(data[[var]])])
  if (any(dim(tbl) < 2)) return(NA_real_)
  suppressWarnings(chisq.test(tbl)$p.value)
}

fmt_p <- function(p) {
  if (is.na(p)) return("")
  if (p < 0.001) return("<0.001")
  sprintf("%.3f", p)
}

# --- Build Table 1 ---
build_col <- function(d) {
  n <- nrow(d)
  rows <- c()
  rows["N"] <- as.character(n)
  rows["PM2.5 (ug/m3), median (Q1, Q3)"] <- fmt_median_iqr(d$pm25)

  # Prefer year of diagnosis (YEAR_DIAG); fall back to YEAR_TEST when YEAR_DIAG
  # is unavailable (e.g. MSKCC). The caption should footnote this fallback.
  year_vec <- if ("YEAR_DIAG" %in% names(d) && any(!is.na(d$YEAR_DIAG))) d$YEAR_DIAG
              else if ("YEAR_TEST" %in% names(d)) d$YEAR_TEST
              else if ("year_test" %in% names(d)) d$year_test
              else NULL
  if (!is.null(year_vec)) {
    rows["Year of diagnosis, median (Q1, Q3)"] <- fmt_year_median_iqr(year_vec)
  }

  rows["Age, median (Q1, Q3)"] <- fmt_median_iqr(d$age)

  n_female <- sum(d$sex == "FEMALE", na.rm = TRUE)
  n_male <- sum(d$sex == "MALE", na.rm = TRUE)
  rows["Sex, n (%)"] <- ""
  rows[paste0(INDENT, "Female")] <- fmt_n_pct(n_female, n)
  rows[paste0(INDENT, "Male")] <- fmt_n_pct(n_male, n)

  n_never <- sum(d$smoking == FALSE, na.rm = TRUE)
  n_ever <- sum(d$smoking == TRUE, na.rm = TRUE)
  rows["Smoking status, n (%)"] <- ""
  rows[paste0(INDENT, "Never smoker")] <- fmt_n_pct(n_never, n)
  rows[paste0(INDENT, "Ever smoker")] <- fmt_n_pct(n_ever, n)

  n_adv <- sum(d$stage == 1, na.rm = TRUE)
  n_nonadv <- sum(d$stage == 0, na.rm = TRUE)
  rows["Stage, n (%)"] <- ""
  rows[paste0(INDENT, "Non-advanced (<IV)")] <- fmt_n_pct(n_nonadv, n)
  rows[paste0(INDENT, "Advanced (>=IV)")] <- fmt_n_pct(n_adv, n)

  n_luad <- sum(d$histology_luad == 1, na.rm = TRUE)
  rows["Histology, n (%)"] <- ""
  rows[paste0(INDENT, "Adenocarcinoma")] <- fmt_n_pct(n_luad, n)
  rows[paste0(INDENT, "Non-adenocarcinoma")] <- fmt_n_pct(sum(d$histology_luad == 0, na.rm = TRUE), n)

  rows["EGFR mutation, n (%)"] <- fmt_n_pct(sum(d$egfr == 1, na.rm = TRUE), n)

  if ("kras" %in% names(d) && any(!is.na(d$kras))) {
    rows["KRAS mutation, n (%)"] <- fmt_n_pct(sum(d$kras == 1, na.rm = TRUE), n)
  }

  rows["TMB, median (Q1, Q3)"] <- fmt_median_iqr(d$mutational_burden)

  rows
}

col_all  <- build_col(data_all)
col_high <- build_col(data_high)
col_low  <- build_col(data_low)

# --- Compute p-values (high vs low) ---
p_vals <- c()
p_vals["N"] <- ""
p_vals["Age, median (Q1, Q3)"] <- fmt_p(p_continuous("age"))
# Year rows: report descriptively only (no p-test).
for (yr_row in grep("^Year of ", names(col_all), value = TRUE)) {
  p_vals[yr_row] <- ""
}
p_vals["Sex, n (%)"] <- ""
p_vals[paste0(INDENT, "Female")] <- fmt_p(p_categorical("sex", "FEMALE"))
p_vals[paste0(INDENT, "Male")] <- ""
p_vals["Smoking status, n (%)"] <- ""
p_vals[paste0(INDENT, "Never smoker")] <- fmt_p(p_categorical_multi("smoking"))
p_vals[paste0(INDENT, "Ever smoker")] <- ""
p_vals["Stage, n (%)"] <- ""
p_vals[paste0(INDENT, "Non-advanced (<IV)")] <- fmt_p(p_categorical_multi("stage"))
p_vals[paste0(INDENT, "Advanced (>=IV)")] <- ""
p_vals["Histology, n (%)"] <- ""
p_vals[paste0(INDENT, "Adenocarcinoma")] <- fmt_p(p_categorical_multi("histology_luad"))
p_vals[paste0(INDENT, "Non-adenocarcinoma")] <- ""
p_vals["EGFR mutation, n (%)"] <- fmt_p(p_categorical("egfr", 1))

if ("KRAS mutation, n (%)" %in% names(col_all)) {
  p_vals["KRAS mutation, n (%)"] <- fmt_p(p_categorical("kras", 1))
}

p_vals["PM2.5 (ug/m3), median (Q1, Q3)"] <- fmt_p(p_continuous("pm25"))
p_vals["TMB, median (Q1, Q3)"] <- fmt_p(p_continuous("mutational_burden"))

# --- Assemble ---
var_names <- names(col_all)
result <- tibble(
  Variable   = var_names,
  All        = unname(col_all),
  PM25_high  = unname(col_high[var_names]),
  PM25_low   = unname(col_low[var_names]),
  p_value    = unname(p_vals[var_names])
)
result$p_value[is.na(result$p_value)] <- ""

# --- Output ------------------------------------------------------------------
strata_tag <- strata_label_for_file(subset_criteria)
today      <- format(Sys.Date(), "%Y%m%d")
out_dir    <- cohort_cfg$paths$output
base_name  <- paste0("01-table1_", window, "_", strata_tag, "_", today)

write_pipeline_outputs(out_dir, base_name, result,
  manifest_meta = list(
    script = "01-table1.R", section = "table1",
    cohort = cohort_cfg$id %||% "cohort", outcome = "",
    window = window, strata = strata_description(subset_criteria),
    covar_set = "", exposure = "pm25_cat9",
    n = nrow(data), notes = ""
  ))

message("Table 1 (stratified) saved: ",
        file.path(out_dir, paste0(base_name, ".tsv")))
print(result, n = Inf, width = Inf)
