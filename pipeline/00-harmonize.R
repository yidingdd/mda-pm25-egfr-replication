# =============================================================================
# Harmonize cohort: config-driven variable mapping, no derived variables.
# Takes config file path; loads raw data from config paths; outputs harmonized RDS.
# See notebooks/00-harnotize-cohort.ipynb for the same flow.
# =============================================================================

`%||%` <- function(x, y) if (is.null(x)) y else x

# Load cohort YAML config (path or list).
load_cohort_config <- function(yaml_config) {
  if (is.character(yaml_config) && length(yaml_config) == 1L) {
    yaml::read_yaml(yaml_config)
  } else {
    yaml_config
  }
}

# Get cohort block from config (key must be "cohort").
get_cohort_cfg <- function(cfg) {
  cfg[["cohort"]]
}

# Apply variable mapping: standard name <- raw column, with optional value map.
# No type coercion, no derived/transform. Missing columns are skipped with a warning.
apply_variable_mapping <- function(data, vars_cfg) {
  out <- data
  for (std_name in names(vars_cfg)) {
    spec <- vars_cfg[[std_name]]
    col <- spec$column
    if (is.null(col) || !nzchar(col)) next
    if (!col %in% names(out)) {
      warning(sprintf("Column '%s' for standardized variable '%s' not found in input data.", col, std_name))
      next
    }
    value <- out[[col]]
    if (!is.null(spec$type) && nzchar(spec$type)) {
      value <- switch(spec$type,
        numeric   = suppressWarnings(as.numeric(value)),
        integer   = suppressWarnings(as.integer(value)),
        logical   = as.logical(value),
        character = as.character(value),
        value
      )
    }
    if (!is.null(spec$map)) {
      # YAML map is a (named) list. We:
      # 1) convert it to a named vector,
      # 2) index by the current values.
      # This preserves the original row count and fills unmatched levels with NA
      # instead of dropping them (which previously shortened the vector).
      map_vec <- unlist(spec$map, use.names = TRUE)
      value_chr <- as.character(value)
      mapped <- unname(map_vec[value_chr])
      value <- mapped
    }
    out[[std_name]] <- value
  }
  out
}

# Apply EGFR definition override after variable mapping.
# egfr_def: "oncdrs" (default, no change), "jackie", "union", or "reviewed".
# raw_data: the original raw data (needed to access EGFR_mut).
# cohort_cfg: cohort config (needed for reviewed_path).
apply_egfr_definition <- function(data, raw_data, egfr_def = "oncdrs", cohort_cfg = NULL) {
  if (is.null(egfr_def) || egfr_def == "oncdrs") return(data)

  if (!"EGFR_mut" %in% names(raw_data)) {
    warning("EGFR_mut column not found in raw data; cannot apply egfr_definition='", egfr_def, "'. Keeping OncDRS definition.")
    return(data)
  }

  oncdrs <- raw_data[["EGFR"]]
  jackie <- raw_data[["EGFR_mut"]]

  if (egfr_def == "jackie") {
    data[["egfr"]] <- jackie
    message("EGFR definition: jackie (EGFR_mut). n_positive = ", sum(data[["egfr"]] == 1, na.rm = TRUE))

  } else if (egfr_def == "union") {
    data[["egfr"]] <- pmax(oncdrs, jackie, na.rm = TRUE)
    # For patients where OncDRS+ but Jackie-, set egfr_other = 1 (subtype unknown)
    oncdrs_only <- which(oncdrs == 1 & (jackie == 0 | is.na(jackie)))
    if ("egfr_other" %in% names(data)) {
      data[["egfr_other"]][oncdrs_only] <- 1
    }
    message("EGFR definition: union. n_positive = ", sum(data[["egfr"]] == 1, na.rm = TRUE),
            ", n_oncdrs_only (set egfr_other=1) = ", length(oncdrs_only))

  } else if (egfr_def == "reviewed") {
    # Start with OncDRS as base, then override discordant patients with manually
    # reviewed final_* values from the reviewed TSV.
    reviewed_path <- cohort_cfg$paths$egfr_reviewed
    if (is.null(reviewed_path) || !nzchar(reviewed_path) || !file.exists(reviewed_path)) {
      stop("egfr_definition='reviewed' requires cohort.paths.egfr_reviewed pointing to the reviewed TSV.")
    }
    rev <- read.delim(reviewed_path, stringsAsFactors = FALSE)
    pid_col <- cohort_cfg$patient_id %||% "DFCI_MRN"

    # Match reviewed patients to data rows
    idx <- match(rev[["DFCI_MRN"]], raw_data[[pid_col]])
    matched <- !is.na(idx)
    n_matched <- sum(matched)

    # Override egfr and subtypes for matched patients
    data[["egfr"]][idx[matched]] <- rev[["final_egfr"]][matched]
    for (col_pair in list(
      c("egfr_l858r", "final_l858r"),
      c("egfr_del19", "final_del19"),
      c("egfr_ins20", "final_ins20"),
      c("egfr_other", "final_other")
    )) {
      std_col <- col_pair[1]; rev_col <- col_pair[2]
      if (std_col %in% names(data) && rev_col %in% names(rev)) {
        data[[std_col]][idx[matched]] <- rev[[rev_col]][matched]
      }
    }
    # Also override kras if available
    if ("kras" %in% names(data) && "final_kras" %in% names(rev)) {
      data[["kras"]][idx[matched]] <- rev[["final_kras"]][matched]
    }

    message("EGFR definition: reviewed. Overrode ", n_matched, "/", nrow(rev),
            " patients. n_positive = ", sum(data[["egfr"]] == 1, na.rm = TRUE))

  } else {
    warning("Unknown egfr_definition: '", egfr_def, "'. Keeping OncDRS definition.")
  }
  data
}

# Build harmonized data from raw table and config: mapping only, no derived vars.
build_cohort <- function(raw_main, yaml_config) {
  cfg <- load_cohort_config(yaml_config)
  cohort_cfg <- get_cohort_cfg(cfg)
  if (is.null(cohort_cfg)) {
    stop("Config must contain a 'cohort' block.")
  }
  mapped <- apply_variable_mapping(raw_main, cohort_cfg$variables)
  egfr_def <- cohort_cfg$egfr_definition %||% "oncdrs"
  apply_egfr_definition(mapped, raw_main, egfr_def, cohort_cfg)
}

load_raw_data <- function(cohort_cfg) {
  readRDS(cohort_cfg$paths$raw_data)
}

# Load exposure RDS (zip-level). Returns all columns (PM2.5, components, etc.)
# with normalized zip and lowercase standard names (PM25 -> pm25, etc.).
load_exposure <- function(exposure_path) {
  expo <- readRDS(exposure_path)
  zip_col <- if ("ZIP" %in% names(expo)) "ZIP" else if ("zipcode" %in% names(expo)) "zipcode" else NULL
  if (is.null(zip_col)) {
    stop("Exposure file must contain column 'ZIP' or 'zipcode'.")
  }
  expo$zip <- sprintf("%05d", as.integer(expo[[zip_col]]))
  if (zip_col != "zip") expo[[zip_col]] <- NULL
  for (nm in c("PM25", "OZONE", "NO2")) {
    lc <- tolower(nm)
    if (nm %in% names(expo) && !lc %in% names(expo))
      names(expo)[names(expo) == nm] <- lc
  }
  expo
}

# Load SES RDS (zip-level). Detects zip column (ZIP or zipcode), renames to 'zip', normalizes to 5-char.
load_ses <- function(ses_path) {
  ses <- readRDS(ses_path)
  if ("ZIP" %in% names(ses)) {
    names(ses)[names(ses) == "ZIP"] <- "zip"
  } else if ("zipcode" %in% names(ses)) {
    names(ses)[names(ses) == "zipcode"] <- "zip"
  }
  if ("zip" %in% names(ses)) {
    ses$zip <- sprintf("%05d", as.integer(ses$zip))
  }
  ses
}

# Join exposure and SES to harmonized data by zip. Requires cohort to have column 'zip'.
join_exposure_ses <- function(data, cohort_cfg) {
  paths <- cohort_cfg$paths
  if (!"zip" %in% names(data)) {
    stop("Harmonized data must contain 'zip' to join exposure and SES.")
  }
  data$zip <- sprintf("%05d", as.integer(data$zip))
  if (!is.null(paths$exposure) && nzchar(paths$exposure)) {
    expo_df <- load_exposure(paths$exposure)
    data <- merge(data, expo_df, by = "zip", all.x = TRUE)
  }
  if (!is.null(paths$ses) && nzchar(paths$ses)) {
    ses_df <- load_ses(paths$ses)
    if ("zip" %in% names(ses_df)) {
      data <- merge(data, ses_df, by = "zip", all.x = TRUE)
    }
  }
  data
}

# Attach YEAR_DIAG to harmonized data using the method declared in
# cohort.year_diag.  Supported methods: passthrough, formula, careg,
# careg_jackie (see pipeline/R/year_diag_methods.R for details).
# Skipped silently if the cohort config omits year_diag.
attach_year_diag <- function(data, cohort_cfg) {
  yd_cfg <- cohort_cfg$year_diag
  if (is.null(yd_cfg)) return(data)
  id_var <- cohort_cfg$patient_id %||% "id"
  method <- yd_cfg$method %||% "passthrough"

  if (method == "passthrough") {
    col <- yd_cfg$column %||% "YEAR_DIAG"
    if (!col %in% names(data)) {
      warning("year_diag.method='passthrough' but '", col, "' not in data; skipping.")
      return(data)
    }
    if (col != "YEAR_DIAG") data$YEAR_DIAG <- as.integer(data[[col]])
    return(data)
  }

  if (method == "formula") {
    yr  <- yd_cfg$year_test_col   %||% stop("year_diag.year_test_col not set.")
    at  <- yd_cfg$age_at_test_col %||% stop("year_diag.age_at_test_col not set.")
    ad  <- yd_cfg$age_at_dx_col   %||% stop("year_diag.age_at_dx_col not set.")
    for (c in c(yr, at, ad)) if (!c %in% names(data))
      stop("year_diag.method='formula' requires column '", c, "'.")
    data$YEAR_DIAG <- as.integer(
      suppressWarnings(as.numeric(data[[yr]])) -
      (suppressWarnings(as.numeric(data[[at]])) -
       suppressWarnings(as.numeric(data[[ad]])))
    )
    return(data)
  }

  if (method %in% c("careg", "careg_jackie")) {
    careg_path <- yd_cfg$careg_path %||% cohort_cfg$paths$careg %||%
      stop("year_diag.method='", method, "' requires careg_path.")
    if (!file.exists(careg_path))
      stop("careg file not found: ", careg_path)
    careg <- readRDS(careg_path)
    if (id_var %in% names(careg) && id_var %in% names(data))
      careg[[id_var]] <- as(careg[[id_var]], class(data[[id_var]]))
    careg_df <- careg |>
      dplyr::filter(grepl("^C34", .data$SITE_CD)) |>
      dplyr::mutate(YEAR_DIAG = as.integer(format(as.Date(.data$DIAGNOSIS_DT), "%Y"))) |>
      dplyr::filter(!is.na(.data$YEAR_DIAG)) |>
      dplyr::group_by(dplyr::across(dplyr::all_of(id_var))) |>
      dplyr::summarize(YEAR_DIAG = min(.data$YEAR_DIAG, na.rm = TRUE), .groups = "drop")

    if (method == "careg_jackie") {
      jackie_path <- yd_cfg$jackie_path %||% stop("year_diag.jackie_path required.")
      jackie_mrn_col  <- yd_cfg$jackie_mrn_col  %||% "DCFI MRN"
      jackie_date_col <- yd_cfg$jackie_date_col %||% "Date of first diagnosis of thoracic cancer"
      if (!file.exists(jackie_path)) stop("jackie file not found: ", jackie_path)
      jackie <- readr::read_csv(jackie_path, show_col_types = FALSE)
      jackie_df <- tibble::tibble(
        id_val = as(jackie[[jackie_mrn_col]], class(data[[id_var]])),
        YEAR_DIAG_J = as.integer(format(lubridate::mdy(jackie[[jackie_date_col]]), "%Y"))
      ) |>
        stats::setNames(c(id_var, "YEAR_DIAG_J")) |>
        dplyr::filter(!is.na(.data$YEAR_DIAG_J)) |>
        dplyr::group_by(dplyr::across(dplyr::all_of(id_var))) |>
        dplyr::summarize(YEAR_DIAG_J = min(.data$YEAR_DIAG_J, na.rm = TRUE), .groups = "drop")
      careg_df <- dplyr::full_join(careg_df, jackie_df, by = id_var) |>
        dplyr::mutate(YEAR_DIAG = ifelse(!is.na(.data$YEAR_DIAG),
                                         .data$YEAR_DIAG, .data$YEAR_DIAG_J)) |>
        dplyr::select(dplyr::all_of(c(id_var, "YEAR_DIAG")))
    }

    # Drop any pre-existing YEAR_DIAG to avoid name clash
    data <- data |> dplyr::select(-dplyr::any_of("YEAR_DIAG")) |>
      dplyr::left_join(careg_df, by = id_var)
    return(data)
  }

  stop("Unknown year_diag.method: '", method, "'.")
}

# Attach binary geographic flags derived from ZIP-prefix ranges, declared
# under cohort.geo_flags.  Each entry is:
#     {name: <colname>, zip_prefix_range: [<lo>, <hi>]}
# Where lo, hi are inclusive 3-digit ZIP prefixes.  E.g. for the SF Bay
# Area MSA: {name: bay_area, zip_prefix_range: [940, 951]}.  For Houston-
# Sugar Land-The Woodlands MSA: {name: isHouston, zip_prefix_range: [770, 775]}.
# Adds one logical column per entry.  No-op if cohort.geo_flags is missing
# or empty, preserving back-compat with cohorts that don't declare any.
attach_geo_flags <- function(data, cohort_cfg) {
  flags <- cohort_cfg$geo_flags
  if (is.null(flags) || length(flags) == 0L) return(data)
  if (!"zip" %in% names(data)) {
    warning("attach_geo_flags: cohort declares geo_flags but no 'zip' column ",
            "is present; skipping.")
    return(data)
  }
  pfx <- suppressWarnings(as.integer(substr(data$zip, 1L, 3L)))
  zip5 <- trimws(as.character(data$zip))
  for (f in flags) {
    nm <- f$name %||% stop("geo_flags entry missing 'name'.")
    if (!is.null(f$zip_list)) {
      # Explicit 5-digit ZIP membership (e.g. a distance-ring exclusion set).
      zl <- trimws(as.character(unlist(f$zip_list)))
      data[[nm]] <- zip5 %in% zl
      message(sprintf("  geo_flag '%s' (%d-ZIP list): TRUE=%d, FALSE=%d",
                      nm, length(zl), sum(data[[nm]], na.rm = TRUE),
                      sum(!data[[nm]], na.rm = TRUE)))
    } else {
      rng <- as.integer(f$zip_prefix_range %||%
                        stop("geo_flags entry '", nm, "' missing zip_prefix_range or zip_list."))
      if (length(rng) != 2L || any(is.na(rng)))
        stop("geo_flags entry '", nm, "' zip_prefix_range must be [lo, hi].")
      data[[nm]] <- !is.na(pfx) & pfx >= rng[1L] & pfx <= rng[2L]
      message(sprintf("  geo_flag '%s' (ZIP %d-%d): TRUE=%d, FALSE=%d, NA=%d",
                      nm, rng[1L], rng[2L],
                      sum(data[[nm]], na.rm = TRUE),
                      sum(!data[[nm]], na.rm = TRUE),
                      sum(is.na(data[[nm]]))))
    }
  }
  data
}

# Resolve the directory holding per-component ZIP x year sidecar RDS files
# (e.g. oc.rds, br.rds, ...).  Each sidecar is a wide ZIP x year panel for
# one component, produced by process-exposure.  Lookup order:
#   1. cohort_cfg$paths$component_panels (explicit override)
#   2. sibling "intermediate" directory next to cohort_cfg$paths$exposure
#      (the standard process-exposure layout)
# Returns NULL if no usable directory is found (callers should warn).
resolve_component_panel_dir <- function(cohort_cfg) {
  paths <- cohort_cfg$paths %||% list()
  cand <- character()
  if (!is.null(paths$component_panels) && nzchar(paths$component_panels))
    cand <- c(cand, paths$component_panels)
  if (!is.null(paths$exposure) && nzchar(paths$exposure)) {
    expo_dir <- dirname(paths$exposure)
    cand <- c(cand,
              file.path(dirname(expo_dir), "intermediate"),
              file.path(expo_dir, "intermediate"))
  }
  for (d in cand) if (dir.exists(d)) return(normalizePath(d))
  NULL
}

# Load a single per-component ZIP x year sidecar and return a wide panel
# (ZIP + 4-digit year columns) suitable for compute_windowed_exposure().
# Returns NULL if the sidecar does not exist.
load_component_panel <- function(comp, panel_dir) {
  f <- file.path(panel_dir, paste0(comp, ".rds"))
  if (!file.exists(f)) return(NULL)
  p <- as.data.frame(readRDS(f))
  zip_col <- if ("ZIP" %in% names(p)) "ZIP" else if ("zipcode" %in% names(p)) "zipcode" else NULL
  if (is.null(zip_col)) return(NULL)
  p[[zip_col]] <- sprintf("%05d", suppressWarnings(as.integer(p[[zip_col]])))
  if (zip_col != "ZIP") names(p)[names(p) == zip_col] <- "ZIP"
  year_cols <- grep("^\\d{4}$", names(p), value = TRUE)
  if (length(year_cols) == 0L) return(NULL)
  p[, c("ZIP", year_cols)]
}

# Attach windowed PM2.5 *and* PM2.5-component exposures for each window
# declared in cohort.exposure_windows.  Produces columns:
#   pm25__<window>     for every non-"all_years" window (PM2.5 panel)
#   <comp>__<window>   for every non-"all_years" window x every component
#                      listed in cohort_cfg$components$all (loaded from
#                      per-component sidecar RDS files)
# "all_years" leaves the bare pm25 / <comp> columns untouched.
# If cohort.exposure_windows is missing or empty, this function is a no-op
# (back-compat: existing single-window configs keep working unchanged).
# If components are listed but the sidecar dir or any individual sidecar is
# missing, this function ERRORS.  Silent fallback to all-years components
# is the bug that motivated this code path; we refuse to repeat it.
attach_windowed_exposures <- function(data, cohort_cfg) {
  if (!exists("compute_windowed_exposure", mode = "function") ||
      !exists("resolve_exposure_windows", mode = "function"))
    stop("windowed_exposure.R must be sourced before calling ",
         "attach_windowed_exposures(). ",
         "Use source_pipeline_deps() from pipeline/R/cli.R.")
  windows <- resolve_exposure_windows(cohort_cfg)
  # Filter to anchored windows (all_years is already the bare pm25 column).
  anchored <- Filter(function(w) !identical(w$anchor, "none"), windows)
  if (length(anchored) == 0L) return(data)

  # Identify ZIP x year columns already attached by join_exposure_ses.
  # These are the all-years PM2.5 panel.
  year_cols <- grep("^\\d{4}$", names(data), value = TRUE)
  if (length(year_cols) == 0L) {
    warning("No ZIP x year exposure columns attached; cannot compute windowed ",
            "exposures. Check cohort.paths.exposure panel format.")
    return(data)
  }

  # PM2.5 panel: built from the harmonized data itself (one row per patient
  # with ZIP replicated; de-dup gives the ZIP-level panel).
  pm25_panel <- unique(data[, c("zip", year_cols)])
  names(pm25_panel)[1L] <- "ZIP"

  # --- 1. PM2.5 windows ---------------------------------------------------
  pm25_windows <- Filter(function(w) identical(w$variable %||% "pm25", "pm25"), anchored)
  for (w in pm25_windows) {
    out_col <- windowed_colname(w$variable, w$name)
    if (!w$anchor %in% names(data)) {
      warning("exposure_windows[name=", w$name, "]: anchor column '", w$anchor,
              "' not in harmonized data; skipping this window.")
      next
    }
    data <- compute_windowed_exposure(
      data         = data,
      panel        = pm25_panel,
      anchor_col   = w$anchor,
      window_start = w$window_start,
      window_end   = w$window_end,
      out_col      = out_col,
      zip_col      = "zip"
    )
    # Companion boolean: TRUE if patient has a non-NA windowed PM25 (i.e.
    # not censored at this window). Lets analysis scripts subset to a
    # consistent-N cohort across windows by passing has_<window>=TRUE.
    has_col <- paste0("has_", w$name)
    data[[has_col]] <- !is.na(data[[out_col]])
    n_ok <- sum(data[[has_col]])
    message(sprintf("  window '%s' (%s %d-%d): %d / %d patients not censored (mean=%.2f)",
                    w$name, w$anchor, w$window_start, w$window_end,
                    n_ok, nrow(data), mean(data[[out_col]], na.rm = TRUE)))
  }

  # --- 2. Component windows ----------------------------------------------
  # Load each component's ZIP x year sidecar and run the same anchored
  # windows over it.  Sidecars live by convention next to the exposure RDS
  # in process-exposure/intermediate/<comp>.rds (overridable via
  # cohort.paths.component_panels).
  comps <- cohort_cfg$components$all %||% character()
  if (length(comps) == 0L) return(data)

  panel_dir <- resolve_component_panel_dir(cohort_cfg)
  if (is.null(panel_dir)) {
    stop("attach_windowed_exposures: components listed in cohort.components.all ",
         "but no component panel directory found. Looked for:\n",
         "  1. cohort.paths.component_panels (explicit override)\n",
         "  2. sibling 'intermediate/' of cohort.paths.exposure\n",
         "Ship the per-component sidecar RDSes (one .rds per component, ZIP x year ",
         "wide format) and either set cohort.paths.component_panels or place them ",
         "in the canonical layout. Refusing to silently fall back to all-years ",
         "components — that's the bug that motivated this code path.")
  }
  message("  Loading component panels from: ", panel_dir)

  for (comp in comps) {
    cpanel <- load_component_panel(comp, panel_dir)
    if (is.null(cpanel)) {
      stop("Component '", comp, "': sidecar RDS not found in ", panel_dir, ".\n",
           "Expected file: ", file.path(panel_dir, paste0(comp, ".rds")), "\n",
           "Either ship the missing sidecar, or remove '", comp, "' from ",
           "cohort.components.all in the YAML.")
    }
    for (w in anchored) {
      if (!w$anchor %in% names(data)) next  # already warned above for pm25
      out_col <- windowed_colname(comp, w$name)
      data <- compute_windowed_exposure(
        data         = data,
        panel        = cpanel,
        anchor_col   = w$anchor,
        window_start = w$window_start,
        window_end   = w$window_end,
        out_col      = out_col,
        zip_col      = "zip"
      )
    }
    last_col <- windowed_colname(comp, anchored[[length(anchored)]]$name)
    if (last_col %in% names(data)) {
      n_ok <- sum(!is.na(data[[last_col]]))
      message(sprintf("  component '%s' x %d windows attached (last: %s, n_ok=%d, mean=%.4f)",
                      comp, length(anchored), last_col, n_ok,
                      mean(data[[last_col]], na.rm = TRUE)))
    }
  }
  data
}

# Main entry: read config, load raw data, harmonize, create output dir, save and return.
# Config must have a top-level "cohort" block.
# output_path: if NULL, uses paths$output/harmonized.rds from config.
# check_types: if TRUE, validate harmonized data types against covariate_schema and warn on mismatch.
run_harmonize <- function(yaml_config,
                          output_path = NULL,
                          check_types = TRUE) {
  cfg <- load_cohort_config(yaml_config)
  cohort_cfg <- get_cohort_cfg(cfg)
  if (is.null(cohort_cfg)) {
    stop("Config must contain a 'cohort' block.")
  }

  raw_data <- load_raw_data(cohort_cfg)
  harmonized <- build_cohort(raw_data, cfg)
  harmonized <- join_exposure_ses(harmonized, cohort_cfg)
  harmonized <- attach_year_diag(harmonized, cohort_cfg)
  harmonized <- attach_geo_flags(harmonized, cohort_cfg)
  harmonized <- attach_windowed_exposures(harmonized, cohort_cfg)

  if (is.null(output_path) || !nzchar(output_path)) {
    output_path <- file.path(cohort_cfg$paths$output, "harmonized.rds")
  }
  dir.create(dirname(output_path), recursive = TRUE, showWarnings = FALSE)
  saveRDS(harmonized, output_path)
  message("Harmonized data saved: ", output_path, " (nrow = ", nrow(harmonized), ")")

  # Write cohort ZIP x count summary (matches UCSF v2 cohort_zip_counts.csv
  # format so scripts/plot_cohort_map.R works on any cohort's output).
  if (exists("zip_count_summary", mode = "function") &&
      "zip" %in% names(harmonized)) {
    cohort_id <- cohort_cfg$id %||% "cohort"
    pid <- cohort_cfg$patient_id
    zcs <- zip_count_summary(harmonized, cohort_id = cohort_id,
                             patient_id_col = pid)
    zip_counts_path <- file.path(dirname(output_path), "cohort_zip_counts.csv")
    utils::write.csv(zcs, zip_counts_path, row.names = FALSE)
    message(sprintf("  cohort_zip_counts.csv: %d ZIPs, %d patients",
                    nrow(zcs), sum(zcs$n)))
  }

  if (check_types) {
    type_check <- validate_harmonized_types(harmonized, cfg)
    bad <- type_check[!type_check$ok, ]
    for (i in seq_len(nrow(bad))) {
      if (bad$issue[i] == "missing") {
        warning("Type validation: variable '", bad$variable[i], "' is missing from harmonized data (expected ", bad$expected_type[i], ").")
      } else {
        warning("Type validation: variable '", bad$variable[i], "' has wrong type (expected ", bad$expected_type[i], ", got ", bad$actual_class[i], ").")
      }
    }
  }

  # Check for duplicated patient IDs in harmonized data
  pid_col <- NULL
  # Try to get patient id column from config
  if (!is.null(cohort_cfg$patient_id)) {
    pid_col <- cohort_cfg$patient_id
  } else if (!is.null(cohort_cfg$id)) {
    pid_col <- cohort_cfg$id
  }
  if (!is.null(pid_col) && pid_col %in% names(harmonized)) {
    dup_count <- sum(duplicated(harmonized[[pid_col]]))
    if (dup_count > 0L) {
      warning(
        sprintf(
          "Harmonized cohort contains %d duplicated patient IDs in column '%s'.",
          dup_count, pid_col
        )
      )
    }
  }

  invisible(harmonized)
}

# -----------------------------------------------------------------------------
# Type validation: check harmonized data against expected types in config schema
# -----------------------------------------------------------------------------

# Get variables block from config (covariate_schema.variables). Required for type validation.
get_schema_variables <- function(config) {
  if (is.null(config$covariate_schema) || is.null(config$covariate_schema$variables)) {
    return(list())
  }
  config$covariate_schema$variables
}

# Validate that harmonized data have the correct types per covariate_schema.
# config: full config (with covariate_schema.variables and optional type per variable).
# Returns a data frame: variable, expected_type, actual_class, ok, issue.
# issue: "ok", "missing" (variable not in data), "wrong_type" (exists but wrong type).
validate_harmonized_types <- function(data, config) {
  vars_spec <- get_schema_variables(config)
  if (length(vars_spec) == 0L) {
    return(data.frame(
      variable = character(), expected_type = character(), actual_class = character(),
      ok = logical(), issue = character(), stringsAsFactors = FALSE
    ))
  }

  type_ok <- function(expected, actual_classes) {
    switch(
      expected,
      numeric = any(c("numeric", "integer") %in% actual_classes),
      integer = "integer" %in% actual_classes,
      logical = "logical" %in% actual_classes,
      character = "character" %in% actual_classes,
      factor = "factor" %in% actual_classes,
      FALSE
    )
  }

  out <- list()
  for (var in names(vars_spec)) {
    expected <- vars_spec[[var]]$type
    if (is.null(expected) || !nzchar(expected)) next
    exists <- var %in% names(data)
    actual_classes <- if (exists) class(data[[var]]) else character()
    actual_class_str <- paste(actual_classes, collapse = ", ")
    if (!exists) {
      issue <- "missing"
      ok <- FALSE
    } else if (!type_ok(expected, actual_classes)) {
      issue <- "wrong_type"
      ok <- FALSE
    } else {
      issue <- "ok"
      ok <- TRUE
    }
    out[[length(out) + 1L]] <- list(
      variable = var,
      expected_type = as.character(expected),
      actual_class = actual_class_str,
      ok = ok,
      issue = issue
    )
  }
  if (length(out) == 0L) {
    return(data.frame(
      variable = character(), expected_type = character(), actual_class = character(),
      ok = logical(), issue = character(), stringsAsFactors = FALSE
    ))
  }
  data.frame(
    variable = vapply(out, `[[`, "variable", FUN.VALUE = ""),
    expected_type = vapply(out, `[[`, "expected_type", FUN.VALUE = ""),
    actual_class = vapply(out, `[[`, "actual_class", FUN.VALUE = ""),
    ok = vapply(out, `[[`, "ok", FUN.VALUE = TRUE),
    issue = vapply(out, `[[`, "issue", FUN.VALUE = ""),
    stringsAsFactors = FALSE
  )
}

# Validate cohort: run type check and attach result; return data unchanged.
validate_cohort <- function(data, config, cohort_id = NULL, section = NULL, check_types = TRUE) {
  if (check_types) {
    type_check <- validate_harmonized_types(data, config)
    attr(data, "harmonization_type_check") <- type_check
    bad <- type_check[!type_check$ok, ]
    for (i in seq_len(nrow(bad))) {
      if (bad$issue[i] == "missing") {
        warning("Variable '", bad$variable[i], "' missing (expected ", bad$expected_type[i], ").")
      } else {
        warning("Variable '", bad$variable[i], "' wrong type (expected ", bad$expected_type[i], ", got ", bad$actual_class[i], ").")
      }
    }
  }
  data
}


# Build covariate sets for section 2: baseline, baseline_tmb, baseline_tmb_ses, etc.
# exclude_vars: variable names to remove from every set (e.g. subset criteria variables).
# secondary_mut_var: "kras" when outcome is EGFR, "egfr" when outcome is KRAS.
# Returns named list of character vectors (standard variable names).
build_covar_sets <- function(cohort_cfg, schema, exclude_vars = character(), secondary_mut_var = "kras") {
  avail <- cohort_cfg$covariate_availability
  sets <- schema$covariate_sets
  if (is.null(sets)) stop("Schema must contain covariate_sets.")

  drop_excluded <- function(x) setdiff(x, exclude_vars)

  # Drop variables that have their own covariate_availability set to false (e.g. race: false).
  drop_unavailable_vars <- function(x) {
    for (v in x) {
      a <- avail[[v]]
      if (!is.null(a) && is.logical(a) && !a) x <- setdiff(x, v)
    }
    x
  }

  include_set <- function(name) {
    v <- avail[[name]]
    if (is.null(v)) return(FALSE)
    if (is.logical(v)) return(v)
    if (is.list(v)) return(TRUE)
    TRUE
  }
  has_secondary <- include_set("kras") && nzchar(secondary_mut_var)

  base_order <- c("demographics", "tumor", "smoking", "pc")
  tech_std <- as.character(cohort_cfg$technical_variables %||% character())
  baseline_parts <- character()
  for (s in base_order) {
    if (include_set(s)) baseline_parts <- c(baseline_parts, sets[[s]] %||% character())
  }
  baseline_parts <- drop_unavailable_vars(unique(baseline_parts))
  baseline_parts <- c(baseline_parts, tech_std)
  baseline <- drop_excluded(unique(baseline_parts))

  baseline_tmb <- if (include_set("mutational_burden")) drop_excluded(c(baseline, sets$mutational_burden)) else NULL
  baseline_tmb_ses <- if (include_set("ses") && length(baseline_tmb) > 0L) drop_excluded(c(baseline_tmb, sets$ses)) else if (include_set("ses")) drop_excluded(c(baseline, sets$ses)) else NULL
  sec_var <- if (has_secondary) secondary_mut_var else character()

  out <- list(unadjusted = character(), baseline = baseline)
  if (length(baseline_tmb) > 0L) out$baseline_tmb <- baseline_tmb
  if (length(baseline_tmb_ses) > 0L) out$baseline_tmb_ses <- baseline_tmb_ses
  if (has_secondary && nzchar(sec_var)) {
    out$baseline_tmb_ses_sec <- drop_excluded(c(baseline_tmb_ses %||% baseline_tmb %||% baseline, sec_var))
    if (length(baseline_tmb) > 0L) out$baseline_tmb_sec <- drop_excluded(c(baseline_tmb, sec_var))
    out$baseline_sec <- drop_excluded(c(baseline, sec_var))
  }
  out
}

# CLI: when run via Rscript, first argument is config path.
# sys.nframe() == 0 distinguishes top-level execution from being source()'d by another script.
if (!interactive() && sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) < 1L) {
    message("Usage: Rscript 00-harmonize.R <config_path>")
    quit(save = "no", status = 1L)
  }
  # Locate our own directory so we can source sibling helpers.
  this_script <- tryCatch(normalizePath(
    sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1L])),
    error = function(e) NA_character_)
  pipe_dir <- if (!is.na(this_script)) dirname(this_script) else getwd()
  source(file.path(pipe_dir, "R", "windowed_exposure.R"), local = globalenv())
  source(file.path(pipe_dir, "R", "model_utils.R"),       local = globalenv())
  run_harmonize(args[1L])
}
