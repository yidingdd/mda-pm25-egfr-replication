# =============================================================================
# pipeline/R/windowed_exposure.R
#
# Generalizable ZIP x year window averaging for any exposure variable
# (PM2.5, any of the 15 PM2.5 components, SES — anything panelled by
# ZIP x year).  Replaces the older anchor_pm25.R side-channel approach.
#
# Window semantics (UPDATED 2026-05-06; see legacy/pre_windowing_fix/)
# --------------------------------------------------------------------
# For patient i with anchor year A_i (usually YEAR_TEST or YEAR_DIAG), a
# window [s, e] (s < e, both non-negative integers) selects exactly e-s
# years: the years (A_i - e) through (A_i - s - 1) inclusive.
#   year_range = [A_i - e, A_i - s - 1]
# Equivalently, year `y` belongs to window [s, e] iff s <= A_i - y - 1 < e,
# i.e. the year is between (s+1) and e years before A_i (1-indexed).
#
# Worked example: window [0, 2] with anchor A_i = 2010 -> years 2008, 2009.
# Worked example: window [2, 5] with anchor A_i = 2010 -> years 2005, 2006,
# 2007. So 0-2 / 2-5 / 5-10 are mutually exclusive, and the anchor year
# itself (A_i) is never included.
#
# Censoring vs missingness (the rule)
# -----------------------------------
# Censoring (return NA, drop patient): the requested year range falls
#   partially or wholly outside the years covered by the exposure panel.
#   The reason for dropping: the patient's signal window literally isn't
#   measurable for them.
#
# Missingness (tolerate, average the rest): the requested range is fully
#   inside the covered years, but specific ZIP x year cells are NA.  Average
#   over the non-missing cells with na.rm=TRUE.
#
# This rule is enforced here in one place.  Earlier ad-hoc versions that
# allowed "any overlap" silently mixed truncated-window patients into the
# estimate and attenuated signal; see legacy/pipeline_removed/TIME_WINDOWS.md.
#
# API
# ---
#   compute_windowed_exposure(data, panel, anchor_col, window_start,
#                             window_end, out_col, zip_col = "zip",
#                             id_col = NULL)
#     data        — data frame with one row per patient; must contain zip_col
#                   and anchor_col
#     panel       — wide ZIP x year table with columns ZIP and 4-digit year
#                   columns (e.g. "2000" ... "2019")
#     anchor_col  — name of integer/numeric anchor year column in data
#                   (e.g. "YEAR_TEST", "YEAR_DIAG")
#     window_start, window_end — integer years before anchor (see semantics);
#                   require 0 <= window_start < window_end
#     out_col     — name of the new column to add to data
#     zip_col     — ZIP column name in data (normalized to 5-char)
#
# Returns `data` with an added column out_col (double, NA where censored).
# =============================================================================

compute_windowed_exposure <- function(data, panel, anchor_col,
                                      window_start, window_end,
                                      out_col, zip_col = "zip") {
  stopifnot(is.data.frame(data), is.data.frame(panel))
  if (!anchor_col %in% names(data))
    stop("anchor column '", anchor_col, "' not found in data")
  if (!zip_col %in% names(data))
    stop("zip column '", zip_col, "' not found in data")

  # --- Defensive: validate window bounds --------------------------------------
  ws <- suppressWarnings(as.integer(window_start))
  we <- suppressWarnings(as.integer(window_end))
  if (is.na(ws) || is.na(we))
    stop("window_start and window_end must be integer-coercible; got ",
         "window_start=", window_start, ", window_end=", window_end)
  if (ws < 0L || we < 0L)
    stop("window_start and window_end must be non-negative; got ",
         "window_start=", ws, ", window_end=", we)
  if (we <= ws)
    stop("window_end must be strictly greater than window_start; got ",
         "window_start=", ws, ", window_end=", we)

  # Detect ZIP column in panel (ZIP or zipcode).
  panel_zip <- if ("ZIP" %in% names(panel)) "ZIP" else
               if ("zipcode" %in% names(panel)) "zipcode" else
               stop("panel must contain column 'ZIP' or 'zipcode'")

  year_cols <- grep("^\\d{4}$", names(panel), value = TRUE)
  if (length(year_cols) == 0L)
    stop("panel has no 4-digit year columns (e.g. '2000' ... '2019').")

  # --- Defensive: validate panel year columns are numeric ---------------------
  # as.matrix() silently coerces character -> NaN with a warning, masking
  # data-quality bugs upstream.  Require numeric explicitly.
  non_numeric <- vapply(year_cols, function(cn) !is.numeric(panel[[cn]]),
                        logical(1L))
  if (any(non_numeric))
    stop("panel year columns must be numeric; non-numeric: ",
         paste(year_cols[non_numeric], collapse = ", "))

  yrs_avail <- as.integer(year_cols)
  yr_min <- min(yrs_avail)
  yr_max <- max(yrs_avail)

  # Normalize both ZIP keys to 5-char
  data_zip <- sprintf("%05d", suppressWarnings(as.integer(data[[zip_col]])))
  panel_zip_vec <- sprintf("%05d", suppressWarnings(as.integer(panel[[panel_zip]])))

  # --- Defensive: warn on duplicate panel ZIPs (match() picks first) ----------
  dups <- panel_zip_vec[duplicated(panel_zip_vec)]
  if (length(dups) > 0L) {
    n_dup <- length(unique(dups))
    warning("panel contains ", n_dup, " duplicate ZIP key",
            if (n_dup == 1L) "" else "s",
            "; match() will silently pick the first occurrence. ",
            "Examples: ", paste(utils::head(unique(dups), 5L), collapse = ", "))
  }

  # Left-join the panel onto data rows in ZIP order
  panel_mat <- as.matrix(panel[, year_cols, drop = FALSE])
  storage.mode(panel_mat) <- "double"
  idx <- match(data_zip, panel_zip_vec)
  row_mat <- panel_mat[idx, , drop = FALSE]  # rows of NA where ZIP unmatched

  # --- Defensive: count anchors that fail integer coercion --------------------
  anchors_raw <- data[[anchor_col]]
  anchors <- suppressWarnings(as.integer(anchors_raw))
  bad <- is.na(anchors) & !is.na(anchors_raw)
  if (any(bad))
    warning(sum(bad), " row(s) have anchor_col '", anchor_col,
            "' values that fail integer coercion (treated as NA).")

  n <- nrow(data)
  out <- rep(NA_real_, n)

  for (i in seq_len(n)) {
    a <- anchors[i]
    if (is.na(a)) next
    # Window [s, e] selects years (A-e) ... (A-s-1) inclusive.
    lo <- a - we
    hi <- a - ws - 1L
    # Censoring: the full requested window must lie within available years.
    if (lo < yr_min || hi > yr_max) next
    keep <- yrs_avail >= lo & yrs_avail <= hi
    v <- row_mat[i, keep]
    if (all(is.na(v))) next
    out[i] <- mean(v, na.rm = TRUE)
  }

  data[[out_col]] <- out
  data
}

# -----------------------------------------------------------------------------
# Load an exposure YAML spec.
#
# exposure_windows is a list of windows.  Each entry has:
#   name         — string identifier (e.g. "all_years", "yt_5_10")
#   anchor       — "none" | "YEAR_TEST" | "YEAR_DIAG" | any column in data
#   window_start — integer (ignored when anchor="none")
#   window_end   — integer (ignored when anchor="none")
#   variable     — variable name in exposure panel to window over (default "pm25")
#   panel_col    — column in panel to use when anchor="none" (default NULL
#                  meaning use the variable's all-years column e.g. "PM25")
#
# Returns the list as-is with defaults filled in.  A config without an
# exposure_windows block defaults to a single all_years entry, for back-compat.
# -----------------------------------------------------------------------------
resolve_exposure_windows <- function(cohort_cfg) {
  ew <- cohort_cfg$exposure_windows
  if (is.null(ew) || length(ew) == 0L) {
    return(list(list(
      name = "all_years", anchor = "none",
      window_start = NA_integer_, window_end = NA_integer_,
      variable = "pm25"
    )))
  }
  lapply(ew, function(w) {
    list(
      name         = w$name         %||% stop("exposure_windows entry missing 'name'"),
      anchor       = w$anchor       %||% "none",
      window_start = as.integer(w$window_start %||% NA_integer_),
      window_end   = as.integer(w$window_end   %||% NA_integer_),
      variable     = w$variable     %||% "pm25",
      panel_col    = w$panel_col
    )
  })
}

# -----------------------------------------------------------------------------
# Windowed-column name convention.
# All windows other than "all_years" produce columns suffixed __<window_name>.
# "all_years" leaves the bare variable name (pm25, oc, br, ...) for back-compat.
# -----------------------------------------------------------------------------
windowed_colname <- function(variable, window_name) {
  if (identical(window_name, "all_years")) variable
  else paste0(variable, "__", window_name)
}
