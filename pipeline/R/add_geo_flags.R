#!/usr/bin/env Rscript
# =============================================================================
# add_geo_flags.R — attach geographic stratifiers to a harmonized RDS
#
# Usage:
#   Rscript add_geo_flags.R <harmonized_path> [bay_zip_range=940-951]
#
# Adds:
#   bay_area (logical): TRUE when zip prefix (first 3 digits) falls in
#                       bay_zip_range (inclusive).  Defaults to SF-Oakland-
#                       San Jose MSA: 940-951.
#
# Overwrites the input file in place (harmonized pipeline files are
# cheap to regenerate).  Intended to be run after anchor_pm25.R so every
# anchor/window variant gets the same flags.
# =============================================================================

`%||%` <- function(x, y) if (is.null(x)) y else x

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) stop("Usage: Rscript add_geo_flags.R <harmonized_path> [bay_zip_range=940-951]")

in_path <- args[1]
kv <- list()
for (a in args[-1]) {
  if (grepl("=", a, fixed = TRUE)) {
    p <- strsplit(a, "=", fixed = TRUE)[[1]]
    kv[[p[1L]]] <- paste(p[-1L], collapse = "=")
  }
}

rng_str <- kv$bay_zip_range %||% "940-951"
rng <- suppressWarnings(as.integer(strsplit(rng_str, "-", fixed = TRUE)[[1L]]))
if (length(rng) != 2 || any(is.na(rng))) stop("bay_zip_range must be like '940-951'")

h <- readRDS(in_path)
if (!"zip" %in% names(h)) stop("harmonized file has no 'zip' column.")

pfx <- suppressWarnings(as.integer(substr(h$zip, 1L, 3L)))
h$bay_area <- !is.na(pfx) & pfx >= rng[1L] & pfx <= rng[2L]

cat(sprintf("bay_area (ZIP prefix %d-%d):\n", rng[1L], rng[2L]))
cat(sprintf("  TRUE  %d\n", sum(h$bay_area)))
cat(sprintf("  FALSE %d\n", sum(!h$bay_area)))
cat(sprintf("  NA    %d\n", sum(is.na(h$bay_area))))

saveRDS(h, in_path)
cat("Updated: ", in_path, "\n", sep = "")
