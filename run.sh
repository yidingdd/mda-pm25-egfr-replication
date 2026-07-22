#!/usr/bin/env bash
# =============================================================================
# MDA replication entry point.
#
# Runs the full primary analysis grid plus 5 pre-specified sensitivity
# scenarios. All scenarios share the SAME config.yml (you only edit one
# file). Sensitivities are derived at runtime by patching specific YAML
# fields and writing temp configs to the output directory.
#
# Usage:
#   1. conda env create -f environment.yml   (one-time, ~10 min)
#   2. conda activate mda-pm25
#   3. Edit config.yml: cohort.paths.raw_data → your curated cohort RDS,
#      and verify variables: column-name mappings match your raw data
#   4. ./run.sh
#
# Outputs (under output/):
#   primary/                       — primary analysis (no temporal-trend
#                                    adjustment, full cohort)
#   sensitivity_year_diag_adj/     — primary + YEAR_DIAG in covariates
#   sensitivity_houston_adj/       — primary + isHouston in covariates
#   stratified_houston/            — primary, restricted to Houston metro
#   stratified_nonhouston/         — primary, restricted to non-Houston
#   consistent_n_yd_0_10/          — primary, restricted to patients with
#                                    valid yd_0_10 window (consistent N
#                                    across all windows)
#   stratified_texas/              — primary, restricted to Texas (ZIP 750-799)
#   stratified_nontexas/           — primary, restricted to non-Texas
#   stratified_no_flagship/        — primary, EXCLUDING patients within 10 miles
#                                    of the MD Anderson flagship (TMC, 77030)
#
# Final output: mda_outputs_<DATE>.tar.gz
#   - excludes harmonized.rds, cohort RDS, and any other patient-level files
# =============================================================================

set -uo pipefail
# NOTE: -e is intentionally NOT set so a failure in one scenario (e.g.
# n=0 in a stratified subset) doesn't halt the rest. Each scenario's
# exit code is captured and surfaced at the end.

PKG_ROOT="$(cd "$(dirname "$0")" && pwd)"
cd "$PKG_ROOT"

CFG="config.yml"
PIPE="$PKG_ROOT/pipeline"
DATE=$(date +%Y%m%d)
TARBALL="mda_outputs_${DATE}.tar.gz"
TMP_DIR="output/_tmp_configs"
mkdir -p output "$TMP_DIR"

# --- Pre-flight checks ------------------------------------------------------
test -f "$CFG"                                || { echo "ERROR: $CFG not found"; exit 1; }
test -d "$PIPE"                               || { echo "ERROR: pipeline/ not found"; exit 1; }
test -f "data/zip_exposure_2000_2019.rds"     || { echo "ERROR: data/zip_exposure_2000_2019.rds missing"; exit 1; }
test -f "data/00-ses2.rds"                    || { echo "ERROR: data/00-ses2.rds missing"; exit 1; }
test -d "data/intermediate"                   || { echo "ERROR: data/intermediate/ (component sidecars) missing"; exit 1; }

RAW=$(Rscript --vanilla -e 'cat(yaml::read_yaml("config.yml")$cohort$paths$raw_data)')
test -f "$RAW" || { echo "ERROR: cohort.paths.raw_data ($RAW) not found. Edit config.yml."; exit 1; }

echo "============================================================"
echo "MDA replication pipeline"
echo "Package root  : $PKG_ROOT"
echo "Config        : $CFG"
echo "Raw cohort    : $RAW"
echo "Started       : $(date)"
echo "============================================================"

# --- Config-derivation helper ----------------------------------------------
# Generates a derived YAML by patching specific fields. Args:
#   $1: out_path (path to write the derived YAML)
#   $2: output_subdir (under output/)
#   $3: extra_technical_vars (space-sep list to append; "" for none)
#   $4: enable_isHouston_avail (0 or 1)
gen_config () {
  local out_path="$1"; local outdir="$2"
  local extra_tech="$3"; local enable_isHouston="$4"
  Rscript --vanilla -e "
    suppressPackageStartupMessages(library(yaml))
    cfg <- read_yaml('config.yml')
    cfg\$cohort\$paths\$output <- 'output/${outdir}'
    extra <- strsplit('${extra_tech}', ' ', fixed = TRUE)[[1]]
    extra <- extra[nzchar(extra)]
    if (length(extra)) cfg\$cohort\$technical_variables <- unique(c(cfg\$cohort\$technical_variables, extra))
    if ('${enable_isHouston}' == '1') cfg\$cohort\$covariate_availability\$isHouston <- TRUE
    write_yaml(cfg, '${out_path}')
  "
}

# --- Scenario runner with exit-code capture ---------------------------------
# Parallel indexed arrays for label/rc tracking. Avoids associative-array
# pitfalls (bash sometimes mis-parses "4_houston" as arithmetic).
SCENARIO_LABELS=()
SCENARIO_CODES=()
run_scenario () {
  local label="$1"; local cfg="$2"; shift 2; local extra_args="$*"
  echo ""
  echo "── $label ──"
  set +e
  bash "$PIPE/_run_internal.sh" "$cfg" $extra_args 2>&1 | tee "output/run_${label}_${DATE}.log"
  local rc=${PIPESTATUS[0]}
  set -uo pipefail
  SCENARIO_LABELS+=("$label")
  SCENARIO_CODES+=("$rc")
  if [ "$rc" -ne 0 ]; then
    echo "WARNING: $label exited with code $rc — continuing to next scenario."
  fi
}

# --- Run 1: Primary ---------------------------------------------------------
run_scenario "1_primary" "$CFG"

# --- Run 2: Sensitivity — YEAR_DIAG adjusted --------------------------------
gen_config "$TMP_DIR/c2_year_diag_adj.yml" "sensitivity_year_diag_adj" "YEAR_DIAG" "0"
run_scenario "2_year_diag_adj" "$TMP_DIR/c2_year_diag_adj.yml"

# --- Run 3: Sensitivity — isHouston adjusted --------------------------------
gen_config "$TMP_DIR/c3_houston_adj.yml" "sensitivity_houston_adj" "isHouston" "1"
run_scenario "3_houston_adj" "$TMP_DIR/c3_houston_adj.yml"

# --- Run 4: Stratified — Houston only ---------------------------------------
gen_config "$TMP_DIR/c4_houston.yml" "stratified_houston" "" "0"
run_scenario "4_houston" "$TMP_DIR/c4_houston.yml" isHouston=TRUE

# --- Run 5: Stratified — non-Houston ----------------------------------------
gen_config "$TMP_DIR/c5_nonhouston.yml" "stratified_nonhouston" "" "0"
run_scenario "5_nonhouston" "$TMP_DIR/c5_nonhouston.yml" isHouston=FALSE

# --- Run 6: Consistent-N cohort (has_yd_0_10) -------------------------------
gen_config "$TMP_DIR/c6_consistent_n.yml" "consistent_n_yd_0_10" "" "0"
run_scenario "6_consistent_n" "$TMP_DIR/c6_consistent_n.yml" has_yd_0_10=TRUE

# --- Run 7: Stratified — Texas only -----------------------------------------
gen_config "$TMP_DIR/c7_texas.yml" "stratified_texas" "" "0"
run_scenario "7_texas" "$TMP_DIR/c7_texas.yml" isTexas=TRUE

# --- Run 8: Stratified — non-Texas ------------------------------------------
gen_config "$TMP_DIR/c8_nontexas.yml" "stratified_nontexas" "" "0"
run_scenario "8_nontexas" "$TMP_DIR/c8_nontexas.yml" isTexas=FALSE

# --- Run 9: Hospital-proximity exclusion ------------------------------------
# Drop patients whose ZIP is within 10 miles of the MD Anderson flagship (TMC,
# 77030) — the immediate-catchment / relocate-for-treatment patients.
gen_config "$TMP_DIR/c9_no_flagship.yml" "stratified_no_flagship" "" "0"
run_scenario "9_no_flagship" "$TMP_DIR/c9_no_flagship.yml" near_flagship=FALSE

# --- Per-scenario exit-code summary -----------------------------------------
echo ""
echo "── Scenario summary ──"
n_scenarios=${#SCENARIO_LABELS[@]}
for ((i=0; i<n_scenarios; i++)); do
  label="${SCENARIO_LABELS[$i]}"
  rc="${SCENARIO_CODES[$i]}"
  if [ "$rc" = "0" ]; then echo "  $label: OK"
  else echo "  $label: FAILED (exit $rc) — see output/run_${label}_${DATE}.log"
  fi
done

# --- Pack outputs (exclude any file that may contain patient-level data) ----
echo ""
echo "── Packaging output for return to authors ──"
tar czf "$TARBALL" \
    --exclude='**/harmonized.rds' \
    --exclude='**/harmonized.preYEAR_DIAG.rds' \
    --exclude='**/cohort_mda.rds' \
    --exclude='output/_tmp_configs' \
    config.yml \
    output/

echo ""
ls -lh "$TARBALL"
echo ""
echo "Sanity check (should print no harmonized.rds entries):"
tar tzf "$TARBALL" | grep -i harmonized || echo "  (none — clean)"

echo ""
echo "============================================================"
echo "DONE.  Send $TARBALL back to the authors."
echo "Finished: $(date)"
echo "============================================================"
