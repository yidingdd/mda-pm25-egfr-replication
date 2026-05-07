#!/usr/bin/env bash
# =============================================================================
# pipeline/run.sh — one-cohort replication driver
#
# Runs the full replication grid:
#   Table 1  →  Primary association  →  EGFR subtype  →
#   Exposure-response  →  Component/SuSiE fine-mapping
#
# Each step is executed once per exposure window listed in the YAML's
# cohort.exposure_windows (e.g. all_years, yt_5_10, yt_0_10, yd_5_10).
# Smoking stratification (all / never / ever) is handled inside each script
# except when `smoking=TRUE|FALSE` is passed as an extra arg.
#
# Usage:
#   bash pipeline/run.sh <config.yml> [key=value ...]
#
# Any extra key=value args are forwarded to every analysis script as
# additional subset criteria (e.g. ancestry=EUR, all_clear=TRUE,
# is_primary_biopsy=TRUE, isNYNJ=FALSE).
#
# All plots: high-resolution JPG (600 dpi); switch with plot_format=pdf.
# =============================================================================

set -euo pipefail

if [ $# -lt 1 ]; then
  echo "Usage: bash pipeline/run.sh <config.yml> [key=value ...]"
  echo ""
  echo "Examples:"
  echo "  bash pipeline/run.sh analysis/default/dfci_profile.yml ancestry=EUR"
  echo "  bash pipeline/run.sh analysis/mskcc/msk.yml ancestry=EUR all_clear=TRUE"
  exit 1
fi

CFG="$1"; shift
EXTRA_ARGS="$*"

# Locate scripts: this script's directory is the canonical pipeline dir.
PIPE_DIR="$(cd "$(dirname "$0")" && pwd)"
RSCRIPT="${RSCRIPT:-$(command -v Rscript)}"
export RSCRIPT_PIPELINE_DIR="$PIPE_DIR"

PLOT_FMT="plot_format=jpg"

# Read the list of windows from the YAML. all_years is the fallback when the
# block is absent.
WINDOWS=$("$RSCRIPT" --vanilla -e 'cfg <- yaml::read_yaml(commandArgs(TRUE)[1]); ew <- cfg$cohort$exposure_windows; if (is.null(ew) || length(ew) == 0L) cat("all_years") else cat(paste(vapply(ew, function(w) w$name, character(1L)), collapse=" "))' "$CFG")

echo "============================================================"
echo "PM2.5-EGFR replication pipeline"
echo "Config   : $CFG"
echo "Windows  : $WINDOWS"
echo "Extra    : $EXTRA_ARGS"
echo "Pipeline : $PIPE_DIR"
echo "Started  : $(date)"
echo "============================================================"

# ---------------------------------------------------------------------------
# Step 0: Harmonize (runs once; precomputes all windows into harmonized.rds)
# ---------------------------------------------------------------------------
echo ""
echo "── Step 0: Harmonize ──────────────────────────────────────"
"$RSCRIPT" "$PIPE_DIR/00-harmonize.R" "$CFG"

# Helper: run a step with window= and $EXTRA_ARGS.
run_step () {
  local script="$1"; shift
  local win="$1"; shift
  echo ""
  echo "── $script  [window=$win] ────────────────────────────────"
  "$RSCRIPT" "$PIPE_DIR/$script" "$CFG" window="$win" "$@" $EXTRA_ARGS $PLOT_FMT
}

# Whether smoking was pre-specified; if so, single stratum; else loop all/ever/never.
case " $EXTRA_ARGS " in
  *" smoking="*) SMOKING_PRESET=1 ;;
  *)              SMOKING_PRESET=0 ;;
esac

# ---------------------------------------------------------------------------
# For each window, run the full analysis grid
# ---------------------------------------------------------------------------
for W in $WINDOWS; do
  # Step 1: Table 1 (stratified by PM2.5 >9 / <=9)
  run_step 01-table1.R "$W"

  # Step 2: Primary association (all smoking + never + ever unless preset)
  run_step 02-primary_association.R "$W" outcome=egfr
  if [ "$SMOKING_PRESET" = "0" ]; then
    run_step 02-primary_association.R "$W" outcome=egfr smoking=FALSE
    run_step 02-primary_association.R "$W" outcome=egfr smoking=TRUE
  fi

  # Step 3: EGFR subtype (binary + continuous exposure)
  for EXP in pm25_cat9 pm25; do
    run_step 03-subtype.R "$W" exposure=$EXP
  done

  # Step 4: Exposure-response (always produces all+smoker+never combined
  #         plot unless smoking is preset, in which case single stratum)
  run_step 04-exposure_response.R "$W" outcome=egfr

  # Step 5: Component analysis + SuSiE
  run_step 05-components.R "$W" outcome=egfr
  if [ "$SMOKING_PRESET" = "0" ]; then
    run_step 05-components.R "$W" outcome=egfr smoking=FALSE
    run_step 05-components.R "$W" outcome=egfr smoking=TRUE
  fi

  # Step 6: Delta decomposition (geographic vs within-ZIP temporal).
  # Skipped automatically for window=all_years (no delta defined).
  if [ "$W" != "all_years" ]; then
    run_step 06-delta.R "$W" outcome=egfr
    if [ "$SMOKING_PRESET" = "0" ]; then
      run_step 06-delta.R "$W" outcome=egfr smoking=FALSE
      run_step 06-delta.R "$W" outcome=egfr smoking=TRUE
    fi
  fi
done

echo ""
echo "============================================================"
echo "ALL STEPS COMPLETE"
echo "Finished: $(date)"
echo "============================================================"
