#!/usr/bin/env bash
# ============================================================
# run_all.sh -- ADMIXTURE K-scan pipeline
# Usage: source env.sh && bash run_all.sh [START_STEP]
#   1 = 00_make_arms          (full + region-excluded BED arms)
#   2 = 01_ld_prune           (shared prune.in, preflight, config fingerprint)
#   3 = 02_run_kscan          (unsupervised ADMIXTURE: KLIST x NSEEDS x 2 arms)
#   4 = 03_stability_analysis (between-arm vs between-seed correlation, CV vs K)
#   5 = 04_plot_Q_barplots    (Q stacked barplots, fixed sample order)
# Skipped steps require their outputs to already exist (breakpoint-safe).
# ============================================================
set -euo pipefail
export SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
START=${1:-1}
mkdir -p "$RESULTS_DIR/logs"
exec > >(tee -a "$RESULTS_DIR/logs/run_all.log") 2>&1
step() { # $1=threshold $2=script
  local n="$1"; shift
  local f="$1"; shift
  if [[ $START -le $n ]]; then
    case "$f" in
      *.R) "$RSCRIPT" "$SCRIPT_DIR/$f" "$@" ;;
      *)   bash "$SCRIPT_DIR/$f" "$@" ;;
    esac
  else echo "== skipping $f (START_STEP=$START)"; fi
}
step 1 00_make_arms.sh
step 2 01_ld_prune.sh
step 3 02_run_kscan.sh
step 4 03_stability_analysis.R
step 5 04_plot_Q_barplots.R
echo "=== run_all finished (START_STEP=$START) ==="
