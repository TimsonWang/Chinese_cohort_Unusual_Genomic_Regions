#!/usr/bin/env bash
# ============================================================
# run_all.sh -- QC pipeline (unrelated-cohort construction)
# Usage: source env.sh && bash run_all.sh [START_STEP]
#   1 = 00_extract_merge (per-chromosome extraction + pmerge-list)
#   2 = 01_initial_filter (initial variant filter -> 01_king_input)
#   3 = 02_sample_qc      (missingness / heterozygosity -> 02_king_input_clean)
#   4 = 03_king_relatedness (KING --degree 2 -> 03_unrelated.list, 2611 samples)
#   5 = 04_unrelated_panels (04a full / 04b QC panel)
#   6 = 05_sparsify_2kb   (2 kb sparse panel)
# Skipped steps require their outputs to already exist (breakpoint-safe).
# ============================================================
set -euo pipefail
START=${1:-1}
step() { # $1=threshold $2=script $3...=arguments
  local n="$1"; shift
  local f="$1"; shift
  if [[ $START -le $n ]]; then
    case "$f" in
      *.R) Rscript "$f" "$@" ;;
      *)   bash "$f" "$@" ;;
    esac
  else echo "== skipping $f (START_STEP=$START)"; fi
}
mkdir -p "$WORK"
cd "$WORK"
step 1 00_extract_merge.sh
step 2 01_initial_filter.sh
step 3 02_sample_qc.sh
step 4 03_king_relatedness.sh
step 5 04_unrelated_panels.sh
step 6 05_sparsify_2kb.sh
echo "=== run_all finished (START_STEP=$START) ==="
