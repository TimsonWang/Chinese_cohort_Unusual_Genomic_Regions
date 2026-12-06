#!/usr/bin/env bash
# ============================================================
# run_all.sh -- East Asian selection gene-evidence pipeline
# Usage: source env.sh && bash run_all.sh [START_STEP]
#   1 = 00_prepare_regions  (Table 1 -> regions.tsv, bp coordinates)
#   2 = 01_region_genes     (regions x GENCODE v47 basic -> tableS3_reconstructed)
#   3 = 02_build_catalog    (PopHumanScan Table S2 -> evidence_catalog)
#   4 = 03_map_intersect    (symbol -> Ensembl mapping, alias rescue,
#                            region-gene intersection -> tableS4/S5_reconstructed)
#   5 = 04_compare_original (row-level comparison with the original
#                            TableS3/S4/S5 -> comparison_report.md)
# Skipped steps require their outputs to already exist (breakpoint-safe).
# ============================================================
set -euo pipefail
export SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
START=${1:-1}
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
mkdir -p "$RESULTS_DIR"
step 1 00_prepare_regions.R
step 2 01_region_genes.R
step 3 02_build_catalog.R
step 4 03_map_intersect.R
step 5 04_compare_original.R
echo "=== run_all finished (START_STEP=$START) ==="
