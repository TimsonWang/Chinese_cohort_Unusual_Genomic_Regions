#!/usr/bin/env bash
# ============================================================
# 07_compute_introgression_freq.sh -- compute population-level
# introgression frequencies from the ArchaicSeeker per-chromosome
# .seg outputs: per-base frequency = coverage/2n, high-frequency
# regions at frequency > 0.3 and length >= 15 kb, plus the
# per-individual archaic ancestry summary from the combined .sum
# Usage: source env.sh && bash 07_compute_introgression_freq.sh
# ============================================================
set -euo pipefail
SCRIPT_DIR="${SCRIPT_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}"
cd "$WORK"

if [[ ! -f "$SUM_FILE" ]]; then echo "ERROR: $SUM_FILE not found" >&2; exit 1; fi

for chr in {1..22}; do
  seg="CNRP${chr}.seg"
  out="CNRP${chr}.highfreq_combined.tsv"
  if [[ -f "$out" ]]; then echo "== $out already exists, skipping"; continue; fi
  if [[ ! -f "$seg" ]]; then echo "Warning: $seg not found, skipping"; continue; fi

  echo "Computing introgression frequencies for chr${chr} ..."
  "$RSCRIPT" "$SCRIPT_DIR/R/compute_introgression_freq.R" "$SUM_FILE" "$seg"
done
echo "Done -> $WORK/CNRP*.highfreq_*.tsv"
