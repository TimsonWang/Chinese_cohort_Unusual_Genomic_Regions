#!/usr/bin/env bash
# ============================================================
# 06_run_archaicseeker.sh -- run ArchaicSeeker 2.0 on each autosome
# (chr1-22); per-chromosome outputs are written as CNRP${chr}*
# Usage: source env.sh && bash 06_run_archaicseeker.sh
# ============================================================
set -euo pipefail
cd "$WORK"

FAIL=0
for chr in {1..22}; do
  echo "========================================"
  echo "Running chromosome ${chr} ..."
  echo "========================================"

  if "$SEEKER" \
      -v "$PAR_DIR/vcf${chr}.par" \
      -r "$PAR_DIR/remap${chr}.par" \
      -m "$MODEL" \
      -X "$PAR_DIR/outgroup${chr}.par" \
      -p "$POP" \
      -A "$PAR_DIR/anc${chr}.par" \
      -o "CNRP${chr}"; then
    echo "Chromosome ${chr} finished successfully."
  else
    echo "ERROR: Chromosome ${chr} failed!" >&2
    FAIL=$((FAIL + 1))
  fi
done

if [[ $FAIL -gt 0 ]]; then
  echo "ERROR: $FAIL chromosome(s) failed" >&2
  exit 1
fi
echo "All chromosomes processed."
