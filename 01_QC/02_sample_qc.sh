#!/usr/bin/env bash
# ============================================================
# 02_sample_qc.sh -- sample QC on missingness and heterozygosity
# per-sample missingness and heterozygosity F are computed on
# 01_king_input; samples with F_MISS > 0.05 or F outside
# mean +/- 3 SD (thresholds defined in R/02_bad_sample.R) are
# removed
# Usage: source env.sh && bash 02_sample_qc.sh
# ============================================================
set -euo pipefail
cd "$WORK"
if [[ ! -f 02_king_input_clean.bed ]]; then
  "$PLINK2" --bfile 01_king_input --missing --out 02_sample_missing
  "$PLINK2" --bfile 01_king_input --het --out 02_sample_het
  "$RSCRIPT" "$SCRIPT_DIR/R/02_bad_sample.R"   # writes 02_bad_samples.list
  wc -l 02_bad_samples.list
  "$PLINK2" --bfile 01_king_input --remove 02_bad_samples.list --make-bed \
    --out 02_king_input_clean --threads "$THREADS"
else echo "02_king_input_clean already exists, skipping"; fi
echo "Done -> $WORK/02_king_input_clean.bed/.bim/.fam"
