#!/usr/bin/env bash
# ============================================================
# 01_initial_filter.sh -- initial variant filter (input set for
# the sample-QC step): SNPs only, just ACGT, max 2 alleles,
# variant missingness <= 10%, MAF >= 1%
# Usage: source env.sh && bash 01_initial_filter.sh
# ============================================================
set -euo pipefail
cd "$WORK"
if [[ ! -f 01_king_input.bed ]]; then
  "$PLINK2" --pfile "$OUT_DIR/CNRP_hg38" \
    --snps-only just-acgt --max-alleles 2 \
    --geno 0.1 --maf 0.01 \
    --make-bed --out 01_king_input --threads "$THREADS" --memory "$MEMORY"
else echo "01_king_input already exists, skipping"; fi
echo "Done -> $WORK/01_king_input.bed/.bim/.fam"
