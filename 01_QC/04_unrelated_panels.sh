#!/usr/bin/env bash
# ============================================================
# 04_unrelated_panels.sh -- two variant panels on the unrelated
# samples:
#   04a full panel   -- geno 0.05 only (full-variant panel)
#   04b QC panel     -- geno 0.05 + MAF 0.05 + HWE 1e-8
#                       (used for PCA / GWAS / ADMIXTURE)
# Usage: source env.sh && bash 04_unrelated_panels.sh
# ============================================================
set -euo pipefail
cd "$WORK"
if [[ ! -f 04a_unrelated_full.pgen ]]; then
  "$PLINK2" --pfile "$OUT_DIR/CNRP_hg38" \
    --keep 03_unrelated.list \
    --snps-only just-acgt --max-alleles 2 --geno 0.05 \
    --make-pgen --out 04a_unrelated_full --threads "$THREADS" --memory "$MEMORY"
else echo "04a_unrelated_full already exists, skipping"; fi
if [[ ! -f 04b_unrelated_qc.pgen ]]; then
  "$PLINK2" --pfile "$OUT_DIR/CNRP_hg38" \
    --keep 03_unrelated.list \
    --snps-only just-acgt --max-alleles 2 \
    --geno 0.05 --maf 0.05 --hwe 1e-8 \
    --make-pgen --out 04b_unrelated_qc --threads "$THREADS" --memory "$MEMORY"
else echo "04b_unrelated_qc already exists, skipping"; fi
echo "Done -> $WORK/04a_unrelated_full.pgen, 04b_unrelated_qc.pgen"
