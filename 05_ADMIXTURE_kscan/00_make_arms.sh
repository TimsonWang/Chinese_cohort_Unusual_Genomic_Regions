# ============================================================
# 00_make_arms.sh -- build the two analysis arms as PLINK BED files
#
#   arm_full : all autosomal SNPs of the QC'd unrelated panel
#   arm_exreg: the same panel after removing the region SNPs
#
# Both arms are built SNPs-only, biallelic, chromosomes 1-22, and
# without a .pop file, so ADMIXTURE runs in unsupervised mode.
#
# Usage: Rscript-free; paths from env.sh
# ============================================================
set -euo pipefail
mkdir -p "$RESULTS_DIR"
cd "$RESULTS_DIR"

$PLINK2 --pfile "$PFILE" --snps-only just-acgt --chr 1-22 --max-alleles 2 \
  --make-bed --out arm_full
$PLINK2 --pfile "$PFILE" --exclude "$REGION_SNPS" --snps-only just-acgt --chr 1-22 \
  --max-alleles 2 --make-bed --out arm_exreg
echo "before pruning: full $(wc -l < arm_full.bim) | exreg $(wc -l < arm_exreg.bim) SNPs | $(wc -l < arm_full.fam) samples"
echo "Done -> arm_full and arm_exreg BED files"
