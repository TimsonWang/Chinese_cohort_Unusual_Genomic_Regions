#!/usr/bin/env bash
# =============================================================================
# plink2_conditioned_regions.sh
#
# Generate a conditional genotype set for region re-identification: variants
# inside the difficult regions (overlap_difficult_full.nochr.bed, produced by
# overlap_stratifications.R) are excluded, and the remaining variants are
# thinned to a --bp-space grid. The output PGEN set is the input for the
# Find_region step; regions identified from it are the conditional-corrected
# regions.
#
# Usage:
#   ./plink2_conditioned_regions.sh \
#       -e <difficult_regions.bed> -p <pfile_prefix> -o <output_prefix> [-b bp_space] [-x plink2_bin]
#
# Requires: plink2 (https://www.cog-genomics.org/plink/2.0/)
# =============================================================================
set -euo pipefail

usage() { sed -n '2,16p' "$0"; exit 1; }

PLINK2=${PLINK2:-plink2}
EXCLUDE=${EXCLUDE:-overlap_difficult_full.nochr.bed}
PFILE=${PFILE:-qc_unrelated}          # plink2 --pfile prefix (qc pass from 01_QC)
OUT=${OUT:-New_Region_Conditioned_full}
BPSPACE=${BPSPACE:-2000}

while getopts "e:p:o:b:x:h" opt; do
  case $opt in
    e) EXCLUDE=$OPTARG ;;
    p) PFILE=$OPTARG ;;
    o) OUT=$OPTARG ;;
    b) BPSPACE=$OPTARG ;;
    x) PLINK2=$OPTARG ;;
    *) usage ;;
  esac
done

"$PLINK2" \
  --bp-space "$BPSPACE" \
  --exclude range "$EXCLUDE" \
  --make-pgen \
  --out "$OUT" \
  --pfile "$PFILE"

echo "== done: ${OUT}.pgen / ${OUT}.pvar / ${OUT}.psam =="
echo "   use these files as input to the Find_region step;"
echo "   regions identified from them are the conditional-corrected regions"
