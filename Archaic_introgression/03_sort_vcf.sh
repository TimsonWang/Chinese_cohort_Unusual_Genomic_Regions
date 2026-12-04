#!/usr/bin/env bash
# ============================================================
# 03_sort_vcf.sh -- coordinate-sort the concatenated
# per-chromosome VCFs (bcftools sort)
# Usage: source env.sh && bash 03_sort_vcf.sh
# ============================================================
set -euo pipefail
shopt -s nullglob
cd "$MERGED_DIR"

for file in chr*_merged.vcf.gz; do
  sorted="sorted_${file}"
  if [[ -f "$sorted" ]]; then echo "== $sorted already exists, skipping"; continue; fi
  echo "Sorting $file ..."
  "$BCFTOOLS" sort "$file" -o "$sorted" -Oz &
done
wait
echo "Done -> $MERGED_DIR/sorted_chr*_merged.vcf.gz"
