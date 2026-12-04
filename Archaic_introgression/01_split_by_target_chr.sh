#!/usr/bin/env bash
# ============================================================
# 01_split_by_target_chr.sh -- split every liftover output by
# target autosome (bcftools view -r), producing one file per
# source-chromosome x target-chromosome combination
# Usage: source env.sh && bash 01_split_by_target_chr.sh
# ============================================================
set -euo pipefail
shopt -s nullglob
mkdir -p "$SPLIT_DIR"

for infile in "$LIFTOVER_DIR"/07_phased_chr*_hg19_sorted_chr1-22.vcf.gz; do
  base=$(basename "$infile" .vcf.gz)
  # source chromosome number, e.g. 18 from 07_phased_chr18_hg19_sorted_chr1-22
  src=$(echo "$base" | sed -E 's/.*chr([0-9]+)_.*/\1/')
  if [[ -z "$src" ]]; then
    echo "Warning: cannot extract chromosome number from $infile, skipping"
    continue
  fi

  # extract every autosome from this source file (parallel per target)
  for chr in {1..22}; do
    outfile="$SPLIT_DIR/chr${src}_chr${chr}.vcf.gz"
    if [[ -f "$outfile" ]]; then continue; fi
    echo "Extracting chr${chr} from $base"
    "$BCFTOOLS" view -r "chr${chr}" "$infile" -Oz -o "$outfile" --threads "$THREADS" &
  done
  wait

  # index the split files (required by bcftools concat -a in step 02)
  for chr in {1..22}; do
    outfile="$SPLIT_DIR/chr${src}_chr${chr}.vcf.gz"
    if [[ -s "$outfile" && ! -f "${outfile}.tbi" ]]; then
      "$BCFTOOLS" index -t "$outfile" --threads "$THREADS" &
    fi
  done
  wait
done
echo "Done -> $SPLIT_DIR/chr*_chr*.vcf.gz"
