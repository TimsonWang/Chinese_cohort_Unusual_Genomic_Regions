#!/usr/bin/env bash
# ============================================================
# 04_rename_contigs.sh -- rename contigs "chrN" -> "N"
# (bcftools annotate --rename-chrs), as expected by the
# ArchaicSeeker input VCFs
# Usage: source env.sh && bash 04_rename_contigs.sh
# ============================================================
set -euo pipefail
cd "$MERGED_DIR"

# contig renaming map: chr1-22 -> 1-22
MAPPING_FILE="rename_chr_map.txt"
> "$MAPPING_FILE"
for chr in {1..22}; do
  echo "chr${chr} ${chr}" >> "$MAPPING_FILE"
done

for chr in {1..22}; do
  input="sorted_chr${chr}_merged.vcf.gz"
  output="sorted_chr${chr}_merged_nochr.vcf.gz"
  if [[ -f "$output" ]]; then echo "== $output already exists, skipping"; continue; fi
  if [[ ! -f "$input" ]]; then echo "Warning: $input not found, skipping"; continue; fi

  echo "Renaming contigs chr${chr} ..."
  "$BCFTOOLS" annotate --rename-chrs "$MAPPING_FILE" "$input" -Oz -o "$output"
  "$BCFTOOLS" index -t "$output" --threads "$THREADS"
  echo "Finished chr${chr} -> $output"
done
echo "Done -> $MERGED_DIR/sorted_chr*_merged_nochr.vcf.gz"
