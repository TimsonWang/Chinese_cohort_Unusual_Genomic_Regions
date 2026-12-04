#!/usr/bin/env bash
# ============================================================
# 04b_norm.sh -- normalize the renamed per-chromosome VCFs for
# ArchaicSeeker: remove duplicate records (bcftools norm -d all),
# producing the sorted_chr${chr}_merged_nochr_norm-d.vcf.gz files
# consumed by step 06 (ArchaicSeeker requires strictly increasing,
# non-duplicated biallelic SNP positions with reference alleles
# matching the ancestral states)
# Usage: source env.sh && bash 04b_norm.sh
# ============================================================
set -euo pipefail
cd "$MERGED_DIR"

for chr in {1..22}; do
  input="sorted_chr${chr}_merged_nochr.vcf.gz"
  output="sorted_chr${chr}_merged_nochr_norm-d.vcf.gz"
  if [[ -f "$output" ]]; then echo "== $output already exists, skipping"; continue; fi
  if [[ ! -f "$input" ]]; then echo "Warning: $input not found, skipping"; continue; fi

  echo "Normalizing chr${chr} ..."
  "$BCFTOOLS" norm -d all -Oz -o "$output" "$input"
  "$BCFTOOLS" index -t "$output" --threads "$THREADS"
  echo "Finished chr${chr} -> $output"
done
echo "Done -> $MERGED_DIR/sorted_chr*_merged_nochr_norm-d.vcf.gz"
