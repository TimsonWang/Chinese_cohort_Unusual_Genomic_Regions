#!/usr/bin/env bash
# ============================================================
# 00_liftover_hg38_to_hg19.sh -- lift the phased per-chromosome
# study VCFs from GRCh38 to hg19 (CrossMap), coordinate-sort, keep
# autosomes chr1-22, and index
# Usage: source env.sh && bash 00_liftover_hg38_to_hg19.sh
# ============================================================
set -euo pipefail
mkdir -p "$LIFTOVER_DIR"
cd "$LIFTOVER_DIR"

# comma-separated target list for bcftools view -r
chr_list=$(echo chr{1..22} | tr ' ' ',')

for chr in {1..22}; do
  input="${PHASED_DIR}/07_phased_chr${chr}_renamed.vcf.gz"
  output="07_phased_chr${chr}_hg19_sorted_chr1-22.vcf.gz"
  if [[ -f "$output" ]]; then echo "== $output already exists, skipping"; continue; fi
  if [[ ! -f "$input" ]]; then echo "Warning: $input not found, skipping"; continue; fi

  echo "Processing chr${chr} ..."
  tmp_vcf="tmp_${chr}.vcf"
  tmp_vcfgz="tmp_${chr}.vcf.gz"
  tmp_sorted="tmp_${chr}_sorted.vcf.gz"

  # 1. CrossMap liftover (uncompressed VCF output)
  if ! "$CROSSMAP" vcf "$CHAIN" "$input" "$HG19_REF" "$tmp_vcf"; then
    echo "Warning: CrossMap failed for chr${chr}, skipping" >&2
    rm -f "$tmp_vcf"
    continue
  fi

  # 2. bgzip compression
  if ! "$BGZIP" "$tmp_vcf"; then
    echo "Warning: bgzip failed for chr${chr}, skipping" >&2
    continue
  fi

  # 3. coordinate sort
  if ! "$BCFTOOLS" sort "$tmp_vcfgz" -Oz -o "$tmp_sorted"; then
    echo "Warning: bcftools sort failed for chr${chr}, skipping" >&2
    rm -f "$tmp_vcfgz"
    continue
  fi

  # 4. index (needed by bcftools view -r)
  "$BCFTOOLS" index -t "$tmp_sorted" --threads "$THREADS"

  # 5. keep autosomes chr1-22 only
  if ! "$BCFTOOLS" view -r "$chr_list" "$tmp_sorted" -Oz -o "$output" --threads "$THREADS"; then
    echo "Warning: bcftools view failed for chr${chr}, skipping" >&2
    rm -f "$tmp_vcfgz" "$tmp_sorted" "${tmp_sorted}.tbi"
    continue
  fi

  # 6. index the final output
  "$BCFTOOLS" index -t "$output" --threads "$THREADS"

  # 7. clean up temporary files
  rm -f "$tmp_vcfgz" "$tmp_sorted" "${tmp_sorted}.tbi"

  echo "Finished chr${chr} -> $output"
done
echo "Done -> $LIFTOVER_DIR/07_phased_chr*_hg19_sorted_chr1-22.vcf.gz"
