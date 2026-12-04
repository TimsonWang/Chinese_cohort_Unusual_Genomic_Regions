#!/usr/bin/env bash
# ============================================================
# 02_concat_target_chr.sh -- assemble complete per-chromosome VCFs:
# for each target autosome, concatenate the per-source-chromosome
# split files in source order (bcftools concat -a)
# Usage: source env.sh && bash 02_concat_target_chr.sh
# ============================================================
set -euo pipefail
mkdir -p "$MERGED_DIR"
cd "$SPLIT_DIR"

for t_chr in {1..22}; do
  target="chr${t_chr}"
  outfile="$MERGED_DIR/${target}_merged.vcf.gz"
  if [[ -f "$outfile" ]]; then echo "== $outfile already exists, skipping"; continue; fi
  echo "Concatenating $target ..."

  # collect the split files of this target chromosome in source order
  file_list=()
  for s_chr in {1..22}; do
    infile="chr${s_chr}_${target}.vcf.gz"
    if [[ -f "$infile" && -s "$infile" ]]; then
      file_list+=("$infile")
    else
      echo "  Warning: $infile missing or empty, skipped"
    fi
  done
  if [[ ${#file_list[@]} -eq 0 ]]; then
    echo "  No input files for $target, skipped"
    continue
  fi

  list_file=$(mktemp)
  printf "%s\n" "${file_list[@]}" > "$list_file"
  echo "  Concatenating ${#file_list[@]} files -> $outfile"
  "$BCFTOOLS" concat -a -f "$list_file" -Oz -o "$outfile"
  rm -f "$list_file"
done

# index the concatenated outputs
for t_chr in {1..22}; do
  outfile="$MERGED_DIR/chr${t_chr}_merged.vcf.gz"
  if [[ -s "$outfile" && ! -f "${outfile}.tbi" ]]; then
    "$BCFTOOLS" index -t "$outfile" --threads "$THREADS" &
  fi
done
wait
echo "Done -> $MERGED_DIR/chr*_merged.vcf.gz"
