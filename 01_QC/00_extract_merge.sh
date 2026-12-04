#!/usr/bin/env bash
# ============================================================
# 00_extract_merge.sh -- extract the target samples from the
# per-chromosome VCFs and concatenate the 22 autosomes into one
# pgen set (CNRP_hg38).
# The original run executed the same plink2 command manually for
# each of the 22 autosomes; this script automates the identical
# command over a list of per-chromosome VCF paths.
# Usage: source env.sh && bash 00_extract_merge.sh
# ============================================================
set -euo pipefail
mkdir -p "$WORK"

# ---- [1/2] per-chromosome extraction (identical command for every chromosome) ----
: > "$WORK/merge_list.txt"
n=0
while IFS= read -r INPUT; do
  [[ -n "$INPUT" ]] || continue
  n=$((n+1))
  OUT_PREFIX="$OUT_DIR/CNRP_chr${n}"         # n follows the chromosome order of VCF_LIST
  if [[ ! -f "${OUT_PREFIX}.pgen" ]]; then
    echo "[extract] chromosome ${n}: $(basename "$INPUT")"
    "$PLINK2" --vcf "$INPUT" \
      --keep "$SAMPLE_LIST" \
      --out "$OUT_PREFIX" \
      --make-pgen \
      --threads "$THREADS" \
      --vcf-half-call missing \
      --memory 55000 \
      --set-all-var-ids '@_#_$r_$a' --new-id-max-allele-len 100 missing
  else echo "[extract] chromosome ${n} already exists, skipping"; fi
  echo "$OUT_PREFIX" >> "$WORK/merge_list.txt"
done < "$VCF_LIST"

# ---- [2/2] concatenate the 22 autosomes ----
if [[ ! -f "$OUT_DIR/CNRP_hg38.pgen" ]]; then
  "$PLINK2" --pmerge-list "$WORK/merge_list.txt" \
    --make-pgen \
    --out "$OUT_DIR/CNRP_hg38" \
    --threads "$MERGE_THREADS" --memory "$MERGE_MEMORY"
else echo "[merge] CNRP_hg38 already exists, skipping"; fi
echo "Done -> $OUT_DIR/CNRP_hg38.pgen/.pvar/.psam"
