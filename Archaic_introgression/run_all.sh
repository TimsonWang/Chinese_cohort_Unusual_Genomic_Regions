#!/usr/bin/env bash
# ============================================================
# run_all.sh -- archaic-introgression pipeline (ArchaicSeeker 2.0)
# Usage: source env.sh && bash run_all.sh [START_STEP]
#   1 = 00_liftover_hg38_to_hg19 (CrossMap hg38 -> hg19, sort, keep chr1-22)
#   2 = 01_split_by_target_chr   (split each liftover output by target autosome)
#   3 = 02_concat_target_chr     (concatenate per target chromosome)
#   4 = 03_sort_vcf              (bcftools sort -> sorted_chrN_merged.vcf.gz)
#   5 = 04_rename_contigs        (chrN -> N -> sorted_chrN_merged_nochr.vcf.gz)
#   6 = 05_create_seeker_input   (per-chromosome ArchaicSeeker .par files)
#   7 = 06_run_archaicseeker     (ArchaicSeeker 2.0, chr1-22 -> CNRP${chr})
#   8 = 07_compute_introgression_freq (high-frequency regions from .seg)
# Skipped steps require their outputs to already exist (breakpoint-safe).
# ============================================================
set -euo pipefail
export SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
START=${1:-1}
step() { # $1=threshold $2=script
  local n="$1"; shift
  local f="$1"; shift
  if [[ $START -le $n ]]; then
    bash "$SCRIPT_DIR/$f" "$@"
  else echo "== skipping $f (START_STEP=$START)"; fi
}
mkdir -p "$WORK"
cd "$WORK"
step 1 00_liftover_hg38_to_hg19.sh
step 2 01_split_by_target_chr.sh
step 3 02_concat_target_chr.sh
step 4 03_sort_vcf.sh
step 5 04_rename_contigs.sh
step 6 05_create_seeker_input.sh
step 7 06_run_archaicseeker.sh
step 8 07_compute_introgression_freq.sh
echo "=== run_all finished (START_STEP=$START) ==="
