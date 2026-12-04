#!/usr/bin/env bash
###############################################################################
# smcpp_vcf2smc_one.sh — vcf2smc conversion for one (distinguished index j,
#                        chromosome c) pair of the analysed replicate group
#
# Manual run:   bash smcpp_vcf2smc_one.sh <j> <c>   e.g.: bash smcpp_vcf2smc_one.sh 3 2
# Batch run:    sbatch --array=1-220 smcpp_vcf2smc_one.sh
#               (with no arguments, the mapping is derived from
#                SLURM_ARRAY_TASK_ID:  ID = 1..220 →
#                j = (ID-1)/22 + 1,  c = (ID-1)%22 + 1)
#
# SBATCH suggestion: 2 cores / 8G / minutes per task
#   #SBATCH --cpus-per-task=2
#   #SBATCH --mem=8G
#   #SBATCH --array=1-220
#
# NOTE: the original in-house version looped over 9 replicate groups
#       (array 1-1980); the published analysis used replicate group 2 only,
#       so the replicate dimension is fixed here (REP = 2, array 1-220).
###############################################################################
set -euo pipefail

#----------------------------- Configuration (matches smcpp_prep.sh) ----------
SMC="/path/to/smcpp/bin/smc++"
WORKDIR="/path/to/workdir"
REP=2          # replicate group actually analysed (original design: 9 groups)
N_DIST=10
#------------------------------------------------------------------------------

if [ $# -eq 2 ]; then
  j=$1; c=$2
elif [ $# -eq 0 ] && [ -n "${SLURM_ARRAY_TASK_ID:-}" ]; then
  ID=$SLURM_ARRAY_TASK_ID
  j=$(( (ID-1)/22 + 1 ))
  c=$(( (ID-1)%22 + 1 ))
else
  echo "Usage: bash smcpp_vcf2smc_one.sh <j 1-$N_DIST> <c 1-22>   or sbatch --array=1-$((N_DIST*22))"; exit 1
fi

cd "$WORKDIR"
MASK="mask/smcpp_mask.chr1-22.bed.gz"     # vcf2smc reads the mask with pysam TabixFile; it must be a bgzip+tabix indexed .gz
in_vcf="work/rep_$REP/chr$c.vcf.gz"
out="work/rep_$REP/chr$c.dist$j.smc.gz"

# Skip if already done (idempotent; safe to resubmit)
if [ -s "$out" ]; then
  echo "[vcf2smc] rep=$REP dist=$j chr=$c already exists, skipping"; exit 0
fi

[ -s "$MASK" ] && [ -s "$MASK.tbi" ] || { echo "ERROR: cannot find $MASK or its .tbi index; run smcpp_prep.sh first"; exit 1; }
[ -s "$in_vcf" ] || { echo "ERROR: cannot find $in_vcf; run smcpp_subset_one.sh $c first"; exit 1; }
[ -s "$in_vcf.tbi" ] || { echo "ERROR: cannot find index $in_vcf.tbi"; exit 1; }

# Chromosome length: taken from the sizes file and passed explicitly via --length
# (does not rely on the ##contig lines of the VCF header — the chr2-22 inputs
#  lack them and vcf2smc then fails with
#  "Failed to acquire contig length from VCF header")
len=$(awk -v cc="$c" '$1==cc{print $2}' mask/hg38.chr1-22.sizes)
[ -n "$len" ] || { echo "ERROR: no length for chr$c in mask/hg38.chr1-22.sizes"; exit 1; }

d=$(sed -n "${j}p" "lists/rep_$REP.distinguished")
[ -n "$d" ] || { echo "ERROR: line $j of lists/rep_$REP.distinguished is empty"; exit 1; }
SAMPLES=$(paste -sd, "lists/rep_$REP.samples")

echo "[vcf2smc] rep=$REP dist=$j ($d) chr=$c  $(date)"
"$SMC" vcf2smc --mask "$MASK" --length "$len" \
  -d "$d" "$d" \
  "$in_vcf" "$out" "$c" \
  "CNRP:$SAMPLES"
# Note: vcf2smc has no --cores option; --mask and --missing-cutoff are mutually exclusive
echo "[vcf2smc] rep=$REP dist=$j chr=$c done  $(date)"
