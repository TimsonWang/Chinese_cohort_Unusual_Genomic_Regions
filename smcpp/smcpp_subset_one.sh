#!/usr/bin/env bash
###############################################################################
# smcpp_subset_one.sh — per-chromosome sample subsetting for the analysed
#                        replicate group
#
# !!! RECONSTRUCTED SCRIPT !!!
# This script is referenced by smcpp_vcf2smc_one.sh (its error message says
# "run smcpp_subset_one.sh first") but was NOT part of the original code
# upload. It has been rebuilt from those references and from the file layout
# the other scripts expect. Verify it against the original in-house version
# before relying on it.
#
# For chromosome c it subsets the per-chromosome phased VCF (Beagle output
# of the iHS pipeline) down to the rep_<REP> sample list and writes
#   work/rep_<REP>/chr<c>.vcf.gz (+ .tbi index)
# which is the input expected by smcpp_vcf2smc_one.sh.
#
# Manual run:  bash smcpp_subset_one.sh <c>     e.g.: bash smcpp_subset_one.sh 5
###############################################################################
set -euo pipefail

#----------------------------- Configuration (matches smcpp_prep.sh) ----------
BCFTOOLS="/path/to/bcftools"        # bcftools 1.11
WORKDIR="/path/to/workdir"

# Directory holding the per-chromosome phased VCFs (iHS pipeline output) and
# their file-name prefix; the chromosome number is appended, e.g.
# /path/to/phased_vcfs/07_phased_chr22.vcf.gz
PHASED_VCF_DIR="/path/to/phased_vcfs"
PHASED_VCF_PREFIX="07_phased_chr"

REP=2          # replicate group actually analysed (original design: 9 groups)
#------------------------------------------------------------------------------

if [[ "${1:-}" =~ ^[0-9]+$ ]] && [ "$1" -ge 1 ] && [ "$1" -le 22 ]; then
  c=$1
else
  echo "Usage: bash smcpp_subset_one.sh <c 1-22>"; exit 1
fi

cd "$WORKDIR"
in_vcf="$PHASED_VCF_DIR/${PHASED_VCF_PREFIX}${c}.vcf.gz"
out="work/rep_$REP/chr$c.vcf.gz"

# Skip if already done (idempotent; safe to re-run)
if [ -s "$out" ] && [ -s "$out.tbi" ]; then
  echo "[subset] rep=$REP chr=$c already exists, skipping"; exit 0
fi

[ -s "$in_vcf" ] || { echo "ERROR: cannot find $in_vcf"; exit 1; }
[ -s "lists/rep_$REP.samples" ] || { echo "ERROR: cannot find lists/rep_$REP.samples; run smcpp_prep.sh first"; exit 1; }

mkdir -p "work/rep_$REP"

echo "[subset] rep=$REP chr=$c  $(date)"
# The input is a single-chromosome phased VCF, so no region filter is needed;
# subsetting by the rep_<REP> sample list is sufficient.
"$BCFTOOLS" view -S "lists/rep_$REP.samples" \
  -Oz -o "$out" "$in_vcf"
"$BCFTOOLS" index -t "$out"        # .tbi index (required by vcf2smc)
echo "[subset] rep=$REP chr=$c done -> $out  $(date)"
