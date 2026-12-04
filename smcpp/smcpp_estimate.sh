#!/usr/bin/env bash
###############################################################################
# smcpp_estimate.sh — SMC++ estimation: ONE joint estimate per replicate
#                     group r over all 220 .smc.gz files (10 distinguished
#                     individuals x 22 chromosomes), followed by the
#                     `smc++ plot -c` CSV export consumed by plot_smcpp.R.
#
# The composite likelihood over the 10 distinguished individuals is handled
# internally by `smc++ estimate` (all .smc.gz files are passed to a single
# run; cf. the smc++ documentation on varying -d over the same data to form
# composite likelihoods). There is no per-individual loop and no averaging.
#
# Inputs : work/rep_<r>/chr<c>.dist<j>.smc.gz  (220 files, all must be present)
#          produced by smcpp_vcf2smc_one.sh via run_vcf2smc.sh
# Outputs: estimate/rep_<r>/model.final.json   (final model; default --base)
#          plot/rep_<r>.png + plot/rep_<r>.csv (smc++ plot -c export; CSV
#          columns label,x,y,plot_type,plot_num; x in generations, y = diploid
#          Ne) — pass plot/rep_2.csv to plot_smcpp.R
#
# Manual run:  bash smcpp_estimate.sh <r>    e.g.: bash smcpp_estimate.sh 2
# Batch run:   sbatch --array=1-9 smcpp_estimate.sh
#              (with no arguments, r = SLURM_ARRAY_TASK_ID)
#
# SBATCH suggestion: 32 cores / >=64G / hours
#   #SBATCH --cpus-per-task=32
#   #SBATCH --mem=64G
#   #SBATCH --array=1-9
#
# NOTE ON PARAMETERS: the invocation below (mutation rate 1.25e-8 per site
# per generation; smc++ v1.15.x defaults otherwise: knots 8, piecewise
# spline, 20 EM steps) is the command used for the manuscript.
#
# Usage:  bash smcpp_estimate.sh
###############################################################################
set -euo pipefail

#----------------------------- Configuration (matches smcpp_prep.sh) ----------
SMC="/path/to/smcpp/bin/smc++"      # smc++ v1.15.2
WORKDIR="/path/to/workdir"
N_REP=9        # replicate groups of the original design (published: rep_2 only)
N_DIST=10
MU="1.25e-8"   # mutation rate per site per generation (value used in the paper)
CORES_EST=32   # keep equal to --cpus-per-task
#------------------------------------------------------------------------------

if [ $# -eq 1 ]; then
  r=$1
elif [ $# -eq 0 ] && [ -n "${SLURM_ARRAY_TASK_ID:-}" ]; then
  r=$SLURM_ARRAY_TASK_ID
else
  echo "Usage: bash smcpp_estimate.sh <r 1-$N_REP>   or   sbatch --array=1-$N_REP $0"
  exit 1
fi

cd "$WORKDIR"
EXPECT=$((N_DIST * 22))

if [ -s "estimate/rep_$r/model.final.json" ]; then
  echo "[estimate] rep=$r already has model.final.json, skipping estimation"
else
  n=$(ls work/rep_$r/*.smc.gz 2>/dev/null | wc -l)
  if [ "$n" -ne "$EXPECT" ]; then
    echo "ERROR: found $n .smc.gz files in work/rep_$r/ (expected $EXPECT) — vcf2smc not finished"
    exit 1
  fi
  mkdir -p "estimate/rep_$r"
  echo "[estimate] rep=$r: joint estimation over $n .smc.gz files  $(date)"
  # positional args of estimate: mu, then the data files; the pop id is not a
  # positional argument (it is embedded in the smc files by vcf2smc)
  "$SMC" estimate --cores "$CORES_EST" -o "estimate/rep_$r/" "$MU" work/rep_$r/*.smc.gz
  echo "[estimate] rep=$r done  $(date)"
fi

# CSV export (no -g: x stays in generations; y = diploid Ne)
mkdir -p plot
if [ ! -s "plot/rep_$r.csv" ]; then
  "$SMC" plot -c "plot/rep_$r.png" "estimate/rep_$r/model.final.json"
  echo "[plot] rep=$r -> plot/rep_$r.csv"
fi

echo "[estimate] rep=$r complete  $(date)"
echo "next:  Rscript plot_smcpp.R plot/rep_$r.csv <outdir>"
