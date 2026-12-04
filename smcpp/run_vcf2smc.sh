#!/usr/bin/env bash
###############################################################################
# run_vcf2smc.sh — launch all vcf2smc conversions for the analysed replicate
#                  group (REP = 2): 10 distinguished individuals x 22
#                  chromosomes = 220 tasks.
#
# Replaces the original in-house launcher (run_task_rep2.sh), which started
# the tasks manually with "&", one chromosome batch at a time, commenting out
# chromosomes that had already been processed. This launcher submits the full
# 220-task grid with bounded parallelism; smcpp_vcf2smc_one.sh skips outputs
# that already exist, so re-running is safe and reaches the same state.
#
# Usage:  bash run_vcf2smc.sh
###############################################################################
set -euo pipefail

#----------------------------- Configuration ----------------------------------
REP=2            # replicate group actually analysed (fixed inside smcpp_vcf2smc_one.sh)
MAX_PARALLEL=10  # concurrent tasks (the original launcher started 10 tasks per chromosome batch)
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ONE="$SCRIPT_DIR/smcpp_vcf2smc_one.sh"
#------------------------------------------------------------------------------

[ -f "$ONE" ] || { echo "ERROR: cannot find $ONE"; exit 1; }

pids=()
n_total=0
for c in $(seq 1 22); do
  for j in $(seq 1 10); do
    # keep at most MAX_PARALLEL tasks running
    while [ "$(jobs -rp | wc -l)" -ge "$MAX_PARALLEL" ]; do sleep 2; done
    echo "[launch] dist=$j chr=$c"
    bash "$ONE" "$j" "$c" &
    pids+=("$!")
    n_total=$((n_total + 1))
  done
done

fail=0
for pid in "${pids[@]}"; do
  wait "$pid" || fail=$((fail + 1))
done

echo "Done: $((n_total - fail))/$n_total vcf2smc tasks succeeded (failed: $fail)"
[ "$fail" -eq 0 ]
