# ============================================================
# 02_run_kscan.sh -- unsupervised ADMIXTURE K-scan
#
# KLIST x NSEEDS x 2 arms runs, each in its own directory
# (kscan/<arm>/K<k>_s<s>/) with symlinked bed/bim/fam. Runs are
# executed in chunks of MAXPAR concurrent jobs; runs whose
# run.<K>.Q already exists are skipped, so the script is safe to
# re-run after an interruption.
#
# Usage: paths and scan settings from env.sh
# ============================================================
set -euo pipefail
cd "$RESULTS_DIR"
: "${KLIST:?KLIST must be set}" "${NSEEDS:?NSEEDS must be set}"
MAXPAR=${MAXPAR:-4}
THREADS_PER=${THREADS_PER:-4}
USE_CV=${USE_CV:-1}

run_K () {  # $1=arm $2=K $3=seed
  local d="kscan/$1/K$2_s$3"
  if [ -s "$d/run.$2.Q" ]; then echo "skipping completed: $1 K$2 s$3"; return 0; fi
  local cvflag="" jflag="-j${THREADS_PER}"
  if [ "$USE_CV" = "1" ]; then cvflag="--cv=5"; fi
  mkdir -p "$d"
  ln -sf "$RESULTS_DIR/arm_$1.bed" "$d/run.bed"
  ln -sf "$RESULTS_DIR/arm_$1.bim" "$d/run.bim"
  ln -sf "$RESULTS_DIR/arm_$1.fam" "$d/run.fam"
  (
    cd "$d" || exit 1
    "$ADMIXTURE" $cvflag $jflag -s "$3" run.bed "$2" > admix.log 2>&1 \
      || { echo "[$(date +%H:%M:%S)] ADMIXTURE failed arm=$1 K=$2 seed=$3"; tail -20 admix.log; exit 1; }
  )
}

joblist=()
for seed in $(seq "$NSEEDS"); do
  for K in $KLIST; do
    for arm in full exreg; do joblist+=("$arm $K $seed"); done
  done
done
total=${#joblist[@]}; i=0; fail=0
while [ "$i" -lt "$total" ]; do
  chunk=("${joblist[@]:$i:$MAXPAR}")
  pids=()
  for j in "${chunk[@]}"; do run_K $j & pids+=($!); done
  for p in "${pids[@]}"; do wait "$p" || fail=1; done
  i=$((i + MAXPAR))
  echo "progress: $i/$total ($(date +%H:%M))"
done
if [ "$fail" -ne 0 ]; then
  echo "error: some runs failed (common cause: out of memory -- lower MAXPAR). Example logs:"
  for f in $(find kscan -name admix.log | sort | head -2); do echo "-- $f"; tail -4 "$f"; done
  exit 1
fi
echo "Done -> $total ADMIXTURE runs under kscan/"
