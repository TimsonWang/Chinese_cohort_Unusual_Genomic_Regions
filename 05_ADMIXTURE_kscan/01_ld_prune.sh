# ============================================================
# 01_ld_prune.sh -- LD pruning shared by both arms
#
# Pruning is done on the full arm only and the same prune.in is
# applied to both arms, so the two arms still differ only at the
# region SNPs and the stability comparison is not affected.
# Also runs the preflight check (all 6 arm files present and
# non-empty) and writes the config fingerprint that 02_run_kscan.sh
# uses to invalidate stale results when the inputs change.
#
# Usage: paths from env.sh
# ============================================================
set -euo pipefail
cd "$RESULTS_DIR"

PBIN="$PLINK1_9"
command -v "$PBIN" >/dev/null 2>&1 || { echo "error: LD pruning needs plink 1.9 ($PBIN not found)"; exit 1; }

"$PBIN" --bfile arm_full --indep-pairwise 50 10 0.1 --out prune_full
$PLINK2 --bfile arm_full  --extract prune_full.prune.in --make-bed --out arm_full_pr
$PLINK2 --bfile arm_exreg --extract prune_full.prune.in --make-bed --out arm_exreg_pr
for arm in full exreg; do
  for ext in bed bim fam; do mv arm_${arm}_pr.$ext arm_$arm.$ext; done
done
echo "after pruning: full $(wc -l < arm_full.bim) | exreg $(wc -l < arm_exreg.bim) SNPs"

# preflight: the 6 arm files must exist and be non-empty, otherwise the
# pipeline stops here instead of inside ADMIXTURE
for arm in full exreg; do
  for ext in bed bim fam; do
    [ -s "$PWD/arm_$arm.$ext" ] || { echo "error: $PWD/arm_$arm.$ext missing or empty -- 00/01 did not complete"; exit 1; }
  done
done

# config fingerprint: when the inputs change (different pruning, different
# panel), stale kscan results are removed so Q files from different
# configurations can never be mixed; unchanged inputs keep finished runs
HASH=$(md5sum arm_full.bim arm_exreg.bim arm_full.fam | md5sum | cut -d' ' -f1)
if [ -f kscan/.config_hash ] && [ "$(cat kscan/.config_hash)" != "$HASH" ]; then
  echo "input configuration changed -- removing stale kscan results"
  rm -rf kscan
fi
mkdir -p kscan
echo "$HASH" > kscan/.config_hash
echo "Done -> pruned arms + config fingerprint $HASH"
