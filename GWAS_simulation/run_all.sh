#!/usr/bin/env bash
# ============================================================
# run_all.sh -- SimuGWAS_PCeffect pipeline
# Usage: source env.sh && bash run_all.sh [START_STEP]
#   1 = 00a_ldsc_ref  (1kGP EAS -> LDSC 参考 bfile1..22, ID 重写为 chr_pos_ref_alt)
#   2 = 00b_ldsc_l2   (ldsc --l2 -> ldscore{1-22}.l2.ldscore.gz; 需要 ldsc 环境 python2)
#   3 = 00c_ldsc_panel (QC 面板 ∩ LDSC 参考位点 -> gwas_ldsc, 统一 GWAS 面板)
#   4 = 00_prep   (directories / bed / region lists / out-of-region candidates)
#   5 = 01_pca    (three-arm PCA: full / minusLiu / minusOwn)
#   6 = 02_select_signal (signal variants: in-region + matched out-of-region)
#   7 = 03_sim_pheno     (GCTA genetic term + PC structure term C)
#   8 = 04_gwas   (6 scenarios main/sens/fullC x in/out, x 3 arms x REP)
#   9 = 05_stats  (P-value changes / TP / FP / lambda + figures)
#  10 = 06_ldsc_h2 (needs the LDSC environment; can also be run separately)
#  11 = cojo_cond (GCTA COJO conditional analysis; optional)
# 断点安全: 已有产出的步骤自动跳过, 中断后 bash run_all.sh <STEP> 续跑。
# 注: 步骤 2 与 10 需要 ldsc 环境 (python2 + ldsc.py); 脚本会自动尝试
#     conda activate ldsc, 若失败请先手动激活再从对应步骤续跑。
# Skipped steps require their outputs to already exist (breakpoint-safe).
# ============================================================
set -euo pipefail
START=${1:-1}
step() { # $1=threshold $2=script $3...=arguments
  local n="$1"; shift
  local f="$1"; shift
  if [[ $START -le $n ]]; then
    case "$f" in
      *.R) Rscript "$f" "$@" ;;
      *)   bash "$f" "$@" ;;
    esac
  else echo "== skipping $f (START_STEP=$START)"; fi
}
cd "$RUN_ROOT"
step 1 00a_ldsc_ref.sh
step 2 00b_ldsc_l2.sh
step 3 00c_ldsc_panel.sh
step 4 00_prep.sh
step 5 01_pca.sh
step 6 02_select_signal.R "$RUN_ROOT/work/input"
step 7 03_sim_pheno.sh
step 8 04_gwas.sh
step 9 05_stats.sh
step 10 06_ldsc_h2.sh
step 11 cojo_cond.sh
echo "=== run_all finished (START_STEP=$START) ==="
