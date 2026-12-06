#!/usr/bin/env bash
# ============================================================================
# 00b_ldsc_l2.sh -- 从 00a_ldsc_ref.sh 产出的 bfile1..22 计算 LD scores
#                   (流水线第 2 步; 需要 ldsc 环境: python2 + ldsc.py)
#
# 即参考面板目录中的 ldscore{1-22}.l2.ldscore.gz (+ .l2M / .l2M_5_50)。
# h2 估计由上游 06_ldsc_h2.sh 负责。
#
# 用法 (在 ldsc 环境, python2 可用; run_all.sh 会自动尝试 conda activate ldsc):
#   source env.sh && bash 00b_ldsc_l2.sh
# 可调环境变量:
#   L2DIR     LD 面板目录 (默认 $L2_REF, 即 00a_ldsc_ref.sh 的 OUTDIR)
#   LDSC_DIR  ldsc 仓库路径 (含 ldsc.py; 默认 /ldsc)
#   PAR       并行染色体数 (默认 16)
#   LD_WIND   LD 窗口; 默认 "--ld-wind-kb 1000"。注意: 00a_ldsc_ref.sh
#             不填 cM (bim 第 3 列 = 0), 必须用碱基对窗口; 若改用
#             --ld-wind-cm 需先在 bim 中填 cM, 否则 ldsc 会退化成全染色体
#             窗口并报错 (脚本内有检查)。
# 输出: $L2DIR/ldscore{1-22}.l2.ldscore.gz, ldscore{1-22}.l2.M, .l2.M_5_50
#       $L2DIR/chr*.err (失败日志), failures.txt
# 断点安全: 已存在的 ldscore{c}.l2.ldscore.gz 自动跳过。
# 依赖: ldsc.py, python2, bash/awk/xargs
# ============================================================================
set -euo pipefail
LDSC_DIR=${LDSC_DIR:-/ldsc}
PAR=${PAR:-16}
LD_WIND=${LD_WIND:-"--ld-wind-kb 1000"}
L2DIR=${L2DIR:-$L2_REF}
[[ -n "$L2DIR" ]] || { echo "FATAL: 请设置 L2_REF (00a_ldsc_ref.sh 的 OUTDIR, 内含 bfile1..22)"; exit 1; }
# 断点优先: 22 条染色体 LD scores 已齐全则直接跳过 (强制重建: rm -f $L2DIR/ldscore*)
nl=0; for c in $(seq 1 22); do [[ -s "$L2DIR/ldscore$c.l2.ldscore.gz" ]] && nl=$((nl+1)); done
if [[ "$nl" -eq 22 ]]; then
  echo "00b: $L2DIR/ldscore1..22.l2.ldscore.gz 已齐全, 跳过"
  exit 0
fi

# ---- ldsc + python2 ----
if [[ -f "$LDSC_DIR/ldsc.py" ]]; then LDSC="$LDSC_DIR/ldsc.py"
elif [[ -f "$LDSC_DIR/bin/ldsc.py" ]]; then LDSC="$LDSC_DIR/bin/ldsc.py"
else echo "FATAL: $LDSC_DIR 下找不到 ldsc.py"; exit 1; fi
if ! command -v python2 >/dev/null 2>&1; then
  for csh in ~/anaconda3/etc/profile.d/conda.sh ~/miniconda3/etc/profile.d/conda.sh \
             ~/anaconda2/etc/profile.d/conda.sh; do
    [[ -f "$csh" ]] && { source "$csh"; conda activate ldsc 2>/dev/null || true; }
  done
  source activate ldsc 2>/dev/null || true
fi
PYTHON=$(command -v python2 || true)
[[ -n "$PYTHON" ]] || { echo "FATAL: python2 不可用，请先 source activate ldsc"; exit 1; }
ldsc_out=$("$PYTHON" "$LDSC" --h2 2>&1 || true)
echo "$ldsc_out" | grep -q "usage: ldsc.py" || { echo "FATAL: ldsc.py 无法运行: $ldsc_out"; exit 1; }
echo "ldsc=$LDSC | python2=$PYTHON | LD_WIND=$LD_WIND"

[[ -f "$L2DIR/bfile22.bed" ]] || { echo "FATAL: $L2DIR/bfile22.bed 不存在，先跑 00a_ldsc_ref.sh"; exit 1; }
# --ld-wind-cm 从 bim 第 3 列读 cM；若全为 0 会退化成全染色体窗口（ldsc 报错）
if [[ "$LD_WIND" == *"--ld-wind-cm"* ]]; then
  n_cm=$(awk '$3>0' "$L2DIR/bfile1.bim" | wc -l)
  [[ "$n_cm" -gt 0 ]] || { echo "FATAL: bim 的 cM 列全为 0，无法用 $LD_WIND。请改用 --ld-wind-kb (01 脚本 v2 未填 cM)"; exit 1; }
fi
export LDSC PYTHON L2DIR LD_WIND

seq 1 22 | xargs -P "$PAR" -I{} bash -c '
  c={}; [[ -f "$L2DIR/ldscore$c.l2.ldscore.gz" ]] && exit 0
  "$LDSC" --bfile "$L2DIR/bfile$c" --l2 $LD_WIND \
    --out "$L2DIR/ldscore$c" 2>"$L2DIR/chr$c.err" \
    || echo "L2_FAIL chr$c" >> "$L2DIR/failures.txt"' || true
n=$(ls "$L2DIR"/ldscore*.l2.ldscore.gz 2>/dev/null | wc -l)
[[ "$n" -ge 1 ]] || { echo "FATAL: LD scores 构建失败 (见 $L2DIR/chr*.err)"; exit 1; }
echo "LD scores 完成: $n/22 条染色体 -> $L2DIR/"
# 上游 06_ldsc_h2.sh 用法: L2_REF=$L2DIR LDPREFIX=ldscore (或依赖其前缀自动探测)
