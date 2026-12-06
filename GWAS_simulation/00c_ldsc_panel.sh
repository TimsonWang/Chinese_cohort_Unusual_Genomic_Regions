#!/usr/bin/env bash
# =============================================================================
# 00c_ldsc_panel.sh -- 生成 LDSC 交集面板 gwas_ldsc (流水线第 3 步)
#
# 动机: 只有当"被检验的每个 SNP + 每个因果 SNP"都在 LDSC 参考面板内时,
#       LDSC h2 才无合并损失、可准确解释 (06_ldsc_h2.sh)。故从 QC 面板抽出
#       LDSC 参考面板的交集位点, 作为 GWAS / 表型模拟 / COJO 的统一面板
#       (PGEN_GWAS), 供 00_prep 及后续脚本直接使用。
#
# 用法: source env.sh && bash 00c_ldsc_panel.sh
# 可调环境变量: PGEN_QC L2_REF L2_PREFIX L2_SNPS PLINK2 THREADS MEMORY MIN_SNP
# 输入: QC 面板 (PGEN_QC, plink2 pgen 前缀; 上游 QC 的产出, 如 04b_unrelated_qc)
#       LDSC 参考面板目录 L2_REF 下的 {L2_PREFIX}{1-22}.bim
#       (或直接给 L2_SNPS=已抽好的 SNP 列表文件, 一行一个 SNP ID)
# 输出: $RUN_ROOT/work/input/gwas_ldsc.{pgen,pvar,psam}  -- PGEN_GWAS 的默认值
#       $RUN_ROOT/work/input/ldsc_snps.txt               -- 交集所用 SNP 列表
#       $RUN_ROOT/work/input/ldsc_panel_report.txt       -- 匹配率 / 计数报告
#
# 注意: 本脚本只限制位点、不限制个体 (个体在 QC 阶段已固定);
#       PCA 用的 2kb 稀疏面板 (PGEN_2KB) 不做此交集, 由 01_pca.sh 独立处理。
#       断点安全: gwas_ldsc.pvar 已存在则跳过。
# =============================================================================
set -euo pipefail
PLINK2=${PLINK2:-plink2}; THREADS=${THREADS:-64}; MEMORY=${MEMORY:-64000}
MIN_SNP=${MIN_SNP:-100000}          # 交集 SNP 数下限 (低于此值报错)
W="$RUN_ROOT/work"; IN="$W/input"
mkdir -p "$IN"
OUT="$IN/gwas_ldsc"

[[ -n "${PGEN_QC:-}" ]] || { echo "FATAL: env.sh 未设置 PGEN_QC (QC 面板 pgen 前缀)"; exit 1; }
[[ -n "${L2_REF:-}"   ]] || { echo "FATAL: env.sh 未设置 L2_REF (LDSC 参考面板目录)"; exit 1; }
for ext in pgen pvar psam; do
  [[ -s "$PGEN_QC.$ext" ]] || { echo "FATAL: QC 面板 $PGEN_QC.$ext 不存在"; exit 1; }
done

if [[ -f "$OUT.pvar" ]]; then
  echo "00c: $OUT.pvar 已存在, 跳过 (断点安全; 如需重建请先删除 work/input/gwas_ldsc.*)"
  exit 0
fi

# ---- [1/4] LDSC 参考 SNP 列表 (优先 L2_SNPS; 否则从 L2_REF 的 bim 提取) ----
L2_SNPS=${L2_SNPS:-$IN/ldsc_snps.txt}
L2_PREFIX=${L2_PREFIX:-bfile}
if [[ ! -s "$L2_SNPS" ]]; then
  nbim=$(ls "$L2_REF"/${L2_PREFIX}*.bim 2>/dev/null | wc -l)
  [[ "$nbim" -ge 1 ]] || { echo "FATAL: $L2_REF 下找不到 ${L2_PREFIX}*.bim (可用 L2_PREFIX= 或 L2_SNPS= 指定)"; exit 1; }
  echo "00c [1/4] 从 $L2_REF/${L2_PREFIX}*.bim ($nbim 个文件) 提取参考 SNP 列表"
  cat "$L2_REF"/${L2_PREFIX}*.bim | awk '{print $2}' | sort -u > "$L2_SNPS"
else
  echo "00c [1/4] 使用已有 SNP 列表 $L2_SNPS"
fi
N_REF=$(wc -l < "$L2_SNPS")
[[ "$N_REF" -ge 1000 ]] || { echo "FATAL: 参考 SNP 列表仅 $N_REF 行, 疑似路径/格式错误"; exit 1; }

# ---- [2/4] QC 面板与参考面板的 SNP ID 匹配率 (防止 rs ID / build 不匹配静默丢位点) ----
echo "00c [2/4] SNP ID 匹配率检查"
# .pvar columns: #CHROM POS ID REF ALT (ID = $3; in .bim the ID is $2)
awk '!/^#/{print $3}' "$PGEN_QC.pvar" | sort -u > "$IN/_qc.ids"
sort -u "$L2_SNPS" > "$IN/_ref.ids"
N_QC=$(wc -l < "$IN/_qc.ids")
comm -12 "$IN/_qc.ids" "$IN/_ref.ids" > "$IN/_hit.ids"
N_HIT=$(wc -l < "$IN/_hit.ids")
MATCH_PCT=$(awk -v h="$N_HIT" -v q="$N_QC" 'BEGIN{printf "%.1f", 100*h/q}')
echo "  QC 面板 $N_QC SNPs, 参考面板 $N_REF SNPs, 交集 $N_HIT ($MATCH_PCT%)"
{
  echo "QC_panel	$PGEN_QC"
  echo "L2_REF	$L2_REF"
  echo "QC_snps	$N_QC"
  echo "Ref_snps	$N_REF"
  echo "Shared_snps	$N_HIT"
  echo "Match_pct	$MATCH_PCT"
} > "$IN/ldsc_panel_report.txt"
# 匹配率过低几乎必然是 ID 体系或 build 不一致, 交集会静默丢掉大量位点
awk -v p="$MATCH_PCT" 'BEGIN{exit (p<50)}' || {
  echo "FATAL: QC 面板与 LDSC 参考的 SNP ID 匹配率仅 $MATCH_PCT% (<50%)."
  echo "       请检查两者是否为同一基因组 build、QC 面板 ID 是否已统一为 rs ID"
  echo "       (报告: $IN/ldsc_panel_report.txt)"
  rm -f "$IN/_qc.ids" "$IN/_ref.ids" "$IN/_hit.ids"; exit 1
}
rm -f "$IN/_qc.ids" "$IN/_ref.ids"

# ---- [3/4] 抽取交集面板 (先写临时前缀, 全部校验通过后再改名, 失败不留半成品) ----
echo "00c [3/4] 抽取交集面板 -> $OUT"
rm -f "$OUT.tmp."*
"$PLINK2" --pfile "$PGEN_QC" --extract "$IN/_hit.ids" --make-pgen --out "$OUT.tmp" \
  --threads "$THREADS" --memory "$MEMORY" --allow-extra-chr >/dev/null 2>&1
rm -f "$IN/_hit.ids"
N=$(grep -vc '^#' "$OUT.tmp.pvar")
[[ "$N" -ge "$MIN_SNP" ]] || {
  rm -f "$OUT.tmp."*
  echo "FATAL: 交集面板仅 $N SNPs (< MIN_SNP=$MIN_SNP). 请核对 PGEN_QC / L2_REF / MIN_SNP"; exit 1; }
N_SAMPLES=$(tail -n +2 "$OUT.tmp.psam" | wc -l)

# ---- [4/4] 样本一致性断言 (交集不得改变样本集) ----
if ! cmp -s <(tail -n +2 "$OUT.tmp.psam" | awk '{print $1, $2}') \
            <(tail -n +2 "$PGEN_QC.psam" | awk '{print $1, $2}'); then
  rm -f "$OUT.tmp."*
  echo "FATAL: 交集面板的样本集与 QC 面板不一致 (不应发生)"; exit 1
fi
for ext in pgen pvar psam; do mv "$OUT.tmp.$ext" "$OUT.$ext"; done
mv "$OUT.tmp.log" "$OUT.log"
echo "  交集面板: $N SNPs, $N_SAMPLES 个体 (QC 面板 ∩ LDSC 参考)"
echo "00c 完成: 后续 00_prep / 04_gwas 等以 PGEN_GWAS=$OUT 为统一输入"
