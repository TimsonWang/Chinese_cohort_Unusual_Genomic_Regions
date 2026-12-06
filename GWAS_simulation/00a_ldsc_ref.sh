#!/usr/bin/env bash
# ============================================================================
# 00a_ldsc_ref.sh -- 构建 LDSC 参考面板 bfile1..22 (流水线第 1 步)
#
# 思路: 仅用 1kGP 30x (hg38) 东亚五人群基因型作 LD 参考(不含 CNRP 样本,
# 避免 LD 与 GWAS 同样本的抽样噪声共享导致 h2 高估)。位点集合直接复用
# merge_1kgp_cnrp_v3.sh 已算好的交集(cnrp_match_detail.txt 第3列 = 1kGP
# 原始 ID, 已经过等位基因匹配/回文剔除/MAF>=5% QC), 不重新扫描 pvar。
# bim ID 重写为 CNRP sumstats 的 chr_pos_ref_alt 格式(对照表从 QC 面板
# freq 的 ID 字符串解析), 从而与 GWAS sumstats 的 ID 体系完全一致。
#
# 注意: 本脚本不填 cM(bim 第3列=0)。00b_ldsc_l2.sh 默认用碱基对窗口:
#   LD_WIND="--ld-wind-kb 1000"   (1 cM ≈ 1 Mb 标准近似)
# 若想用标准 --ld-wind-cm 1: 安装 zstd 后解压 1kGP pvar 并提供 CM, 见 v1 逻辑。
#
# 前置:
#   merge_1kgp_cnrp_v3.sh 已跑过 -> MERGE_DIR/cnrp_match_detail.txt
#   env.sh 中 KGP_PGEN/KGP_PVAR/KGP_PSAM/POP_MAP 已配置
#   QC 面板 freq 缺失时自动由 PGEN_QC 计算 (work/input/freq_qc.afreq)
# 后续: 00b_ldsc_l2.sh (LD scores) -> 00c_ldsc_panel.sh (QC 面板 ∩ 参考位点)
#
# 断点续跑: OUTDIR 留 .done_<步>_<配置指纹> 标记; 配置变更自动全部重跑。
# 强制重跑: rm -f $OUTDIR/.done_*
# 依赖: plink2, plink1.9, awk (不需要 zstd)
# ============================================================================
set -euo pipefail

# ================================ CONFIG ====================================
[[ -n "${RUN_ROOT:-}" ]] || { echo "FATAL: RUN_ROOT 未设置 (请先 source env.sh)"; exit 1; }
MERGE_DIR="${MERGE_DIR:-}"
MATCH_DETAIL="${MATCH_DETAIL:-}"  # 规范键 类别 1kGP原始ID
KGP_PGEN="${KGP_PGEN:-}"
KGP_PVAR="${KGP_PVAR:-}"
KGP_PSAM="${KGP_PSAM:-}"
POP_MAP="${POP_MAP:-}"
POP_COL="${POP_COL:-POP}"             # psam 中人群列名; 30x psam 无此列时用 POP_MAP
POPS="${POPS:-CHS CHB JPT KHV CDX}"   # 东亚五人群 (~504 人)
GENO="${GENO:-0.05}"         # 1kGP EAS 内位点缺失率阈值
THREADS="${THREADS:-8}"
PLINK2="${PLINK2:-plink2}"
PLINK="${PLINK:-plink}"      # plink1.9
W="$RUN_ROOT/work"; IN="$W/input"
OUTDIR="${OUTDIR:-$RUN_ROOT/work/ldsc_ref_1kgpEAS}"

# 断点优先: L2_REF (默认 = OUTDIR) 的 bfile1..22 已齐全则直接跳过 ——
# 若 env.sh 里 L2_REF 指向已建好的面板 (如服务器上的旧面板), 本步与
# 00b_ldsc_l2.sh 都会自动跳过, 不需要 MERGE_DIR/KGP_* 等重建输入;
# 强制重建: rm -f $OUTDIR/bfile* $OUTDIR/.done_*
REFCHK="${L2_REF:-$OUTDIR}"
nb=0; for c in $(seq 1 22); do [[ -s "$REFCHK/bfile$c.bim" ]] && nb=$((nb+1)); done
if [[ "$nb" -eq 22 ]]; then
  echo "00a: $REFCHK/bfile1..22 已齐全, 跳过 (重建请删 bfile* 或改 L2_REF/OUTDIR)"
  exit 0
fi

# 未跳过 -> 构建路径必填项检查
[[ -n "$MERGE_DIR" ]] || { echo "FATAL: env.sh 未设置 MERGE_DIR (merge_1kgp_cnrp 目录)"; exit 1; }
MATCH_DETAIL="${MATCH_DETAIL:-$MERGE_DIR/cnrp_match_detail.txt}"
[[ -n "$KGP_PGEN" && -n "$KGP_PVAR" && -n "$KGP_PSAM" && -n "$POP_MAP" ]] || {
  echo "FATAL: env.sh 未设置 KGP_PGEN/KGP_PVAR/KGP_PSAM/POP_MAP (1kGP 30x hg38 输入)"; exit 1; }

# QC 面板 freq (ID = chr_pos_ref_alt 自描述); 缺失时自动从 PGEN_QC 计算
CNRP_FREQ="${CNRP_FREQ:-$IN/freq_qc.afreq}"
if [[ ! -s "$CNRP_FREQ" ]]; then
  mkdir -p "$IN"
  [[ -n "${PGEN_QC:-}" ]] || { echo "FATAL: $CNRP_FREQ 不存在且未设置 PGEN_QC"; exit 1; }
  echo "freq_qc.afreq 不存在, 从 PGEN_QC 计算"
  "$PLINK2" --pfile "$PGEN_QC" --freq --out "$IN/freq_qc" \
    --threads "$THREADS" --memory "${MEMORY:-64000}" --allow-extra-chr >/dev/null 2>&1
fi
# 因果/信号 SNP 校验为可选项: 主流水线中信号位点在 02 才选出, 且必取自
# gwas_ldsc 面板 (00c 的输出), 已天然 ⊆ LD 面板, 故单跑 run_all 时无需提供
CAUSAL_IDS="${CAUSAL_IDS:-}"
# ============================================================================

mkdir -p "$OUTDIR"; cd "$OUTDIR"
LOG=ldsc_ref_1kgpEAS.log
exec > >(tee -a "$LOG") 2>&1
echo "==== 00a_ldsc_ref $(date) ===="
step(){ echo; echo ">>>> $1 $(date +%T)"; }

GFP=$(echo "$MATCH_DETAIL|$KGP_PGEN|$KGP_PVAR|$KGP_PSAM|$POP_MAP|$POP_COL|$POPS|$CNRP_FREQ|$CAUSAL_IDS|$GENO" | md5sum | cut -c1-10)
done_chk(){ [ -f ".done_$1_$GFP" ] && { echo " 跳过 (已完成, 配置未变)"; return 0; } || return 1; }
mark(){ touch ".done_$1_$GFP"; }

# ---- 0. 预检 ----
step "0. 预检"
for f in "$MATCH_DETAIL" "$KGP_PGEN" "$KGP_PVAR" "$KGP_PSAM" "$POP_MAP" "$CNRP_FREQ"; do
  [ -e "$f" ] || { echo "缺少输入文件: $f"; exit 1; }
done
[[ -z "$CAUSAL_IDS" || -e "$CAUSAL_IDS" ]] || { echo "缺少输入文件: $CAUSAL_IDS"; exit 1; }
head -1 "$MATCH_DETAIL" | awk '{if (NF<3) { print "FATAL: cnrp_match_detail.txt 列数不足3 (需要: 规范键 类别 1kGP原始ID)"; exit 1 }}'
$PLINK --version | head -1
$PLINK2 --version | head -1

# ---- 1. 构建 1kGP ID -> CNRP sumstats ID 对照表 ----
# freq.afreq 的 ID = chr_pos_ref_alt (自描述); 解析成规范键 chr:pos:字母序等位对,
# 与 cnrp_match_detail.txt 第1列的规范键对接。A/T、C/G 回文在之前 merge 中已剔除,
# 此处再防御一遍。
step "1. 构建 ID 对照表 (freq.afreq ID 解析 + 交集对接)"
if done_chk 1; then :; else
  awk 'BEGIN{OFS="\t"}
    FILENAME==ARGV[1]{
      if (FNR==1){ for(i=1;i<=NF;i++){t=$i; sub(/^#/,"",t); h[t]=i}
                   if(!("ID" in h && "ALT_FREQS" in h)){ print "FATAL: freq.afreq 缺 ID/ALT_FREQS 列" > "/dev/stderr"; exit 1 }
                   next }
      id=$h["ID"]
      if (id in seen){ ndup++; next } ; seen[id]=1; nfreq++
      n=split(id,p,"_")
      if (n<4){ nbad++; next }
      ch=p[1]; pos=p[2]; ref=p[3]; alt=p[4]
      if ((ref=="A"&&alt=="T")||(ref=="T"&&alt=="A")||(ref=="C"&&alt=="G")||(ref=="G"&&alt=="C")){ namb++; next }
      lo=(ref<alt)?ref:alt; hi=(ref<alt)?alt:ref
      key2id[ch":"pos":"lo":"hi]=id; nkey++
      next }
    { # cnrp_match_detail.txt: $1=规范键 $2=类别 $3=1kGP原始ID
      total++
      if ($1 in key2id){ print $3, key2id[$1]; nok++ } else nmiss++ }
    END{ printf " freq.afreq: %d IDs (重复%d, 格式异常%d, 回文剔除%d) -> 规范键 %d\n", nfreq+0, ndup+0, nbad+0, namb+0, nkey+0 > "/dev/stderr"
         printf " 交集对接: match_detail %d 行, 对上 %d, 没对上 %d\n", total+0, nok+0, nmiss+0 > "/dev/stderr" }' \
    "$CNRP_FREQ" "$MATCH_DETAIL" > kgp_id_map.txt
  [ -s kgp_id_map.txt ] || { echo "FATAL: ID 对照表为空"; exit 1; }
  echo "ID 对照表: $(wc -l < kgp_id_map.txt) 行"
  cut -f1 kgp_id_map.txt > kgp_extract_ids.txt
  mark 1
fi

# ---- 2. 提取 1kGP EAS 五人群样本 + 交集位点 ----
step "2. 提取 1kGP EAS 样本与交集位点"
if done_chk 2; then :; else
  read -r HAS_FID IID_IDX POP_IDX <<< "$( awk -v pc="$POP_COL" 'NR==1{
    for(i=1;i<=NF;i++){ t=$i; sub(/^#/,"",t); sub(/\r$/,"",t); h[t]=i }
    printf "%s %s %s\n", ("FID" in h)?"yes":"no", h["IID"], (pc in h)?h[pc]:-1 }' "$KGP_PSAM" )"
  if [ "${POP_IDX:- -1}" -ge 0 ]; then
    awk -v ic="$IID_IDX" -v pc="$POP_IDX" -v pops="$POPS" -v fid="$HAS_FID" 'NR==1{next}
      BEGIN{n=split(pops,p," "); for(i=1;i<=n;i++) want[p[i]]=1}
      { sub(/\r$/,"")
        if ($pc in want){ f=(fid=="yes")?$1:0; print f, $ic } }' "$KGP_PSAM" > eas_samples.txt
  else
    read -r IID_C POP_C <<< "$( awk 'NR==1{ for(i=1;i<=NF;i++){t=$i; sub(/\r$/,"",t); h[t]=i}
      if ("SampleID" in h && "Population" in h) print h["SampleID"], h["Population"];
      else if ("sample" in h && "pop" in h) print h["sample"], h["pop"];
      else print 1, 2 }' "$POP_MAP" )"
    echo "POP_MAP 列: IID=$IID_C POP=$POP_C"
    awk -v ic="$IID_C" -v pc="$POP_C" -v pops="$POPS" '
      BEGIN{n=split(pops,p," "); for(i=1;i<=n;i++) want[p[i]]=1}
      NR==1{next} { sub(/\r$/,""); if ($pc in want) print $ic }' \
      "$POP_MAP" > wanted_iids.txt
    if [ "$HAS_FID" = yes ]; then
      awk 'NR==FNR{ w[$1]=1; next }
           { f=$1; sub(/^#/,"",f); if (f=="FID") next; if ($2 in w) print f, $2 }' \
        wanted_iids.txt "$KGP_PSAM" > eas_samples.txt
    else
      awk '{print "0", $1}' wanted_iids.txt > eas_samples.txt
    fi
  fi
  echo "目标样本数: $(wc -l < eas_samples.txt)"
  [ -s eas_samples.txt ] || { echo "FATAL: 未匹配到任何 $POPS 样本, 检查 POP_MAP/POP_COL/POPS"; exit 1; }

  extract_kgp(){
    $PLINK2 --pgen "$KGP_PGEN" --pvar "$KGP_PVAR" --psam "$KGP_PSAM" \
      --keep eas_samples.txt --extract kgp_extract_ids.txt \
      --make-bed --out kgp_sub --threads "$THREADS"
  }
  if ! extract_kgp; then
    echo "plink2 直读 .pvar.zst 失败 -> zstd 解压后重试"
    command -v zstd >/dev/null || { echo "未安装 zstd, 无法解压"; exit 1; }
    zstd -d -f -c "$KGP_PVAR" > "${KGP_PVAR%.zst}"
    KGP_PVAR="${KGP_PVAR%.zst}"
    extract_kgp
  fi
  echo "提取位点: $(wc -l < kgp_sub.bim)  样本: $(wc -l < kgp_sub.fam)"
  mark 2
fi

# ---- 3. 1kGP EAS 内 geno QC (LD 与链/等位方向无关, 无需 flip) ----
step "3. geno QC"
if done_chk 3; then :; else
  $PLINK --bfile kgp_sub --geno "$GENO" --make-bed --out kgp_h --keep-allele-order --silent
  echo "QC 后位点: $(wc -l < kgp_h.bim)"
  mark 3
fi

# ---- 4. bim ID 重写为 CNRP sumstats 格式 (cM 列置 0, 配合 --ld-wind-kb) ----
step "4. bim ID 重写"
if done_chk 4; then :; else
  awk 'BEGIN{OFS="\t"}
       FILENAME==ARGV[1]{ m[$1]=$2; next }
       { if (!($2 in m)) { print "FATAL: 提取位点缺 ID map: " $2 > "/dev/stderr"; bad++; next }
         print $1, m[$2], 0, $4, $5, $6 }' \
    kgp_id_map.txt kgp_h.bim > _bim
  if [ "${bad:-0}" -gt 0 ]; then echo "FATAL: $bad 个位点缺 ID map"; exit 1; fi
  cp kgp_h.bed kgp_final.bed; cp kgp_h.fam kgp_final.fam; mv _bim kgp_final.bim
  echo "ID 重写完成: $(wc -l < kgp_final.bim)"
  mark 4
fi

# ---- 5. 逐染色体拆分 bfile1..22 ----
step "5. 拆分 bfile1..22"
if done_chk 5; then :; else
  for c in $(seq 1 22); do
    n=$(awk -v c="$c" '$1==c' kgp_final.bim | wc -l)
    [ "$n" -gt 0 ] || { echo "FATAL: chr$c 无位点, 02 脚本 build_l2 需要 bfile1..22 全部存在"; exit 1; }
    $PLINK --bfile kgp_final --chr "$c" --make-bed --out "bfile$c" --keep-allele-order --silent
  done
  echo "bfile 数: $(ls bfile*.bed | wc -l)"
  mark 5
fi

# ---- 6. 因果 SNP 校验 (可选) + 汇总报告 ----
step "6. 因果 SNP 校验 + 汇总"
if [[ -n "$CAUSAL_IDS" ]]; then
  awk '{print $2}' kgp_final.bim | sort -u > final_ids.sorted
  sort -u "$CAUSAL_IDS" | grep -v '^$' > causal.sorted
  MISSING=$(comm -13 final_ids.sorted causal.sorted | wc -l)
  if [ "$MISSING" -gt 0 ]; then
    echo "FATAL: $MISSING 个因果 SNP 不在 LD 面板中:"
    comm -13 final_ids.sorted causal.sorted
    exit 1
  fi
  echo "因果 SNP 校验: 全部 $(wc -l < causal.sorted) 个在 LD 面板中"
else
  echo "未提供 CAUSAL_IDS, 跳过因果 SNP 校验 (主流水线中信号位点取自 00c 的交集面板, 天然在 LD 面板内)"
fi

$PLINK2 --bfile kgp_final --freq --out kgp_final_freq --threads "$THREADS" >/dev/null 2>&1
awk 'NR==1{ for(i=1;i<=NF;i++){t=$i; sub(/^#/,"",t); h[t]=i} next }
     { f=$h["ALT_FREQS"]+0; maf=(f<0.5)?f:1-f
       if(maf<0.01) rare++; else if(maf<0.05) low++; n++ }
     END{ printf "1kGP EAS 内 MAF<1%%: %d | 1%%-5%%: %d | 总: %d\n", rare+0, low+0, n+0 }' kgp_final_freq.afreq

echo "最终 LD 面板: 样本 $(wc -l < kgp_final.fam) | 位点 $(wc -l < kgp_final.bim)"
echo "逐染色体位点数:"
awk '{c[$1]++} END{for(i=1;i<=22;i++) printf "  chr%d: %d\n", i, c[i]+0}' kgp_final.bim
echo "==== 完成 $(date) ===="
echo "下一步: bash 00b_ldsc_l2.sh (在 ldsc 环境中; LD scores -> $OUTDIR/ldscore{1-22})"
