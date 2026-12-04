#!/bin/bash
# ============================================================================
# merge_1kgp_cnrp_v3.sh
# 1kGP 30x 高覆盖 (hg38) CHS+CHB 参考面板 与 CNRP WGS 的位点校正 + plink1.9 合并
#
# 流程:
#   0b. CNRP pgen/pvar/psam -> bed/bim/fam (仅 chr1-22)
#   1.  提取 CHS+CHB (仅 chr1-22), FID 重写为人群代码
#   2.  1kGP 位点级 QC (缺失率/MAF)
#   3.  双方 bim ID 重写为规范 ID = chr:pos:等位基因对(字母序); 匹配分类:
#       match=同碱基对(顺序无关, plink1.9 自动对齐) / flip=互补链(--flip 回救) /
#       ambiguous=A/T、C/G(链不可判定, 剔除) / no_match=单侧独有(剔除, 取交集)
#   4-6. plink1.9 --bmerge 合并
#   7.  1kGP rsID 回填
#   8.  汇总报告
#
# 断点续跑: 每步完成后在 OUTDIR 留 .done_<步>_<配置指纹> 标记, 重跑时自动跳过;
#           任何 CONFIG 参数变更会改变指纹 -> 全部步骤自动重跑。
#           强制全部重跑: rm -f $OUTDIR/.done_*
# ============================================================================
set -euo pipefail

# ================================ CONFIG ====================================
# Inputs (directly downloadable): 1kGP 30x hg38 pgen/pvar.zst/psam + ALL.panel
KGP_PGEN="${KGP_PGEN:-/path/to/1kGP_EAS/1kGP.snp_indel.split_multiallelics.pgen}"
KGP_PVAR="${KGP_PVAR:-/path/to/1kGP_EAS/1kGP.snp_indel.split_multiallelics.pvar.zst}"
KGP_PSAM="${KGP_PSAM:-/path/to/1kGP_EAS/1kGP.snp_indel.split_multiallelics.psam}"
POP_COL="${POP_COL:-POP}" # psam 中人群列名 (NYGC 30x psam 无此列, 用下面的 POP_MAP)
POP_MAP="${POP_MAP:-/path/to/1kGP_EAS/ALL.panel}"
POPS="${POPS:-CHS CHB}" # 提取的人群
CHR="${CHR:-1-22}"      # 染色体范围 (30x 面板含 PAR1/PAR2/chrX 等, plink1.9 不认, 统一只留 1-22)
# CNRP QC 产物 (01_QC 的 04b_unrelated_panels.sh 输出; plink2 格式, 脚本内部先转 bed/bim/fam)
CNRP_PGEN="${CNRP_PGEN:-/path/to/cohort/QC/04b_unrelated_qc.pgen}"
CNRP_PVAR="${CNRP_PVAR:-/path/to/cohort/QC/04b_unrelated_qc.pvar}"
CNRP_PSAM="${CNRP_PSAM:-/path/to/cohort/QC/04b_unrelated_qc.psam}"
OUTDIR="${OUTDIR:-/path/to/output/merge_1kgp_cnrp}"

GENO="${GENO:-0.05}"            # 位点缺失率阈值 (CHS+CHB 内)
MAF="${MAF:-0.05}"              # 位点 MAF 阈值 (CHS+CHB 内)
SNPS_ONLY="${SNPS_ONLY:-false}" # true=只留 SNP; false=SNP+indel 都留 (最大化合并)
KEEP_AMBIGUOUS="${KEEP_AMBIGUOUS:-false}"  # true=保留 A/T、C/G 位点 (不推荐)
THREADS="${THREADS:-4}"
PLINK2="${PLINK2:-plink2}"
PLINK="${PLINK:-plink}" # plink1.9
# ============================================================================

mkdir -p "$OUTDIR"; cd "$OUTDIR"
LOG=merge_1kgp_cnrp.log
exec > >(tee -a "$LOG") 2>&1
echo "==== merge_1kgp_cnrp_v3 $(date) ===="
step(){ echo; echo ">>>> $1 $(date +%T)"; }

# ---- 断点标记: 配置指纹变了自动全部重跑 ----
GFP=$(echo "$KGP_PGEN|$KGP_PVAR|$KGP_PSAM|$POP_MAP|$POPS|$CHR|$CNRP_PGEN|$CNRP_PVAR|$CNRP_PSAM|$GENO|$MAF|$SNPS_ONLY|$KEEP_AMBIGUOUS" | md5sum | cut -c1-10)
done_chk(){ [ -f ".done_$1_$GFP" ] && { echo "  跳过 (已完成, 配置未变)"; return 0; } || return 1; }
mark(){ touch ".done_$1_$GFP"; }

# ---- 0. 预检 (每次都跑, 瞬时) ----
step "0. 预检"
for f in "$KGP_PGEN" "$KGP_PVAR" "$KGP_PSAM" "$POP_MAP" "$CNRP_PGEN" "$CNRP_PVAR" "$CNRP_PSAM"; do
  [ -e "$f" ] || { echo "缺少输入文件: $f"; exit 1; }
done
$PLINK  --version | head -1
$PLINK2 --version | head -1

# ---- 0b. CNRP pgen/pvar/psam -> bed/bim/fam (仅 chr1-22) ----
step "0b. CNRP 转换为 bed/bim/fam (chr $CHR)"
if done_chk 0b; then :; else
  $PLINK2 --pgen "$CNRP_PGEN" --pvar "$CNRP_PVAR" --psam "$CNRP_PSAM" \
          --chr "$CHR" --make-bed --out cnrp_raw --threads "$THREADS"
  echo "CNRP 位点数: $(wc -l < cnrp_raw.bim)  样本数: $(wc -l < cnrp_raw.fam)"
  mark 0b
fi
CNRP_BFILE=cnrp_raw

# ---- 1. 提取 CHS+CHB (plink2 直读 .pvar.zst; 失败则 zstd 解压重试) ----
step "1. 提取 ${POPS} 子集 (chr $CHR)"
# 人群来源 1: psam 内的人群列; 来源 2: 外挂 POP_MAP (NYGC 30x psam 只有 #IID PAT MAT SEX)
read -r HAS_FID IID_IDX POP_IDX <<< "$( awk -v pc="$POP_COL" 'NR==1{
  for(i=1;i<=NF;i++){ t=$i; sub(/^#/,"",t); sub(/\r$/,"",t); h[t]=i }
  printf "%s %s %s\n", ("FID" in h)?"yes":"no", h["IID"], (pc in h)?h[pc]:-1 }' "$KGP_PSAM" )"

write_lists(){  # $1=IID列号 $2=人群列号 $3=文件 $4=psam是否含FID列
  awk -v ic="$1" -v pc="$2" -v pops="$POPS" -v fid="$4" 'NR==1{next}
    BEGIN{n=split(pops,p," "); for(i=1;i<=n;i++) want[p[i]]=1}
    { sub(/\r$/,"")
      if ($pc in want){ f=(fid=="yes")?$1:0; print f, $ic; print $ic, $pc > "eas_iid_pop.txt" } }' "$3" > eas_samples.txt
}
if [ "${POP_IDX:- -1}" -ge 0 ]; then
  write_lists "$IID_IDX" "$POP_IDX" "$KGP_PSAM" "$HAS_FID"
else
  [ -e "$POP_MAP" ] || {
    echo "psam 无人群列 (表头: $(head -1 "$KGP_PSAM")) 且未找到 POP_MAP 文件: $POP_MAP"
    echo "请设 POP_MAP=路径 (如 1kGP_EAS/ALL.panel, 或官方 3202 人群表)"
    exit 1; }
  read -r IID_C POP_C <<< "$( awk 'NR==1{ for(i=1;i<=NF;i++){t=$i; sub(/\r$/,"",t); h[t]=i}
    if ("SampleID" in h && "Population" in h) print h["SampleID"], h["Population"];
    else if ("sample" in h && "pop" in h) print h["sample"], h["pop"];
    else print 1, 2 }' "$POP_MAP" )"
  echo "POP_MAP 列: IID=$IID_C POP=$POP_C"
  write_lists "$IID_C" "$POP_C" "$POP_MAP" no
fi
echo "目标样本数: $(wc -l < eas_samples.txt)"

extract_kgp(){
  $PLINK2 --pgen "$KGP_PGEN" --pvar "$KGP_PVAR" --psam "$KGP_PSAM" \
          --chr "$CHR" --keep eas_samples.txt --make-bed --out kgp_eas_raw --threads "$THREADS"
}
if done_chk 1; then :; else
  if ! extract_kgp; then
    echo "plink2 直读 .pvar.zst 失败 -> zstd 解压后重试"
    command -v zstd >/dev/null || { echo "未安装 zstd, 无法解压"; exit 1; }
    zstd -d -c "$KGP_PVAR" > "${KGP_PVAR%.zst}"
    KGP_PVAR="${KGP_PVAR%.zst}"
    extract_kgp
  fi
  # FID 重写为人群代码 (合并后 fam 可直接当分组协变量)
  awk 'NR==FNR{pop[$1]=$2; next} {$1=($2 in pop)?pop[$2]:$1; print}' \
      eas_iid_pop.txt kgp_eas_raw.fam > _f && mv _f kgp_eas_raw.fam
  awk '{c[$1]++} END{for(k in c) print "  ", k, c[k]}' kgp_eas_raw.fam
  mark 1
fi

# ---- 2. 1kGP 位点级 QC ----
step "2. 1kGP 位点级 QC (geno=$GENO, maf=$MAF)"
if done_chk 2; then :; else
  awk '$5=="*" || $6=="*" {print $2}' kgp_eas_raw.bim > star_alleles.txt
  echo "星等位基因 <*> 位点数: $(wc -l < star_alleles.txt)"
  SNPFLAG=""; [ "$SNPS_ONLY" = true ] && SNPFLAG="--snps-only"
  EXCL=""; [ -s star_alleles.txt ] && EXCL="--exclude star_alleles.txt"
  $PLINK --bfile kgp_eas_raw $EXCL $SNPFLAG --geno "$GENO" --maf "$MAF" \
         --make-bed --out kgp_qc --keep-allele-order
  echo "QC 后位点数: $(wc -l < kgp_qc.bim)"
  mark 2
fi

# ---- 3. 规范化重键 + 匹配分类 ----
step "3. 规范 ID 重键 + 匹配分类"
if done_chk 3; then :; else
  # 染色体命名统一为 CNRP 风格 (chr 前缀有无必须一致, 否则 plink1.9 合并按不同染色体处理)
  CHRSTYLE=$(awk 'NR==1{print ($1~/^chr/)?"chr":"plain"}' "${CNRP_BFILE}.bim")
  echo "染色体命名风格 (以 CNRP 为准): $CHRSTYLE"

  cat > harmonize.awk <<'AWKEOF'
function comp(a){ return a=="A"?"T": a=="T"?"A": a=="C"?"G": a=="G"?"C": a }
function canon(ch,pos,x,y,  lo,hi){ lo=(x<y)?x:y; hi=(x<y)?y:x; return ch":"pos":"lo":"hi }
function fixchr(ch){ sub(/^chr/,"",ch); if (CHRSTYLE=="chr") return "chr" ch; return ch }
function issnp(x,y){ return length(x)==1 && length(y)==1 && \
  (x=="A"||x=="C"||x=="G"||x=="T") && (y=="A"||y=="C"||y=="G"||y=="T") }
NR==FNR{  # pass1: 1kGP bim -> 规范键索引 + 重写 bim
  ch=fixchr($1); k=canon(ch,$4,$5,$6)
  if (k in kseen) { kdup++; print k > (out"/kgp_dup_ids.txt") } else { kseen[k]=1; krs[k]=$2; nk++ }
  print ch, k, $3, $4, $5, $6 > (out"/kgp_canon.bim")
  next
}
{         # pass2: CNRP bim -> 分类 + 重写 bim (每行都写, 保持与 bed 对齐)
  ch=fixchr($1); k=canon(ch,$4,$5,$6)
  isdup = (k in cseen); if (isdup) { cdup++; print k > (out"/cnrp_dup_ids.txt") }
  cseen[k]=1
  snp=issnp($5,$6)
  selfcomp = snp && (k == canon(ch,$4,comp($5),comp($6)))
  fk=canon(ch,$4,comp($5),comp($6))   # flip 后的规范键
  cls=""; usek=k
  if (selfcomp && !KEEPAMB) { na++; print k > (out"/cnrp_drop_ambiguous.txt") }
  else if (k in kseen)           { nm++; cls="match" }
  else if (snp && (fk in kseen)) { nf++; cls="flip"; usek=fk }
  else { nn++; print k > (out"/cnrp_drop_nomatch.txt") }
  print ch, usek, $3, $4, $5, $6 > (out"/cnrp_canon.bim")
  if (cls != "" && !isdup) {
    mkeys[usek]=1
    print usek > (out"/cnrp_matched_ids.txt")
    if (cls=="flip") print usek > (out"/cnrp_flip_ids.txt")
    print usek, cls, krs[usek] > (out"/cnrp_match_detail.txt")
  }
}
END{
  for (k in mkeys) { nkq++; print k > (out"/kgp_matched_ids.txt") }
  printf "CNRP : match=%d flip=%d ambiguous_drop=%d no_match=%d 自身重复=%d\n", nm, nf, na, nn, cdup
  printf "1kGP : 总=%d 自身重复=%d 被CNRP匹配=%d\n", nk, kdup, nkq
}
AWKEOF
  # bed/fam 复制 + bim 重写 (原位改 ID 列, 行序不变, 与 bed 对齐保持)
  cp "${CNRP_BFILE}.bed" cnrp_canon.bed; cp "${CNRP_BFILE}.fam" cnrp_canon.fam
  cp kgp_qc.bed kgp_canon.bed;           cp kgp_qc.fam  kgp_canon.fam
  awk -v out="$OUTDIR" -v CHRSTYLE="$CHRSTYLE" -v KEEPAMB="$([ "$KEEP_AMBIGUOUS" = true ] && echo 1 || echo 0)" \
      -f harmonize.awk kgp_qc.bim "${CNRP_BFILE}.bim"
  mark 3
fi
# 重复规范 ID (同 pos 同碱基对出现两次) 必须剔除, 否则合并报 duplicate ID
DUPFLAG_C=""; DUPFLAG_K=""
[ -s cnrp_dup_ids.txt ] && DUPFLAG_C="--exclude cnrp_dup_ids.txt"
[ -s kgp_dup_ids.txt ]  && DUPFLAG_K="--exclude kgp_dup_ids.txt"

# ---- 4. CNRP 侧: 提取交集 -> (互补链 flip) ----
step "4. CNRP 等位基因校正"
if done_chk 4; then :; else
  if [ -s cnrp_flip_ids.txt ]; then
    $PLINK --bfile cnrp_canon $DUPFLAG_C --extract cnrp_matched_ids.txt \
           --flip cnrp_flip_ids.txt --make-bed --out cnrp_h --keep-allele-order
  else
    $PLINK --bfile cnrp_canon $DUPFLAG_C --extract cnrp_matched_ids.txt \
           --make-bed --out cnrp_h --keep-allele-order
  fi
  mark 4
fi

# ---- 5. 1kGP 侧: 提取交集 ----
step "5. 1kGP 侧提取"
if done_chk 5; then :; else
  $PLINK --bfile kgp_canon $DUPFLAG_K --extract kgp_matched_ids.txt \
         --make-bed --out kgp_h --keep-allele-order
  mark 5
fi

# ---- 6. plink1.9 合并 ----
step "6. plink1.9 --bmerge"
if done_chk 6; then :; else
  $PLINK --bfile cnrp_h --bmerge kgp_h.bed kgp_h.bim kgp_h.fam \
         --make-bed --out merged_raw --keep-allele-order || true
  if [ -s merged_raw.missnp ]; then
    echo "错误: 仍有 $(wc -l < merged_raw.missnp) 个冲突位点 (不应发生), 前 10 个:"
    head merged_raw.missnp; exit 1
  fi
  [ -e merged_raw.bed ] || { echo "合并失败, 见上方日志"; exit 1; }
  mark 6
fi

# ---- 7. rsID 回填 ----
step "7. rsID 回填 (来自 1kGP)"
if done_chk 7; then :; else
  awk 'NR==FNR{ if ($3!=".") rs[$1]=$3; next } ($2 in rs){ $2=rs[$2]; print; next } { print }' \
      cnrp_match_detail.txt merged_raw.bim > _bim
  cp merged_raw.bed _bed; cp merged_raw.fam _fam
  mv _bim merged_raw.bim; mv _bed merged_raw.bed; mv _fam merged_raw.fam
  $PLINK --bfile merged_raw --make-bed --out cnrp_1kgp_CHSCHB --keep-allele-order
  mark 7
fi

# ---- 8. 汇总报告 (每次都跑, 快) ----
step "8. 汇总报告"
$PLINK --bfile cnrp_1kgp_CHSCHB --freq --out merged_freq --silent
echo "最终: 样本 $(wc -l < cnrp_1kgp_CHSCHB.fam) | 位点 $(wc -l < cnrp_1kgp_CHSCHB.bim)"
CN=$(wc -l < "${CNRP_BFILE}.bim"); KN=$(wc -l < kgp_qc.bim); MN=$(wc -l < cnrp_1kgp_CHSCHB.bim)
awk -v cn="$CN" -v kn="$KN" -v mn="$MN" 'BEGIN{
  printf "  CNRP  %d 位点中合并 %d (%.1f%%)\n", cn, mn, 100*mn/cn
  printf "  1kGP  %d 位点中合并 %d (%.1f%%)\n", kn, mn, 100*mn/kn }'
echo "rsID 回填数: $(awk '$3!="."' cnrp_match_detail.txt | wc -l)"
echo "MAF 分布 (合并面板):"
awk 'NR>1{ if($5<=0.05) a++; else if($5<0.5) b++; else c++ }
     END{printf "  MAF<=0.05: %d   0.05<MAF<0.5: %d   MAF>=0.5: %d\n", a+0, b+0, c+0}' merged_freq.frq
echo "==== 完成 $(date) ===="
