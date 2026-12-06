#!/usr/bin/env bash
# ============================================================
# 00_prep.sh -- directories / bed conversion / region variant
# lists / out-of-region candidate variants
# Usage: source env.sh && bash 00_prep.sh
# ============================================================
set -euo pipefail
W="$RUN_ROOT/work"; IN="$W/input"
mkdir -p "$IN" "$W/pca" "$W/pheno" "$W/gwas" "$W/stats"

# ---- [1/4] gwas_ldsc pgen -> bed (GCTA only reads bed/bim/fam) + allele frequencies ----
if [[ ! -f "$IN/gwas_ldsc_bed.bim" ]]; then
  echo "[1/4] pgen -> bed ..."
  "$PLINK2" --pfile "$PGEN_GWAS" --make-bed --out "$IN/gwas_ldsc_bed" \
    --threads "$THREADS" --memory "$MEMORY"
else echo "[1/4] bed already exists, skipping"; fi
if [[ ! -f "$IN/freq.afreq" ]]; then
  "$PLINK2" --pfile "$PGEN_GWAS" --freq --out "$IN/freq" --threads "$THREADS"
else echo "    freq already exists, skipping"; fi

# ---- Region-file parser (works with or without header, with or without chr prefix) ----
# Output: three columns chrom start end, no header.
# Header detection: the first line is a header only if the START column ($2) is
# non-numeric -- do NOT test "first line != chr1": for a headerless file whose
# first region lies on chr11 (e.g. a centromeric region) that test would
# silently drop the first region!
norm_regions() { # $1=region file $2=output
  awk 'BEGIN{OFS="\t"} NR==1 && $2 !~ /^[0-9]+$/ {next}
       {c=$1; sub(/^chr/, "", c); print c, $2, $3}' "$1" > "$2"
}

# ---- [2/4] Region variant counts in the 2kb panel for both region sets (QC report) ----
# 纯 awk 统计: 只读文本变异表 (.pvar/.pvar.zst/.bim, 数十 MB), 不启动 plink2、
# 不装载 .pgen 基因型 —— 此步原本用 plink2 --extract range --make-just-pvar 数
# 区域内变异数, 但那会强迫 plink2 读整个 pgen (数 GB 且可能在网络盘上),
# 盘慢/文件异常时表现为长时间无响应 (且 stderr 被 2>/dev/null 吞掉无法诊断)。
echo "[2/4] Region variant counts (2kb panel)"
norm_regions "$REGIONS_LIU" "$IN/regions_liu.tsv"
norm_regions "$REGIONS_OWN" "$IN/regions_own.tsv"
if   [[ -s "$PGEN_2KB.pvar" ]];     then PV="$PGEN_2KB.pvar";     ZCAT=(cat)
elif [[ -s "$PGEN_2KB.pvar.zst" ]]; then PV="$PGEN_2KB.pvar.zst"; ZCAT=(zstd -dc)
elif [[ -s "$PGEN_2KB.bim" ]];      then PV="$PGEN_2KB.bim";      ZCAT=(cat)
else echo "FATAL: $PGEN_2KB 下找不到 .pvar / .pvar.zst / .bim"; exit 1; fi
IS_BIM=0; [[ "$PV" == *.bim ]] && IS_BIM=1
for set in liu own; do
  # .pvar 列: CHROM POS ID REF ALT;  .bim 列: CHR ID CM POS REF ALT
  "${ZCAT[@]}" "$PV" | awk -v regs="$IN/regions_${set}.tsv" -v bim="$IS_BIM" -v setn="$set" '
    FNR==NR { c=$1; sub(/^chr/,"",c); reg[c] = reg[c] " " $2 " " $3; next }
    {
      if (bim==1) { c=$1; pos=$4+0; id=$2 } else { c=$1; pos=$2+0; id=$3 }
      sub(/^chr/,"",c)
      n = split(reg[c], r, " ")
      for (i=1; i < n; i += 2) {
        if (pos >= r[i]+0 && pos <= r[i+1]+0) {
          nin++
          if (id !~ /^[0-9]+_/) njunk++      # ID 非 chr_pos 自动格式 = 可疑 ID
          break
        }
      }
    }
    END { printf "  %s: %d region variants (2kb panel; %d with malformed IDs)\n", setn, nin+0, njunk+0 }' \
    "$IN/regions_${set}.tsv" -
done

# ---- [3/4] Out-of-region candidates (gwas_ldsc panel, >= FLANK_MB from the
#           nearest boundary of either region set) ----
echo "[3/4] Out-of-region candidates (>= ${FLANK_MB}Mb)"
cat "$IN/regions_liu.tsv" "$IN/regions_own.tsv" > "$IN/regions_all.tsv"
awk -v flank_mb="$FLANK_MB" '
  NR==FNR { reg[$1] = reg[$1] " " $2 " " $3; next }
  FNR==1 { next }
  {
    flank = flank_mb * 1000000
    c=$1; sub(/^chr/, "", c); pos=$4+0        # bim: $2=ID, $4=POS
    ok = 1
    n = split(reg[c], r, " ")
    for (i = 1; i < n; i += 2) {
      s = r[i]+0; e = r[i+1]+0
      d = (pos < s) ? s - pos : (pos > e) ? pos - e : 0   # d=0 inside a region
      if (d < flank) { ok = 0; break }                    # use break, not exit (exit would kill the whole awk)
    }
    if (ok) print $2
  }' "$IN/regions_all.tsv" "$IN/gwas_ldsc_bed.bim" > "$IN/outside_ids.txt"
# Candidate MAF (>=5%)
# Locate the MAF column by header name (the ALT_FREQS column position differs
# between plink2 versions; older versions have a PROVISIONAL_REF column first).
# Note: in .afreq the ID is column 2 ($1 is CHROM).
awk 'NR==FNR{ids[$1];next}
     FNR==1{for(i=1;i<=NF;i++) if($i=="ALT_FREQS") c=i; next}
     ($2 in ids) && $c>=0.05 && $c<=0.5 {print $2"\t"$c}' \
  "$IN/outside_ids.txt" "$IN/freq.afreq" > "$IN/outside_candidates.tsv"
echo "  candidates: $(wc -l < "$IN/outside_candidates.tsv") (MAF 5-50%)"

# ---- [4/4] Report ----
echo "[4/4] Region-set summary:"
echo "  Liu : $(wc -l < "$IN/regions_liu.tsv") rows"
echo "  Own : $(wc -l < "$IN/regions_own.tsv") rows"
echo "Done -> $IN/"
