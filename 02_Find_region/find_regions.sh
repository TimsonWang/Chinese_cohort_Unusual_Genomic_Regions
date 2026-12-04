#!/bin/bash
# =============================================================================
#  find_regions.sh -- iterative identification of unusual genomic regions
#
#  Per round: PCA on the (accumulated-exclusion) panel -> Tracy-Widom test to
#  select significant PCs -> per-PC GWAS with genomic-control adjustment on the
#  ORIGINAL panel -> cross-PC Sidak combination -> LD clumping -> NUM>=5 filter
#  -> clump intervals from SP2 members -> overlap-only merging -> accumulation
#  across rounds. Stops when a round adds no new region or MAX_ITER is reached.
#
#  Skeleton: original in-house workflow. Six corrections align it with the
#  published procedure of Liu, Wu & Wang (2022) (source code:
#  github.com/dwuab/UnRegFinder); each is marked [corr-N] below and summarized
#  in README.md.
#
#  Usage: edit the CONFIG block, then  bash find_regions.sh
# =============================================================================
set -euo pipefail

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)

# --------------------------------- CONFIG -----------------------------------
# All values can be overridden from the environment (source ../config.template.sh)
QC_DIR=${QC_DIR:-/path/to/cohort/QC}
BASE=${BASE:-$QC_DIR/05_unrelated_qc_2kb}  # QC + 2kb sparse panel (GWAS input of every round; PCA input of round 1)
OUT_DIR=${OUT_DIR:-/path/to/output/New_Region} # all outputs are written here

PLINK2=${PLINK2:-plink2}                   # PLINK 2 (see README for the version used)
RSCRIPT=${RSCRIPT:-Rscript}                # R (package: data.table)
TWSTATS=${TWSTATS:-/path/to/EIG-6.1.4/bin/twstats}     # EIGENSOFT twstats
TWTABLE=${TWTABLE:-/path/to/EIG-6.1.4/POPGEN/twtable}  # EIGENSOFT Tracy-Widom table

THREADS=${THREADS:-64}
MEMORY=${MEMORY:-64000}

NPCA=${NPCA:-50}            # fixed number of PCs per PCA round (top 50; TW test selects the significant ones)
TW_ALPHA=${TW_ALPHA:-0.001}     # TW significance threshold (p < 0.001, as in the manuscript's tracy_widom.R; not recorded by the original workflow -- adjust if yours differed)
TW_PCOL=${TW_PCOL:-0}          # p-value column of tw_stats.txt; 0 = locate the "p-value" column automatically from the header (EIG-6.1.4 output: column 5)
CLUMP_P1=${CLUMP_P1:-5e-8}
CLUMP_P2=${CLUMP_P2:-1e-3}
CLUMP_KB=${CLUMP_KB:-10000}
CLUMP_R2=${CLUMP_R2:-0.3}
GAP_BP=${GAP_BP:-1}           # [corr-3] was 500000 -> 1 (overlap-only merging, equivalent to the paper's bedtools merge)
MAX_ITER=${MAX_ITER:-4}         # maximum number of rounds (paper config: 4; stops early when no new region appears)
# -----------------------------------------------------------------------------

mkdir -p "$OUT_DIR"/logs
exec > >(tee "$OUT_DIR/logs/run.log") 2>&1
echo "== Unusual-region identification run: $(date)  BASE=$BASE =="
echo "== Corrections: corr-1 PC-GWAS on the original panel / corr-2 region-excluded clumping reference /"
echo "          corr-3 overlap-only merge + cross-round accumulation / corr-4 intervals from SP2 members only /"
echo "          corr-5 Sidak underflow fallback / corr-6 GC==0 retained =="

# ==================== main iteration ========================================
ACC_INT="$OUT_DIR/accum_intervals.bed"; : > "$ACC_INT"
PREV_MERGED=""; FINAL=""

for R in $(seq 1 "$MAX_ITER"); do
  RD="$OUT_DIR/round$R"; mkdir -p "$RD"
  echo "==================== Round $R ===================="

  ## (1) PCA panel: round 1 = original data; rounds >= 2 = original data with
  ##     the [accumulated] regions removed (as in the original workflow)
  if [ "$R" -eq 1 ]; then
    $PLINK2 --pfile "$BASE" --pca "$NPCA" --out "$RD/pca" --threads "$THREADS" --memory "$MEMORY"
  else
    $PLINK2 --pfile "$BASE" --exclude "$OUT_DIR/region_snps.txt" --make-pgen --out "$RD/input" \
      --threads "$THREADS" --memory "$MEMORY"
    $PLINK2 --pfile "$RD/input" --pca "$NPCA" --out "$RD/pca" --threads "$THREADS" --memory "$MEMORY"
  fi

  ## (2) Tracy-Widom test -> number of significant PCs
  $TWSTATS -t "$TWTABLE" -i "$RD/pca.eigenval" -o "$RD/tw_stats.txt"
  echo "-- first 3 lines of tw_stats.txt:"
  head -3 "$RD/tw_stats.txt"
  ## p-value column: TW_PCOL > 0 = fixed column; = 0 = locate the "p-value"
  ## column automatically from the header (EIG-6.1.4 output: column 5)
  if [ "$TW_PCOL" -gt 0 ]; then
    PCOL="$TW_PCOL"
  else
    PCOL=$(head -1 "$RD/tw_stats.txt" | awk '{for(i=1;i<=NF;i++) if($i=="p-value") print i}')
    PCOL=${PCOL:-5}
    echo "-- auto-located: p values = column $PCOL"
  fi
  NSIG=$(awk -v a="$TW_ALPHA" -v c="$PCOL" \
    '$c ~ /^[0-9.eE+-]+$/ && $c+0 < a {n++} END{print n+0}' "$RD/tw_stats.txt")
  NSIG=${NSIG:-0}
  echo "Round $R: number of significant PCs = $NSIG (TW p < $TW_ALPHA)"
  if [ "$NSIG" -eq 0 ]; then echo "No significant PCs, iteration ends"; break; fi

  ## (3) Significant PCs -> phenotype files (original workflow's writing;
  ##     plink2 eigenvec is in #IID PC1.. format)
  for j in $(seq 1 "$NSIG"); do
    awk -v j=$((j+1)) -v name="PC${j}" 'NR==1{print "#IID",name} NR>1{print $1,$j}' \
      OFS='\t' "$RD/pca.eigenvec" > "$RD/pheno_PC${j}.txt"
  done

  ## (4) PC-GWAS -- [corr-1] every round runs on the [original] BASE (the
  ##     original workflow mistakenly used the region-excluded panel from round 2 on)
  for j in $(seq 1 "$NSIG"); do
    $PLINK2 --pfile "$BASE" --pheno "$RD/pheno_PC${j}.txt" --pheno-name "PC${j}" \
      --adjust gc --glm allow-no-covars --out "$RD/gwas_PC${j}" \
      --threads "$THREADS" --memory "$MEMORY"
  done

  ## (5) GC is handled by --adjust gc; cross-PC Sidak combination ([corr-5][corr-6])
  $RSCRIPT "$SCRIPT_DIR/R/sidak_gc.R" "$RD"

  ## (6) Clumping -- [corr-2] LD reference: round 1 = original panel;
  ##     rounds >= 2 = region-excluded panel (paper step 4)
  if [ "$R" -eq 1 ]; then LDREF="$BASE"; else LDREF="$RD/input"; fi
  $PLINK2 --pfile "$LDREF" --clump "$RD/psidak.txt" --clump-snp-field ID --clump-field Psidak \
    --clump-p1 "$CLUMP_P1" --clump-p2 "$CLUMP_P2" --clump-kb "$CLUMP_KB" --clump-r2 "$CLUMP_R2" \
    --clump-allow-overlap --out "$RD/clumped" --threads "$THREADS" --memory "$MEMORY"

  ## (7) NUM filter + SP2 intervals + within-round merging ([corr-4]);
  ##     no qualifying clump -> iteration ends
  $RSCRIPT "$SCRIPT_DIR/R/clump2region.R" "$RD" "$BASE.pvar" "$GAP_BP" || {
    echo "Round $R: no clump with NUM>=5, iteration ends"; break; }

  ## (8) Cross-round accumulation + overlap-only merging ([corr-3])
  cat "$RD/clump_intervals.bed" >> "$ACC_INT"
  sort -k1,1 -k2,2n "$ACC_INT" | \
    awk 'BEGIN{OFS="\t"} NR==1{c=$1;s=$2;m=$3;next}
         {if ($1!=c || $2>m) {print c,s,m; c=$1;s=$2;m=$3} else {if ($3>m) m=$3}}
         END{if (NR>=1) print c,s,m}' > "$OUT_DIR/accum_regions_r$R.txt"
  NREG=$(wc -l < "$OUT_DIR/accum_regions_r$R.txt")
  echo "Round $R: region count after accumulation and merging = $NREG"

  ## (9) Stop rule: accumulated regions identical to the previous round = no new regions
  if [ -n "$PREV_MERGED" ] && cmp -s "$OUT_DIR/accum_regions_r$R.txt" "$PREV_MERGED"; then
    echo "Round $R: no new regions, iteration ends"; FINAL="$OUT_DIR/accum_regions_r$R.txt"; break
  fi
  PREV_MERGED="$OUT_DIR/accum_regions_r$R.txt"
  FINAL="$OUT_DIR/accum_regions_r$R.txt"

  ## (10) Exclusion list for the next round's PCA panel (based on the [accumulated] regions)
  $RSCRIPT "$SCRIPT_DIR/R/make_excl.R" "$BASE.pvar" "$OUT_DIR/accum_regions_r$R.txt" \
    "$OUT_DIR/region_snps.txt"
done

# ==================== final output ==========================================
echo ""
if [ -n "$FINAL" ] && [ -s "$FINAL" ]; then
  cp "$FINAL" "$OUT_DIR/final_regions.txt"
  NFINAL=$(wc -l < "$OUT_DIR/final_regions.txt")
  SPAN=$(awk '{s+=$3-$2} END{printf "%.1f", s/1e6}' "$OUT_DIR/final_regions.txt")
  echo "=================================================="
  echo "==== Done: $NFINAL unusual regions, total span ${SPAN} Mb ===="
  echo "  Final regions: final_regions.txt (CHROM START END, exact coordinates)"
  echo "  Per-round regions: round*/regions.bed; clump details: round*/clumped.clumps"
  echo "  Accumulated clump intervals: accum_intervals.bed; run log: logs/run.log"
  echo "=================================================="
else
  echo "==== No unusual regions identified ===="
fi
