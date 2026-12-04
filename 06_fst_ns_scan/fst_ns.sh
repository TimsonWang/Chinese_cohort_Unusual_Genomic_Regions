#!/bin/bash
# =============================================================================
# fst_ns.sh -- genome-wide North-vs-South Fst window scan + target-region
#              comparison (one-shot: Fst -> Table S6 + attribution tests + figs)
#
# Method: plink2 --fst (Hudson, ratio-of-averages) per SNP -> 1 Mb
#         non-overlapping windows (mean) -> in-region vs background
#         Wilcoxon + empirical percentiles.
# Design: a whole-genome scan gives the empirical null distribution of window
#         Fst, so "is the region outstanding" is answerable (a per-region Fst
#         alone has no background). Two label sets are scanned:
#           ns   = full North/South labels (main analysis)
#           nsex = labels from the region-excluded ADMIXTURE run
#                  (sensitivity: labels independent of the tested regions,
#                  excluding circularity)
# Input:  QC'd unrelated panel (pgen/pvar/psam or bed/bim/fam, auto-detected)
#         + North/South labels csv reused from the ADMIXTURE step (ADMIXTURE
#         is not rerun) + region list (3 columns: chr start end).
# Note:   region membership uses interval overlap (window [start,end] vs
#         region [START,END] share any bp), consistent with the manuscript.
# =============================================================================
set -euo pipefail

# ------------------------------- CONFIG --------------------------------------
SNP_QC=${SNP_QC:-/path/to/panel_qc_unrelated}          # QC'd unrelated panel prefix (pgen/pvar/psam or bed/bim/fam)
NS_LABELS=${NS_LABELS:-/path/to/NS_labels_two_runs.csv} # North/South labels from the ADMIXTURE step (run,IID,pop,Q,NS)
REGIONS_BED=${REGIONS_BED:-/path/to/output/New_Region/region_final.txt}  # target regions (3 columns: chr start end; 02_Find_region's final 500kb-merged region set)
OUT=${OUT:-/path/to/output/fst_ns}                      # output directory
PLINK2=${PLINK2:-plink2}
THREADS=${THREADS:-8}
WIN=${WIN:-1000000}                         # window size (bp, non-overlapping)
MIN_SNP=${MIN_SNP:-20}                      # minimum SNPs per window (fewer -> excluded from statistics)
MAF=${MAF:-0.01}                            # per-SNP MAF floor (low-frequency Hudson Fst is noisy); 0 disables
# -----------------------------------------------------------------------------

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# R driver for step 3 (expects fst_s6_repro.R and regions_attribution.csv
# next to this script unless overridden):
FST6_R=${FST6_R:-$SCRIPT_DIR/fst_s6_repro.R}
REGIONS_CSV=${REGIONS_CSV:-$SCRIPT_DIR/regions_attribution.csv}   # Table1-derived attribution table
mkdir -p "$OUT"/logs; cd "$OUT"
exec > >(tee logs/run.log) 2>&1
echo "== fst_ns $(date) =="

## 0. preflight + genotype format detection
for f in "$NS_LABELS" "$REGIONS_BED" "$FST6_R" "$REGIONS_CSV"; do
  [ -e "$f" ] || { echo "missing: $f"; exit 1; }
done
if [ -e "$SNP_QC.pgen" ] && [ -e "$SNP_QC.pvar" ] && [ -e "$SNP_QC.psam" ]; then
  FILE_ARG="--pfile $SNP_QC"; SAMPLE_FILE="$SNP_QC.psam"; PHENO_HDR=1
  # psam header may be "#FID IID ..." or "#IID ..." (FID column optional);
  # detect the IID column position
  read -r IID_COL HAS_FID <<< "$(head -1 "$SAMPLE_FILE" | sed 's/^#//' | awk '{ic=0; fc=0; for(i=1;i<=NF;i++) if($i=="IID") ic=i; if(ic>1 && $(ic-1)=="FID") fc=1; print ic+0, fc+0}')"
  [ "$IID_COL" -ge 1 ] || { echo "no IID column in psam header: $(head -1 "$SAMPLE_FILE")"; exit 1; }
elif [ -e "$SNP_QC.bed" ] && [ -e "$SNP_QC.bim" ] && [ -e "$SNP_QC.fam" ]; then
  FILE_ARG="--bfile $SNP_QC"; SAMPLE_FILE="$SNP_QC.fam"; PHENO_HDR=0; IID_COL=2; HAS_FID=1
else
  echo "genotype files not found: $SNP_QC.{pgen,pvar,psam} or .{bed,bim,fam}"; exit 1
fi
NSNP=$(grep -vc '^#' "$SNP_QC.pvar" 2>/dev/null || grep -vc '^#' "$SNP_QC.bim")
NSAM=$(grep -vc '^#' "$SNP_QC.psam" 2>/dev/null || grep -vc '^#' "$SNP_QC.fam")
echo "panel: $SNP_QC ($NSAM samples x $NSNP sites) | window $WIN bp"
NREG=$(awk 'NF>=3 && $2 ~ /^[0-9]+$/ && $3 ~ /^[0-9]+$/ {c++} END{print c+0}' "$REGIONS_BED")
echo "region file: $REGIONS_BED ($NREG rows)"
MAF_ARG=$(awk -v m="$MAF" 'BEGIN{print (m>0) ? "--maf " m : ""}')

## 1. phenotype files (cohort North/South, two label sets)
## NS_labels_two_runs.csv (run,IID,pop,Q_CHB,NS); R write.csv quotes fields,
## so quotes are stripped before splitting. pop == "-" selects cohort samples
## (reference-panel rows carry a population code and are excluded).
awk -v hdr="$PHENO_HDR" -v ic="$IID_COL" -v fc="$HAS_FID" \
    'NR==FNR{gsub(/"/, ""); split($0, F, ","); if(FNR>1 && F[1]=="full" && F[3]=="-") lab[F[2]]=F[5]; next}
     (FNR>hdr && ($ic in lab)){ f=(fc==1 ? $(ic-1) : "0"); print f, $ic, lab[$ic]}' \
    "$NS_LABELS" "$SAMPLE_FILE" > _ns_body.txt
{ echo -e "FID\tIID\tNS"; cat _ns_body.txt; } > ns.pheno
echo "cohort labels (full): North=$(awk '$3=="North"' ns.pheno | wc -l) South=$(awk '$3=="South"' ns.pheno | wc -l)"
[ "$(tail -n +2 ns.pheno | wc -l)" -gt 0 ] || { echo "error: full-label join produced 0 rows -- check NS_LABELS format / IID match. First 3 lines:"; head -3 "$NS_LABELS"; exit 1; }
awk -v hdr="$PHENO_HDR" -v ic="$IID_COL" -v fc="$HAS_FID" \
    'NR==FNR{gsub(/"/, ""); split($0, F, ","); if(FNR>1 && F[1]=="exreg" && F[3]=="-") lab[F[2]]=F[5]; next}
     (FNR>hdr && ($ic in lab)){ f=(fc==1 ? $(ic-1) : "0"); print f, $ic, lab[$ic]}' \
    "$NS_LABELS" "$SAMPLE_FILE" > _nsex_body.txt
{ echo -e "FID\tIID\tNS"; cat _nsex_body.txt; } > ns_exreg.pheno
echo "cohort labels (exreg): North=$(awk '$3=="North"' ns_exreg.pheno | wc -l) South=$(awk '$3=="South"' ns_exreg.pheno | wc -l)"
[ "$(tail -n +2 ns_exreg.pheno | wc -l)" -gt 0 ] || { echo "error: exreg-label join produced 0 rows -- check NS_LABELS format / IID match. First 3 lines:"; head -3 "$NS_LABELS"; exit 1; }

## 2. per-SNP Fst (two contrasts; finished passes are skipped)
if [ ! -f fst_ns.North.South.fst.var ]; then
  echo "==== Fst: cohort North vs South ===="
  $PLINK2 $FILE_ARG --pheno ns.pheno --pheno-name NS $MAF_ARG \
    --fst NS report-variants --out fst_ns --threads "$THREADS" > logs/fst_ns.log 2>&1
  cat fst_ns.fst.summary
fi
if [ ! -f fst_nsex.North.South.fst.var ]; then
  echo "==== Fst: cohort North vs South (exreg labels, sensitivity) ===="
  $PLINK2 $FILE_ARG --pheno ns_exreg.pheno --pheno-name NS $MAF_ARG \
    --fst NS report-variants --out fst_nsex --threads "$THREADS" > logs/fst_nsex.log 2>&1
  cat fst_nsex.fst.summary
fi
FST_NS_VAR=$(ls fst_ns.*.fst.var | head -1)
FST_NSEX_VAR=$(ls fst_nsex.*.fst.var | head -1)
echo "per-SNP files: $FST_NS_VAR | $FST_NSEX_VAR"

## 3. window aggregation + Table S6 + attribution Wilcoxon tests + figures (R)
##    fst_s6_repro.R replaces fst_windows.R: same positional-arg style, plus
##    TableS6_reproduced.csv and R6_wilcoxon_tests.csv; plotting code unchanged.
##    WIN and MIN_SNP from the CONFIG block are passed through.
Rscript "$FST6_R" "$FST_NS_VAR" "$FST_NSEX_VAR" "$REGIONS_CSV" "$REGIONS_BED" s6 "$WIN" "$MIN_SNP"

echo "== done $(date) == outputs in $OUT/s6/ =="
