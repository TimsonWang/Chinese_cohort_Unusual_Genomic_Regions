#!/usr/bin/env bash
# ============================================================
# cojo_cond.sh -- GCTA COJO conditional analysis (summary-statistics based)
# Usage: source env.sh && bash cojo_cond.sh
# Note: COJO reconstructs conditional tests approximately from summary
#   statistics plus an in-sample LD reference, and back-derives the phenotype
#   variance / per-variant effective sample size from the statistics.
#   In a sandbox test (n=200) conditional P values differed from exact
#   individual-level regression by 2-3x (e.g. 0.019 vs 0.069). With real data
#   (large n, many variants) the error is much smaller, but variants near the
#   significance threshold may still flip. With individual-level data available,
#   exact conditional regression is preferred.
# Inputs: work/gwas/{sc}_{arm}.P{rep}.glm.linear.gz (results of 04)
#         work/input/signal_{in,out}.txt (signal lists from 02; each scenario is
#         conditioned on its own set of 51 variants)
# LD reference: gwas_ldsc_bed (same individuals as the GWAS -> no reference-LD bias)
# Output: work/cojo/{sc}.{arm}.r{rep}.cma.cojo  (all variants after conditioning, pC column = conditional P)
#         work/cojo/cojo_summary.txt (per sc x arm: mean FP after conditioning)
# Interpretation: in the defined arm, FP after conditioning ~ 0 (the structure is
#   fully absorbed by the PCs); in arms that miss the structure, residual
#   significant variants remain after conditioning -- pure structure-driven
#   false positives, unrelated to the true signals
# ============================================================
set -euo pipefail
W="$RUN_ROOT/work"; IN="$W/input"; GW="$W/gwas"; OUT="$W/cojo"
GCTA=${GCTA:-gcta64}
# Each COJO process reads the whole bfile into memory (approx. n*M/8 bytes plus
# the LD workspace; for 900k variants about 0.11 GB per 1000 samples per process),
# so total memory grows with parallelism.
# To lower parallelism for this script only (without touching other scripts):
# COJO_PAR=2 bash cojo_cond.sh
PAR=${COJO_PAR:-${PAR:-16}}; THREADS=${THREADS:-64}
mkdir -p "$OUT"
THREADS_PER=$(( THREADS / PAR )); [[ $THREADS_PER -ge 1 ]] || THREADS_PER=1

# Conditioning lists (each scenario uses its own signal set: in/out)
for exp in in out; do
  awk '{print $1}' "$IN/signal_${exp}.txt" > "$IN/cond_${exp}.txt"
done

run_one() { # $1=glm.gz  $2=sc  $3=arm  $4=rep
  local f="$1" sc="$2" arm="$3" rep="$4"
  local out="$OUT/$sc.$arm.r$rep"
  [[ -f "${out}.cma.cojo" ]] && { echo "skip $sc.$arm.r$rep"; return 0; }
  local exp="${sc##*_}" tmp
  tmp=$(mktemp -d)
  # glm -> COJO summary statistics (columns located by header name, tolerating
  # plink2 version differences; A1 = effect allele)
  zcat "$f" | awk 'NR==1{
      for(i=1;i<=NF;i++){h=$i; sub(/^#/,"",h)
        if(h=="ID")c_id=i; else if(h=="REF")c_ref=i; else if(h=="A1")c_a1=i
        else if(h=="A1_FREQ")c_fr=i; else if(h=="BETA")c_b=i; else if(h=="SE")c_se=i
        else if(h=="P")c_p=i; else if(h=="OBS_CT")c_n=i}
      print "SNP\tA1\tA2\tfreq\tb\tse\tp\tn"; next}
    $c_p!="NA" && $c_p!="" && $c_b!="NA" && $c_b!="" {
      print $c_id"\t"$c_a1"\t"$c_ref"\t"$c_fr"\t"$c_b"\t"$c_se"\t"$c_p"\t"$c_n}' > "$tmp/sumstats.txt"
  "$GCTA" --bfile "$IN/gwas_ldsc_bed" --cojo-file "$tmp/sumstats.txt" \
    --cojo-cond "$IN/cond_${exp}.txt" --out "$out" --thread-num "$THREADS_PER" \
    > "$tmp/gcta.log" 2>&1 || { echo "COJO_FAIL $sc.$arm.r$rep (see $tmp/gcta.log)"; return 1; }
  rm -rf "$tmp"
}
export -f run_one
export OUT IN GCTA THREADS_PER

# ---- [1/2] COJO conditioning (breakpoint-safe: skip existing .cma.cojo) ----
ls "$GW"/*.P*.glm.linear.gz 2>/dev/null | while read -r f; do
  b=$(basename "$f"); b=${b%.glm.linear.gz}          # {sc}_{arm}.P{r}
  rep=${b##*.}; rep=${rep#P}
  rest=${b%.*}; arm=${rest##*_}; sc=${rest%_*}
  echo "$f $sc $arm $rep"
done | xargs -P "$PAR" -L 1 bash -c \
  'set -euo pipefail; run_one "$1" "$2" "$3" "$4"' _

# ---- [2/2] Count over all .cma.cojo files (independent of whether COJO reran) ----
: > "$OUT/_raw.tsv"
for f in "$OUT"/*.cma.cojo; do
  [[ -f "$f" ]] || continue
  b=$(basename "$f" .cma.cojo)                       # {sc}.{arm}.r{rep}
  rep=${b##*.r}; rest=${b%.r$rep}
  arm=${rest##*.}; sc=${rest%.*}
  exp="${sc##*_}"
  awk -v OFS="\t" -v sc="$sc" -v arm="$arm" -v rep="$rep" '
    NR==FNR{sig[$1]; next}
    FNR==1{for(i=1;i<=NF;i++){h=$i; if(h=="SNP")c_s=i; else if(h=="pC")c_p=i} next}
    $c_p=="NA" || $c_p==""{next}
    {nt++; p=$c_p+0
     if(p<1e-5){n1++; if(!($c_s in sig))f1++}
     if(p<5e-8 && !($c_s in sig))f5++}
    END{print "RESULT", sc, arm, rep, nt+0, f5+0, f1+0}' \
    "$IN/cond_${exp}.txt" "$f" >> "$OUT/_raw.tsv"
done

# Summary (means across replicates)
Rscript - "$OUT" <<'RS'
a <- commandArgs(TRUE); OUT <- a[1]
r <- read.table(file.path(OUT, "_raw.tsv"), header = FALSE,
                col.names = c("tag","sc","arm","rep","n_test","fp5","fp1"))
s <- aggregate(cbind(fp5, fp1, n_test) ~ sc + arm, r[, -1], mean)
s <- s[order(s$sc, match(s$arm, c("minusOwn","full","minusLiu"))), ]
write.table(s, file.path(OUT, "cojo_summary.txt"), sep = "\t",
            quote = FALSE, row.names = FALSE)
cat("FP after COJO conditioning (means across replicates, non-signal variants):\n"); print(s, row.names = FALSE)
RS
rm -f "$OUT/_raw.tsv"
echo "Done -> $OUT/"
