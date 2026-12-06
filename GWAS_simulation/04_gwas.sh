#!/usr/bin/env bash
# ============================================================
# 04_gwas.sh -- three-arm GWAS: minusOwn / full / minusLiu
# Panel = gwas_ldsc all variants; covariates = first N_PCS PCs of the
# corresponding arm's PCA
# Usage: source env.sh && bash 04_gwas.sh
# ============================================================
set -euo pipefail
W="$RUN_ROOT/work"; IN="$W/input"; PH="$W/pheno"; GW="$W/gwas"
mkdir -p "$GW"
REP=${REP:-1}; N_PCS=${N_PCS:-5}
THREADS_PER=$(( THREADS / PAR )); [[ $THREADS_PER -ge 1 ]] || THREADS_PER=1
MEM_PER=$(( MEMORY / PAR ))

# Scenario discovery (main_in / main_out / sens_in / sens_out / fullC_in / fullC_out)
SCENS=$(ls "$PH"/*.pheno 2>/dev/null | xargs -n1 basename | sed 's/\.pheno$//' | grep -v '^gcta_' | sort -u)
[[ -n "$SCENS" ]] || { echo "FATAL: no scenario phenotypes under $PH, run 03 first"; exit 1; }
echo "Scenarios: $SCENS (rep=$REP, covariate PC count=$N_PCS)"

# Covariate files (eigenvec -> plink2 --covar format: FID IID + PC1-N_PCS)
# Tolerates eigenvec with/without a FID column and with/without a header:
# PC columns are located by header name, or taken as the last N_PCS columns
# when headerless; if the eigenvec lacks a FID column it is looked up from
# the fam file by IID
for arm in full minusLiu minusOwn; do
  awk -v n="$N_PCS" '
    NR==FNR { fid[$2]=$1; next }
    FNR==1 {
      if ($1 ~ /^#/ || $1=="FID" || $1=="IID") {
        pcf=0
        for (i=1; i<=NF; i++) { h=$i; sub(/^#/,"",h); if (h=="PC1") pcf=i }
        if (pcf==0) { print "FATAL: " FILENAME " header has no PC1" > "/dev/stderr"; exit 1 }
      } else { pcf = NF - n + 1 }
      iif = pcf - 1
      next
    }
    {
      if (iif > 1) f = $1
      else { f = ($iif in fid) ? fid[$iif] : "" }
      if (f == "") { print "FATAL: IID " $iif " not in fam" > "/dev/stderr"; exit 1 }
      printf "%s\t%s", f, $iif
      for (i=0; i<n; i++) printf "\t%s", $(pcf+i)
      print ""
    }' "$IN/gwas_ldsc_bed.fam" "$W/pca/${arm}.eigenvec" > "$IN/covar_${arm}.txt"
done
# Phenotype column-name list (P1,P2,...; the range syntax P1-P5 raises a
# duplicate error when REP=1)
PNAME="P1"; for r in $(seq 2 "$REP"); do PNAME="$PNAME,P$r"; done

run_one() { # $1=scenario $2=arm
  local sc="$1" arm="$2"
  local out="$GW/${sc}_${arm}"
  if [[ -f "${out}.P${REP}.glm.linear.gz" ]]; then echo "skip $sc $arm"; return 0; fi
  echo "GWAS $sc $arm"
  "$PLINK2" --pfile "$PGEN_GWAS" \
    --pheno "$PH/${sc}.pheno" --pheno-name "$PNAME" \
    --covar "$IN/covar_${arm}.txt" --covar-col-nums "3-$(( N_PCS + 2 ))" \
    --glm hide-covar --out "$out" \
    --threads "$THREADS_PER" --memory "$MEM_PER"
  find "$GW" -maxdepth 1 -name "$(basename "$out").P*.glm.*" ! -name "*.gz" \
    -print0 | xargs -0 -r -P 8 gzip -f
}
export -f run_one
export GW IN PH REP N_PCS PNAME THREADS_PER MEM_PER PGEN_GWAS PLINK2

for sc in $SCENS; do for arm in minusOwn full minusLiu; do echo "$sc $arm"; done; done \
  | xargs -P "$PAR" -n 2 bash -c 'set -euo pipefail; run_one "$1" "$2"' _
echo "GWAS done -> $GW/"
