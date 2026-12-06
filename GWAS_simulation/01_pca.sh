#!/usr/bin/env bash
# ============================================================
# 01_pca.sh -- three PCAs on the sparse 2kb panel:
# full / minusLiu / minusOwn
# Usage: source env.sh && bash 01_pca.sh
# ============================================================
set -euo pipefail
W="$RUN_ROOT/work"; IN="$W/input"

run_pca() { # $1=name $2=extra plink2 arguments
  local name="$1" extra="$2"
  if [[ -f "$W/pca/${name}.eigenvec" ]]; then echo "PCA $name already exists, skipping"; return 0; fi
  echo "PCA: $name $extra"
  "$PLINK2" --pfile "$PGEN_2KB" $extra --pca "$N_PCS" \
    --out "$W/pca/${name}" --threads "$THREADS" --memory "$MEMORY"
}

run_pca full      ""
run_pca minusLiu  "--exclude range $IN/regions_liu.tsv"
run_pca minusOwn  "--exclude range $IN/regions_own.tsv"
# Regions are excluded by coordinates via --exclude range, not via variant IDs:
# the ID column of the 2kb panel is contaminated (it contains file paths,
# template strings and other junk IDs), so ID-based exclusion is unreliable.

echo "Done -> $W/pca/ (full / minusLiu / minusOwn, $N_PCS PCs each)"
