#!/usr/bin/env bash
# ============================================================
# 05_sparsify_2kb.sh -- 2 kb sparse panel (final PCA/GWAS set),
# thinned from 04b_unrelated_qc with --bp-space 2000
# Usage: source env.sh && bash 05_sparsify_2kb.sh
# ============================================================
set -euo pipefail
cd "$WORK"
if [[ ! -f 05_unrelated_qc_2kb.pgen ]]; then
  "$PLINK2" --pfile 04b_unrelated_qc --bp-space 2000 --make-pgen \
    --out 05_unrelated_qc_2kb --threads "$THREADS" --memory "$MEMORY"
else echo "05_unrelated_qc_2kb already exists, skipping"; fi
echo "Done -> $WORK/05_unrelated_qc_2kb.pgen"
