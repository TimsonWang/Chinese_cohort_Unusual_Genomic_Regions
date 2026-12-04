#!/usr/bin/env bash
# ============================================================
# 03_king_relatedness.sh -- kinship inference with KING and
# construction of the unrelated-sample list.
# The bed set is first rewritten with plink 1.9 so that A1 = minor
# allele (plink 1.9's default allele order; the input had A1 = ALT).
# KING --related / --unrelated with --degree 2 removes
# second-degree relatives; the resulting unrelated list contains
# the 2611 cohort samples of the manuscript.
# Usage: source env.sh && bash 03_king_relatedness.sh
# ============================================================
set -euo pipefail
cd "$WORK"
if [[ ! -f 03_unrelated.list ]]; then
  "$PLINK1" --bfile 02_king_input_clean --make-bed --allow-no-sex \
    --out 02_king_input_clean_king
  "$KING" -b 02_king_input_clean_king.bed --related --degree 2 --prefix 03_king
  "$KING" -b 02_king_input_clean_king.bed --unrelated --degree 2 --prefix 03_king_unrel
  tail -n +2 03_king_unrelunrelated.txt > 03_unrelated.list
  wc -l 03_unrelated.list
else echo "03_unrelated.list already exists, skipping"; fi
echo "Done -> $WORK/03_unrelated.list"
