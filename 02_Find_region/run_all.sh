#!/usr/bin/env bash
# ============================================================
# run_all.sh -- Find_region module, 3 steps
#   1. find_regions.sh   iterative unusual-region identification
#                        (final_regions.txt = accumulated, overlap-merged)
#   2. merge_region.R    final 500 kb merge -> region_final.txt
#                        (THE region set used by every downstream module)
#   3. make_region_snps.R region SNPs of the consumer panel, by coordinate
#                        -> region_snps_final.txt
# Usage: source env.sh && bash run_all.sh
#        source env.sh && bash run_all.sh 2   # resume from step 2
# ============================================================
set -euo pipefail
SDIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
START_AT=${1:-1}

if [ ! -s "$OUT_DIR/final_regions.txt" ] || [ "$START_AT" -le 1 ]; then
  echo "==== step 1: iterative region identification ===="
  bash "$SDIR/find_regions.sh"
fi

if [ "$START_AT" -le 2 ]; then
  echo "==== step 2: final 500 kb merge -> region_final.txt ===="
  "$RSCRIPT" "$SDIR/merge_region.R" "$OUT_DIR" "${MERGE_GAP_BP:-500000}"
fi

if [ "$START_AT" -le 3 ]; then
  echo "==== step 3: region SNPs of the consumer panel ===="
  CONSUMER_VARIANTS=${CONSUMER_VARIANTS:?set CONSUMER_VARIANTS to the .bim or plain .pvar \
of the panel that will exclude the region SNPs (e.g. the merged CNRP+1kGP panel)}
  "$RSCRIPT" "$SDIR/make_region_snps.R" "$OUT_DIR/region_final.txt" \
             "$CONSUMER_VARIANTS" "$OUT_DIR/region_snps_final.txt"
fi

echo "==== Find_region module done ===="
echo "  final_regions.txt      : accumulated regions, overlap-merged (iteration output)"
echo "  region_final.txt       : FINAL region set after the 500 kb merge (downstream input)"
echo "  region_snps_final.txt  : consumer-panel variants inside the final regions (downstream input)"
