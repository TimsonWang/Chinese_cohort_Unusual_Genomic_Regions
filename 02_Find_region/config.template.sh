#!/usr/bin/env bash
# ============================================================
# Configuration for the Find_region module (iterative unusual-
# region identification + final 500 kb merge + region SNP list)
#
# Setup:
#   cp config.template.sh env.sh    # env.sh is git-ignored
#   edit env.sh: replace every /path/to/... with a real location
#   source env.sh && bash run_all.sh
# ============================================================

# ---- Inputs (from 01_QC) ----
export QC_DIR=/path/to/cohort/QC
export BASE=$QC_DIR/05_unrelated_qc_2kb    # QC'd unrelated cohort, 2 kb sparse panel (pgen/pvar/psam)

# ---- Binaries ----
export PLINK2=${PLINK2:-plink2}
export RSCRIPT=${RSCRIPT:-Rscript}
export TWSTATS=/path/to/EIG-6.1.4/bin/twstats      # EIGENSOFT twstats
export TWTABLE=/path/to/EIG-6.1.4/POPGEN/twtable   # EIGENSOFT Tracy-Widom table

# ---- Output ----
export OUT_DIR=/path/to/output/New_Region  # all outputs are written here

# ---- Iteration settings (manuscript values) ----
export THREADS=${THREADS:-64}
export MEMORY=${MEMORY:-64000}
export NPCA=${NPCA:-50}            # fixed number of top PCs per PCA round (TW test picks the significant ones)
export TW_ALPHA=${TW_ALPHA:-0.001}
export TW_PCOL=${TW_PCOL:-0}       # 0 = auto-locate the p-value column
export CLUMP_P1=${CLUMP_P1:-5e-8}
export CLUMP_P2=${CLUMP_P2:-1e-3}
export CLUMP_KB=${CLUMP_KB:-10000}
export CLUMP_R2=${CLUMP_R2:-0.3}
export GAP_BP=${GAP_BP:-1}         # within-iteration interval merge = overlap only
export MAX_ITER=${MAX_ITER:-4}

# ---- Final merge (merge_region.R) ----
export MERGE_GAP_BP=${MERGE_GAP_BP:-500000}  # 500 kb: final regions closer than this merge into one
