#!/usr/bin/env bash
# ============================================================
# Configuration for the East Asian selection gene-evidence pipeline
# (annotation of the 51 unusual regions with literature-curated
# positively-selected-gene evidence)
#
# Setup:
#   cp config.template.sh env.sh    # env.sh is git-ignored
#   edit env.sh: replace every /path/to/... with a real location
#   source env.sh && bash run_all.sh
# ============================================================

# ---- Inputs ----
# Manuscript Table 1: the 51 unusual genomic regions (Region_Mb, Mb
# coordinates with two decimals)
export TABLE1=/path/to/Table1.xlsx
# GENCODE v47 basic gene-level annotation (GRCh38), as used throughout
export GENCODE_V47_GTF=/path/to/gencode.v47.basic.annotation.gtf.gz

# Literature-curated selection-evidence source
export POPHUMANSCAN_XLSX=/path/to/PopHumanScan_TableS2.xlsx   # Table S2, region-level records

# Original supplementary tables, used only by the step-04 comparison
export ORIG_S3_XLSX=/path/to/TableS3.xlsx
export ORIG_S4_XLSX=/path/to/TableS4.xlsx
export ORIG_S5_XLSX=/path/to/TableS5.xlsx

# ---- Output locations ----
export OUT_DIR=/path/to/output
export WORK=$OUT_DIR/east_asian_selection     # working directory
export RESULTS_DIR=$WORK/results              # all pipeline outputs

# ---- Tools (versions used: see README) ----
export RSCRIPT=${RSCRIPT:-Rscript}            # R 4.4.2 (data.table, readxl, org.Hs.eg.db)
