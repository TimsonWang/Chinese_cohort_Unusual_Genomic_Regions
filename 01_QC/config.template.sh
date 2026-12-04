#!/usr/bin/env bash
# ============================================================
# Configuration for the QC pipeline (unrelated-cohort construction)
#
# Setup:
#   cp config/config.template.sh env.sh    # env.sh is git-ignored
#   edit env.sh: replace every /path/to/... with a real location
#   source env.sh && bash run_all.sh
# ============================================================

# ---- Inputs ----
# One per-chromosome VCF path per line, 22 autosomes, in chromosome order
export VCF_LIST=/path/to/vcf_list.txt
# Sample-extraction list for --keep: FID IID per line (target sample set)
export SAMPLE_LIST=/path/to/cnrp_samples.txt

# ---- Output locations ----
# CNRP_hg38.pgen/.pvar/.psam and the QC/ working directory are written here
export OUT_DIR=/path/to/output
export WORK=$OUT_DIR/QC                    # QC working directory (all QC outputs)

# ---- Tools (versions used: see README) ----
export PLINK2=${PLINK2:-plink2}            # PLINK 2, v2.0.0-a.6LM (14 Oct 2024)
export PLINK1=${PLINK1:-plink}             # PLINK 1.9, v1.9.0-b.7.6 (13 Oct 2024)
export KING=${KING:-/path/to/king}         # KING 2.3.2
export RSCRIPT=${RSCRIPT:-Rscript}         # R (package: data.table)

# ---- Compute resources ----
export THREADS=64
export MEMORY=64000
export MERGE_THREADS=32                    # resources for the pmerge-list step (as run)
export MERGE_MEMORY=35000
