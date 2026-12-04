#!/usr/bin/env bash
# ============================================================
# Configuration for the ADMIXTURE-NS module
# (supervised ADMIXTURE K=2 North/South classification, full vs
#  region-excluded double run, + Psi 2x2 comparison)
#
# Setup:
#   cp config.template.sh env.sh    # env.sh is git-ignored
#   edit env.sh: replace every /path/to/... with a real location
#   source env.sh && bash run_all.sh
# ============================================================

# ---- Inputs ----
# 1kGP data directory holding ALL.panel and the merge output:
export EAS_DIR=/path/to/1kGP_EAS
# Merged panel from 03_merge_1kgp_cnrp (bed/bim/fam; 2611 CNRP + 208 CHB/CHS):
export MERGED=$EAS_DIR/merge_1kgp_cnrp/cnrp_1kgp_CHSCHB
# Population map (sample, pop, super_pop, gender):
export PANEL=$EAS_DIR/ALL.panel
# Final merged region set from 02_Find_region (CHROM START END, 1-based closed):
export REGIONS_BED=/path/to/output/New_Region/region_final.txt
# Backup coordinate-based exclusion list from 02_Find_region (used only if
# REGIONS_BED is missing):
export REGION_SNPS=/path/to/output/New_Region/region_snps_final.txt

# ---- Binaries ----
export ADMIXTURE=/path/to/admixture_linux-1.3.0/admixture
export PLINK2=${PLINK2:-plink2}
export PLINK=${PLINK:-plink}    # plink1.9 (LD pruning required)

# ---- Output ----
export OUT=/path/to/output/ADMIXTURE_NS

# ---- Settings ----
export THREADS=${THREADS:-8}
export SEED=${SEED:-1}
export NPCA_PSI=${NPCA_PSI:-10}   # Psi curve, top 1..10 PCs
export GENO=${GENO:-0.02}         # joint missingness filter on the merged panel
