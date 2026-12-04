#!/usr/bin/env bash
# ============================================================
# Configuration for the merge_1kgp_cnrp module
# (1kGP 30x CHS+CHB reference panel x CNRP QC panel -> merged panel)
#
# Setup:
#   cp config.template.sh env.sh    # env.sh is git-ignored
#   edit env.sh: replace every /path/to/... with a real location
#   source env.sh && bash run_all.sh
# ============================================================

# ---- Inputs ----
# 1kGP 30x hg38 high-coverage panel (directly downloadable), SNPs+indels,
# multiallelics split:
export KGP_PGEN=/path/to/1kGP_EAS/1kGP.snp_indel.split_multiallelics.pgen
export KGP_PVAR=/path/to/1kGP_EAS/1kGP.snp_indel.split_multiallelics.pvar.zst
export KGP_PSAM=/path/to/1kGP_EAS/1kGP.snp_indel.split_multiallelics.psam
# Population map (sample, pop, super_pop, gender); NYGC 30x psam has no pop column:
export POP_MAP=/path/to/1kGP_EAS/ALL.panel
# CNRP QC'd unrelated cohort panel (plink2 format), from 01_QC/04_unrelated_panels.sh:
export CNRP_PGEN=/path/to/cohort/QC/04b_unrelated_qc.pgen
export CNRP_PVAR=/path/to/cohort/QC/04b_unrelated_qc.pvar
export CNRP_PSAM=/path/to/cohort/QC/04b_unrelated_qc.psam

# ---- Output ----
export OUTDIR=/path/to/output/merge_1kgp_cnrp

# ---- Settings ----
export POPS=${POPS:-"CHS CHB"}    # reference populations to extract (note: the
                                  # LDSC reference build in GWAS_simulation uses
                                  # five EAS populations; this merged panel uses CHS+CHB)
export GENO=${GENO:-0.05}         # variant missingness threshold within CHS+CHB
export MAF=${MAF:-0.05}           # variant MAF threshold within CHS+CHB
export SNPS_ONLY=${SNPS_ONLY:-false}
export THREADS=${THREADS:-4}
