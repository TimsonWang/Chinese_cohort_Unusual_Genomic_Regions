#!/usr/bin/env bash
# ============================================================
# Configuration for the archaic-introgression pipeline
# (ArchaicSeeker 2.0, per-chromosome scan of phased haplotypes)
#
# Setup:
#   cp config.template.sh env.sh    # env.sh is git-ignored
#   edit env.sh: replace every /path/to/... with a real location
#   source env.sh && bash run_all.sh
# ============================================================

# ---- Inputs ----
# Directory holding the phased per-chromosome study VCFs (GRCh38), one
# per autosome: ${PHASED_DIR}/07_phased_chr${chr}_renamed.vcf.gz
export PHASED_DIR=/path/to/phased_hg38

# ---- Reference files ----
# UCSC hg38 -> hg19 liftOver chain
export CHAIN=/path/to/hg38ToHg19.over.chain.gz
# hg19 reference FASTA (used by CrossMap to realign indels)
export HG19_REF=/path/to/hg19.fa

# ---- Output locations ----
export OUT_DIR=/path/to/output
export WORK=$OUT_DIR/archaic_introgression   # working directory (all outputs)
export LIFTOVER_DIR=$WORK/liftover_hg19      # 00: lifted, sorted, autosome-only VCFs
export SPLIT_DIR=$WORK/split_by_chr          # 01: per-target-autosome extracts
export MERGED_DIR=$WORK/merged_chr           # 02-04: concatenated/sorted/renamed VCFs
export PAR_DIR=$WORK/par                     # 05: ArchaicSeeker parameter files

# ---- Normalized study VCFs consumed by ArchaicSeeker ----
# Directory holding sorted_chr${chr}_merged_nochr_norm-d.vcf.gz, i.e. the
# step-04 output after normalization with bcftools norm (the normalization
# command is not part of this repository)
export SEEKER_VCF_DIR=/path/to/seeker_input

# ---- ArchaicSeeker 2.0 database (hg19-compatible, as distributed) ----
# Per-chromosome files are resolved by the scripts as:
#   ${DB_DIR}/YRI_norm/chr${chr}/YRI_${chr}_hg19_nrom.vcf.gz            (African panel)
#   ${DB_DIR}/Altai_deniso/Denisova_${chr}_norm.vcf.gz                  (Denisova)
#   ${DB_DIR}/Altai_neand/Neanderthal_${chr}_norm.vcf.gz                (Altai Neanderthal)
#   ${DB_DIR}/homo_sapiens_ancestor/homo_sapiens_ancestor_${chr}.fa.gz  (ancestral sequence)
#   ${DB_DIR}/genetic_map/genetic_map_chr${chr}_combined_b37.txt        (genetic map)
#   ${DB_DIR}/chimp/chr${chr}.hg19.chimp.fa.gz                          (outgroup)
export DB_DIR=/path/to/ArchaicSeeker2.0/Database

# ---- Model and population files ----
# model.txt (Newick tree) ships with this repository
export MODEL=/path/to/model.txt
# Sample list, 3-column TSV (ID, Pop, ArchaicSeekerPop); pop.example.par in
# this repository shows the format -- replace with the full cohort list
export POP=/path/to/pop.par

# ---- ArchaicSeeker outputs (input of step 07) ----
# Combined per-individual summary (.sum) over all tested individuals;
# the number of individuals is its row count (haplotypes = 2 x rows)
export SUM_FILE=$WORK/CNRP_all.sum

# ---- Tools (versions used: see README) ----
export CROSSMAP=${CROSSMAP:-/path/to/CrossMap.py}   # CrossMap
export BCFTOOLS=${BCFTOOLS:-bcftools}               # bcftools 1.11
export BGZIP=${BGZIP:-bgzip}                        # HTSlib bgzip
export SEEKER=${SEEKER:-/path/to/ArchaicSeeker2}    # ArchaicSeeker 2.0
export RSCRIPT=${RSCRIPT:-Rscript}                  # R (packages: data.table, IRanges)

# ---- Compute resources ----
export THREADS=32
