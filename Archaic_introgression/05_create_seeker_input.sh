#!/usr/bin/env bash
# ============================================================
# 05_create_seeker_input.sh -- write the per-chromosome ArchaicSeeker
# parameter files: vcf${chr}.par (study VCF + YRI + Denisova +
# Neanderthal), anc${chr}.par (ancestral sequence), remap${chr}.par
# (genetic map), outgroup${chr}.par (chimp outgroup)
# Usage: source env.sh && bash 05_create_seeker_input.sh
# ============================================================
set -euo pipefail
mkdir -p "$PAR_DIR"
cd "$PAR_DIR"

for chr in {1..22}; do
  # 1. study VCF (hg19, normalized) + archaic reference VCFs
  cat > "vcf${chr}.par" << EOF
vcf
${SEEKER_VCF_DIR}/sorted_chr${chr}_merged_nochr_norm-d.vcf.gz
${DB_DIR}/YRI_norm/chr${chr}/YRI_${chr}_hg19_nrom.vcf.gz
${DB_DIR}/Altai_deniso/Denisova_${chr}_norm.vcf.gz
${DB_DIR}/Altai_neand/Neanderthal_${chr}_norm.vcf.gz
EOF

  # 2. ancestral sequence
  printf 'ancestor\tcontig\n' > "anc${chr}.par"
  printf '%s\t%s\n' "${DB_DIR}/homo_sapiens_ancestor/homo_sapiens_ancestor_${chr}.fa.gz" "${chr}" >> "anc${chr}.par"

  # 3. genetic map
  printf 'remap\tcontig\n' > "remap${chr}.par"
  printf '%s\t%s\n' "${DB_DIR}/genetic_map/genetic_map_chr${chr}_combined_b37.txt" "${chr}" >> "remap${chr}.par"

  # 4. outgroup
  printf 'outgroup\tcontig\n' > "outgroup${chr}.par"
  printf '%s\t%s\n' "${DB_DIR}/chimp/chr${chr}.hg19.chimp.fa.gz" "${chr}" >> "outgroup${chr}.par"
done
echo "Done -> $PAR_DIR/{vcf,anc,remap,outgroup}{1..22}.par"
