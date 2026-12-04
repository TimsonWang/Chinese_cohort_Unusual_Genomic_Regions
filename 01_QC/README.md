# qc_unrelated_cohort

QC pipeline that constructs the unrelated analysis cohort of the manuscript
*"Unusual genomic regions distort population-structure inference in a large
Chinese cohort"*: from per-chromosome VCFs to the 2,611-unrelated-sample
variant panels used by the downstream pipelines (`find_unusual_regions`,
`SimuGWAS_PCeffect`).

## Pipeline

```
00_extract_merge      extract target samples from 22 per-chromosome VCFs,
                      concatenate with --pmerge-list  -> CNRP_hg38
01_initial_filter     SNPs-only just-acgt, max-alleles 2, geno 0.1, MAF 0.01
                                                                    -> 01_king_input
02_sample_qc          per-sample missingness + heterozygosity F;
                      remove F_MISS > 0.05 or F outside mean +/- 3 SD
                                                                    -> 02_king_input_clean
03_king_relatedness   KING --related/--unrelated --degree 2
                      (bed rewritten with plink 1.9, A1 = minor)
                                                                    -> 03_unrelated.list (2,611 samples)
04_unrelated_panels   04a full panel (geno 0.05);
                      04b QC panel (geno 0.05, MAF 0.05, HWE 1e-8; PCA/GWAS/ADMIXTURE)
05_sparsify_2kb       --bp-space 2000 thinning of 04b
                                                                    -> 05_unrelated_qc_2kb
```

`run_all.sh` runs steps 1-6 in order; every step is breakpoint-safe (existing
outputs are skipped), so an interrupted run resumes with
`bash run_all.sh <START_STEP>`.

Note on step 00: the original run executed the same plink2 extraction command
manually for each of the 22 autosomes; `00_extract_merge.sh` automates the
identical command over a list of per-chromosome VCF paths.

## Repository layout

```
config/config.template.sh   configuration template (copy to env.sh, fill in paths)
00_extract_merge.sh ... 05_sparsify_2kb.sh   pipeline steps
R/02_bad_sample.R           sample-exclusion list (missingness / heterozygosity rules)
run_all.sh                  pipeline driver
```

## Software requirements

| Software | Version used |
|---|---|
| PLINK 2 | v2.0.0-a.6LM (14 Oct 2024) |
| PLINK 1.9 | v1.9.0-b.7.6 (13 Oct 2024) |
| KING | 2.3.2 |
| R | 4.1.1 |

## Usage

```bash
cp config/config.template.sh env.sh   # env.sh is git-ignored
# edit env.sh: VCF_LIST (22 per-chromosome VCF paths), SAMPLE_LIST, OUT_DIR, KING
source env.sh
bash run_all.sh            # full pipeline
bash run_all.sh 5          # resume from step 5 (04_unrelated_panels)
```

## QC criteria

| Step | Criterion |
|---|---|
| Variant filter (01) | SNPs only, just ACGT, max 2 alleles, `--geno 0.1`, `--maf 0.01` |
| Sample missingness (02) | `F_MISS > 0.05` removed |
| Sample heterozygosity (02) | `F` outside `mean +/- 3 SD` removed (two-sided) |
| Relatedness (03) | KING `--degree 2`: second-degree relatives removed |
| Variant filter (04) | `--geno 0.05`; 04b adds `--maf 0.05 --hwe 1e-8` |

## Outputs and downstream use

| Output | Content | Used by |
|---|---|---|
| `CNRP_hg38.pgen/.pvar/.psam` | all target samples, 22 autosomes, `chr_pos_ref_alt` variant IDs | upstream of all QC |
| `02_bad_samples.list` | samples removed by missingness / heterozygosity QC | Methods (sample counts) |
| `03_king.kin`, `03_king_unrelunrelated.txt` | KING kinship, unrelated set | Methods (relatedness) |
| `03_unrelated.list` | 2,611 unrelated samples | cohort definition |
| `04a_unrelated_full.pgen` | full-variant panel, geno 0.05 | full-variant analyses |
| `04b_unrelated_qc.pgen` | QC panel (MAF/HWE) | `03_merge_1kgp_cnrp` (merge input), `05_ADMIXTURE_kscan` (PFILE), `06_fst_ns_scan` (SNP_QC), `GWAS_simulation` (PGEN_QC) |
| `05_unrelated_qc_2kb.pgen` | 2 kb sparse panel | `02_Find_region` (BASE), `GWAS_simulation` (PGEN_2KB) |

## Reproducibility notes

- All steps are deterministic plink2/plink/KING invocations; no random numbers.
- Variant IDs are normalized at extraction with
  `--set-all-var-ids '@_#_$r_$a'` (chr_pos_ref_alt); IDs longer than 100
  characters are set to missing (`--new-id-max-allele-len 100 missing`).
- Half-calls in the VCFs are set to missing (`--vcf-half-call missing`).
- The sample-exclusion rules are exactly those implemented in
  `R/02_bad_sample.R`.
