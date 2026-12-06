# SimuGWAS_PCeffect

Simulation pipeline accompanying the manuscript *"Unusual genomic regions distort
population-structure inference in a large Chinese cohort"*.

The pipeline quantifies how unusual genomic regions (long-range LD / selection
regions) distort GWAS population-structure correction, using synthetic
phenotypes in a whole-genome sequencing cohort. Phenotypes are simulated under
three definitions of the structure term `C` (built from PCs of three PCA arms:
`minusLiu` = regions of Liu et al. 2022 removed, `minusOwn` = this study's
regions removed, `full` = no regions removed), each with signal variants placed
either inside the unusual regions (`in`) or far outside them (`out`), giving a
3 (C definition) x 2 (signal placement) scenario design. Each scenario is then
analyzed in three GWAS arms that differ only in which PCA the covariate PCs come
from (`minusOwn` / `full` / `minusLiu`), so that P-value changes at the signal
variants isolate the effect of the structure term.

## Pipeline

```
00a_ldsc_ref     1kGP 30x (hg38) East Asians -> LDSC reference bfile1..22
                 (bim IDs rewritten to the cohort chr_pos_ref_alt format)
00b_ldsc_l2      ldsc --l2 -> ldscore{1-22}.l2.ldscore.gz (needs the LDSC env)
00c_ldsc_panel   QC panel ∩ LDSC reference SNPs -> gwas_ldsc (unified GWAS panel)
00_prep          pgen->bed conversion, region parsing, out-of-region candidates
01_pca           three PCAs on the sparse 2kb panel (full / minusLiu / minusOwn)
02_select_signal in-region signal variants + MAF-matched out-of-region variants
03_sim_pheno     GCTA genetic term + PC structure term C -> synthetic phenotypes
04_gwas          6 scenarios x 3 arms x REP replicates, plink2 --glm with PC covariates
05_stats         P-value changes / TP / FP / lambda_GC + figures (incl. Manhattan)
06_ldsc_h2       LDSC heritability per scenario/arm/replicate vs simulated truth
cojo_cond        GCTA COJO conditional analysis (summary-statistics based)
```

`run_all.sh` runs all 11 steps in order; every step is breakpoint-safe (existing
outputs are skipped), so an interrupted run resumes with
`bash run_all.sh <START_STEP>`. Steps 2 and 10 need the LDSC environment
(Python 2.7 + ldsc.py; the scripts try `conda activate ldsc` automatically) and
can also be run separately; step 11 is optional.

## Why the LDSC-intersected panel

LDSC h2 is only losslessly interpretable when every tested SNP and every causal
SNP lies inside the LDSC reference panel. Steps 00a-00c therefore build the
in-house reference panel (00a, 00b) and restrict the whole simulation to its
intersection with the QC panel (00c), producing `work/input/gwas_ldsc` — the
unified input for GWAS, phenotype simulation, COJO and the in-sample LD
reference.

## Upstream modules

This pipeline consumes three files produced by the sibling modules of the same
repository (see the top-level README for the full chain):

- `cnrp_match_detail.txt` — from `../03_merge_1kgp_cnrp` (1kGP 30x hg38 x CNRP
  QC panel merge); input of step 00a.
- `region_final.txt` — this study's final region set, from
  `../02_Find_region` (accumulated regions after the final 500 kb merge);
  used as `REGIONS_OWN`.
- `NS_labels_exreg.txt` — cohort North/South labels, from
  `../04_admixture_ns` (supervised ADMIXTURE K=2, CHB-anchored, exreg run);
  used as `NS_LABELS` in step 03.

## Repository layout

```
config.template.sh   configuration template (copy to env.sh, fill in paths)
00a_ldsc_ref.sh ... 06_ldsc_h2.sh  pipeline steps (bash + one R script)
cojo_cond.sh         optional COJO conditional analysis
run_all.sh           pipeline driver
data/                small text inputs (region coordinate files; see data/README.md)
```

## Software requirements

| Software | Version used | Notes |
|---|---|---|
| GCTA | 1.93.3beta2 | phenotype simulation (`--simu-qt`), COJO |
| PLINK | v2.0.0 | PCA, GWAS, frequency |
| PLINK 1.9 | v1.90b7.2 | LD reference panel build only (00a_ldsc_ref.sh) |
| LDSC | v1.0.1 | steps 00b_ldsc_l2.sh and 06; needs Python 2.7 |
| bcftools | 1.22 | upstream genotype QC (not invoked by these scripts) |
| R | 4.1.1 | packages: ggplot2 |
| GNU awk, gzip, coreutils | any recent | used throughout |

## Setup

```bash
cp config.template.sh env.sh          # env.sh is git-ignored
# edit env.sh: replace every /path/to/... placeholder with a real location
source env.sh
bash run_all.sh            # full pipeline (steps 1-11)
bash run_all.sh 8          # resume from step 8 (04_gwas)
```

Parameter defaults in `env.sh` are the values used for the manuscript
(`N_PCS=5`, `REP=5`, `H2SQ=0.5`, `EFFECT=0.2`, `WEIGHTS="5 4 3 2 1"`,
`PC_VAR_PCT=10`, `FLANK_MB=5`). For a quick smoke test set `REP=1` before
running.

## Inputs

| Variable | Format | Availability |
|---|---|---|
| `PGEN_QC` | plink2 pgen/pvar/psam, QC panel (e.g. `04b_unrelated_qc`); 00c intersects it with the LDSC reference to build `PGEN_GWAS` | cohort genotypes, controlled access |
| `PGEN_GWAS` | plink2 pgen format; LDSC-intersected panel, generated by `00c_ldsc_panel.sh` (default `$RUN_ROOT/work/input/gwas_ldsc`) | generated by the pipeline |
| `PGEN_2KB` | plink2 pgen format, sparse ~2 kb panel, same individuals | cohort genotypes, controlled access |
| `MERGE_DIR` / `MATCH_DETAIL` | `cnrp_match_detail.txt`: `cohort_key class 1kGP_ID` per line, the QC'd intersection of the cohort and 1kGP variant sets (alleles matched, palindromic SNPs removed, MAF >= 5%), produced by `../03_merge_1kgp_cnrp/merge_1kgp_cnrp.sh` | cohort-derived, **not distributed** |
| `KGP_PGEN` / `KGP_PVAR` / `KGP_PSAM` | 1000 Genomes 30x hg38 genotypes (SNPs+indels, multiallelics split; pvar may be zstd-compressed) | public (1kGP, restricted-access agreement) |
| `POP_MAP` / `POP_COL` / `POPS` | 1kGP population labels (`ALL.panel` or a population column in the psam); default `POPS="CHS CHB JPT KHV CDX"` | public |
| `REGIONS_LIU` | text, `CHROM START END [NREGION]` per line, optional header, `chr` prefix optional | from Liu et al. 2022 (see `data/README.md`) |
| `REGIONS_OWN` | same format | this study: `../02_Find_region`'s `region_final.txt` (accumulated regions after the final 500 kb merge); the file is cohort-derived and **not distributed** |
| `NS_LABELS` | text, header (`FID IID NS`) + `FID IID LABEL` per line | generated by `../04_admixture_ns` (`NS_labels_exreg.txt`); individual-level data, **not distributed** |
| `L2_REF` | LDSC LD-score panel, `{prefix}{1-22}.l2.ldscore.gz`; the `{prefix}{1-22}.bim` files in the same directory define the LDSC SNP set used by 00c. Default: the panel built by steps 1-2 (`$RUN_ROOT/work/ldsc_ref_1kgpEAS`); if it already contains a finished panel, steps 1-2 skip automatically | built by the pipeline |

## Outputs

All outputs are written under `$RUN_ROOT/work/`:

- `ldsc_ref_1kgpEAS/` — in-house LDSC reference panel: `bfile{1-22}.{bed,bim,fam}` (00a) and `ldscore{1-22}.l2.ldscore.gz` + `.l2.M`/`.l2.M_5_50` (00b), plus build logs and `kgp_id_map.txt`
- `input/` — converted bed/bim/fam, allele frequencies, parsed region lists, signal-variant lists (`signal_in.txt`, `signal_out.txt`, `signal_annot.tsv`)
- `pca/` — eigenvectors for the three PCA arms
- `pheno/` — simulated phenotypes per scenario and `truth.tsv` (realized `h2_true`, `pc_share`, correlation of `C` with the population label)
- `gwas/` — plink2 `.glm.linear.gz` per scenario/arm/replicate
- `stats/` — `signal_paired.tsv`, `lambda.tsv`, `summary.tsv`, `arm_comparisons.tsv`, figures (`fig_lambda.png`, `fig_tp.png`, `fig_z_scatter.png`, `manhattan/*.png`)
- `ldsc_h2/` — LDSC logs and `ldsc_summary.txt` (mean h2, bias, RMSE, intercept per scenario/arm)
- `cojo/` — conditional results and `cojo_summary.txt` (false positives after conditioning)

## Reproducibility notes

- Signal-variant selection (02) is deterministic: no random numbers are used.
- The GCTA simulation step (03) does not set a random seed explicitly and relies
  on GCTA's default seed behaviour; use the same GCTA version (1.93.3beta2) to
  reproduce the published replicates.
- All steps are breakpoint-safe and can be rerun without repeating completed work.
- `cojo_cond.sh` reconstructs conditional tests from summary statistics and is
  approximate (see the notes in the script header); with individual-level data,
  exact conditional regression is preferred.

## Data availability

The cohort WGS data cannot be shared through this repository; see the Data
availability section of the manuscript for access procedures (accession TODO).
The region coordinate files are small text files: `REGIONS_OWN` is generated by
the `02_Find_region` module (`region_final.txt`), `REGIONS_LIU` comes from the
literature (see `data/README.md`); individual-level North/South labels are not
distributed (regenerate from your cohort with the `04_admixture_ns` module).
The LDSC reference panel (`ldsc_ref_1kgpEAS`) is not downloadable: it is built
in-house by steps `00a_ldsc_ref.sh` + `00b_ldsc_l2.sh` from 1000 Genomes Project
30x (hg38) East Asian populations; see the Inputs table for the required files
(the cohort-1kGP intersection table comes from the `03_merge_1kgp_cnrp` module,
itself cohort-derived and not distributed).

## License

MIT (see [LICENSE](LICENSE)).

## Citation

If you use this pipeline, please cite the manuscript and the archived code
version on Zenodo (DOI: TODO, generated from the GitHub release).
