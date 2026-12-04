# ADMIXTURE-NS (supervised North/South classification)

Supervised ADMIXTURE K=2 on the **merged CNRP + CHB/CHS panel** (from
`03_merge_1kgp_cnrp`), run twice — on all sites and on the panel with the
final unusual regions excluded — plus the Ψ (Psi) 2×2 structure comparison of
Liu 2022. The CHB/CHS reference rows anchor the component direction
(`Q_CHB`); cohort samples are classified **North** when `Q_CHB >= 0.5`,
otherwise South.

## Why the merged panel

The cohort panel alone gives unsupervised components with no labels; adding
208 CHB/CHS 1kGP references (same merge pipeline, same variant namespace)
makes the K=2 components identifiable and the North/South assignment
reproducible.

## Pipeline

```
merged panel cnrp_1kgp_CHSCHB + ALL.panel + region_final.txt (02_Find_region)
        |
   1. supervised labels: CHB/CHS <- ALL.panel by IID, cohort = "-"
   2. joint QC (--geno 0.02, snps-only) + plink1.9 LD prune (50 10 0.1)
   3. region-excluded arm: exclusion list regenerated FROM COORDINATES of
      region_final.txt (rsID namespaces are incompatible between the 2 kb
      panel and the rsID-backfilled merged panel; a coordinate-based list
      from 02_Find_region/region_snps_final.txt is the fallback)
   4. supervised ADMIXTURE K=2, seeds=1, full and exreg arms
   5. plink2 PCA (10 PCs) on both arms; Psi computed on CNRP samples only
   6. psi_compare.R -> psi_2x2.csv, NS_labels_two_runs.csv, figures
   7. ns_labels_exreg.awk -> NS_labels_exreg.txt (FID IID NS)
```

## Usage

```bash
cp config.template.sh env.sh
# edit env.sh: replace every /path/to/... with a real location
source env.sh && bash run_all.sh
```

## Inputs

| Variable | Content | Producer |
|---|---|---|
| `MERGED` | merged CNRP+CHB/CHS panel (bed/bim/fam) | 03_merge_1kgp_cnrp |
| `PANEL` | `ALL.panel` (sample, pop, super_pop, gender) | directly downloadable |
| `REGIONS_BED` | final merged regions `CHROM START END` | 02_Find_region (`region_final.txt`) |
| `REGION_SNPS` | fallback exclusion list (coordinate-based) | 02_Find_region (`region_snps_final.txt`) |
| `ADMIXTURE` | ADMIXTURE 1.3.0 binary | external |

## Outputs (in `$OUT`)

| File | Content | Consumed by |
|---|---|---|
| `NS_labels_two_runs.csv` | `run,IID,pop,Q_CHB,NS` for both runs (`full`/`exreg`); reference rows carry a population code, cohort rows `-` | 06_fst_ns_scan |
| `NS_labels_exreg.txt` | `FID IID NS` header + exreg-run cohort labels | GWAS_simulation (`03_sim_pheno.sh`) |
| `psi_2x2.csv` | per-PC Ψ for the 2×2 design | manuscript Ψ figures |
| `fig_psi_2x2.png`, `fig_pca_ns.png` | Ψ curves; PC1/PC2 colored by North/South with references | manuscript |
| `admix_{full,exreg}.2.Q/.P`, `pca_{full,exreg}.eigenvec` | raw ADMIXTURE/PCA outputs | — |

## Notes

1. ADMIXTURE runs `--supervised -s $SEED -j$THREADS`; a fixed seed keeps the
   labels reproducible.
2. `get_ns()` asserts the CHB anchor (mean Q of CHB rows within 0.01 of 0 or 1)
   and fails loudly if supervision did not take effect.
3. Ψ is computed on CNRP samples only; the 208 reference rows only anchor the
   labels.
