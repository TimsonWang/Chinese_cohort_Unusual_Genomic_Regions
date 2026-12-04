# ADMIXTURE K-scan pipeline

Unsupervised ADMIXTURE K-scan comparing ancestry components before and after
removing a set of candidate SNPs ("regions"), with a stability analysis that
separates real structural changes from seed noise, and stacked Q barplots
with a fixed sample order.

Two arms are built from the same QC'd unrelated panel:

- **arm_full** — all autosomal SNPs ("All sites")
- **arm_exreg** — the panel after excluding the region SNPs ("Region-excluded")

Both arms are LD-pruned with the same prune set, so they differ only at the
region SNPs. For every K, ADMIXTURE is run on both arms with several seeds;
components are matched between runs by greedy correlation pairing, and the
between-arm correlation is compared against the between-seed baseline. If
removing the region SNPs changes the population structure, the between-arm
correlation drops below the seed-noise baseline.

## Pipeline

```
QC'd unrelated panel (PLINK2 pfile, no .pop -> unsupervised)
        |
        +-- 00_make_arms.sh --> arm_full.bed/bim/fam
        |                    \> arm_exreg.bed/bim/fam  (region SNPs excluded)
        |
01_ld_prune.sh -- plink1.9 --indep-pairwise 50 10 0.1 on the full arm,
        |           the same prune.in extracted on both arms
        v
02_run_kscan.sh -- ADMIXTURE --cv=5, KLIST x NSEEDS x 2 arms
        |           kscan/<arm>/K<k>_s<s>/run.<k>.Q + admix.log
        v
03_stability_analysis.R --> stability_comparison.csv
        |                   fig_stability_vs_K.png, fig_CV_vs_K.png
04_plot_Q_barplots.R ----> fig_Q_barplots_K2-8.png, fig_Q_barplots_K2-3.png
```

## Requirements

| Software | Version used | Purpose |
|---|---|---|
| PLINK2 | 2.x | build the two arms (SNPs-only, biallelic, chr 1-22) |
| PLINK 1.9 | 1.9x | LD pruning (`--indep-pairwise`) |
| ADMIXTURE | 1.3.0 | unsupervised ancestry estimation with `--cv` |
| R | 4.x | analysis and figures |
| ggplot2 | 3.4.x | figures |

## Usage

```bash
cp config.template.sh env.sh
# edit env.sh: replace every /path/to/... with a real location
source env.sh && bash run_all.sh            # run all steps
source env.sh && bash run_all.sh 3          # resume from 02_run_kscan
```

Steps can also be run individually (`bash 00_make_arms.sh`, `Rscript
03_stability_analysis.R`, ...). All steps read their paths and settings from
the environment variables defined in `env.sh`.

## Inputs

| Variable | Content |
|---|---|
| `PFILE` | PLINK2 pfile prefix (pgen/pvar/psam) of the QC'd unrelated cohort panel (from `01_QC`, `04b_unrelated_qc`); no `.pop` file, so ADMIXTURE runs unsupervised |
| `REGION_SNPS` | region SNPs to exclude for the region-excluded arm (one SNP ID per line); generate with `../02_Find_region/make_region_snps.R` from `region_final.txt` so the IDs match this panel's namespace |
| `ADMIXTURE`, `PLINK2`, `PLINK1_9` | binary paths |
| `KLIST` | K values to scan (default `2 3 4 5 6 7 8`) |
| `NSEEDS` | seeds per (arm, K); >= 2 gives a noise baseline (default 3) |
| `MAXPAR` | concurrent ADMIXTURE runs (default 4) |
| `THREADS_PER` | threads per run, `-j` (default 4; compatible with `--cv`) |
| `USE_CV` | 1 = `--cv=5` (default), 0 = skip CV, ~1/3 faster |
| `KLIST_SUBSET` | K values for the supplementary barplot (default `2 3`) |

## Outputs (in `$RESULTS_DIR`)

| File | Step | Content |
|---|---|---|
| `arm_full.*`, `arm_exreg.*` | 00-01 | pruned BED arms (differ only at region SNPs) |
| `kscan/<arm>/K<k>_s<s>/run.<k>.Q` | 02 | ancestry fraction matrix per run |
| `kscan/<arm>/K<k>_s<s>/admix.log` | 02 | ADMIXTURE log (CV error parsed from here) |
| `stability_comparison.csv` | 03 | per-K between-arm vs between-seed matched correlation |
| `fig_stability_vs_K.png` | 03 | stability vs K with the 0.9 reference line |
| `fig_CV_vs_K.png` | 03 | 5-fold CV error per arm vs K |
| `fig_Q_barplots_K2-8.png` | 04 | stacked Q barplots, all K, both arms |
| `fig_Q_barplots_K2-3.png` | 04 | supplementary barplots for the low-K subset |

## Reproducibility notes

1. **Unsupervised mode.** The panel carries no `.pop` file, so ADMIXTURE
   estimates ancestry without population labels.
2. **Shared prune set.** LD pruning (`--indep-pairwise 50 10 0.1`) is done on
   the full arm only and the same `prune.in` is extracted on both arms, so
   the two arms still differ exactly at the region SNPs and the stability
   comparison is unaffected. Pruning also satisfies ADMIXTURE's
   linkage-equilibrium assumption and cuts a run from ~14.5 h to ~1 h
   (~900k -> ~200k SNPs on the reference panel).
3. **Config fingerprint.** `01_ld_prune.sh` writes an md5 fingerprint of the
   pruned bim/fam files to `kscan/.config_hash`. When the inputs change, the
   whole `kscan/` directory is removed automatically so Q files from
   different configurations can never be mixed; unchanged inputs keep all
   finished runs.
4. **Breakpoint-safe K-scan.** A run is skipped when its `run.<K>.Q` already
   exists. Runs are launched in chunks of `MAXPAR` concurrent jobs; a pruned
   run peaks at ~10 GB RAM, so keep `MAXPAR` x 10 GB below the free memory.
   Reference timing: 42 runs (2 arms x 7 K x 3 seeds), `MAXPAR=4`,
   `-j4 --cv=5`, roughly 1-2 days on a shared server.
5. **Stability metric.** Components of two Q matrices are matched greedily by
   largest correlation (each match removes its row and column). For each K:
   between-arm = all full x exreg seed pairs; between-seed = all seed pairs
   within an arm (noise baseline). A K is flagged when `arm_mean < 0.9` and
   `seed_mean - arm_mean > 0.05`.
6. **Best seed.** Per (arm, K), the seed with the lowest CV error is used for
   the CV figure and the Q barplots.
7. **Sample order.** One order is fixed by ward.D2 clustering of the max-K
   region-excluded run at its best-CV seed and applied to every panel, so
   arms and K values are directly comparable. Q rows follow the `.fam` order
   (all runs use the same BED input).
