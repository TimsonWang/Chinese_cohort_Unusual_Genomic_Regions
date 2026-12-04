# Fst North-vs-South window scan

Genome-wide Fst window scan comparing cohort North vs South, with the target
regions evaluated against the empirical background distribution. One-shot:
`fst_ns.sh` runs the whole analysis — per-SNP Fst (plink2), 1 Mb window
aggregation, the Table S6 per-region summary, the attribution-based Wilcoxon
tests and the scan figures.

Per-SNP Hudson Fst (plink2, ratio-of-averages) is aggregated into 1 Mb
non-overlapping windows (mean, minimum 20 SNPs). A window belongs to a target
region when it overlaps it by any bp. In-region windows are compared with the
background by two-sided Wilcoxon rank-sum tests and empirical percentiles, so
"is the region outstanding" is answered against a genome-wide null rather
than a per-region point estimate.

Two label sets are scanned:

- `ns` — full North/South labels (main analysis)
- `nsex` — labels from the region-excluded ADMIXTURE run (sensitivity: labels
  independent of the tested regions, excluding circularity)

## Usage

Put `fst_s6_repro.R` and `regions_attribution.csv` next to `fst_ns.sh`, edit
the `CONFIG` block at the top of `fst_ns.sh` (panel prefix, North/South label
csv, region file, output directory — every variable is also settable through
the environment), then:

```bash
bash fst_ns.sh
```

Finished Fst passes are skipped on re-run (breakpoint-safe). If only the
region attribution changed, the R step can be rerun alone in seconds (see
below).

## Inputs

| Variable | Content |
|---|---|
| `SNP_QC` | QC'd unrelated cohort panel prefix (from `01_QC`, `04b_unrelated_qc`); pgen/pvar/psam or bed/bim/fam (auto-detected) |
| `NS_LABELS` | North/South labels csv produced by `../04_admixture_ns` (`NS_labels_two_runs.csv`, `run,IID,pop,Q_CHB,NS`); ADMIXTURE is not rerun |
| `REGIONS_BED` | target regions, 3 columns: chr start end — use `../02_Find_region`'s final merged set `region_final.txt` |
| `FST6_R` | R driver for step 3, default `fst_s6_repro.R` next to `fst_ns.sh` |
| `REGIONS_CSV` | region attribution table, default `regions_attribution.csv` next to `fst_ns.sh` (built from Table1.xlsx) |
| `WIN` / `MIN_SNP` / `MAF` | window size (default 1 Mb), minimum SNPs per window (default 20), per-SNP MAF floor (default 0.01; low-frequency Hudson Fst is noisy) |

The region coordinates and IDs in `regions_attribution.csv` (Mb-rounded from
Table1) are overridden by the exact bp coordinates of `REGIONS_BED`, so the
`Region ID` values match Table S6.

## Outputs

All outputs land in `$OUT/s6/`:

| File | Content |
|---|---|
| `TableS6_reproduced.csv` | per-region window count, mean Fst and max empirical percentile for both contrasts (Table S6 format) |
| `R6_wilcoxon_tests.csv` | two-sided Wilcoxon tests of region windows vs background, per label set, for the 51-region set, the selection-evidence and structurally-driven sets, and the mutually exclusive groups (pure selection / mixed / pure structural / unattributed) |
| `fst_ns_windows.csv`, `fst_nsex_windows.csv` | per-window mean Fst, SNP count, in-region flag, percentile |
| `top_region_windows.csv` | top 20 in-region windows |
| `fig_fst_scan_ns.png`, `fig_fst_scan_nsex.png` | Manhattan-style window Fst, target regions colored |

## Attribution check

On start the R step prints the attribution counts derived from
`regions_attribution.csv`. The manuscript's mutually exclusive partition is
17 pure-selection / 12 mixed / 14 pure-structural / 8 unattributed, while the
Table1 annotation columns give 18/14/12/7: three regions annotated with
selection-related evidence in Table1 are not counted as selection evidence in
the final partition. If the printed counts are 18/14/12/7, correct the
`attribution` column of `regions_attribution.csv` according to Table S2 and
rerun; `TableS6_reproduced.csv` itself does not depend on the attribution.

## Rerunning step 3 only

```bash
Rscript fst_s6_repro.R fst_ns.North.South.fst.var fst_nsex.North.South.fst.var \
        regions_attribution.csv region_final.txt s6
```

Positional arguments: ns `.fst.var`, nsex `.fst.var`, attribution csv, exact
region coordinates (optional; overrides Table1 rounding), output directory.
Named arguments (`--fst-ns`, `--fst-nsex`, `--regions`, `--regions-bp`,
`--pct-ref all|background`, `--outdir`) are also accepted; `--pct-ref`
switches the reference distribution of the max-window percentile from all
analysed windows (default) to background windows only.

## Notes

- Region membership uses interval overlap (window vs region share any bp).
  An earlier version used the window-center-point rule, which mislabeled
  windows at region edges; the overlap rule is the one consistent with the
  manuscript.
- North/South labels are reused from the ADMIXTURE labeling step; the
  `nsex` contrast re-labels samples with the region-excluded run to show the
  result is not an artifact of labels defined by the tested regions.
- plink2's `.fst.var` header (`#CHROM ... HUDSON_FST`) is normalized on
  read; both `FST` and `HUDSON_FST` column spellings are accepted, and
  monomorphic sites (NA/NaN Fst) are dropped before window aggregation.
- The figure code is the original `fst_windows.R` ggplot block, unchanged.
- Requires plink2 and R with ggplot2.
