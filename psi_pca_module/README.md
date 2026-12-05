# psi_pca

North/South population-structure quantification for the manuscript
*"Unusual genomic regions distort population-structure inference in a large
Chinese cohort"*.

For six combinations of PCA version x North/South label set, the script
computes Psi = 1 - WSS/TSS (within-group over total sum of squares of the PC
coordinates) for K = 1..8 principal components and plots the PC1 x PC2
scatter.

| PCA version | Meaning | Label sets |
|---|---|---|
| `round1` | PCA on all autosomal sites | `full` (full-data run), `exreg` (region-excluded run) |
| `round4` | PCA after excluding the 51 unusual regions | same |
| `liuEAS` | PCA after excluding the regions reported by Liu et al. for East Asians | same |

## Usage

```bash
Rscript psi_pca_plot.R <eigenvec_round1> <eigenvec_round4> \
                       <eigenvec_liuEAS> <NS_labels_two_runs.csv> \
                       <outdir> [NPCA]
```

Inputs:

- `*eigenvec`: whitespace-delimited PC table with a header row (a leading
  `#` in column names is stripped); requires an IID column (or the first
  column as ID) and PC1..PC<NPCA> columns — the standard PLINK
  `--pca`/`--pca <k>` eigenvec output works.
- `NS_labels_two_runs.csv`: CSV with columns `IID`, `run` (`full` or
  `exreg`), `NS` (`North` or `South`), one row per individual per run.

Outputs in `<outdir>`: `psi_curves_long.csv` (K, Psi, arm),
`pc1_pc2_scatter.csv`, and six `fig_pca_<arm>.png` (300 dpi).

## Notes

- Requires R with `ggplot2`.
- Individuals without a North/South label (or labelled otherwise) are
  excluded; both groups must be present in every combination.
- `NPCA` defaults to 8 (value used in the manuscript).
- Deterministic; no random numbers.
