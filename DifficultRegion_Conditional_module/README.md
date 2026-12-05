# overlap_stratifications

Quantify which GIAB stratification categories (segmental duplications, low
complexity, ...) overlap the candidate difficult regions, and build a
conditional genotype set for re-identifying those regions.

## Workflow

This repository covers two steps of the region-identification pipeline. It
does **not** re-run the region finding itself:

1. **Input** - use the region result files produced by `01_QC`
   (`region_final.txt`, header `CHROM START END NREGION`, 1-based inclusive
   coordinates). No further QC is repeated here.
2. **Overlap quantification** - `overlap_stratifications.R` crosses the
   regions with GIAB stratification BEDs and removes the stratification
   intervals that overlap the regions (`overlap_difficult_full.nochr.bed`).
3. **Region re-identification** - feed the conditioned genotype set produced
   by `plink2_conditioned_regions.sh` into the `02_Find_region` method to
   re-identify regions on the conditioned data. This repository does not
   repeat the `Find_region` step itself.

## Scripts

### `overlap_stratifications.R`

```bash
Rscript overlap_stratifications.R \
  --region-file <path/to/region_final.txt> \
  --strat-dir   <path/to/giab_stratifications> \
  --out-dir     <output_dir>
```

Requires R packages `data.table` and `optparse`.

Outputs (in `--out-dir`):

| File | Content |
|---|---|
| `region_overlap_stratifications_long.csv` | one row per region x stratification: overlap bp and fraction |
| `region_overlap_stratifications_wide.csv` | one row per region, one column per stratification |
| `region_top_difficulty_cause.csv` | dominant difficulty category per region |
| `overlap_intervals_exact.bed` | merged exact-overlap intervals (chr-prefixed) |
| `overlap_difficult_full.nochr.bed` | merged full difficult intervals; the first column has **no** `chr` prefix, matching the coordinate format of the upstream `01_QC` / `Find_region` result files |

All sorting and interval merging is done in base R (`base::order`,
`base::duplicated`), deliberately avoiding data.table's C-level ordering
(`forder`), so the script behaves identically on any locale and data.table
version.

### `plink2_conditioned_regions.sh`

```bash
./plink2_conditioned_regions.sh \
  -e <overlap_difficult_full.nochr.bed> \
  -p <pfile_prefix_from_01_QC> \
  -o New_Region_Conditioned_full
```

Requires plink2 (https://www.cog-genomics.org/plink/2.0/).

Runs:

```
plink2 --bp-space 2000 --exclude range <difficult_regions.bed> \
       --make-pgen --out New_Region_Conditioned_full --pfile <pfile>
```

- `--exclude range` removes variants inside the difficult regions,
- `--bp-space 2000` thins the remaining variants to a 2 kb grid.

The resulting `New_Region_Conditioned_full.pgen/.pvar/.psam` files are the
input for region identification: regions identified from them are the
**conditional-corrected regions** (i.e. identified after conditioning on the
difficult regions being excluded).

## Notes

- Coordinates are 1-based inclusive on the GRCh38 primary assembly;
  `overlap_difficult_full.nochr.bed` uses chromosome names without the `chr`
  prefix (1, 2, ..., X) for consistency with upstream files.
