# find_unusual_regions

Iterative identification of unusual genomic regions (long-range LD / selection
regions) that distort population-structure inference. Companion code of the
manuscript *"Unusual genomic regions distort population-structure inference in
a large Chinese cohort"*; the resulting regions (`final_regions.txt`) are the
input region set of the SimuGWAS_PCeffect simulation pipeline.

## Method

Each round:

1. **PCA** on the 2 kb sparse panel; from round 2 on, variants inside the
   *accumulated* regions are excluded.
2. **Tracy-Widom test** (`twstats`, EIGENSOFT) on the eigenvalues selects the
   number of significant PCs (p < `TW_ALPHA`); no significant PCs -> stop.
3. **Per-PC GWAS** with `--adjust gc` (genomic control) on the **original**
   panel.
4. **Cross-PC Sidak combination** of the GC-adjusted P values.
5. **LD clumping** of the combined P values (LD reference: round 1 = original
   panel, later rounds = region-excluded panel).
6. Clumps with **NUM >= 5** (`S0.001 + S0.0001`) form intervals spanning their
   SP2 members; intervals are merged overlap-only and **accumulated across
   rounds**. A round that adds no new region stops the iteration (max
   `MAX_ITER` rounds).

### Corrections relative to the original in-house workflow

Six corrections align the workflow with the published procedure of Liu, Wu &
Wang (2022) ([source code](https://github.com/dwuab/UnRegFinder)); each is
marked `[corr-N]` in the scripts:

| Mark | Correction |
|---|---|
| `corr-1` | PC-GWAS runs on the original panel in every round (the original workflow mistakenly used the region-excluded panel from round 2 on) |
| `corr-2` | Clumping LD reference: original panel in round 1, region-excluded panel afterwards (paper step 4) |
| `corr-3` | Overlap-only interval merging (`GAP_BP` 500000 -> 1, equivalent to the paper's `bedtools merge`) plus cross-round accumulation of clump intervals |
| `corr-4` | Clump intervals span SP2 members only (index SNP excluded) |
| `corr-5` | Sidak underflow fallback (`Psidak -> p0 * k` when the exact form underflows) |
| `corr-6` | GC values of exactly 0 are retained (floored at 1e-300) so the most significant SNP lost to underflow keeps its index eligibility |

## Repository layout

```
find_regions.sh      main driver (settings overridable from the environment)
R/sidak_gc.R         cross-PC Sidak combination of GC-adjusted P values
R/clump2region.R     NUM>=5 filter, SP2 intervals, overlap-only merging
R/make_excl.R        exclusion list for the next round's PCA panel
merge_region.R       final 500 kb merge of the accumulated regions
make_region_snps.R   region SNPs of a consumer panel, by coordinate overlap
run_all.sh           runs all three steps in order
```

## Post-processing (final region set)

The iteration output (`final_regions.txt`) merges clump intervals with
overlap only. The manuscript's region set is the **final merged** list:

- `merge_region.R` merges the accumulated regions of all rounds, joining
  regions that overlap or are **less than 500 kb apart** into one region
  (`gap_bp = 500000`). Output: `region_final.txt` (`CHROM START END NREGION`).
  This is THE region set every downstream module consumes (ADMIXTURE, Fst
  scan, GWAS simulation); the manuscript's region count refers to this file.
- `make_region_snps.R` extracts, **by coordinate overlap** (`START <= POS <=
  END`), the variants of a consumer panel that fall inside the final regions.
  This is needed because the iteration's internal exclusion list
  (`region_snps.txt`, keyed to the 2 kb panel's `chr_pos_ref_alt` IDs) is in a
  different ID namespace than panels with backfilled rsIDs (e.g. the merged
  CNRP+1kGP panel), where it matches zero variants. Output:
  `region_snps_final.txt` (one variant ID per line).

Run the whole module with `run_all.sh` (set `CONSUMER_VARIANTS` to the
`.bim`/plain `.pvar` of the panel that will use the exclusion list).

## Software requirements

| Software | Version used | Notes |
|---|---|---|
| PLINK 2 | TODO: record `plink2 --version` | PCA, GWAS, clumping |
| EIGENSOFT | 6.1.4 | `twstats` + Tracy-Widom `twtable` |
| R | TODO: record `R --version` | package: data.table |

## Usage

```bash
# edit the CONFIG block in find_regions.sh (paths, parameters), then:
bash find_regions.sh
```

Key parameters (values used for the manuscript): `NPCA=50` (fixed number of
top PCs per PCA round; the Tracy-Widom test then selects the significant
ones), `TW_ALPHA=0.001`, `CLUMP_P1=5e-8`, `CLUMP_P2=1e-3`,
`CLUMP_KB=10000`, `CLUMP_R2=0.3`, `GAP_BP=1`, `MAX_ITER=4`.

Inputs: `BASE` = plink2 pgen prefix of the QC'd unrelated cohort with a ~2 kb
sparse variant panel; `TWSTATS`/`TWTABLE` = EIGENSOFT binaries. All outputs are
written under `OUT_DIR`.

## Outputs

- `final_regions.txt` — accumulated unusual regions, `CHROM START END` per line (exact coordinates; iteration output, overlap-merged only)
- `region_final.txt` — **final region set after the 500 kb merge** (`CHROM START END NREGION`); the input region set of every downstream module
- `region_snps_final.txt` — consumer-panel variant IDs inside the final regions (one ID per line, coordinate-based)
- `round*/` — per round: `pca.eigenvec/val`, `tw_stats.txt`, `gwas_PC*`, `psidak.txt`, `clumped.clumps`, `regions.bed`
- `accum_intervals.bed`, `accum_regions_r*.txt`, `region_snps.txt` — cross-round accumulation (`region_snps.txt` is the internal next-round exclusion list, keyed to the 2 kb panel IDs)
- `logs/run.log` — full run log

## Reproducibility notes

- The iteration is deterministic given the inputs (no random numbers).
- `TW_PCOL=0` auto-locates the p-value column of `tw_stats.txt`; check the
  printed column number against your EIGENSOFT version's output.
- The R helpers require the `data.table` package in the default library path
  (no custom `.libPaths()` is set).
