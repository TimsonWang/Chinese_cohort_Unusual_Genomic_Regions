# ihs_analysis

iHS (integrated haplotype score) analysis for the cohort of the manuscript
*"Unusual genomic regions distort population-structure inference in a large
Chinese cohort"*: per-chromosome selscan iHS scans, genome-wide joint
normalization, 200 kb window statistics, and intersection of the top-1% iHS
windows with the unusual regions.

## Pipeline

1. **`ihs.wdl`** (WDL 1.0, scatter over 22 autosomes):
   - `ihs_scan` — `selscan --ihs` per chromosome on phased VCFs (Beagle
     output, 0|1 coding) with a real genetic map (SHAPEIT5 gmap interpolation,
     cM units); core SNPs at MAF >= 0.05 (selscan default), low-frequency
     variants excluded from haplotype construction (`--skip-low-freq`, default).
   - `norm_genomewide` — joint standardization of all 22 chromosomes
     (selscan recommendation): mean/variance per 100 allele-frequency bins;
     non-overlapping 200 kb windows counting the fraction of SNPs with
     |std iHS| > 2 (`--crit-val` default); windows grouped into 10 percentile
     bins by SNP count; top-1% windows extracted.
2. **`iHS_Region_intersection.R`** — intersects the top-1% iHS windows
   (0-based half-open) with the unusual regions (1-based inclusive) after
   coordinate unification; reports per-overlap lengths, per-region window hit
   counts, and the deduplicated set of regions with an iHS hit.

### Changes relative to the previous in-house version

1. Real genetic map (SHAPEIT5 gmap interpolation, cM units) replaces the
   former flat placeholder map.
2. `plink --recode` step removed (it only existed to generate the fake map).
3. awk rewrite of `ihs.out` removed (the real map carries true locus IDs; the
   output is directly usable).
4. `norm` standardizes all 22 chromosomes jointly (official recommendation);
   window percentiles are on genome-wide scale.
5. Significance outputs at both SNP level (incl. `crit` flag) and window level
   (top 1%).

## Repository layout

```
ihs.wdl                       WDL workflow (ihs_scan + norm_genomewide tasks)
inputs.example.json           example WDL inputs (arrays must each have 22 entries, in matching order)
iHS_Region_intersection.R     region-window intersection (R, data.table)
```

## Software requirements

| Software | Version used | Notes |
|---|---|---|
| selscan | 2.0.3 | `selscan --ihs` and `norm` binaries |
| SHAPEIT5 | — | genetic map interpolation (gmap), map provenance |
| R | 4.1.1 | package: data.table |
| WDL engine | platform-specific | runtime keys `docker_url`/`req_memory`/`req_cpu` follow the in-house HPC backend |

## Usage

1. Edit `ihs.wdl`: replace the two TODO placeholders (docker image in the
   `runtime` blocks, selscan binary paths in the `command` blocks).
2. Fill `inputs.example.json` with the 22 phased VCFs, the matching selscan
   map files (4 columns: chr id cM pos, space-separated), and chromosome
   numbers, all in the same order; run with your WDL engine.
3. Edit `base_dir` in `iHS_Region_intersection.R` and run
   `Rscript iHS_Region_intersection.R` with
   `hg38_region_final.txt` (regions) and `cnrp_iHS_top1pct_windows.tsv`
   (WDL output) present in that directory.

## Outputs

| File | Content |
|---|---|
| `cnrp_iHS_norm_allchr.tsv` | SNP-level standardized iHS, all chromosomes (chr + 8 norm columns) |
| `cnrp_iHS_extreme_snps.tsv` | extreme SNPs, \|std iHS\| > 2 (`crit==1`) |
| `cnrp_iHS_windows_allchr.tsv` | 200 kb window statistics, all chromosomes |
| `cnrp_iHS_top1pct_windows.tsv` | top-1% windows (`percentile==1`) |
| `region_iHS_overlap.tsv` | region-window overlaps with `ovlp_bp`, sorted by overlap |
| `regions_with_iHS_hit.tsv` | deduplicated regions with >= 1 iHS window hit |

## Reproducibility notes

- The iHS sign is arbitrary under 0=REF/1=ALT coding; downstream analyses use
  |iHS|.
- MAF < 0.05 variants are not used as core SNPs (selscan default); the skip
  warnings in the selscan log are expected.
- The intersection script is deterministic (no random numbers).
