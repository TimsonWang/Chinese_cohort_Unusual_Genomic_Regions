# figure3_assembly_reproducibility

Reproducibility assessment of GRCh38 "unusual regions" across three human
reference genomes: **GRCh38**, **CHM13 (T2T-hs1)** and **CN1**.

For each region initially identified in GRCh38, we ask whether the region is
reproduced when the alternative assemblies (CHM13, CN1) are lifted back into
GRCh38 coordinates. Regions that cannot be reproduced by either alternative
assembly are candidates for GRCh38 assembly artifacts. The figure layout
follows the assembly-comparison figure of Aganezov et al., Science 2022
("A complete reference genome improves analysis of human genetic variation").

## Repository structure

```
figure3_assembly_reproducibility/
├── liftover_regions.sh          # lift region tables between GRCh38 / CHM13 / CN1 (UCSC liftOver)
├── data/
│   ├── hg38_regions.tsv         # 51 GRCh38 regions (1-based, GRCh38 coordinates)
│   │                            # accepted headers: "chr start end" or the Find_region
│   │                            # pipeline format "CHROM START END NREGION" (region_final.txt)
│   ├── chm13_to_hg38.tsv        # CHM13 regions lifted back to GRCh38 (headerless: chr start end region_id n)
│   └── cn1_to_hg38.tsv          # CN1 regions lifted back to GRCh38 (same format)
├── scripts/
│   ├── 01_summarize_replication.R   # build the replication summary table
│   └── 02_figure3.R                 # draw Figure 3
└── results/
    ├── replication_summary.tsv      # classification per region (generated)
    └── Figure3.png / Figure3.svg    # figure (generated)
```

## Requirements

- UCSC `liftOver` binary: https://hgdownload.soe.ucsc.edu/admin/exe/linux.x86_64/liftOver
- six chain files (see `liftover_regions.sh` header for exact file names and
  direction conventions)
- R >= 4.2 with packages `optparse` and `ggplot2`

## Step 1 - lift regions between assemblies

```bash
./liftover_regions.sh -r <regions_dir> -c <chains_dir> -o <out_dir> -b ./bin/liftOver -m 0.5
```

The script verifies every chain's direction with chr19/21/22 chromosome-length
fingerprints before use, converts between `chrN` and GenBank accession naming
for the GRCh38 <-> CN1 chains, and writes one `<src>_to_<dst>.tsv` per
direction plus unmapped-region records and a summary.

## Step 2 - classify reproducibility

```bash
Rscript scripts/01_summarize_replication.R \
  --regions data/hg38_regions.tsv \
  --chm13   data/chm13_to_hg38.tsv \
  --cn1     data/cn1_to_hg38.tsv \
  --out     results/replication_summary.tsv
```

Classification per assembly (`--shift-mb`, default 1 Mb):

| Label     | Rule                                                              |
|-----------|-------------------------------------------------------------------|
| `overlap` | any lifted block on the same chromosome overlaps the GRCh38 region |
| `Shifted` | no overlap; nearest lifted block within `--shift-mb` of the region |
| `No`      | no lifted block within `--shift-mb`                               |

Output: `results/replication_summary.tsv` with columns
`chr  start  end  Replicate_in_chm13  Replicate_in_cn1`.

## Step 3 - draw Figure 3

```bash
Rscript scripts/02_figure3.R \
  --summary results/replication_summary.tsv \
  --chm13   data/chm13_to_hg38.tsv \
  --cn1     data/cn1_to_hg38.tsv \
  --out-prefix results/Figure3
```

Layout: CHM13 (top), GRCh38 (middle), CN1 (bottom) over concatenated
chromosomes 1-22.

- CHM13 / CN1 tracks: bars at the lifted-back positions;
  blue = strict overlap, orange = shifted, nothing = not reproduced.
- GRCh38 track: blue if at least one assembly reproduces the region with
  strict overlap, orange if none overlap but at least one is shifted,
  red if neither assembly reproduces the region (candidate GRCh38
  assembly problem).

## Notes

- GRCh38 region coordinates are 1-based and refer to the GRCh38 primary
  assembly; chromosome lengths used for plotting are GRCh38 primary lengths.
- The liftOver `--shift-mb` / `-m` (minMatch) parameters influence how much
  boundary drift is tolerated; rerun with different values to test sensitivity.
