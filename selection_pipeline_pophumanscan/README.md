# East Asian selection gene-evidence pipeline (PopHumanScan-only)

Reconstruction of the literature-curated positively-selected-gene evidence
analysis for the 51 unusual genomic regions (manuscript Methods item vii),
restricted to the PopHumanScan catalog as the single evidence source.
Starting from manuscript Table 1 and PopHumanScan Table S2, the pipeline
rebuilds the supplementary Tables S3/S4/S5:

- **Table S3** — genes overlapping each of the 51 unusual regions
  (regions x GENCODE v47 basic gene annotation).
- **Table S4** — region genes with published selection evidence, with the
  number of supporting studies and East Asian evidence per gene.
- **Table S5** — stringent set: protein-coding genes supported by at least two
  independent East Asian studies.

## Pipeline

```
Table1.xlsx ──00──> regions.tsv (51 regions, bp coordinates)
                          |
GENCODE v47 GTF ──01──> tableS3_reconstructed.csv   (region-gene annotation)
                          |
PopHumanScan S2 ────02──> evidence_catalog.csv      (gene-level records from
                          |                          PopHumanScan publications)
org.Hs.eg.db ────03──> tableS4_reconstructed.csv    (genes with evidence)
                          └──> tableS5_reconstructed.csv    (stringent set)
                          |
Original S3/S4/S5 ─04──> comparison_report.md       (row-level agreement)
```

## Requirements

| Software | Version used | Purpose |
|---|---|---|
| R | 4.4.2 | all analysis steps |
| data.table | 1.15.x | fast I/O and joins |
| readxl | 1.4.x | reading the .xlsx inputs |
| org.Hs.eg.db | 3.19.x | gene-symbol alias rescue |
| AnnotationDbi | 1.66.x | interface to org.Hs.eg.db |
| GENCODE v47 basic GTF | GRCh38 (release 47) | gene models and current symbols |

No shell dependencies beyond R itself; the GTF is streamed with `zcat`.

## Usage

```bash
cp config.template.sh env.sh
# edit env.sh: replace every /path/to/... with a real location
source env.sh && bash run_all.sh            # run all steps
source env.sh && bash run_all.sh 4          # resume from step 03_map_intersect
```

Steps can also be run individually: `Rscript 00_prepare_regions.R`, etc.
All steps read their paths from the environment variables defined in
`env.sh` and are breakpoint-safe: re-running a step overwrites only its own
outputs.

## Inputs

| Variable | File | Content |
|---|---|---|
| `TABLE1` | `Table1.xlsx` | the 51 unusual regions (`Region_Mb`, Mb coordinates with two decimals) |
| `GENCODE_V47_GTF` | `gencode.v47.basic.annotation.gtf.gz` | GENCODE v47 basic gene-level annotation |
| `POPHUMANSCAN_XLSX` | `PopHumanScan_TableS2.xlsx` | PopHumanScan catalogue: region-level records + publication list |
| `ORIG_S3_XLSX` / `ORIG_S4_XLSX` / `ORIG_S5_XLSX` | `TableS3/S4/S5.xlsx` | original supplementary tables, used only by step 04 |

## Outputs (in `$RESULTS_DIR`)

| File | Step | Content |
|---|---|---|
| `regions.tsv` | 00 | the 51 regions with bp `Start_bp`/`End_bp` converted from Table 1 Mb coordinates |
| `tableS3_reconstructed.csv` | 01 | region-gene records (region, gene, coordinates, overlap length) |
| `evidence_catalog.csv` | 02 | one row per gene-level evidence record: source, study (PMID), gene symbol, population, statistic |
| `tableS4_reconstructed.csv` | 03 | region genes with published selection evidence (study counts, East Asian counts, evidence sources, detail strings) |
| `tableS5_reconstructed.csv` | 03 | stringent set: protein-coding, >= 2 independent East Asian studies |
| `comparison_report.md` | 04 | row-level comparison with the original Tables S3/S4/S5 |

## Steps

| Script | What it does |
|---|---|
| `00_prepare_regions.R` | Parses Table 1, converts `chr:start-end` Mb coordinates to bp (x 1e6), writes `regions.tsv`. |
| `01_region_genes.R` | Reads GENCODE v47 gene records, assigns every gene to every region it overlaps (any bp of overlap), writes `tableS3_reconstructed.csv`. |
| `02_build_catalog.R` | Builds the evidence catalogue from PopHumanScan Table S2 alone: region-level records split on multi-gene `Gene` fields (`,`), records with `Gene == "-"` dropped. Writes `evidence_catalog.csv`. |
| `03_map_intersect.R` | Maps catalogue symbols to GRCh38 Ensembl IDs: direct GENCODE v47 symbol match first, then alias rescue through org.Hs.eg.db (ALIAS -> ENTREZID -> ENSEMBL) for obsolete symbols. Counts independent studies (unique PMIDs) and East Asian studies per gene, intersects with the region genes, writes `tableS4_reconstructed.csv` and `tableS5_reconstructed.csv`. |
| `04_compare_original.R` | Row-level comparison with the original tables: shared gene-region pairs, Jaccard indices, genes only in one version, per-gene study-count agreement. Writes `comparison_report.md`. |

## Reproducibility notes

The original analysis also incorporated two genome-wide selection scans not
fully represented in PopHumanScan (Mendes et al. 2022, Indian populations;
Cardona et al. 2014, Siberian and Aboriginal Taiwanese panels). This version
deliberately restricts the evidence to PopHumanScan-cited studies, so the
reconstructed S4/S5 differ from the original tables where those two studies
contributed. Every reconstruction rule that could affect the output is listed
here.

1. **Region coordinates.** Table 1 gives Mb coordinates with two decimals
   (~10 kb precision); the original region screen used exact bp coordinates.
   The reconstruction multiplies by 1e6. Genes whose overlap with a region is
   only a few hundred bp to a few kb can therefore switch sides at region
   edges.
2. **`N_unusual_subregions`** (original S3) counts sub-structures of each
   region that are not part of Table 1; the column is left empty in the
   reconstruction.
3. **PopHumanScan parsing.** Region-level records with multi-gene `Gene`
   fields (comma-separated) are split into one row per gene; records with
   `Gene == "-"` (no gene assigned) are dropped. This yields exactly the
   manuscript's 21,368 gene-level records from 263 publications.
4. **Gene-symbol mapping.** Symbols are matched against GENCODE v47
   gene_names; unique matches only. Unmatched symbols (obsolete HGNC symbols,
   old LOC/FLJ names) are rescued through org.Hs.eg.db
   (ALIAS -> ENTREZID -> ENSEMBL, first match). Intersections use version-
   stripped Ensembl gene IDs.
5. **East Asian evidence rule.** A record counts as East Asian if its
   population string contains one of the 1000 Genomes codes CHB, CHS, JPT,
   KHV, CDX, CHD, the continental codes ASN/EAS, or one of the names Han,
   Chinese, Japanese, Korean, Vietnamese, East Asian (case-insensitive for
   the names). Mixed-population strings count when they contain such a token
   (e.g. "YRI-JPT-CHB-CEU"). The PopHumanScan abbreviation "Easia" (mostly in
   continent compounds such as "Europe-Easia") is **not** counted, matching
   the original tables (e.g. SNTG1 East Asian studies, excluding
   PMID:19924308 "Europe-Easia").
6. **Study counting.** `N_studies_total` counts unique PMIDs;
   `N_studies_with_East_Asian_evidence` counts unique PMIDs with at least one
   East Asian record. `East_Asian_evidence_detail` lists the deduplicated
   (PMID, population) pairs.
7. **Stringent set (S5).** Protein-coding genes (GENCODE v47 `gene_type`)
   with `N_studies_with_East_Asian_evidence >= 2`.
8. **Comparison with the original tables** (see `comparison_report.md` after
   running step 04): S5 membership is expected to be unchanged, because
   Mendes 2022 and Cardona 2014 contribute no East Asian evidence (their
   populations are Indian / Siberian / Aboriginal Taiwanese); they only
   raised per-gene `N_studies_total` (e.g. SNTG1, HEXA) and S4 membership for
   genes whose only evidence came from those two studies.
