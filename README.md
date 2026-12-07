# Unusual genomic regions: analysis code

Companion code of the manuscript *"Unusual genomic regions distort
population-structure inference in a large Chinese cohort"* (2,611 unrelated
CNRP WGS individuals, GRCh38).

## Dependency chain and run order

Run the modules in this order; each module reads only its own `env.sh`
(`cp config.template.sh env.sh`, fill in paths, `source env.sh && bash
run_all.sh`).

```
【下载】 1kGP 30x hg38 (pgen/pvar.zst/psam) + ALL.panel
【QC】   CNRP WGS VCFs (controlled access)
   |
   v
01_QC  (00..05) ------------------> 04b_unrelated_qc, 05_unrelated_qc_2kb
   |                                       |
   v                                       v
02_Find_region                          03_merge_1kgp_cnrp
   find_regions.sh (iteration)          1kGP CHS+CHB x CNRP 04b
   merge_region.R (500 kb merge)   -->  cnrp_1kgp_CHSCHB (merged panel)
   make_region_snps.R                   cnrp_match_detail.txt
   -> region_final.txt                        |
   -> region_snps_final.txt                   v
   |                                  04_admixture_ns
   |                                  supervised ADMIXTURE K=2 (CHB anchor)
   |                                  -> NS_labels_two_runs.csv
   |                                  -> NS_labels_exreg.txt
   |                                       |
   v                       v               v
05_ADMIXTURE_kscan     06_fst_ns_scan   GWAS_simulation (00a..06, cojo)
(unsupervised K-scan,  (North-vs-South  (LDSC ref build + phenotype simulation
 region-excluded arm)   Fst window scan) + GWAS + stats + h2 + COJO)
```

Satellite analyses run off the core outputs (region lists, North/South
labels, merged panels, phased haplotypes) and feed the attribution and
supplementary tables:

```
02_Find_region (region_final.txt) --+
  |                                 |
  v                                 v
liftover_plot_module        DifficultRegion_Conditional_module
(GRCh38 vs CHM13/CN1        (GIAB stratification overlap + conditioned
 liftOver, Figure 3)         genotype set for re-identification)
  |                                 |
  +------------+--------------------+
               v
     M5 attribution evidence
               |
  +------------+-------------+------------------+
  v            v            v                  v
iHS       Archaic_introgression   selection_pipeline_pophumanscan
(selscan  (ArchaicSeeker 2.0,     (PopHumanScan catalog x GENCODE v47
 iHS       introgression freq)     -> Tables S3/S4/S5)
 windows)      |
               |    phased CNRP haplotypes
               v
            smcpp (SMC++ Ne history, Methods M4)

04_admixture_ns (N/S labels) --> psi_pca_module (Psi quantification, PC scatter)
```

## Modules

### Core chain (Methods M1–M3, M6–M8)

| Directory | Manuscript | Content | Main outputs |
|---|---|---|---|
| `01_QC/` | M1 | CNRP WGS sample/variant QC, unrelated-set definition | `04b_unrelated_qc`, `05_unrelated_qc_2kb` |
| `02_Find_region/` | M2 | iterative unusual-region identification (Liu 2022 procedure, 6 corrections) + final 500 kb merge + region SNP lists | `region_final.txt`, `region_snps_final.txt` |
| `03_merge_1kgp_cnrp/` | M3 | 1kGP 30x CHS+CHB x CNRP merge (canonical-ID harmonization, rsID backfill) | `cnrp_1kgp_CHSCHB`, `cnrp_match_detail.txt` |
| `04_admixture_ns/` | M6 | supervised ADMIXTURE K=2 North/South classification (full vs region-excluded) + Ψ 2×2 | `NS_labels_two_runs.csv`, `NS_labels_exreg.txt`, `psi_2x2.csv` |
| `05_ADMIXTURE_kscan/` | M6 | unsupervised ADMIXTURE K-scan, full vs region-excluded arms, stability analysis | `stability_comparison.csv`, Q barplots |
| `06_fst_ns_scan/` | M7 | genome-wide North-vs-South Fst 1 Mb window scan vs region background | `region_fst_summary.csv`, window tables |

### Attribution and robustness modules (Methods M5)

| Directory | Manuscript | Content | Main outputs |
|---|---|---|---|
| `liftover_plot_module/` | M5, Figure 3 | cross-assembly reproducibility of the 51 regions across GRCh38 / CHM13 (T2T-hs1) / CN1: UCSC liftOver with six chain files, per-region overlap/shifted/absent classification, Figure 3 | `replication_summary.tsv`, `Figure3.png/.svg` |
| `DifficultRegion_Conditional_module/` | M5 (difficult-to-map-sequence evidence) | quantifies which GIAB stratification categories overlap the regions, removes the overlapping intervals, and builds the conditioned genotype set that `02_Find_region` re-screens to separate difficult-sequence artifacts | `overlap_difficult_full.nochr.bed`, conditioned plink2 fileset |
| `iHS/` | M5 (iHS evidence) | per-chromosome `selscan --iHS` on phased haplotypes with a SHAPEIT5-interpolated genetic map, genome-wide joint normalization, 200 kb window statistics (fraction of SNPs with \|std iHS\| > 2), top-1% windows intersected with the regions | top-1% window set, per-region iHS intersection table |
| `Archaic_introgression/` | M5 (archaic-introgression evidence) | phased CNRP haplotypes lifted to hg19 (CrossMap) and scanned per autosome with ArchaicSeeker 2.0 vs Altai Neanderthal/Denisova (YRI outgroup); per-haplotype segments summarized to population frequencies (coverage/2n); high-frequency segments at frequency > 0.3, length >= 15 kb (the 284 genome-wide segments) | per-chromosome high-frequency segment tables |
| `selection_pipeline_pophumanscan/` | M5(vii), Tables S3/S4/S5 | literature-curated East Asian selection evidence restricted to the PopHumanScan catalog: region-gene annotation (GENCODE v47), evidence catalog from PopHumanScan Table S2 (21,368 gene-level records, 263 studies), symbol-to-Ensembl mapping with org.Hs.eg.db alias rescue, stringent set (protein-coding, >= 2 East Asian studies) | `tableS3/S4/S5_reconstructed.csv`, `evidence_catalog.csv`, comparison report |

### Downstream analyses

| Directory | Manuscript | Content | Main outputs |
|---|---|---|---|
| `smcpp/` | M4 | SMC++ effective-population-size history: StrictMask complement mask construction, seeded replicate sampling (200 sampled + 10 distinguished individuals; published analysis = replicate group 2), per-chromosome `vcf2smc`, `smc++ estimate`, Ne history plot | per-replicate SMC++ estimates, Ne plot |
| `psi_pca_module/` | M6, R5 | Psi = 1 − WSS/TSS quantification of North/South structure for six PCA-version x label-set combinations (round1 / round4 / liuEAS x full / exreg), with PC1 x PC2 scatter | `psi_curves_long.csv`, `pc1_pc2_scatter.csv`, six figures |
| `GWAS_simulation/` | M8, R7 | phenotype simulation with a PC-defined structure term C (three PCA arms: full / minusLiu / minusOwn) x in-region vs matched out-region signal variants, GWAS with PC covariates (3 arms), false-positive/true-positive counts, lambda_GC, LDSC heritability, COJO conditional analysis | simulation/GWAS summaries, FP and h2 tables, Manhattan figures |

Per-script inputs/outputs/consumers are documented in each module's own
`README.md`.

## Data availability

Directly downloadable inputs (the only files the code cannot generate):

- 1000 Genomes Project 30x hg38 genotypes, SNPs+indels, multiallelics split
  (`1kGP.snp_indel.split_multiallelics.pgen/.pvar.zst/.psam`) — restricted-access agreement
- `ALL.panel` — 1kGP sample population map
- GENCODE v47 basic GTF and PopHumanScan Table S2 — public (see
  `selection_pipeline_pophumanscan/`)
- UCSC liftOver chain files, GIAB stratification BEDs, SHAPEIT5 genetic maps
  (see module READMEs)
- LDSC baseline: ldsc repo + EIGENSOFT twstats/twtable (software, see module READMEs)

Everything else is generated by the chain above from the controlled-access
CNRP WGS data:

- LDSC EAS reference panel — built by `GWAS_simulation/00a` + `00b`
- merged CNRP+CHB/CHS panel and `cnrp_match_detail.txt` — `03_merge_1kgp_cnrp`
- `region_final.txt`, `region_snps_final.txt` — `02_Find_region`
- North/South labels — `04_admixture_ns`
- iHS / archaic-introgression / selection-evidence annotations — the M5
  modules above

Cohort-derived files (panels, region coordinates, individual labels) are not
distributed; see the manuscript's Data availability section.

## Software

PLINK 2 (v2.0.0), PLINK 1.9, GCTA 1.93.3beta2, LDSC v1.0.1 (Python 2.7),
EIGENSOFT 6.1.4 (`twstats`), ADMIXTURE 1.3.0, KING, UCSC liftOver, CrossMap,
selscan, ArchaicSeeker 2.0, smc++ 1.15.x, R 4.x (`data.table`, `readxl`,
`ggplot2`, `org.Hs.eg.db`, `optparse`). Per-module version tables are in each
README.
