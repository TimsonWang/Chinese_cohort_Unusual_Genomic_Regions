# archaic_introgression

Archaic-introgression pipeline of the manuscript *"Unusual genomic regions
distort population-structure inference in a large Chinese cohort"*: phased
CNRP haplotypes (GRCh38) are lifted to hg19, reorganized into complete
per-chromosome VCFs, and scanned per autosome with ArchaicSeeker 2.0 against
the Altai Neanderthal and Denisova references, using the YRI (1000 Genomes)
panel as the African outgroup and the tool's hg19-compatible ancestral
sequence, genetic map, and chimp outgroup. Per-haplotype introgression
segments are summarized to population-level frequencies
(frequency = coverage/2n) by step 07.

## Pipeline

```
00_liftover_hg38_to_hg19  CrossMap (hg38ToHg19 chain) per chromosome, bgzip,
                          bcftools sort, keep autosomes chr1-22, index
                                                                        -> liftover_hg19/
01_split_by_target_chr    split every liftover output by target autosome
                          (bcftools view -r), index                     -> split_by_chr/
02_concat_target_chr      concatenate per target chromosome across source
                          files (bcftools concat -a)                    -> merged_chr/chrN_merged
03_sort_vcf               bcftools sort                                 -> merged_chr/sorted_chrN_merged
04_rename_contigs         contigs chrN -> N (bcftools annotate
                          --rename-chrs)                                -> merged_chr/sorted_chrN_merged_nochr
05_create_seeker_input    per-chromosome ArchaicSeeker parameter files
                          (vcf/anc/remap/outgroup .par)                 -> par/
06_run_archaicseeker      ArchaicSeeker 2.0 per autosome, chr1-22       -> CNRP${chr}*
07_compute_introgression_freq  population-level frequencies from the
                          per-chromosome .seg outputs (per-base
                          frequency = coverage/2n; high-frequency
                          regions at frequency > 0.3 and length
                          >= 15 kb, the 284 genome-wide segments
                          of the manuscript)                        -> CNRP${chr}.highfreq_*.tsv
```

`run_all.sh` runs steps 1-8 in order; every step is breakpoint-safe (existing
outputs are skipped), so an interrupted run resumes with
`bash run_all.sh <START_STEP>`.

## Repository layout

```
config.template.sh          configuration template (copy to env.sh, fill in paths)
00_liftover_hg38_to_hg19.sh ... 07_compute_introgression_freq.sh   pipeline steps
R/compute_introgression_freq.R   frequency post-processing (called by step 07)
model.txt                   ArchaicSeeker model tree (Newick)
pop.example.par             sample-list format example (placeholder IDs)
run_all.sh                  pipeline driver
```

## Software requirements

| Software | Version used |
|---|---|
| ArchaicSeeker 2.0 | 2.0 (https://github.com/Shuhua-Group/ArchaicSeeker2.0; Zenodo 10.5281/zenodo.5526693) |
| CrossMap | <record the output of `CrossMap --version`> |
| bcftools | 1.11 |
| HTSlib (bgzip) | as installed with bcftools 1.11 |
| R (data.table, IRanges) | <record the output of `R --version`> |

## Usage

```bash
cp config.template.sh env.sh   # env.sh is git-ignored
# edit env.sh: PHASED_DIR, CHAIN, HG19_REF, SEEKER_VCF_DIR, DB_DIR,
#              MODEL, POP, SEEKER, SUM_FILE, tool paths, OUT_DIR
source env.sh
bash run_all.sh            # full pipeline
bash run_all.sh 6          # resume from step 6 (05_create_seeker_input)
```

## Inputs

| Input | Content |
|---|---|
| `07_phased_chrN_renamed.vcf.gz` | phased CNRP VCFs, GRCh38, one per autosome |
| `hg38ToHg19.over.chain.gz` | UCSC hg38 -> hg19 liftOver chain |
| hg19 reference FASTA | reference used by CrossMap to realign indels |
| ArchaicSeeker 2.0 database | YRI, Denisova, Altai Neanderthal VCFs; ancestral sequence; genetic map; chimp outgroup (hg19-compatible, file names as distributed) |
| `model.txt` | model tree `((YRI:100,CNRP:100):557.5,(Denisova:340,Neanderthal:300):237.5);` |
| sample list | 3-column TSV: `ID`, `Pop` (CNRP / YRI / Denisova / Neanderthal), `ArchaicSeekerPop` (Test / African / Archaic) |
| `CNRP_all.sum`, `CNRPchr.seg` | ArchaicSeeker outputs: combined per-individual summary and per-chromosome segments (step 07) |

## Sample list

`pop.example.par` shows the three-column format with placeholder IDs. The
full list (2,611 CNRP cohort samples, 111 YRI (1000 Genomes) samples, and the
two archaic references DenisovaPinky and AltaiNea) is provided in the
manuscript supplementary material and available on request.

## Outputs and downstream use

| Output | Content | Used by |
|---|---|---|
| `liftover_hg19/07_phased_chrN_hg19_sorted_chr1-22.vcf.gz` | lifted, sorted, autosome-only VCFs | step 01 |
| `split_by_chr/chrS_chrT.vcf.gz` | target-autosome extracts | step 02 |
| `merged_chr/chrT_merged.vcf.gz` | re-assembled per-chromosome VCFs | step 03 |
| `merged_chr/sorted_chrN_merged_nochr.vcf.gz` | sorted, contig-renamed VCFs | normalization (not included), then step 05 |
| `par/vcfN.par`, `ancN.par`, `remapN.par`, `outgroupN.par` | ArchaicSeeker parameter files | step 06 |
| `CNRPchr*` | per-haplotype introgression segments per autosome | step 07 |
| `CNRPchr.highfreq_combined.tsv` (+ `_Neanderthal`, `_Denisova`) | high-frequency regions (frequency > 0.3, length >= 15 kb): Contig, Start, End, Length, MaxFreq, MeanFreq, MaxHap | manuscript region attribution |

## Reproducibility notes

- All steps are deterministic CrossMap/bcftools/ArchaicSeeker/R invocations;
  no random numbers.
- The pipeline was reorganized for release: all paths are read from `env.sh`
  (no hard-coded locations), comments were translated into English, and the
  ArchaicSeeker run covers chr1-22.
- Minor robustness fixes relative to the original scripts, without changing
  any analysis logic or parameters: backgrounded bcftools calls are joined
  with `wait`; split files are indexed because `bcftools concat -a` requires
  indexes; temporary file lists are removed after use; steps skip existing
  outputs (breakpoint-safe); `run_all.sh` resolves the step scripts via
  `SCRIPT_DIR` (they live next to it, not in the working directory); step 06
  exits non-zero if any chromosome fails instead of reporting success.
- One step of the original study is not part of this repository: the final
  `bcftools norm` normalization producing the
  `sorted_chrN_merged_nochr_norm-d.vcf.gz` files consumed by ArchaicSeeker.
- The frequency post-processing (`R/compute_introgression_freq.R`) implements
  the manuscript definition: per-base frequency = coverage/2n over the 2n
  test haplotypes; high-frequency segments at frequency > 0.3 and length
  >= 15 kb; combined archaic and Neanderthal-/Denisova-specific outputs.
- The ArchaicSeeker 2.0 database file names are used exactly as distributed
  (including `YRI_${chr}_hg19_nrom.vcf.gz`).

## Reference data sources (for Data Availability)

| File(s) (`DB_DIR` layout) | Source |
|---|---|
| `YRI_norm/chr${chr}/YRI_${chr}_hg19_nrom.vcf.gz` | Yoruba in Ibadan (YRI) panel, The 1000 Genomes Project Consortium (2015), phase 3 release (ftp.1000genomes.ebi.ac.uk, release 20130502); formatted and distributed with the ArchaicSeeker 2.0 database |
| `Altai_neand/Neanderthal_${chr}_norm.vcf.gz` | Altai Neanderthal high-coverage genome (Pruefer et al., 2014; ENA ERP002097); processed and distributed with the ArchaicSeeker 2.0 database |
| `Altai_deniso/Denisova_${chr}_norm.vcf.gz` | Altai Denisovan high-coverage genome (Meyer et al., 2012; http://cdna.eva.mpg.de/neandertal/altai/Denisovan); processed and distributed with the ArchaicSeeker 2.0 database |
| `homo_sapiens_ancestor/homo_sapiens_ancestor_${chr}.fa.gz` | Human ancestral allele states, Ensembl (ancestral sequence alignments, GRCh37/hg19); as distributed with the ArchaicSeeker 2.0 database |
| `genetic_map/genetic_map_chr${chr}_combined_b37.txt` | HapMap combined genetic map (b37 coordinates), International HapMap Consortium (2007); as distributed with the ArchaicSeeker 2.0 database |
| `chimp/chr${chr}.hg19.chimp.fa.gz` | Chimpanzee reference genome used as outgroup (Chimpanzee Sequencing and Analysis Consortium, 2005; PanTro lineage); as distributed with the ArchaicSeeker 2.0 database |
| ArchaicSeeker 2.0 software + database | Yuan et al. (2021) Nat Commun 12:6232; https://github.com/Shuhua-Group/ArchaicSeeker2.0; Zenodo 10.5281/zenodo.5526693 |
| `hg38ToHg19.over.chain.gz` | UCSC Genome Browser liftOver chain, hg38 -> hg19 (hgdownload.soe.ucsc.edu/goldenPath/hg38/liftOver/) |
| hg19 reference FASTA | UCSC GRCh37/hg19 reference genome (hgdownload.soe.ucsc.edu/goldenPath/hg19/bigZips/) |
| CrossMap tool | Zhao et al. (2014) Bioinformatics 30:1356-1357 (CrossMap; https://github.com/liguowang/CrossMap) |
