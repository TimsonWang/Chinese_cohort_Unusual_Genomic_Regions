# smcpp_analysis

SMC++ effective-population-size (Ne) history inference for the cohort of the
manuscript *"Unusual genomic regions distort population-structure inference
in a large Chinese cohort"* (2,611 unrelated WGS individuals; Methods M4,
"Population-size history"): strict-masking mask construction, replicate
sampling, per-chromosome `vcf2smc` conversion, `smc++ estimate`, and the Ne
history plot. Option defaults and CLI layouts verified against the smc++
v1.15.x source (`smcpp/commands/vcf2smc.py`, `smcpp/plotting.py`) and the
selscan-adjacent documentation; the manuscript parameters (200 sampled
individuals, 10 distinguished individuals, StrictMask complement ≈26% masked,
generation time 29 years, mutation rate 1.25e-8 per site per generation)
match the scripts.

## Single-replicate note (important)

The original in-house design drew **9 replicate groups** (9 x 200 samples,
10 distinguished individuals per group) from one seeded RNG stream
(`SEED = 20260826`). **The published analysis used replicate group 2
(rep_2) only.** The scripts in this repository reflect that actual usage:

- `smcpp_prep.sh` draws groups 1..`GROUP_IDX` (= 2) with the original seed
  and draw order but writes only group 2, which reproduces the exact
  `rep_2` sample lists used in the manuscript (earlier groups are replayed
  solely to advance the random-number sequence identically).
- `smcpp_vcf2smc_one.sh` fixes the replicate dimension (`REP = 2`); the
  SLURM array covers 10 x 22 = 220 tasks (array 1-220) instead of the
  original 9 x 220 = 1980.
- `run_vcf2smc.sh` replaces the original manual launcher
  (`run_task_rep2.sh`), which started tasks with `&` one chromosome batch
  at a time; the new launcher runs the full 220-task grid with bounded
  parallelism and relies on the idempotent skip in
  `smcpp_vcf2smc_one.sh`.

## Pipeline

1. **`smcpp_prep.sh`** — dependency checks; contig lengths read from the VCF
   header (fallback: built-in hg38 lengths); StrictMask complement (the 1KGP
   bed records *passing* sites, so the mask is genome − passing sites; "chr"
   prefix stripped; per-chromosome and genome-wide masked-fraction sanity
   check, ~26% genome-wide); bgzip + tabix index (vcf2smc reads the mask
   through pysam TabixFile and requires a .tbi); replicate-2 sample lists
   (200 samples, 10 distinguished) drawn in R.
2. **`smcpp_subset_one.sh`** *(reconstructed — see the script header)* —
   subsets each per-chromosome phased VCF (Beagle output of the iHS
   pipeline) to the rep_2 sample list: `work/rep_2/chr<c>.vcf.gz` + .tbi.
3. **`smcpp_vcf2smc_one.sh`** — one `smc++ vcf2smc` conversion
   (distinguished individual j, chromosome c) with the mask and an explicit
   `--length` (the chr2-22 inputs lack `##contig` header lines); manual
   `<j> <c>` arguments or SLURM array 1-220.
4. **`run_vcf2smc.sh`** — launches all 220 conversions with bounded
   parallelism (default 10 concurrent tasks).
5. **`smcpp_estimate.sh`** — ONE joint `smc++ estimate` per replicate
   group over all 220 .smc.gz files (10 distinguished individuals x 22
   chromosomes; the composite likelihood over the distinguished lineages is
   handled internally by smc++), with mu = 1.25e-8 per site per generation
   and smc++ v1.15.x defaults otherwise (knots 8, piecewise spline, 20 EM
   steps); then the `smc++ plot -c` CSV export (`plot/rep_<r>.csv`).
6. **`plot_smcpp.R`** — plots the Ne history from the `smc++ plot --csv`
   export (default input `rep_2.csv`): log-log axes (kya vs Ne x 10^4),
   generation-to-year conversion at 29 years/generation, epoch anchoring at
   the axis edges, monotone-cubic (PCHIP) smoothing through epoch midpoints
   (cf. `smc++ plot -c`); PNG (300 dpi) + SVG.

## Repository layout

```
smcpp_prep.sh           mask construction + replicate-2 sampling (R heredoc)
smcpp_subset_one.sh     per-chromosome subsetting (RECONSTRUCTED, verify)
smcpp_vcf2smc_one.sh    one vcf2smc conversion (manual or SLURM array 1-220)
run_vcf2smc.sh          parallel launcher for all 220 conversions
smcpp_estimate.sh       joint estimate over 220 .smc.gz + CSV export
plot_smcpp.R            Ne history plot (PNG + SVG)
```

## Software requirements

| Software | Version used | Notes |
|---|---|---|
| bcftools | 1.11 | `view -h`, `query -l`, `view -S`, `index -t` |
| bedtools | 2.29.2 | `complement` |
| bgzip / tabix | 1.20 | mask indexing |
| smc++ | v1.15.2 | `vcf2smc`, `estimate`, `plot`; estimate output is `model.final.json` |
| R | 4.1.1 | packages: ggplot2, svglite |

## Input data

- Per-chromosome phased VCFs (Beagle output of the iHS pipeline,
  `07_phased_chr<c>.vcf.gz`; numeric contig names 1-22).
- 1KGP GRCh38 StrictMask (`20160622.allChr.mask.bed`; four columns, fourth
  column `strict`; records passing sites).
- Full sample list: 2,611 individuals (checked inside the R block).

## Usage

1. Edit the configuration block at the top of each script: replace every
   `/path/to/...` with a real location (tool paths, work directory, phased
   VCF directory, StrictMask bed).
2. `bash smcpp_prep.sh`
3. `bash run_vcf2smc.sh` (or per task: `bash smcpp_subset_one.sh <c>` then
   `bash smcpp_vcf2smc_one.sh <j> <c>`, or `sbatch --array=1-220
   smcpp_vcf2smc_one.sh`)
4. `bash smcpp_estimate.sh 2` (or `sbatch --array=1-9 smcpp_estimate.sh`)
   — one joint estimate over the 220 .smc.gz files (mu = 1.25e-8, recorded
   in the script; smc++ v1.15.x defaults otherwise), then the
   `smc++ plot -c` export to `plot/rep_2.csv`
5. `Rscript plot_smcpp.R plot/rep_2.csv <outdir>`

## Notes

- `vcf2smc` has no `--cores` option (verified in `smcpp/commands/vcf2smc.py`);
  parallelism is handled at the task level. `--mask` and `--missing-cutoff`
  are mutually exclusive.
- The mask must be bgzip + tabix indexed (.gz + .tbi).
- `--length` is passed explicitly because the chr2-22 VCF headers lack
  `##contig` lines ("Failed to acquire contig length from VCF header").
- Upstream pipelines: `qc_unrelated_cohort` (the 2,611 unrelated samples)
  and `ihs_analysis` (the phased VCFs).
- Figure S2 overlays the published Han Chinese trajectory on the cohort
  curve; `plot_smcpp.R` draws the cohort curve only ("Average"), the overlay
  was added at publication step from the published values.
- The Fig. S2 curve is the direct output of a single joint
  `smc++ estimate` run over all 220 .smc.gz files: the composite likelihood
  over the 10 distinguished individuals is formed inside smc++ (their
  `model.final.json` contains one model for population CNRP), so no
  averaging across individuals is performed. `plot/rep_2.csv` is the direct
  `smc++ plot -c` export consumed by `plot_smcpp.R`.
