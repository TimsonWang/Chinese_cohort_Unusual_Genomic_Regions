#!/usr/bin/env bash
###############################################################################
# smcpp_prep.sh — SMC++ preparation (section 2.3 of the RePoS manuscript)
#
#   1) Check dependencies
#   2) Process the 1KGP GRCh38 StrictMask: the bed records "passing (P)"
#      sites, so the complement gives the regions to mask; the "chr" prefix
#      is stripped to match the numeric contig names.
#      Output: mask/smcpp_mask.chr1-22.bed(.gz)
#   3) Draw the replicate sample list(s) from the full sample set:
#      200 samples per group, then 10 "distinguished" individuals within
#      each group (composite likelihood: same 200 samples, 10 different
#      distinguished individuals).
#      Output: lists/rep_<GROUP_IDX>.samples / .distinguished
#
# NOTE ON THE NUMBER OF REPLICATE GROUPS
#   The original in-house design drew 9 replicate groups (N_REP = 9) from a
#   single seeded RNG stream; the published analysis used replicate group 2
#   (rep_2) only. This version keeps the original seed and draw order and
#   writes only group GROUP_IDX (= 2), which reproduces the exact rep_2
#   sample lists used in the manuscript: groups with index < GROUP_IDX are
#   replayed solely to advance the random-number sequence identically to
#   the original 9-group run.
#
# Usage:  bash smcpp_prep.sh
###############################################################################
set -euo pipefail

#----------------------------- Configuration ----------------------------------
BCFTOOLS="/path/to/bcftools"        # bcftools 1.11
BEDTOOLS="/path/to/bedtools"        # bedtools 2.29.2
BGZIP="bgzip"      # usually shipped alongside bcftools/htslib
TABIX="tabix"
SMC="/path/to/smcpp/bin/smc++"      # TODO: record the smc++ version (`smc++ version`)

WORKDIR="/path/to/workdir"

# Any one chromosome's phased VCF (used to read sample names and contig lengths)
PHASED_VCF_EXAMPLE="/path/to/07_phased_chr22.vcf.gz"

# Local StrictMask source file (1KGP GRCh38, records "passing" sites)
STRICTMASK_BED="/path/to/20160622.allChr.mask.bed"

GROUP_IDX=2              # replicate group actually analysed (original design: 9 groups)
N_SAMPLE=200             # samples drawn per group (manuscript: 200)
N_DIST=10                # distinguished individuals per group (manuscript: 10)
SEED=20260826            # random seed (fixed for reproducibility)
#------------------------------------------------------------------------------

echo "=== [0] Check dependencies ==="
for t in "$BCFTOOLS" "$BEDTOOLS" "$BGZIP" "$TABIX" "$SMC" Rscript; do
  [ -x "$t" ] || command -v "$t" >/dev/null 2>&1 || { echo "ERROR: cannot find $t"; exit 1; }
done
"$SMC" version || { echo "ERROR: smc++ is not usable"; exit 1; }
[ -s "$STRICTMASK_BED" ] || { echo "ERROR: cannot find $STRICTMASK_BED"; exit 1; }
# Format spot check: expected "chrN<TAB>start<TAB>end<TAB>strict"
head -1 "$STRICTMASK_BED" | grep -qP '^chr\d+\t\d+\t\d+\tstrict' || \
  { echo "ERROR: first line of $STRICTMASK_BED does not look like StrictMask (expected: chr1 55319 55330 strict)"; exit 1; }

mkdir -p "$WORKDIR"/{mask,lists}
cd "$WORKDIR"

echo "=== [1] Read contig lengths from the VCF header (chr1-22, numeric) ==="
"$BCFTOOLS" view -h "$PHASED_VCF_EXAMPLE" 2>/dev/null | grep '^##contig=' | \
  sed -E 's/^##contig=<ID=([^,>]+),length=([0-9]+)>.*/\1\t\2/' | \
  awk 'BEGIN{OFS="\t"} $1 ~ /^[0-9]+$/ && $1+0 >= 1 && $1+0 <= 22 {print $1+0, $2}' | \
  sort -k1,1n > mask/hg38.chr1-22.sizes || true

# Fall back to built-in hg38 lengths if the VCF header lacks contig lines
if [ "$(wc -l < mask/hg38.chr1-22.sizes)" -ne 22 ]; then
  echo "WARNING: no 22 numeric contig lengths found in the VCF header; using built-in hg38 lengths"
  cat > mask/hg38.chr1-22.sizes <<'EOF'
1	248956422
2	242193529
3	198295559
4	190214555
5	181538259
6	170805979
7	159345973
8	145138636
9	138394717
10	133797422
11	135086622
12	133275309
13	114364328
14	107043718
15	101991189
16	90338345
17	83257441
18	80373285
19	58617616
20	64444167
21	46709983
22	50818468
EOF
fi

echo "=== [2] Take the complement: the bed records passing sites, masked regions = genome - passing sites ==="
FINAL_MASK="mask/smcpp_mask.chr1-22.bed"
sed 's/^chr//' "$STRICTMASK_BED" | \
  awk '$1 ~ /^[0-9]+$/ && $1+0 >= 1 && $1+0 <= 22' | \
  sort -k1,1n -k2,2n | \
  "$BEDTOOLS" complement -i - -g mask/hg38.chr1-22.sizes \
  > "$FINAL_MASK"

echo "--- Masked fraction per chromosome (StrictMask is ~26% genome-wide; expect 15%-40% per chromosome) ---"
awk 'NR==FNR{size[$1]=$2; next}
     {masked[$1]+=$3-$2}
     END{for(c in size) printf "chr%s\t%.1f%%\n", c, 100*masked[c]/size[c]}' \
     mask/hg38.chr1-22.sizes "$FINAL_MASK" | sort -V
FRAC=$(awk 'NR==FNR{size[$1]=$2; next}
            {masked[$1]+=$3-$2}
            END{s=0;m=0; for(c in size){s+=size[c]; m+=masked[c]}; printf "%.3f", m/s}' \
            mask/hg38.chr1-22.sizes "$FINAL_MASK")
echo "Genome-wide (chr1-22) masked fraction: $FRAC"
awk -v f="$FRAC" 'BEGIN{ if (f<0.10 || f>0.50) {print "WARNING: abnormal masked fraction, check the mask processing"; exit 1} }' \
  || { echo "ERROR: mask sanity check failed"; exit 1; }

echo "--- bgzip + tabix index the mask (vcf2smc reads it with pysam TabixFile, a .tbi index is required) ---"
"$BGZIP" "$FINAL_MASK"
"$TABIX" -p bed "$FINAL_MASK.gz"

echo "=== [3] Draw the sample list (group ${GROUP_IDX} of the original design: ${N_SAMPLE} samples, ${N_DIST} distinguished) ==="
"$BCFTOOLS" query -l "$PHASED_VCF_EXAMPLE" > lists/all_samples.txt
echo "Total samples: $(wc -l < lists/all_samples.txt)"

Rscript - "$GROUP_IDX" "$N_SAMPLE" "$N_DIST" "$SEED" <<'EOF'
args  <- commandArgs(trailingOnly = TRUE)
GROUP_IDX <- as.integer(args[1]); N_SAMPLE <- as.integer(args[2])
N_DIST   <- as.integer(args[3]); SEED     <- as.integer(args[4])

samples <- readLines("lists/all_samples.txt", warn = FALSE)
samples <- trimws(samples); samples <- samples[nzchar(samples)]
n <- length(samples)
if (n < N_SAMPLE) stop("Total number of samples (", n, ") is smaller than the per-group draw (", N_SAMPLE, ")")
if (n != 2611) message("NOTE: number of samples is ", n, " (expected 2611; if different, check the VCF)")

## Original design: N_REP groups drawn in sequence from one seeded RNG
## stream. The published analysis used group GROUP_IDX only, so groups
## 1..GROUP_IDX-1 are replayed here (same seed, same draw order) without
## being written out; this reproduces the exact group-GROUP_IDX lists.
set.seed(SEED)
summary_tab <- data.frame()
for (r in seq_len(GROUP_IDX)) {
  s <- sample(samples, N_SAMPLE, replace = FALSE)
  d <- sample(s, N_DIST, replace = FALSE)
  if (r != GROUP_IDX) next   # earlier groups: replay the RNG draws only
  writeLines(s, sprintf("lists/rep_%d.samples", r))
  writeLines(d, sprintf("lists/rep_%d.distinguished", r))
  summary_tab <- rbind(summary_tab,
    data.frame(rep = r, role = rep(c("sample", "distinguished"),
                                   times = c(N_SAMPLE, N_DIST)),
               sample = c(s, d)))
}
write.table(summary_tab, "lists/sampling_summary.tsv",
            sep = "\t", quote = FALSE, row.names = FALSE)
cat("Wrote group", GROUP_IDX, "lists:",
    sprintf("lists/rep_%d.samples and lists/rep_%d.distinguished", GROUP_IDX, GROUP_IDX), "\n")
EOF

echo ""
echo "=== Done ==="
echo "mask file:      $WORKDIR/$FINAL_MASK.gz (+ .tbi index; vcf2smc uses the .gz)"
echo "sample lists:   $WORKDIR/lists/rep_${GROUP_IDX}.samples / .distinguished"
echo "Next steps:     bash smcpp_subset_one.sh <c>  for each chromosome c = 1..22"
echo "                (or launch all conversions at once:  bash run_vcf2smc.sh)"
