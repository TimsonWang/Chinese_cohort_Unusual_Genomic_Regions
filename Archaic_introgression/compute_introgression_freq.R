#!/usr/bin/env Rscript
# ============================================================
# compute_introgression_freq.R
# Population-level introgression frequencies from a single
# ArchaicSeeker 2.0 .seg output
#
# Usage:
#   Rscript compute_introgression_freq.R <sum_file> <seg_file>
#
# Example:
#   Rscript compute_introgression_freq.R CNRP_all.sum CNRP12.seg
# ============================================================

library(data.table)
library(IRanges)

# ---- command-line arguments ----
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) {
  stop("Usage: Rscript compute_introgression_freq.R <sum_file> <seg_file>")
}

sum_file <- args[1]
seg_file <- args[2]

# ---- parameters ----
freq_threshold <- 0.3
min_seg_length <- 15000
archaic_pops <- c("Neanderthal", "Denisova", "Denisova_Neanderthal")

# ---- read data ----
seg    <- fread(seg_file)
sum_dt <- fread(sum_file)

# total number of haplotypes
n_test_ind <- nrow(sum_dt)
n_hap      <- 2 * n_test_ind
cat(sprintf("Test individuals: %d | Total haplotypes: %d\n", n_test_ind, n_hap))
cat(sprintf("Frequency threshold: > %.2f\n", freq_threshold))
cat(sprintf("Min segment length: %d bp\n\n", min_seg_length))

# ---- filter segments ----
seg_archaic <- seg[BestMatchedPop %in% archaic_pops]
cat(sprintf("Archaic segments (all lengths): %d\n", nrow(seg_archaic)))

seg_archaic <- seg_archaic[`End(bp)` - `Start(bp)` >= min_seg_length]
cat(sprintf("After length filter (>= %d bp):  %d\n\n", min_seg_length, nrow(seg_archaic)))

cat("Segment count by ancestry:\n")
print(seg_archaic[, .N, by = BestMatchedPop][order(-N)])

# ---- core function ----
compute_freq_regions <- function(chr_seg, n_hap, threshold) {
  ir <- IRanges(start = pmax(1L, chr_seg[["Start(bp)"]]),
                end   = chr_seg[["End(bp)"]])
  cov <- coverage(ir)
  freq_rle <- cov / n_hap
  hv <- slice(freq_rle, lower = threshold, includeLower = FALSE)
  if (length(hv) == 0) return(NULL)
  data.table(
    Start    = start(hv),
    End      = end(hv),
    Length   = width(hv),
    MaxFreq  = viewMaxs(hv),
    MeanFreq = viewMeans(hv),
    MaxHap   = as.integer(round(viewMaxs(hv) * n_hap))
  )
}

# ---- output file names (derived from the input seg file name) ----
base_name <- sub("\\.seg$", "", basename(seg_file))  # strip the .seg suffix
out_combined <- paste0(base_name, ".highfreq_combined.tsv")
out_nean <- paste0(base_name, ".highfreq_Neanderthal.tsv")
out_deni <- paste0(base_name, ".highfreq_Denisova.tsv")

# ---- 1) combined archaic frequency ----
cat("\n=== Computing combined archaic frequency ===\n")
all_regions <- list()
for (chr in sort(unique(seg_archaic$Contig))) {
  chr_seg  <- seg_archaic[Contig == chr]
  regions  <- compute_freq_regions(chr_seg, n_hap, freq_threshold)
  if (!is.null(regions)) {
    regions[, Contig := chr]
    all_regions[[chr]] <- regions
    cat(sprintf("  Chr %s: %d high-freq regions\n", chr, nrow(regions)))
  }
}

if (length(all_regions) > 0) {
  high_freq_combined <- rbindlist(all_regions, fill = TRUE)
  setcolorder(high_freq_combined,
              c("Contig", "Start", "End", "Length", "MaxFreq", "MeanFreq", "MaxHap"))
  high_freq_combined <- high_freq_combined[order(Contig, Start)]

  cat(sprintf("\nTotal high-frequency regions (combined): %d\n", nrow(high_freq_combined)))
  cat(sprintf("Total high-frequency length: %.2f Mb\n\n",
              sum(high_freq_combined$Length) / 1e6))

  fwrite(high_freq_combined, out_combined, sep = "\t")
  cat("Saved:", out_combined, "\n")
} else {
  high_freq_combined <- data.table()
  cat("No high-frequency regions found (combined).\n")
}

# ---- 2) per-lineage frequencies ----
for (pop in c("Neanderthal", "Denisova")) {
  pop_seg <- seg_archaic[BestMatchedPop == pop]
  if (nrow(pop_seg) == 0) {
    cat(sprintf("\nNo %s segments, skipping.\n", pop))
    next
  }
  cat(sprintf("\n=== Computing %s-only frequency ===\n", pop))
  pop_regions <- list()
  for (chr in sort(unique(pop_seg$Contig))) {
    chr_seg <- pop_seg[Contig == chr]
    regions <- compute_freq_regions(chr_seg, n_hap, freq_threshold)
    if (!is.null(regions)) {
      regions[, Contig := chr]
      pop_regions[[chr]] <- regions
    }
  }
  if (length(pop_regions) > 0) {
    pop_high <- rbindlist(pop_regions, fill = TRUE)
    setcolorder(pop_high,
                c("Contig", "Start", "End", "Length", "MaxFreq", "MeanFreq", "MaxHap"))
    pop_high <- pop_high[order(Contig, Start)]
    out_name <- if (pop == "Neanderthal") out_nean else out_deni
    fwrite(pop_high, out_name, sep = "\t")
    cat(sprintf("  %s: %d regions, %.2f Mb total\n",
                pop, nrow(pop_high), sum(pop_high$Length) / 1e6))
    cat(sprintf("  Saved: %s\n", out_name))
  } else {
    cat(sprintf("  No high-frequency %s regions found.\n", pop))
  }
}

# ---- 3) per-individual archaic ancestry summary ----
cat("\n=== Per-individual archaic ancestry summary ===\n")
archaic_cols <- intersect(
  c("Neanderthal(cM)", "Denisova(cM)", "Denisova_Neanderthal(cM)"),
  names(sum_dt)
)
for (col in archaic_cols) {
  sum_dt[, (col) := as.numeric(gsub("%", "", get(col)))]
}
sum_dt[, TotalArchaic_pct := rowSums(.SD, na.rm = TRUE),
       .SDcols = archaic_cols]
cat(sprintf("Mean archaic ancestry: %.4f%%\n", mean(sum_dt$TotalArchaic_pct)))
cat(sprintf("Range: %.4f%% - %.4f%%\n\n",
            min(sum_dt$TotalArchaic_pct), max(sum_dt$TotalArchaic_pct)))

# ---- 4) summary ----
cat("\n=== Summary ===\n")
cat(sprintf("Total test haplotypes:     %d\n", n_hap))
cat(sprintf("Frequency threshold:       > %.2f (%d haplotypes)\n",
            freq_threshold, ceiling(freq_threshold * n_hap)))
cat(sprintf("Min segment length:        %d bp\n", min_seg_length))
cat(sprintf("High-freq regions (all):   %d (%.2f Mb)\n",
            nrow(high_freq_combined),
            ifelse(nrow(high_freq_combined) > 0,
                   sum(high_freq_combined$Length) / 1e6, 0)))
cat("\nOutput files:\n")
cat("  ", out_combined, "\n")
cat("  ", out_nean, "\n")
cat("  ", out_deni, "\n")
cat("\nColumns: Contig, Start, End, Length(bp), MaxFreq, MeanFreq, MaxHap\n")
