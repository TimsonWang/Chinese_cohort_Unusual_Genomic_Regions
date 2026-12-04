#!/usr/bin/env Rscript
## make_synth_check.R — generate synthetic plink2-format .fst.var files that
## cover the real 51 regions, to validate fst_s6_repro.R end-to-end.
## Mechanism baked in: windows overlapping selection-evidence regions get
## elevated Fst; structural / unattributed region windows and background get
## low Fst. A few windows have < 20 SNPs (must be excluded) and some variants
## are NA/NaN (monomorphic, must be dropped).

set.seed(42)
reg <- read.csv("regions_attribution.csv", stringsAsFactors = FALSE)
reg$chrom <- sub("^chr", "", reg$chrom)

WIN <- 1e6
mk_rows_for_window <- function(chrom, win, fst_mean, nsnp) {
  pos <- sort(round(runif(nsnp, win * WIN + 1, (win + 1) * WIN)))
  # per-variant Fst scattered around the window mean (mean preserved approx.)
  fst <- fst_mean + rnorm(nsnp, 0, fst_mean * 0.3 + 1e-4)
  fst <- pmax(fst, 0)
  data.frame(CHROM = chrom, POS = pos, ID = paste0("s_", chrom, "_", pos),
             REF = "A", ALT = "G", OBS_CT = 5000,
             FST = sprintf("%.9f", fst))
}

build <- function(label) {
  rows <- list()
  k <- 0
  # background windows: 90 per chromosome on 1..22
  for (cl in as.character(1:22)) {
    wins <- sample(0:180, 90)
    for (wn in wins) {
      k <- k + 1
      rows[[k]] <- mk_rows_for_window(cl, wn, runif(1, 0, 0.006), 30)
    }
  }
  # region windows
  for (i in seq_len(nrow(reg))) {
    w0 <- floor(reg$start[i] / WIN); w1 <- floor(reg$end[i] / WIN)
    hi <- reg$has_selection[i] == 1          # selection regions: elevated
    for (wn in w0:w1) {
      k <- k + 1
      m <- if (hi) runif(1, 0.002, 0.006) else runif(1, 0, 0.006)
      nsnp <- if (runif(1) < 0.04) 12 else 30  # ~4% of windows have < 20 SNPs
      rows[[k]] <- mk_rows_for_window(reg$chrom[i], wn, m, nsnp)
    }
  }
  d <- do.call(rbind, rows)
  # sprinkle monomorphic NA / NaN
  na_i <- sample(nrow(d), 200); d$FST[na_i] <- "NA"
  nan_i <- sample(nrow(d), 50); d$FST[nan_i] <- "NaN"
  # per-variant noise differs between label sets (labels changed for 19 people)
  if (label == "nsex") d$FST <- sprintf("%.9f", pmax(as.numeric(d$FST) + rnorm(nrow(d), 0, 2e-4), 0))
  d <- d[order(as.numeric(d$CHROM), d$POS), ]
  write.table(d, sprintf("synth_fst_%s.fst.var", label), sep = "\t",
              quote = FALSE, row.names = FALSE)
  nrow(d)
}
cat("ns rows:  ", build("ns"), "\n")
cat("nsex rows:", build("nsex"), "\n")
