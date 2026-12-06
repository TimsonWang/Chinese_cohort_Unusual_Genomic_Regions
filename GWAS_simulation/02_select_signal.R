#!/usr/bin/env Rscript
# ============================================================
# 02_select_signal.R -- signal-variant selection
# Usage: Rscript 02_select_signal.R <IN_dir>   (IN = $RUN_ROOT/work/input)
# Outputs:
#   signal_in.txt    in-region signal variants (one per region; GCTA snplist: ID + effect)
#   signal_out.txt   matched out-of-region variants (>= FLANK_MB from the nearest
#                    boundary of either region set, MAF-matched)
#   signal_annot.tsv variant annotation (snp group region chrom pos maf)
# Selection rule: MAF 5-50%; in-region, the target MAFs are spread evenly over
#   0.05-0.50 across regions (in file order) and the candidate closest to the
#   target MAF is taken (deterministic, no random numbers); out-of-region, the
#   candidate whose MAF is closest to that of the paired in-region variant is
#   taken (same chromosome preferred); no variant is used twice.
# ============================================================
a <- commandArgs(TRUE)
IN <- a[1]
flank_mb <- as.numeric(Sys.getenv("FLANK_MB", "5"))
effect <- as.numeric(Sys.getenv("EFFECT", "0.3"))

bim <- read.table(file.path(IN, "gwas_ldsc_bed.bim"), header = FALSE,
                  comment.char = "",
                  col.names = c("chr", "id", "cm", "pos", "ref", "alt"))
fr <- read.table(file.path(IN, "freq.afreq"), header = TRUE, comment.char = "")
maf <- setNames(fr$ALT_FREQS, fr$ID)
bim$maf <- maf[bim$id]

read_regions <- function(f) {
  z <- read.delim(f, header = FALSE, col.names = c("chr", "start", "end"))
  z$chr <- sub("^chr", "", as.character(z$chr))
  z
}
regs_own <- read_regions(file.path(IN, "regions_own.tsv"))
regs_liu <- read_regions(file.path(IN, "regions_liu.tsv"))
regs_all <- rbind(cbind(set = "own", regs_own), cbind(set = "liu", regs_liu))

# ---- In-region: one variant per region, MAF targets spread evenly over 0.05-0.50 ----
in_snp <- character(nrow(regs_own))
in_maf <- numeric(nrow(regs_own))
for (i in seq_len(nrow(regs_own))) {
  r <- regs_own[i, ]
  cand <- bim[bim$chr == r$chr & bim$pos >= r$start & bim$pos <= r$end &
              !is.na(bim$maf) & bim$maf >= 0.05 & bim$maf <= 0.50, ]
  if (nrow(cand) == 0) {
    warning(sprintf("Region %d (%s:%d-%d) has no MAF 5-50%% candidate, skipping", i, r$chr, r$start, r$end))
    in_snp[i] <- NA; in_maf[i] <- NA; next
  }
  target <- 0.05 + 0.45 * (i - 0.5) / nrow(regs_own)
  j <- which.min(abs(cand$maf - target))
  in_snp[i] <- cand$id[j]; in_maf[i] <- cand$maf[j]
}
keep <- !is.na(in_snp)
if (!any(keep)) stop("No region has a MAF 5-50% candidate; check the region files / MAF filter")
cat(sprintf("In-region signal variants: %d/%d regions with candidates\n", sum(keep), nrow(regs_own)))

# ---- Out-of-region: >= flank_mb from the nearest boundary of either region set,
#      MAF closest to that of the paired in-region variant ----
used <- in_snp[keep]
outside <- bim[!is.na(bim$maf) & bim$maf >= 0.05 & bim$maf <= 0.50, ]
ok <- rep(TRUE, nrow(outside))
for (i in seq_len(nrow(regs_all))) {          # drop each region plus its flank buffer entirely
  r <- regs_all[i, ]
  hit <- outside$chr == r$chr &
         outside$pos >= r$start - flank_mb * 1e6 &
         outside$pos <= r$end + flank_mb * 1e6
  ok[hit] <- FALSE
}
outside <- outside[ok, ]
cat(sprintf("Out-of-region candidate pool: %d variants\n", nrow(outside)))

out_snp <- character(nrow(regs_own)); out_maf <- numeric(nrow(regs_own))
for (i in which(keep)) {
  cand <- outside[outside$chr == regs_own$chr[i] & !outside$id %in% used, ]
  if (nrow(cand) == 0) cand <- outside[!outside$id %in% used, ]
  if (nrow(cand) == 0) { warning("Out-of-region candidate pool exhausted"); out_snp[i] <- NA; next }
  j <- which.min(abs(cand$maf - in_maf[i]))
  out_snp[i] <- cand$id[j]; out_maf[i] <- cand$maf[j]
  used <- c(used, out_snp[i])
}
keep2 <- keep & !is.na(out_snp)

# ---- Output ----
write.table(data.frame(in_snp[keep2], effect), file.path(IN, "signal_in.txt"),
            sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
write.table(data.frame(out_snp[keep2], effect), file.path(IN, "signal_out.txt"),
            sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
annot <- rbind(
  data.frame(snp = in_snp[keep2], group = "in", region = which(keep2),
             chrom = regs_own$chr[keep2], maf = in_maf[keep2]),
  data.frame(snp = out_snp[keep2], group = "out", region = which(keep2),
             chrom = regs_own$chr[keep2], maf = out_maf[keep2]))
write.table(annot, file.path(IN, "signal_annot.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
cat(sprintf("Output: in=%d, out=%d signal variants (effect %s)\n",
            sum(keep2), sum(keep2), effect))
