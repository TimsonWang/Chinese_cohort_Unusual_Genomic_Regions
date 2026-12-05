# 01_summarize_replication.R
#
# Classify each GRCh38 region as reproduced in CHM13 / CN1, based on the
# lift-over result tables (CHM13 and CN1 regions lifted back to GRCh38
# coordinates).
#
# Classification (per assembly):
#   overlap : at least one lifted block on the same chromosome has a
#             base-pair overlap with the GRCh38 region
#   Shifted : no overlap, but the nearest lifted block is within SHIFT_MB megabases
#   No      : no lifted block within SHIFT_MB
#
# Usage:
#   Rscript scripts/01_summarize_replication.R \
#     --regions data/hg38_regions.tsv \
#     --chm13   data/chm13_to_hg38.tsv \
#     --cn1     data/cn1_to_hg38.tsv \
#     --out     results/replication_summary.tsv
#
# Input formats (both liftover TSVs are headerless):
#   chr (1-based)  start (1-based)  end  region_id  n_regions

suppressMessages(library(optparse))

option_list <- list(
  make_option("--regions", default = "data/hg38_regions.tsv", help = "GRCh38 region table with header: chr start end"),
  make_option("--chm13",   default = "data/chm13_to_hg38.tsv", help = "CHM13 -> GRCh38 lifted blocks (headerless)"),
  make_option("--cn1",     default = "data/cn1_to_hg38.tsv",   help = "CN1 -> GRCh38 lifted blocks (headerless)"),
  make_option("--out",     default = "results/replication_summary.tsv", help = "output TSV path"),
  make_option("--shift-mb", default = 1, dest = "shift_mb", help = "max distance in Mb for the 'Shifted' class")
)
opt <- parse_args(OptionParser(option_list = option_list))

SHIFT_BP <- as.numeric(opt$shift_mb) * 1e6

# ---- read inputs ----
regions <- read.delim(opt$regions, stringsAsFactors = FALSE, check.names = FALSE)
stopifnot(all(c("chr", "start", "end") %in% names(regions)))
# normalize chromosome names on both sides to the "chr<n>" form
regions$chr <- paste0("chr", sub("^chr", "", regions$chr))

read_blocks <- function(path) {
  x <- read.delim(path, header = FALSE, stringsAsFactors = FALSE)
  # columns: chr start(end) region_id n_regions; keep the first three
  data.frame(chr = paste0("chr", x[[1]]),
             start = as.numeric(x[[2]]),
             end = as.numeric(x[[3]]),
             stringsAsFactors = FALSE)
}
blocks_chm13 <- read_blocks(opt$chm13)
blocks_cn1   <- read_blocks(opt$cn1)

# ---- classification ----
classify <- function(regions, blocks) {
  vapply(seq_len(nrow(regions)), function(i) {
    b <- blocks[blocks$chr == regions$chr[i], ]
    if (nrow(b) == 0) return("No")
    ov  <- b$start <= regions$end[i] & b$end >= regions$start[i]
    if (any(ov)) return("overlap")
    dist <- ifelse(b$end < regions$start[i], regions$start[i] - b$end,
            ifelse(b$start > regions$end[i], b$start - regions$end[i], 0))
    if (min(dist) <= SHIFT_BP) "Shifted" else "No"
  }, character(1))
}

regions$Replicate_in_chm13 <- classify(regions, blocks_chm13)
regions$Replicate_in_cn1   <- classify(regions, blocks_cn1)

# ---- write output ----
out <- regions[, c("chr", "start", "end", "Replicate_in_chm13", "Replicate_in_cn1")]
dir.create(dirname(opt$out), showWarnings = FALSE, recursive = TRUE)
write.table(out, opt$out, sep = "\t", quote = FALSE, row.names = FALSE)

cat(sprintf("regions: %d | overlap: chm13 %d, cn1 %d | Shifted: chm13 %d, cn1 %d | No: chm13 %d, cn1 %d\n",
            nrow(out),
            sum(out$Replicate_in_chm13 == "overlap"), sum(out$Replicate_in_cn1 == "overlap"),
            sum(out$Replicate_in_chm13 == "Shifted"), sum(out$Replicate_in_cn1 == "Shifted"),
            sum(out$Replicate_in_chm13 == "No"),      sum(out$Replicate_in_cn1 == "No")))
cat("wrote", opt$out, "\n")
