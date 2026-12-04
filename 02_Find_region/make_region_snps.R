## make_region_snps.R -- extract the panel variants inside the FINAL (merged)
## unusual regions, by coordinate overlap.
##
## Why coordinate-based: the Find_region iteration writes an exclusion list
## (region_snps.txt) keyed to the 2 kb panel's chr_pos_ref_alt IDs; downstream
## panels (e.g. the merged CNRP+1kGP panel with backfilled rsIDs) use a
## different ID namespace, so the exclusion list must be regenerated from
## coordinates for each consumer panel. Region membership: a variant counts
## when START <= POS <= END (1-based closed intervals, consistent with
## admixture_ns.sh and the Fst window scan).
##
## Usage: Rscript make_region_snps.R <regions.txt> <variants> <out.txt>
##   <regions.txt>  region_final.txt (CHROM START END ...), 1-based closed
##   <variants>     .bim (CHR ID CM POS REF ALT) or .pvar (CHROM POS ID REF ALT)
##                  of the CONSUMER panel; .pvar.zst not supported (decompress
##                  first); lines starting with '#' (pvar header) are skipped
##   <out.txt>      output: one variant ID per line (in file order)
library(data.table)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3)
  stop("usage: Rscript make_region_snps.R <regions.txt> <variants> <out.txt>")
reg_f <- args[1]; var_f <- args[2]; out_f <- args[3]

## ---- regions: strip optional 'chr' prefix, numeric coordinates ----
reg <- fread(reg_f, select = 1:3, col.names = c("CHROM", "START", "END"))
reg[, CHROM := sub("^chr", "", CHROM)]
cat(sprintf("regions: %d (%s)\n", nrow(reg), reg_f))

## ---- variants: auto-detect .bim vs .pvar by header / column count ----
head_lines <- readLines(var_f, n = 100L)   # pvar headers are short (#CHROM line)
n_hdr <- 0L
for (l in head_lines) {                    # count leading '#' header lines
  if (grepl("^#", l)) n_hdr <- n_hdr + 1L else break
}
if (n_hdr == length(head_lines))
  stop("cannot locate data within the first 100 lines of ", var_f)
hdr <- head_lines[n_hdr + 1L]
if (n_hdr > 0L) {                          # pvar: #CHROM POS ID REF ALT
  v <- fread(var_f, header = FALSE, skip = n_hdr, select = c(1, 2, 3),
             showProgress = FALSE)
  setnames(v, c("CHROM", "POS", "ID"))     # file order: CHROM POS ID
} else if (length(strsplit(hdr, "\\s+")[[1]]) >= 6) {   # bim: CHR ID CM POS REF ALT
  v <- fread(var_f, header = FALSE, select = c(1, 2, 4), showProgress = FALSE)
  setnames(v, c("CHROM", "ID", "POS"))     # file order: CHR ID CM POS ...
} else stop("cannot determine variant file type (need .bim or plain .pvar)")
v[, CHROM := sub("^chr", "", CHROM)]
cat(sprintf("variants: %d (%s)\n", nrow(v), var_f))

## ---- coordinate overlap join ----
setkey(v, CHROM, POS)
hits <- v[reg, on = .(CHROM, POS >= START, POS <= END),
          .(ID), nomatch = NULL]
hits <- unique(hits$ID)
cat(sprintf("variants inside regions: %d\n", length(hits)))
if (length(hits) == 0)
  stop("no variants matched -- check chromosome naming and coordinate style")

writeLines(hits, out_f)
cat("written:", out_f, "\n")
