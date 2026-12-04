## merge_region.R -- merge the accumulated regions of all Find_region rounds
## into the final region set used by every downstream analysis.
##
## Rule: sort by chromosome + start; merge regions that overlap or are less
## than GAP_BP apart (gap_bp = 500000, i.e. 500 kb) into a single region.
##
## Usage: Rscript merge_region.R <out_dir> [gap_bp]
##   <out_dir>  directory containing accum_regions_r1.txt, r2.txt, r3.txt ...
##              (only the first 3 columns CHROM START END are read; extra
##              columns are tolerated). Writes <out_dir>/region_final.txt.
##   [gap_bp]   merge distance in bp (default 500000 = 500 kb)
library(data.table)

args <- commandArgs(trailingOnly = TRUE)
out_dir <- if (length(args) >= 1) args[1] else "."
gap_bp <- as.integer(if (length(args) >= 2) args[2] else 500000)  # 500 kb default

## glob all accumulated round files (r1, r2, r3, ...) in numeric order
files <- list.files(out_dir, pattern = "^accum_regions_r[0-9]+\\.txt$")
if (length(files) == 0)
  stop("no accum_regions_r*.txt files found in ", normalizePath(out_dir))
files <- files[order(as.integer(sub("^accum_regions_r(\\d+)\\.txt$", "\\1", files)))]
cat("input files:", paste(files, collapse = ", "), "\n")

## keep the first 3 columns only (CHROM START END); column counts may differ
dt <- rbindlist(lapply(file.path(out_dir, files), function(f)
  fread(f, select = 1:3, col.names = c("CHROM", "START", "END"))))
cat("total input regions:", nrow(dt), "\n")

## sweep-line merge (same logic as R/clump2region.R):
## a new interval starts a new group only when its start is >= gap_bp past
## the running maximum END on that chromosome
setorder(dt, CHROM, START)
dt[, cmax := cummax(END), by = CHROM]
dt[, grp  := cumsum(START - shift(cmax, fill = -1L) >= gap_bp), by = CHROM]
merged <- dt[, .(START = min(START), END = max(END), NREGION = .N),
             by = .(CHROM, grp)][, grp := NULL]
setorder(merged, CHROM, START)

fwrite(merged, file.path(out_dir, "region_final.txt"), sep = "\t")
cat("merged region count:", nrow(merged), "\n")
cat("total span:",
    sprintf("%.1f Mb", sum(merged$END - merged$START) / 1e6), "\n")
