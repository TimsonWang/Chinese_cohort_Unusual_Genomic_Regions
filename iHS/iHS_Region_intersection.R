#!/usr/bin/env Rscript
# ============================================================
# iHS_Region_intersection.R -- intersect iHS top-1% windows with
# the unusual regions
# Usage: edit base_dir, then  Rscript iHS_Region_intersection.R
# Inputs (in base_dir):
#   hg38_region_final.txt           unusual regions, CHROM START END NREGION
#                                   (1-based inclusive)
#   cnrp_iHS_top1pct_windows.tsv    iHS top-1% windows from the WDL pipeline,
#                                   chr winStart winEnd ... (0-based half-open)
# Outputs (in base_dir):
#   region_iHS_overlap.tsv          per region-window overlap with overlap length
#   regions_with_iHS_hit.tsv        deduplicated regions with >= 1 iHS window hit
# ============================================================
suppressPackageStartupMessages(library(data.table))

base_dir <- "/path/to/analysis_dir"
f_region <- file.path(base_dir, "hg38_region_final.txt")
f_ihs    <- file.path(base_dir, "cnrp_iHS_top1pct_windows.tsv")

# ---------- 1. read ----------
reg <- fread(f_region)   # CHROM START END NREGION  (1-based inclusive)
ihs <- fread(f_ihs)      # chr winStart winEnd ...   (0-based half-open)

# ---------- 2. unify coordinates & chr type (plain numeric strings) ----------
A <- data.table(
  chr       = as.character(reg$CHROM),
  a_start   = reg$START - 1L,
  a_end     = reg$END,
  r_start1  = reg$START,
  r_end1    = reg$END,
  NREGION   = reg$NREGION
)

B <- data.table(
  chr     = as.character(ihs$chr),
  b_start = ihs$winStart,
  b_end   = ihs$winEnd,
  nSNP    = ihs$nSNP,
  fracCrit= ihs$fracCrit,
  maxAbs  = ihs$maxAbs
)

# ---------- 3. interval overlap per chromosome ----------
setkey(A, chr)
setkey(B, chr)

ov <- A[B, on = "chr", allow.cartesian = TRUE, nomatch = 0L]
ov <- ov[a_start < b_end & b_start < a_end]        # half-open interval overlap

# ---------- 4. overlap length ----------
ov[, ovlp_bp := pmin(a_end, b_end) - pmax(a_start, b_start)]

# ---------- 5. output ----------
res <- ov[, .(
  region_chr   = chr,
  region_start = r_start1,
  region_end   = r_end1,
  NREGION,
  ihs_chr      = chr,
  ihs_start    = b_start,
  ihs_end      = b_end,
  nSNP,
  fracCrit,
  maxAbs,
  ovlp_bp
)]

setorder(res, -ovlp_bp)
print(res)

fwrite(res, file.path(base_dir, "region_iHS_overlap.tsv"), sep = "\t")

# ---------- 6. number of iHS windows hitting each region ----------
cat("\nNumber of iHS windows hitting each region:\n")
hit_cnt <- res[, .N, by = .(region_chr, region_start, region_end, NREGION)][order(-N)]
print(hit_cnt)

# ---------- 7. deduplicated hit regions ----------
hit_regions <- unique(res[, .(region_chr, region_start, region_end, NREGION)])
fwrite(hit_regions, file.path(base_dir, "regions_with_iHS_hit.tsv"), sep = "\t")
cat("\nRegions with an iHS intersection:", nrow(hit_regions), "\n")
