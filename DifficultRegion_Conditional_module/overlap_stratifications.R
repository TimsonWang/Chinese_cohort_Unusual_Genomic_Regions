###############################################################################
# overlap_stratifications.R
#
# Quantify how much of each candidate "difficult" region is covered by GIAB
# stratification BED files (segmental duplications, low complexity, etc.).
#
# Inputs
#   --region-file : region table from the Find_region step, i.e.
#                   region_final.txt with header "CHROM START END NREGION"
#                   (1-based inclusive coordinates)
#   --strat-dir   : directory of GIAB stratification BED/BED.gz files
#
# Outputs (written to --out-dir)
#   [1] region_overlap_stratifications_long.csv    one row per region x stratification
#   [2] region_overlap_stratifications_wide.csv    one row per region, one column per stratification
#   [3] region_top_difficulty_cause.csv            dominant stratification per region
#   [4] overlap_intervals_exact.bed                merged exact-overlap intervals (chr-prefixed)
#   [5] overlap_difficult_full.nochr.bed           merged full difficult intervals,
#                                                  chromosome names WITHOUT the "chr" prefix,
#                                                  matching the coordinate format of the
#                                                  upstream Find_region results and usable
#                                                  directly as a plink2 --exclude-range file
#
# Implementation note: all sorting/deduplication is done in base R
# (base::order / base::duplicated) instead of data.table's C-level ordering,
# so the script never calls forder. Output files are identical to the original
# internal version of this script.
#
# Usage:
#   Rscript scripts/overlap_stratifications.R \
#     --region-file <path/to/region_final.txt> \
#     --strat-dir   <path/to/giab_stratifications> \
#     --out-dir     <output_dir>
###############################################################################

suppressPackageStartupMessages(library(data.table))
suppressMessages(library(optparse))

option_list <- list(
  make_option("--region-file", default = "region_final.txt",
              help = "region table, header: CHROM START END NREGION (1-based inclusive)"),
  make_option("--strat-dir", default = "giab_stratifications",
              help = "directory with GIAB stratification BED / BED.gz files"),
  make_option("--out-dir", default = ".",
              help = "output directory [default: current directory]")
)
opt <- parse_args(OptionParser(option_list = option_list))

# note: optparse keeps hyphenated flags as-is ("out-dir"), so use [[ ]] access
REGION_FILE <- opt[["region-file"]]
STRAT_DIR   <- opt[["strat-dir"]]
OUT_DIR     <- opt[["out-dir"]]
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

# ============================================================
# Utility 1: base-R deduplication (does not call unique.data.table)
# ============================================================
dedup_baseR <- function(df, keys) {
  df <- as.data.frame(df, stringsAsFactors = FALSE)
  df[!duplicated(df[, keys, drop = FALSE]), , drop = FALSE]
}

# ============================================================
# Utility 2: base-R interval merging (no data.table ordering)
# Input data.frame with columns CHROM, START, END
# ============================================================
merge_intervals_baseR <- function(df) {
  if (nrow(df) == 0) {
    return(data.frame(CHROM = character(0), START = integer(0),
                      END = integer(0), stringsAsFactors = FALSE))
  }
  df <- as.data.frame(df, stringsAsFactors = FALSE)

  by_chr <- split(df, df$CHROM)

  merge_one <- function(sub) {
    o  <- base::order(sub$START)
    s  <- sub$START[o]
    e  <- sub$END[o]
    ms <- s
    me <- e
    if (length(s) > 1) {
      for (i in 2:length(s)) {
        if (s[i] <= me[i - 1]) {
          ms[i] <- ms[i - 1]
          me[i] <- max(me[i - 1], e[i])
        }
      }
    }
    keep <- c(TRUE, s[-1] > me[-length(me)])
    data.frame(START = ms[keep], END = me[keep], stringsAsFactors = FALSE)
  }

  res_list <- lapply(names(by_chr), function(ch) {
    m <- merge_one(by_chr[[ch]])
    m$CHROM <- ch
    m
  })
  out <- do.call(rbind, res_list)
  out[, c("CHROM", "START", "END")]
}

# ============================================================
# 1. read and clean regions
# ============================================================
regions <- fread(REGION_FILE)
setnames(regions, c("CHROM", "START", "END", "NREGION"), skip_absent = TRUE)

regions <- as.data.frame(regions, stringsAsFactors = FALSE)
regions$CHROM <- as.character(sub("^chr", "", regions$CHROM))
regions$START <- as.integer(regions$START)
regions$END   <- as.integer(regions$END)

regions <- regions[!is.na(regions$CHROM) & !is.na(regions$START) &
                   !is.na(regions$END) & regions$END > regions$START, ]
regions$region_len <- regions$END - regions$START
regions$region_id  <- seq_len(nrow(regions))

region_info <- regions
regions_min <- regions[, c("CHROM", "START", "END", "region_id")]

cat(sprintf("Regions: %d\n", nrow(regions_min)))

# ============================================================
# 2. collect stratification BED files
# ============================================================
strat_files <- list.files(STRAT_DIR, pattern = "\\.bed(\\.gz)?$", full.names = TRUE)
cat(sprintf("Stratification files: %d\n", length(strat_files)))
if (length(strat_files) == 0) stop("no BED files found, check --strat-dir")

results   <- list()
exact_ovs <- list()
full_difs <- list()

# ============================================================
# 3. per-file overlap calculation
# ============================================================
for (f in strat_files) {
  label <- basename(f)
  label <- sub("^GRCh38_", "", label)
  label <- sub("\\.bed(\\.gz)?$", "", label)

  # ---- read BED ----
  dt <- tryCatch({
    if (grepl("\\.gz$", f)) fread(cmd = paste("zcat", shQuote(f)), header = FALSE)
    else                    fread(f, header = FALSE)
  }, error = function(e) { cat("  [read failed]", label, conditionMessage(e), "\n"); NULL })
  if (is.null(dt) || nrow(dt) == 0 || ncol(dt) < 3) next

  dt <- as.data.frame(dt, stringsAsFactors = FALSE)

  # ---- auto-detect header ----
  if (is.na(suppressWarnings(as.numeric(dt[1, 2])))) dt <- dt[-1, , drop = FALSE]
  dt <- dt[, 1:3, drop = FALSE]
  names(dt) <- c("CHROM", "START", "END")

  dt$CHROM <- as.character(sub("^chr", "", dt$CHROM))
  dt$START <- as.integer(dt$START)
  dt$END   <- as.integer(dt$END)
  dt <- dt[!is.na(dt$CHROM) & !is.na(dt$START) &
           !is.na(dt$END) & dt$END > dt$START, , drop = FALSE]
  if (nrow(dt) == 0) next

  # ---- merge + half-open interval filter (base R, no forder) ----
  ov <- base::merge(
    regions_min[, c("CHROM", "START", "END", "region_id")],
    dt[, c("CHROM", "START", "END")],
    by = "CHROM", all = FALSE
  )
  names(ov) <- c("CHROM", "reg_start", "reg_end", "region_id",
                 "st_start", "st_end")
  ov <- ov[ov$reg_start < ov$st_end & ov$st_start < ov$reg_end, , drop = FALSE]

  if (nrow(ov) == 0) {
    results[[label]] <- data.frame(
      strat_type       = label,
      region_id        = regions_min$region_id,
      overlap_bp       = 0L,
      overlap_fraction = 0,
      stringsAsFactors = FALSE
    )
    cat(sprintf("  %-55s %5d intervals  ->   0 regions with overlap\n",
                label, nrow(dt)))
    next
  }

  # ---- exact overlap intervals ----
  ov$ov_start   <- pmax(ov$reg_start, ov$st_start)
  ov$ov_end     <- pmin(ov$reg_end,   ov$st_end)
  ov$overlap_bp <- ov$ov_end - ov$ov_start

  exact_ovs[[label]] <- data.frame(
    CHROM = ov$CHROM, ov_start = ov$ov_start, ov_end = ov$ov_end,
    rid = ov$region_id, label = label, overlap_bp = ov$overlap_bp,
    stringsAsFactors = FALSE
  )

  # ---- full difficult intervals ----
  full_difs[[label]] <- data.frame(
    CHROM = ov$CHROM, diff_start = ov$st_start, diff_end = ov$st_end,
    rid = ov$region_id, label = label,
    stringsAsFactors = FALSE
  )

  # ---- per-region summary (base R aggregate) ----
  agg <- aggregate(ov$overlap_bp, by = list(region_id = ov$region_id), FUN = sum)
  names(agg) <- c("region_id", "overlap_bp")

  all_rids     <- regions_min$region_id
  missing_rids <- setdiff(all_rids, agg$region_id)
  if (length(missing_rids) > 0) {
    agg <- rbind(agg,
                 data.frame(region_id = missing_rids, overlap_bp = 0L,
                            stringsAsFactors = FALSE))
  }

  agg <- merge(agg, region_info[, c("region_id", "region_len")],
               by = "region_id", all.x = TRUE)
  agg$overlap_fraction <- round(agg$overlap_bp / agg$region_len, 4)
  agg$strat_type <- label

  per_region <- agg[, c("strat_type", "region_id",
                        "overlap_bp", "overlap_fraction")]

  results[[label]] <- per_region
  cat(sprintf("  %-55s %5d intervals  -> %3d regions with overlap\n",
              label, nrow(dt), sum(per_region$overlap_bp > 0)))
}

# ---- combine all results ----
all_results <- do.call(rbind, results)
rownames(all_results) <- NULL

# ============================================================
# 4. output 1: long table
# ============================================================
out_long <- file.path(OUT_DIR, "region_overlap_stratifications_long.csv")
write.csv(all_results, out_long, row.names = FALSE, quote = FALSE)
cat("\n[1] long table written:", out_long, "\n")

# ============================================================
# 5. output 2: wide table (base R reshape)
# ============================================================
wide_frac <- reshape(all_results,
                     idvar = "region_id",
                     timevar = "strat_type",
                     direction = "wide")
names(wide_frac) <- sub("^overlap_fraction\\.", "", names(wide_frac))
for (cn in setdiff(names(wide_frac), "region_id")) {
  wide_frac[[cn]][is.na(wide_frac[[cn]])] <- 0
}
wide_frac <- merge(region_info[, c("region_id", "CHROM", "START", "END",
                                   "region_len", "NREGION")],
                   wide_frac, by = "region_id", all.x = TRUE)
wide_frac <- wide_frac[base::order(wide_frac$region_id), , drop = FALSE]
out_wide <- file.path(OUT_DIR, "region_overlap_stratifications_wide.csv")
write.csv(wide_frac, out_wide, row.names = FALSE, quote = FALSE)
cat("[2] wide table written:", out_wide, "\n")

# ============================================================
# 6. output 3: dominant difficulty cause per region (base R)
# ============================================================
tc <- all_results[all_results$overlap_fraction > 0, , drop = FALSE]
tc <- tc[base::order(tc$region_id, -tc$overlap_fraction), , drop = FALSE]
tc <- tc[!duplicated(tc$region_id), , drop = FALSE]

top_cause <- data.frame(
  region_id            = tc$region_id,
  top_strat_type       = tc$strat_type,
  top_overlap_fraction = tc$overlap_fraction,
  stringsAsFactors = FALSE
)

top_cause <- merge(
  region_info[, c("region_id", "CHROM", "START", "END", "region_len", "NREGION")],
  top_cause, by = "region_id", all.x = TRUE
)
top_cause$top_strat_type[is.na(top_cause$top_strat_type)] <- "none"
top_cause$top_overlap_fraction[is.na(top_cause$top_overlap_fraction)] <- 0
top_cause <- top_cause[base::order(top_cause$region_id), , drop = FALSE]

out_top <- file.path(OUT_DIR, "region_top_difficulty_cause.csv")
write.csv(top_cause, out_top, row.names = FALSE, quote = FALSE)
cat("[3] top cause written:", out_top, "\n")

# ============================================================
# 7. output 4: exact overlap interval BED (base R, chr-prefixed)
# ============================================================
exact_all <- do.call(rbind, exact_ovs)
if (!is.null(exact_all) && nrow(exact_all) > 0) {
  rownames(exact_all) <- NULL
  names(exact_all) <- c("CHROM", "START", "END",
                        "region_id", "strat_type", "overlap_bp")
  exact_all <- exact_all[exact_all$END > exact_all$START, , drop = FALSE]
  exact_all <- exact_all[, c("CHROM", "START", "END")]

  exact_all <- dedup_baseR(exact_all, c("CHROM", "START", "END"))
  exact_merged <- merge_intervals_baseR(exact_all)
  exact_merged$CHROM <- paste0("chr", exact_merged$CHROM)

  out_exact <- file.path(OUT_DIR, "overlap_intervals_exact.bed")
  write.table(exact_merged, out_exact, sep = "\t",
              quote = FALSE, row.names = FALSE, col.names = FALSE)
  cat(sprintf("[4] exact overlap intervals: %d (merged), %s\n",
              nrow(exact_merged), out_exact))
}

# ============================================================
# 8. output 5: full difficult interval BED
#    chromosome names WITHOUT the "chr" prefix (overlap_difficult_full.nochr.bed)
#    -> consistent with upstream Find_region outputs and directly usable as a
#       plink2 --exclude-range file (see plink2_conditioned_regions.sh)
# ============================================================
full_all <- do.call(rbind, full_difs)
if (!is.null(full_all) && nrow(full_all) > 0) {
  rownames(full_all) <- NULL
  names(full_all) <- c("CHROM", "START", "END",
                       "region_id", "strat_type")
  full_all <- full_all[full_all$END > full_all$START, , drop = FALSE]
  full_all <- full_all[, c("CHROM", "START", "END")]

  full_all <- dedup_baseR(full_all, c("CHROM", "START", "END"))
  full_merged <- merge_intervals_baseR(full_all)
  # keep chromosome names as-is (no "chr" prefix)

  out_full <- file.path(OUT_DIR, "overlap_difficult_full.nochr.bed")
  write.table(full_merged, out_full, sep = "\t",
              quote = FALSE, row.names = FALSE, col.names = FALSE)
  cat(sprintf("[5] full difficult intervals: %d (merged and deduplicated), %s\n",
              nrow(full_merged), out_full))
}

# ============================================================
# 9. summary
# ============================================================
cat("\n=== dominant difficulty cause per region ===\n")
print(top_cause)
cat("\n=== difficulty cause distribution ===\n")
print(table(top_cause$top_strat_type[top_cause$top_overlap_fraction > 0]))
cat("\ndone.\n")
