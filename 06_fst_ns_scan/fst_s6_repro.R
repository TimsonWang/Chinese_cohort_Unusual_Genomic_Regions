#!/usr/bin/env Rscript
## ============================================================================
## fst_s6_repro.R — reproduce the north–south Fst analysis of the manuscript
##
## Covers Methods M7 (North–south Fst scan) and Result R6 / Table S6:
##   * plink2 --fst report-variants per-variant Fst (Hudson, ratio of averages)
##     between ADMIXTURE-defined north/south groups, two label sets:
##       ns   = labels from the full dataset
##       nsex = labels from the region-excluded dataset
##   * 1 Mb non-overlapping windows, windows with < 20 SNPs excluded
##   * a window is assigned to a region if it intersects it by any amount
##   * background = windows overlapping no region
##   * Table S6: per-region window count / mean Fst / max empirical percentile
##   * R6 "mutual-exclusivity" tests: two-sided Wilcoxon rank-sum of region
##     windows vs background windows for the 51-region set and the mutually
##     exclusive attribution groups (pure selection / mixed / pure structural /
##     unattributed) plus the non-exclusive selection-evidence and
##     structurally-driven groups
##   * Figure 6-style genome-wide window Fst scan (ns / nsex), PNG
##
## Usage:
##   Rscript fst_s6_repro.R \
##     --fst-ns   "path/to/fst_ns*.fst.var" \
##     --fst-nsex "path/to/fst_nsex*.fst.var" \
##     --regions  regions_attribution.csv \
##     [--regions-bp regions_exact.bp.bed] \
##     [--pct-ref all|background] \
##     --outdir   out_s6
##
##   --fst-ns / --fst-nsex : glob for the plink2 .fst.var file(s) of each label
##     set (plink2 --fst <groups> --fst report-variants writes one .fst.var per
##     run; pass one file or a quoted glob covering per-chromosome files).
##   --regions : simplified region table (see regions_attribution.csv, built
##     from Table1.xlsx; the attribution column is editable — the paper's
##     partition is 17 pure-selection / 12 mixed / 14 pure-structural / 8
##     unattributed, while the Table1 annotations give 18/14/12/7; correct the
##     3 differing rows from Table S2 if available).
##   --regions-bp : optional BED (chrom start end id, 0-based start) with the
##     exact bp region coordinates used for variant exclusion; overrides the
##     Mb-rounded Table1 coordinates so region IDs match Table S6 exactly.
##   --pct-ref : reference distribution for the empirical percentile of a
##     region's highest window: "all" (all analysed windows, default) or
##     "background" (windows overlapping no region).
##
## Only base R is required.
## ============================================================================

WIN     <- 1e6   # 1 Mb non-overlapping windows (overridable, see positional args)
MIN_SNP <- 20    # windows with fewer SNPs are excluded (M7)

args <- commandArgs(trailingOnly = TRUE)
getarg <- function(flag, default = NULL) {
  i <- match(flag, args)
  if (is.na(i)) return(default)
  if (is.na(args[i + 1])) stop(flag, " requires a value")
  args[i + 1]
}
if (length(args) && !startsWith(args[1], "--")) {
  ## positional mode, drop-in compatible with fst_windows.R as called by
  ## fst_ns.sh step 3:
  ##   Rscript fst_s6_repro.R <fst_ns.fst.var> <fst_nsex.fst.var>
  ##                          <regions_attribution.csv> [regions_exact.bp.bed]
  fst_ns_glob   <- args[1]; fst_nsex_glob <- args[2]; regions_csv <- args[3]
  regions_bed   <- if (length(args) >= 4 && nzchar(args[4])) args[4] else NULL
  outdir        <- if (length(args) >= 5 && nzchar(args[5])) args[5] else "out_s6"
  if (length(args) >= 6 && nzchar(args[6])) WIN <- as.numeric(args[6])
  if (length(args) >= 7 && nzchar(args[7])) MIN_SNP <- as.integer(args[7])
  pct_ref_mode  <- "all"
} else {
  fst_ns_glob   <- getarg("--fst-ns")
  fst_nsex_glob <- getarg("--fst-nsex")
  regions_csv   <- getarg("--regions", "regions_attribution.csv")
  regions_bed   <- getarg("--regions-bp")
  pct_ref_mode  <- getarg("--pct-ref", "all")
  outdir        <- getarg("--outdir", "out_s6")
}
if (is.null(fst_ns_glob) || is.null(fst_nsex_glob)) {
  stop("Usage: Rscript fst_s6_repro.R --fst-ns <glob> --fst-nsex <glob> ",
       "[--regions <csv>] [--regions-bp <bed>] [--pct-ref all|background] --outdir <dir>")
}
if (!pct_ref_mode %in% c("all", "background")) stop("--pct-ref must be 'all' or 'background'")
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

## ---------------------------------------------------------------- helpers ---
read_fst_var <- function(glob) {
  files <- Sys.glob(glob)
  if (!length(files)) stop("No .fst.var files match: ", glob)
  res <- lapply(files, function(f) {
    d <- read.delim(f, header = TRUE, stringsAsFactors = FALSE, comment.char = "",
                    na.strings = c("NA", "nan", "NaN", ".", ""))
    ## plink2 writes the first column as "#CHROM" -> read.delim makes it "X.CHROM"
    if (grepl("CHROM$", names(d)[1])) names(d)[1] <- "CHROM"
    fst_col <- intersect(c("FST", "HUDSON_FST", "WC_FST"), names(d))
    if (!length(fst_col))
      stop("No Fst column in ", f, " (has: ", paste(names(d), collapse = ", "), ")")
    if (!all(c("CHROM", "POS") %in% names(d)))
      stop("CHROM/POS columns missing in ", f)
    data.frame(chrom = sub("^chr", "", as.character(d$CHROM)),
               pos = as.numeric(d$POS),
               fst = suppressWarnings(as.numeric(d[[fst_col[1]]])))
  })
  d <- do.call(rbind, res)
  d <- d[!is.na(d$fst) & !is.nan(d$fst) & !is.na(d$pos), ]  # monomorphic sites -> NA/NaN
  if (!nrow(d)) stop("No usable variants in files matching: ", glob)
  d
}

make_windows <- function(d) {
  d$win <- floor((d$pos - 1) / WIN)
  key <- paste(d$chrom, d$win, sep = "_")
  idx <- split(seq_len(nrow(d)), key)
  do.call(rbind, lapply(idx, function(ii) {
    data.frame(chrom = d$chrom[ii[1]],
               win   = d$win[ii[1]],
               start = d$win[ii[1]] * WIN + 1,
               end   = (d$win[ii[1]] + 1) * WIN,
               nsnp  = length(ii),
               mean_fst = mean(d$fst[ii]))
  }))
}

assign_regions <- function(w, reg) {
  w$region_idx <- NA_integer_
  for (i in seq_len(nrow(reg))) {
    hit <- w$chrom == reg$chrom[i] & w$start <= reg$end[i] & w$end >= reg$start[i]
    hit[is.na(hit)] <- FALSE
    w$region_idx[hit] <- i   # first matching region wins (regions are disjoint)
  }
  w
}

pctile <- function(x, ref) 100 * mean(ref <= x)

## ------------------------------------------------------------------ regions --
reg <- read.csv(regions_csv, stringsAsFactors = FALSE)
need <- c("region_id", "chrom", "start", "end", "has_structural", "has_selection", "attribution")
if (!all(need %in% names(reg)))
  stop("Region table must contain: ", paste(need, collapse = ", "))
reg$chrom <- sub("^chr", "", reg$chrom)
reg <- reg[order(reg$chrom, reg$start), ]
rownames(reg) <- NULL

if (!is.null(regions_bed)) {
  bed <- read.delim(regions_bed, header = FALSE, stringsAsFactors = FALSE)
  bed <- bed[, 1:min(4, ncol(bed))]
  names(bed) <- c("chrom", "bstart", "bend", "bid")[1:ncol(bed)]
  bed$chrom <- sub("^chr", "", as.character(bed$chrom))
  for (i in seq_len(nrow(reg))) {
    ov <- which(bed$chrom == reg$chrom[i] & bed$bstart < reg$end[i] & bed$bend > reg$start[i])
    if (length(ov)) {
      j <- ov[which.min(pmin(abs(bed$bstart[ov] - reg$start[i]), abs(bed$bend[ov] - reg$end[i])))]
      reg$start[i] <- bed$bstart[j]; reg$end[i] <- bed$bend[j]
      if (ncol(bed) == 4 && nzchar(bed$bid[j])) reg$region_id[i] <- bed$bid[j]
    }
  }
  cat("Region coordinates updated from BED.\n")
}
cat(sprintf("Regions: %d (pure_selection=%d, mixed=%d, pure_structural=%d, unattributed=%d)\n",
            nrow(reg), sum(reg$attribution == "pure_selection"),
            sum(reg$attribution == "mixed"), sum(reg$attribution == "pure_structural"),
            sum(reg$attribution == "unattributed")))
cat("NOTE: the paper reports 17/12/14/8 — if these counts differ, edit the",
    "'attribution' column of", regions_csv, "per Table S2 and rerun.\n\n")

## ------------------------------------------------------------- window stats --
run_label <- function(glob, reg) {
  w <- make_windows(read_fst_var(glob))
  n_excl <- sum(w$nsnp < MIN_SNP)
  w <- w[w$nsnp >= MIN_SNP, ]
  w <- assign_regions(w, reg)
  list(w = w, n_excluded = n_excl)
}
lab_ns   <- run_label(fst_ns_glob, reg)
lab_nsex <- run_label(fst_nsex_glob, reg)
w_ns   <- lab_ns$w
w_nsex <- lab_nsex$w
cat(sprintf("Windows (ns): %d analysed (%d excluded for < %d SNPs); in-region %d, background %d\n",
            nrow(w_ns), lab_ns$n_excluded, MIN_SNP,
            sum(!is.na(w_ns$region_idx)), sum(is.na(w_ns$region_idx))))
cat(sprintf("Windows (nsex): %d analysed (%d excluded); in-region %d, background %d\n\n",
            nrow(w_nsex), lab_nsex$n_excluded,
            sum(!is.na(w_nsex$region_idx)), sum(is.na(w_nsex$region_idx))))

## --------------------------------------------------------------- Table S6 ---
region_stats <- function(w, ref) {
  inreg <- w[!is.na(w$region_idx), ]
  do.call(rbind, lapply(seq_len(nrow(reg)), function(i) {
    g <- inreg[inreg$region_idx == i, ]
    if (!nrow(g)) return(data.frame(n_win = 0L, mean_fst = NA_real_, max_pct = NA_real_))
    data.frame(n_win = nrow(g),
               mean_fst = mean(g$mean_fst),
               max_pct = pctile(max(g$mean_fst), ref))
  }))
}
ref_ns <- if (pct_ref_mode == "all") w_ns$mean_fst else w_ns$mean_fst[is.na(w_ns$region_idx)]
ref_nx <- if (pct_ref_mode == "all") w_nsex$mean_fst else w_nsex$mean_fst[is.na(w_nsex$region_idx)]
s_ns <- region_stats(w_ns, ref_ns)
s_nx <- region_stats(w_nsex, ref_nx)

tab_s6 <- data.frame(
  `Region ID`             = reg$region_id,
  `Windows (ns)`          = s_ns$n_win,
  `Mean Fst (ns)`         = sprintf("%.5f", s_ns$mean_fst),
  `Max percentile (ns)`   = sprintf("%.2f", s_ns$max_pct),
  `Windows (nsex)`        = s_nx$n_win,
  `Mean Fst (nsex)`       = sprintf("%.5f", s_nx$mean_fst),
  `Max percentile (nsex)` = sprintf("%.2f", s_nx$max_pct),
  check.names = FALSE, stringsAsFactors = FALSE)
tab_s6 <- tab_s6[order(-s_ns$max_pct), ]
write.csv(tab_s6, file.path(outdir, "TableS6_reproduced.csv"), row.names = FALSE, na = "")
cat("Wrote", file.path(outdir, "TableS6_reproduced.csv"), "\n")

## ------------------------------------------- R6 mutually exclusive grouping ---
groups <- list(
  all_51              = rep(TRUE, nrow(reg)),
  selection_evidence  = reg$has_selection == 1,
  structurally_driven = reg$has_structural == 1,
  pure_selection      = reg$attribution == "pure_selection",
  mixed               = reg$attribution == "mixed",
  pure_structural     = reg$attribution == "pure_structural",
  unattributed        = reg$attribution == "unattributed")

r6_one <- function(w, ref) {
  inreg <- !is.na(w$region_idx)
  bg <- w$mean_fst[!inreg]
  do.call(rbind, lapply(names(groups), function(g) {
    sel <- groups[[g]]
    idx <- which(sel)
    vals <- w$mean_fst[w$region_idx %in% idx]
    if (!length(vals) || !length(bg)) {
      return(data.frame(group = g, n_regions = length(idx), n_windows = length(vals),
                        mean_fst_regions = NA_real_, mean_fst_background = mean(bg),
                        p_value = NA_real_))
    }
    p <- wilcox.test(vals, bg, alternative = "two.sided", exact = FALSE)$p.value
    data.frame(group = g, n_regions = length(idx), n_windows = length(vals),
               mean_fst_regions = mean(vals), mean_fst_background = mean(bg), p_value = p)
  }))
}
r6 <- rbind(data.frame(label_set = "ns", r6_one(w_ns, ref_ns)),
            data.frame(label_set = "nsex", r6_one(w_nsex, ref_nx)))
r6$p_value <- signif(r6$p_value, 3)
write.csv(r6, file.path(outdir, "R6_wilcoxon_tests.csv"), row.names = FALSE, na = "")
cat("Wrote", file.path(outdir, "R6_wilcoxon_tests.csv"), "\n\n")
print(r6)

## ------------------------------------------------------------------ Figure 6 -
## Plotting code below is the original ggplot block from fst_windows.R,
## UNCHANGED. The only addition is the adapter just above it that maps this
## script's internal columns (chrom, mean_fst, nsnp, region_idx) to the
## column names the original code expects (CHROM, FST, NSNP, in_region).
mk_plot_df <- function(w) {
  p <- data.frame(CHROM = w$chrom, win = w$win, FST = w$mean_fst,
                  NSNP = w$nsnp, start = w$start, end = w$end,
                  in_region = !is.na(w$region_idx))
  p
}
w1 <- mk_plot_df(w_ns); w2 <- mk_plot_df(w_nsex)
win <- WIN

## per-window intermediates, same file names as the original fst_windows.R
write.csv(transform(w1, percentile = round(100 * rank(w1$FST) / nrow(w1), 2)),
          file.path(outdir, "fst_ns_windows.csv"), row.names = FALSE)
write.csv(transform(w2, percentile = round(100 * rank(w2$FST) / nrow(w2), 2)),
          file.path(outdir, "fst_nsex_windows.csv"), row.names = FALSE)
tw <- rbind(cbind(contrast = "ns",   w1[w1$in_region, ]),
            cbind(contrast = "nsex", w2[w2$in_region, ]))
tw <- tw[order(-tw$FST), ]
write.csv(head(tw, 20), file.path(outdir, "top_region_windows.csv"), row.names = FALSE)
cat("Wrote", file.path(outdir, "fst_ns_windows.csv"), ",",
    file.path(outdir, "fst_nsex_windows.csv"), ",",
    file.path(outdir, "top_region_windows.csv"), "\n")

library(ggplot2)
for (nm in c("ns", "nsex")) {
  w <- switch(nm, ns = w1, nsex = w2)
  w$chr_o <- suppressWarnings(as.numeric(w$CHROM)); w$chr_o[is.na(w$chr_o)] <- 100
  w <- w[order(w$chr_o, w$CHROM, w$win), ]
  chrs <- unique(w$CHROM)
  maxend <- sapply(chrs, function(c) max(w$end[w$CHROM == c]))
  off <- cumsum(c(0, head(maxend, -1))); names(off) <- chrs
  w$x <- w$end + off[as.character(w$CHROM)]
  ax <- sapply(chrs, function(c) max(w$x[w$CHROM == c]) - win %/% 2)
  p <- ggplot(w, aes(x, FST, colour = in_region)) +
    geom_point(size = 1, alpha = 0.7) +
    scale_colour_manual(values = c("grey55", "#FF9400"), name = NULL,
                        labels = c("background", "target regions")) +
    scale_x_continuous(breaks = ax, labels = chrs) +
    labs(x = "Chromosome", y = "Mean window Fst (1 Mb)",
         title = switch(nm, ns = "Cohort North vs South (full labels)",
                        nsex = "Cohort North vs South (exreg labels)")) +
    theme_classic(base_family = "Liberation Sans") + theme(legend.position = "top")
  ggsave(paste0(outdir, "/fig_fst_scan_", nm, ".png"), p, width = 10, height = 4, dpi = 300)
}
cat("\nDone ->", file.path(outdir, "TableS6_reproduced.csv"), ",",
    file.path(outdir, "R6_wilcoxon_tests.csv"), ",",
    file.path(outdir, "fig_fst_scan_{ns,nsex}.png"), "\n")
