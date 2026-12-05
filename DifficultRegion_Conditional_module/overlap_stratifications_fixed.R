.libPaths(c('/home/stereonote/library/', .libPaths()))
###############################################################################
# overlap_stratifications_by_category_fixed3.R
#
# 彻底绕开 data.table 的 C 层排序（forder）：
#   - 不用 foverlaps / setkey / setorder
#   - 不用 unique.data.table（它内部调 forderv）
#   - 所有排序改用 base::order
#   - 所有去重改用 base::duplicated
#   - 合并区间用 split + lapply + base::order
#
# 输出与原脚本一致（5 个文件）。
###############################################################################

suppressPackageStartupMessages(library(data.table))

# ============================================================
# 配置
# ============================================================
REGION_FILE <- "/data/work/Genomic_Region/CNRP/hg38/New_Region/region_final.txt"
STRAT_DIR   <- "/data/work/Genomic_Region/CNRP/hg38/09_iter/Difficult_Overlap/giab_stratifications"
OUT_DIR     <- "/data/work/Genomic_Region/CNRP/hg38/09_iter/Difficult_Overlap"
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

# ============================================================
# 工具函数 1：base R 去重（不走 unique.data.table）
# ============================================================
dedup_baseR <- function(df, keys) {
  df <- as.data.frame(df, stringsAsFactors = FALSE)
  df[!duplicated(df[, keys, drop = FALSE]), , drop = FALSE]
}

# ============================================================
# 工具函数 2：base R 合并区间（不走任何 data.table 排序）
# 输入 data.frame 含 CHROM, START, END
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
# 1. 读 region 并清洗
# ============================================================
regions <- fread(REGION_FILE)
setnames(regions, c("CHROM", "START", "END", "NREGION"), skip_absent = TRUE)

# 全部转成普通 data.frame 操作，避免任何 data.table 排序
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

cat(sprintf("Region 数量: %d\n", nrow(regions_min)))

# ============================================================
# 2. 收集 stratification BED
# ============================================================
strat_files <- list.files(STRAT_DIR, pattern = "\\.bed(\\.gz)?$", full.names = TRUE)
cat(sprintf("Stratification 文件数量: %d\n", length(strat_files)))
if (length(strat_files) == 0) stop("未找到 BED 文件, 请检查 STRAT_DIR")

results   <- list()
exact_ovs <- list()
full_difs <- list()

# ============================================================
# 3. 逐文件计算 overlap
# ============================================================
for (f in strat_files) {
  label <- basename(f)
  label <- sub("^GRCh38_", "", label)
  label <- sub("\\.bed(\\.gz)?$", "", label)

  # ---- 读 BED ----
  dt <- tryCatch({
    if (grepl("\\.gz$", f)) fread(cmd = paste("zcat", shQuote(f)), header = FALSE)
    else                    fread(f, header = FALSE)
  }, error = function(e) { cat("  [读取失败]", label, conditionMessage(e), "\n"); NULL })
  if (is.null(dt) || nrow(dt) == 0 || ncol(dt) < 3) next

  dt <- as.data.frame(dt, stringsAsFactors = FALSE)

  # ---- 自动判断表头 ----
  if (is.na(suppressWarnings(as.numeric(dt[1, 2])))) dt <- dt[-1, , drop = FALSE]
  dt <- dt[, 1:3, drop = FALSE]
  names(dt) <- c("CHROM", "START", "END")

  dt$CHROM <- as.character(sub("^chr", "", dt$CHROM))
  dt$START <- as.integer(dt$START)
  dt$END   <- as.integer(dt$END)
  dt <- dt[!is.na(dt$CHROM) & !is.na(dt$START) &
           !is.na(dt$END) & dt$END > dt$START, , drop = FALSE]
  if (nrow(dt) == 0) next

  # ---- merge + 半开区间过滤（base R merge，不走 forder）----
  # 用 base::merge，比 data.table merge 更保险
  ov <- base::merge(
    regions_min[, c("CHROM", "START", "END", "region_id")],
    dt[, c("CHROM", "START", "END")],
    by = "CHROM", all = FALSE
  )
  # 重命名避免冲突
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

  # ---- 精确 overlap 区间 ----
  ov$ov_start   <- pmax(ov$reg_start, ov$st_start)
  ov$ov_end     <- pmin(ov$reg_end,   ov$st_end)
  ov$overlap_bp <- ov$ov_end - ov$ov_start

  exact_ovs[[label]] <- data.frame(
    CHROM = ov$CHROM, ov_start = ov$ov_start, ov_end = ov$ov_end,
    rid = ov$region_id, label = label, overlap_bp = ov$overlap_bp,
    stringsAsFactors = FALSE
  )

  # ---- 完整 difficult 区间 ----
  full_difs[[label]] <- data.frame(
    CHROM = ov$CHROM, diff_start = ov$st_start, diff_end = ov$st_end,
    rid = ov$region_id, label = label,
    stringsAsFactors = FALSE
  )

  # ---- 按 region 汇总（base R aggregate，不走 data.table）----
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

# ---- 合并所有结果（base R rbind）----
all_results <- do.call(rbind, results)
rownames(all_results) <- NULL

# ============================================================
# 4. 输出 1: 长表
# ============================================================
out_long <- file.path(OUT_DIR, "region_overlap_stratifications_long.csv")
write.csv(all_results, out_long, row.names = FALSE, quote = FALSE)
cat("\n[1] 长表已写:", out_long, "\n")

# ============================================================
# 5. 输出 2: 宽表（base R reshape）
# ============================================================
wide_frac <- reshape(all_results,
                     idvar = "region_id",
                     timevar = "strat_type",
                     direction = "wide")
# 清理列名
names(wide_frac) <- sub("^overlap_fraction\\.", "", names(wide_frac))
# 把 NA 填 0
for (cn in setdiff(names(wide_frac), "region_id")) {
  wide_frac[[cn]][is.na(wide_frac[[cn]])] <- 0
}
wide_frac <- merge(region_info[, c("region_id", "CHROM", "START", "END",
                                   "region_len", "NREGION")],
                   wide_frac, by = "region_id", all.x = TRUE)
wide_frac <- wide_frac[base::order(wide_frac$region_id), , drop = FALSE]
out_wide <- file.path(OUT_DIR, "region_overlap_stratifications_wide.csv")
write.csv(wide_frac, out_wide, row.names = FALSE, quote = FALSE)
cat("[2] 宽表已写:", out_wide, "\n")

# ============================================================
# 6. 输出 3: 主要困难原因（base R）
# ============================================================
tc <- all_results[all_results$overlap_fraction > 0, , drop = FALSE]
tc <- tc[base::order(tc$region_id, -tc$overlap_fraction), , drop = FALSE]
tc <- tc[!duplicated(tc$region_id), , drop = FALSE]

top_cause <- data.frame(
  region_id          = tc$region_id,
  top_strat_type     = tc$strat_type,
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
cat("[3] top cause 已写:", out_top, "\n")

# ============================================================
# 7. 输出 4: 精确 overlap 区间 BED（全 base R）
# ============================================================
exact_all <- do.call(rbind, exact_ovs)
rownames(exact_all) <- NULL
if (!is.null(exact_all) && nrow(exact_all) > 0) {
  names(exact_all) <- c("CHROM", "START", "END",
                        "region_id", "strat_type", "overlap_bp")
  exact_all <- exact_all[exact_all$END > exact_all$START, , drop = FALSE]
  exact_all <- exact_all[, c("CHROM", "START", "END")]

  # ---- base R 去重（不用 unique.data.table）----
  exact_all <- dedup_baseR(exact_all, c("CHROM", "START", "END"))

  # ---- base R 合并 ----
  exact_merged <- merge_intervals_baseR(exact_all)
  exact_merged$CHROM <- paste0("chr", exact_merged$CHROM)

  out_exact <- file.path(OUT_DIR, "overlap_intervals_exact.bed")
  write.table(exact_merged, out_exact, sep = "\t",
              quote = FALSE, row.names = FALSE, col.names = FALSE)
  cat(sprintf("[4] 精确 overlap 区间: %d 个 (合并后), %s\n",
              nrow(exact_merged), out_exact))
}

# ============================================================
# 8. 输出 5: 完整 difficult 区间 BED（全 base R）
# ============================================================
full_all <- do.call(rbind, full_difs)
rownames(full_all) <- NULL
if (!is.null(full_all) && nrow(full_all) > 0) {
  names(full_all) <- c("CHROM", "START", "END",
                       "region_id", "strat_type")
  full_all <- full_all[full_all$END > full_all$START, , drop = FALSE]
  full_all <- full_all[, c("CHROM", "START", "END")]

  # ---- base R 去重 ----
  full_all <- dedup_baseR(full_all, c("CHROM", "START", "END"))

  # ---- base R 合并 ----
  full_merged <- merge_intervals_baseR(full_all)
  full_merged$CHROM <- paste0("chr", full_merged$CHROM)

  out_full <- file.path(OUT_DIR, "overlap_difficult_full.bed")
  write.table(full_merged, out_full, sep = "\t",
              quote = FALSE, row.names = FALSE, col.names = FALSE)
  cat(sprintf("[5] 完整 difficult 区间: %d 个 (合并去重后), %s\n",
              nrow(full_merged), out_full))
}

# ============================================================
# 9. 摘要
# ============================================================
cat("\n=== 每个 region 的主要困难原因 ===\n")
print(top_cause)
cat("\n=== 困难原因分布 ===\n")
print(table(top_cause$top_strat_type[top_cause$top_overlap_fraction > 0]))
cat("\n完成。\n")