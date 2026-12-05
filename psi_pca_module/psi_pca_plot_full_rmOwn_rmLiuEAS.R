.libPaths(c('/home/stereonote/library/', .libPaths()))
library(ggplot2)

## ---------------- 配置 ----------------
EIGEN_ROUND1 <- "/data/work/Genomic_Region/CNRP/hg38/New_Region/round1/pca.eigenvec"
EIGEN_ROUND4 <- "/data/work/Genomic_Region/CNRP/hg38/New_Region/round4/pca.eigenvec"
EIGEN_LIU    <- "/data/work/Genomic_Region/CNRP/hg38/1kGP_EAS/ADMIXTURE_NS/pca_liuEAS.eigenvec"
NS_FILE      <- "NS_labels_two_runs.csv"
OUTDIR       <- "."
NPCA         <- 8
dir.create(OUTDIR, showWarnings = FALSE)

## ---------------- Psi = 1 - WSS/TSS ----------------
compute_psi <- function(X, labels) {
  X <- as.matrix(X)
  tss <- sum(scale(X, center = colMeans(X), scale = FALSE)^2)
  wss <- 0
  for (g in unique(labels)) {
    sub <- X[labels == g, , drop = FALSE]
    if (nrow(sub) > 1)
      wss <- wss + sum(scale(sub, center = colMeans(sub), scale = FALSE)^2)
  }
  1 - wss / tss
}

## ---------------- 读 NS 标签 ----------------
ns <- read.csv(NS_FILE, stringsAsFactors = FALSE)
lab_full  <- setNames(ns$NS[ns$run == "full"],  ns$IID[ns$run == "full"])
lab_exreg <- setNames(ns$NS[ns$run == "exreg"], ns$IID[ns$run == "exreg"])

## ---------------- 读 eigenvec ----------------
read_pcs <- function(f, npca) {
  ev <- read.table(f, header = TRUE, comment.char = "", stringsAsFactors = FALSE,
                   check.names = FALSE)
  names(ev) <- sub("^#", "", names(ev))
  iid <- if ("IID" %in% names(ev)) ev$IID else ev[[1]]
  pc_cols <- paste0("PC", seq_len(npca))
  pc_cols <- pc_cols[pc_cols %in% names(ev)]
  if (length(pc_cols) == 0) stop("eigenvec 中找不到 PC1..PC", npca, " 列: ", f)
  X <- as.matrix(ev[, pc_cols, drop = FALSE])
  rownames(X) <- iid
  X
}

## ---------------- Psi 曲线（只保留 North/South） ----------------
psi_curve <- function(X, lab_vec, tag) {
  iid <- intersect(rownames(X), names(lab_vec))
  lab <- unname(lab_vec[iid])
  keep <- lab %in% c("North", "South")
  iid <- iid[keep]; lab <- lab[keep]
  if (length(unique(lab)) < 2) stop(tag, ": 标签少于两组（North/South）")
  X <- X[iid, , drop = FALSE]
  k_max <- min(ncol(X), NPCA)
  data.frame(K = seq_len(k_max),
             Psi = sapply(seq_len(k_max),
                          function(k) compute_psi(X[, 1:k, drop = FALSE], lab)),
             arm = tag, stringsAsFactors = FALSE)
}

## ---------------- 读入三个版本 ----------------
X1 <- read_pcs(EIGEN_ROUND1, NPCA)
X4 <- read_pcs(EIGEN_ROUND4, NPCA)
XL <- read_pcs(EIGEN_LIU,    NPCA)

## ---------------- 6 个组合 ----------------
arms <- list(
  list(X = X1, lab = lab_full,  tag = "round1 / full"),
  list(X = X1, lab = lab_exreg, tag = "round1 / exreg"),
  list(X = X4, lab = lab_full,  tag = "round4 / full"),
  list(X = X4, lab = lab_exreg, tag = "round4 / exreg"),
  list(X = XL, lab = lab_full,  tag = "liuEAS / full"),
  list(X = XL, lab = lab_exreg, tag = "liuEAS / exreg")
)
arm_levels <- sapply(arms, `[[`, "tag")

## ---------------- Psi 表 ----------------
psi_tab <- do.call(rbind, lapply(arms, function(a) psi_curve(a$X, a$lab, a$tag)))
psi_tab$arm <- factor(psi_tab$arm, levels = arm_levels)
write.csv(psi_tab, file.path(OUTDIR, "psi_curves_long.csv"), row.names = FALSE)

cat("\n== Psi (每个 K, 6 条曲线) ==\n")
print(reshape(psi_tab, idvar = "K", timevar = "arm", direction = "wide"),
      row.names = FALSE)

## ---------------- PC1 x PC2 散点数据 ----------------
make_scatter_df <- function(X, lab_vec, tag) {
  iid <- intersect(rownames(X), names(lab_vec))
  lab <- unname(lab_vec[iid])
  keep <- lab %in% c("North", "South")
  data.frame(IID = iid[keep],
             PC1 = X[iid[keep], 1],
             PC2 = X[iid[keep], 2],
             NS  = factor(lab[keep], levels = c("North", "South")),
             arm = tag,
             stringsAsFactors = FALSE)
}

scat <- do.call(rbind, lapply(arms, function(a) make_scatter_df(a$X, a$lab, a$tag)))
scat$arm <- factor(scat$arm, levels = arm_levels)
write.csv(scat, file.path(OUTDIR, "pc1_pc2_scatter.csv"), row.names = FALSE)

## ---------------- 分开画 6 张图（精确使用你指定的标题） ----------------
label_map <- c(
  "round1 / full"  = "PCA(all sites) - full-run NS labels",
  "round1 / exreg" = "PCA(all sites) - exreg NS labels",
  "round4 / full"  = "PCA(region excluded) - full-run NS labels",
  "round4 / exreg" = "PCA(region excluded) - exreg NS labels",
  "liuEAS / full"  = "PCA(LiuEAS region excluded) - full-run NS labels",
  "liuEAS / exreg" = "PCA(LiuEAS region excluded) - exreg NS labels"
)

file_map <- c(
  "round1 / full"  = "round1_full",
  "round1 / exreg" = "round1_exreg",
  "round4 / full"  = "round4_full",
  "round4 / exreg" = "round4_exreg",
  "liuEAS / full"  = "liuEAS_full",
  "liuEAS / exreg" = "liuEAS_exreg"
)

plot_one <- function(df, tag, out_png) {
  p <- ggplot(df, aes(PC1, PC2, colour = NS)) +
    geom_point(size = 1.6, alpha = 0.8) + # 把点稍微调大了一点，匹配你图中的视觉效果
    scale_colour_manual(values = c("North" = "#0279EE", "South" = "#FF9400"),
                        name = NULL, drop = FALSE) +
    labs(title = label_map[tag], x = "PC1", y = "PC2") +
    theme_classic(base_family = "Liberation Sans") +
    theme(
      legend.position = "top",
      plot.title = element_text(size = 14, hjust = 0), # 标题字号调大
      axis.title = element_text(size = 12)
    )
  
  ggsave(file.path(OUTDIR, out_png), p, width = 6, height = 4.5, dpi = 300)
  cat("saved:", out_png, " (", label_map[tag], ")\n", sep = "")
}

for (i in seq_along(arms)) {
  df <- scat[scat$arm == arm_levels[i], ]
  plot_one(df, arm_levels[i],
           sprintf("fig_pca_%s.png", file_map[arm_levels[i]]))
}

cat("\n输出: psi_curves_long.csv, pc1_pc2_scatter.csv, 以及 6 张 fig_pca_*.png\n")