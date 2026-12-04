# ============================================================
# 04_plot_Q_barplots.R -- stacked ancestry barplots (Q matrices)
#
# Samples are ordered once, by ward.D2 clustering of the max-K
# region-excluded run at its best-CV seed, and the same order is
# applied to every panel so arms and K values are directly
# comparable. Q-matrix rows are assumed to follow the .fam order
# (all runs use the same BED input).
#
# Outputs (in $RESULTS_DIR):
#   fig_Q_barplots_K<min>-<max>.png   all K, both arms
#   fig_Q_barplots_K<subset>.png      K subset (default 2-3)
# Usage: Rscript 04_plot_Q_barplots.R   (paths from env.sh)
# ============================================================
suppressPackageStartupMessages(library(ggplot2))

results <- Sys.getenv("RESULTS_DIR")
stopifnot(nzchar(results))
setwd(results)
KLIST  <- sort(as.integer(strsplit(Sys.getenv("KLIST", "2 3 4 5 6 7 8"), " ")[[1]]))
NSEEDS <- as.integer(Sys.getenv("NSEEDS", "3"))
KSUB   <- sort(as.integer(strsplit(Sys.getenv("KLIST_SUBSET", "2 3"), " ")[[1]]))
KSUB   <- KSUB[KSUB %in% KLIST]

PAL <- c("#0072B2","#E69F00","#009E73","#CC79A7","#56B4E9","#D55E00","#F0E442","#999999","#332288","#AA4499")

getQ <- function(arm, K, seed)
  as.matrix(read.table(sprintf("kscan/%s/K%d_s%d/run.%d.Q", arm, K, seed, K)))
getCV <- function(arm, K, seed) {
  lg <- readLines(sprintf("kscan/%s/K%d_s%d/admix.log", arm, K, seed), warn = FALSE)
  cvl <- grep("CV error", lg, value = TRUE)
  if (length(cvl)) as.numeric(sub(".*:\\s*([0-9.]+).*", "\\1", cvl[length(cvl)])) else NA
}
best_seed <- function(arm, K) {
  cvs <- sapply(seq_len(NSEEDS), function(s) getCV(arm, K, s))
  if (all(is.na(cvs))) 1 else which.min(cvs)
}

## fixed sample order: ward.D2 clustering of the max-K region-excluded run
## at its best-CV seed; the same order is reused in every panel
KMAX <- max(KLIST)
Qref <- getQ("exreg", KMAX, best_seed("exreg", KMAX))
sample_order <- hclust(dist(Qref), method = "ward.D2")$order

## assemble the panel data frame for a given set of K values
panel_data <- function(ks) {
  panels <- list()
  for (arm in c("full", "exreg")) {
    for (K in ks) {
      Q <- getQ(arm, K, best_seed(arm, K))[sample_order, , drop = FALSE]
      panels[[length(panels) + 1]] <- data.frame(
        pos = rep(seq_len(nrow(Q)), times = K),
        comp = factor(rep(seq_len(K), each = nrow(Q)), levels = seq_len(K)),
        Q = as.vector(Q),
        arm = arm,
        K = K)
    }
  }
  pd <- do.call(rbind, panels)
  pd$arm <- factor(pd$arm, levels = c("full", "exreg"),
                   labels = c("All sites", "Region-excluded"))
  pd$K <- factor(pd$K)
  pd
}

## stacked barplot figure for a set of K values
plot_Q <- function(pd, strip_size, spacing, file, w, h) {
  p <- ggplot(pd, aes(x = pos, y = Q, fill = comp)) +
    geom_col(width = 1, linewidth = 0) +
    facet_grid(arm ~ K) +
    scale_fill_manual(values = PAL, guide = "none") +
    scale_x_continuous(expand = c(0, 0)) +
    scale_y_continuous(expand = c(0, 0)) +
    labs(x = NULL, y = "Ancestry fraction") +
    theme_classic(base_family = "Liberation Sans") +
    theme(
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank(),
      axis.line.x = element_blank(),
      strip.background = element_blank(),
      strip.text = element_text(size = strip_size, face = "bold"),
      panel.spacing = unit(spacing, "lines"))
  ggsave(file, p, width = w, height = h, dpi = 300)
}

## all K
plot_Q(panel_data(KLIST), strip_size = 12, spacing = 0.2,
       file = sprintf("fig_Q_barplots_K%d-%d.png", min(KLIST), max(KLIST)),
       w = 16, h = 6)

## K subset (supplementary figure)
if (length(KSUB)) {
  plot_Q(panel_data(KSUB), strip_size = 14, spacing = 0.3,
         file = sprintf("fig_Q_barplots_K%s.png", paste(KSUB, collapse = "-")),
         w = 9, h = 6)
}

cat(sprintf("Done -> fig_Q_barplots_K%d-%d.png%s\n",
            min(KLIST), max(KLIST),
            if (length(KSUB)) sprintf(", fig_Q_barplots_K%s.png", paste(KSUB, collapse = "-")) else ""))
