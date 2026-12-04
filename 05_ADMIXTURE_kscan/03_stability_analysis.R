# ============================================================
# 03_stability_analysis.R -- ancestry-component stability between
# the two arms and between seeds, and CV error vs K
#
# For every K, the Q matrices of all seeds from both arms are
# compared with a greedy matching of components (largest
# correlation paired first, then removed from the matrix):
#   between arms  : all full x exreg seed pairs (signal of interest)
#   between seeds : all seed pairs within one arm (noise baseline)
# If removing the region SNPs changes the population structure, the
# between-arm correlations drop below the between-seed baseline.
#
# Outputs (in $RESULTS_DIR):
#   stability_comparison.csv  per-K matched-correlation summary
#   fig_stability_vs_K.png    between-arm vs between-seed correlation
#   fig_CV_vs_K.png           5-fold CV error per arm (needs USE_CV=1)
# Usage: Rscript 03_stability_analysis.R   (paths from env.sh)
# ============================================================
suppressPackageStartupMessages(library(ggplot2))

results <- Sys.getenv("RESULTS_DIR")
stopifnot(nzchar(results))
setwd(results)
KLIST  <- sort(as.integer(strsplit(Sys.getenv("KLIST"), " ")[[1]]))
NSEEDS <- as.integer(Sys.getenv("NSEEDS"))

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
## greedy matching: pair components by largest correlation, one at a time
match_cor <- function(Q1, Q2) {
  cm <- cor(Q1, Q2); K <- ncol(Q1); v <- numeric(0)
  for (rr in seq_len(K)) {
    mx <- arrayInd(which.max(cm), dim(cm))
    v <- c(v, cm[mx[1], mx[2]]); cm[mx[1], ] <- -2; cm[, mx[2]] <- -2
  }
  v
}

## -- per K: between-arm (full x exreg, all seed pairs) vs between-seed baseline --
tab <- do.call(rbind, lapply(KLIST, function(K) {
  Qf <- lapply(seq_len(NSEEDS), function(s) getQ("full", K, s))
  Qe <- lapply(seq_len(NSEEDS), function(s) getQ("exreg", K, s))
  armv <- unlist(lapply(Qf, function(a) lapply(Qe, function(b) match_cor(a, b))))
  seedv <- numeric(0)
  if (NSEEDS > 1) {
    pr <- combn(NSEEDS, 2, simplify = FALSE)
    seedv <- c(unlist(lapply(pr, function(p) match_cor(Qf[[p[1]]], Qf[[p[2]]]))),
               unlist(lapply(pr, function(p) match_cor(Qe[[p[1]]], Qe[[p[2]]]))))
  }
  data.frame(K = K, arm_mean = mean(armv), arm_sd = sd(armv),
             seed_mean = if (length(seedv)) mean(seedv) else NA,
             seed_sd   = if (length(seedv)) sd(seedv)   else NA)
}))
tab$gap <- tab$seed_mean - tab$arm_mean
write.csv(tab, "stability_comparison.csv", row.names = FALSE)
cat("
== stability comparison (matched correlation; between-arm clearly below the
   between-seed baseline means removing the region SNPs changed the structure) ==
")
print(tab, row.names = FALSE)
flagK <- tab$K[!is.na(tab$gap) & tab$arm_mean < 0.9 & tab$gap > 0.05]
if (length(flagK)) cat("K with structure divergence between arms:", paste(flagK, collapse = ", "), "\n") else
  cat("no divergence: between-arm differences are comparable to seed noise at all K\n")

## -- stability vs K --
a <- tab[, c("K","arm_mean","arm_sd")];   names(a) <- c("K","mean","sd"); a$grp <- "Between arms"
s <- tab[, c("K","seed_mean","seed_sd")]; names(s) <- c("K","mean","sd"); s$grp <- "Between seeds (same arm)"
pl <- rbind(a, s)
p <- ggplot(pl, aes(K, mean, colour = grp, group = grp)) +
  geom_line(linewidth = 1) + geom_point(size = 2) +
  geom_errorbar(aes(ymin = mean - sd, ymax = mean + sd), width = 0.15, alpha = 0.6) +
  geom_hline(yintercept = 0.9, linetype = 2, colour = "grey50") +
  scale_colour_manual(values = c("Between arms" = "#0279EE",
                                 "Between seeds (same arm)" = "#FF9400"), name = NULL) +
  scale_x_continuous(breaks = KLIST) + labs(x = "K", y = "Matched component correlation") +
  theme_classic(base_family = "Liberation Sans") + theme(legend.position = "top")
ggsave("fig_stability_vs_K.png", p, width = 6, height = 4.5, dpi = 300)

## -- CV vs K (K selection reference) --
cvtab <- do.call(rbind, lapply(KLIST, function(K) do.call(rbind, lapply(c("full","exreg"), function(arm) {
  cv <- sapply(seq_len(NSEEDS), function(s) getCV(arm, K, s))
  data.frame(K = K, arm = arm, m = mean(cv, na.rm = TRUE), s = sd(cv, na.rm = TRUE))
}))))
if (any(!is.na(cvtab$m))) {
  p <- ggplot(cvtab, aes(K, m, colour = arm, group = arm)) +
    geom_line(linewidth = 1) + geom_point(size = 2) +
    geom_errorbar(aes(ymin = m - s, ymax = m + s), width = 0.15, alpha = 0.6) +
    scale_colour_manual(values = c(full = "#0279EE", exreg = "#FF9400"),
                        labels = c(full = "All sites", exreg = "Region-excluded"), name = NULL) +
    scale_x_continuous(breaks = KLIST) + labs(x = "K", y = "Cross-validation error (5-fold)") +
    theme_classic(base_family = "Liberation Sans") + theme(legend.position = "top")
  ggsave("fig_CV_vs_K.png", p, width = 6, height = 4.5, dpi = 300)
  bk <- cvtab[cvtab$m <= ave(cvtab$m, cvtab$arm, FUN = function(x) min(x, na.rm = TRUE)) + 1e-12, ]
  cat("\nCV-optimal K per arm:\n"); print(bk[, c("arm","K","m")], row.names = FALSE)
}

cat("\nDone -> stability_comparison.csv, fig_stability_vs_K.png, fig_CV_vs_K.png\n")
