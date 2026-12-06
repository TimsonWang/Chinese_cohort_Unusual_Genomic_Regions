#!/usr/bin/env bash
# ============================================================
# 05_stats.sh -- signal-variant P-value changes / TP / FP / lambda + figures
# Usage: source env.sh && bash 05_stats.sh
# Outputs (work/stats/):
#   signal_paired.tsv   per signal variant per rep: P / Z / -log10P in each arm
#   lambda.tsv          per scenario per arm per rep: lambda_GC
#   summary.tsv         per scenario per arm summary + cross-arm paired Wilcoxon tests
#   fig_lambda.png / fig_tp.png / fig_z_scatter.png
# ============================================================
set -euo pipefail
W="$RUN_ROOT/work"; IN="$W/input"; GW="$W/gwas"; ST="$W/stats"
REP=${REP:-1}
mkdir -p "$ST"

# ---- [1/3] Single pass per file: lambda (quickselect) + extraction of signal-variant
#            rows + Manhattan plotting data ----
one_file() {
  f="$1"; raw="$2"; annot="$3"; mdir="$4"
  b=$(basename "$f" .glm.linear.gz)          # {sc}_{arm}.P{r}
  rep=${b##*.}; rep=${rep#P}
  rest=${b%.*}; arm=${rest##*_}; sc=${rest%_*}
  zcat "$f" | awk -v sc="$sc" -v arm="$arm" -v rep="$rep" -v annot="$annot" -v man="$mdir/$b.tsv" '
    function quickselect(A, lo, hi, k,    i, j, piv, t) {
      if (lo >= hi) return A[k]
      piv = A[int((lo+hi)/2)]; i = lo; j = hi
      while (i <= j) {
        while (A[i] < piv) i++
        while (A[j] > piv) j--
        if (i <= j) { t=A[i]; A[i]=A[j]; A[j]=t; i++; j-- }
      }
      if (k <= j) return quickselect(A, lo, j, k)
      else if (k >= i) return quickselect(A, i, hi, k)
      else return A[k]
    }
    NR==FNR{ FNR>1 && sig[$1]=$2; next }
    FNR>1 && $10=="ADD" && $14!="NA" && $15!="NA" {
      n++; v[++m] = $14*$14
      p=$15+0; c++
      g = ($3 in sig) ? sig[$3] : "."
      # Manhattan data: all P<1e-5 + signal variants + every 5th variant
      # (enough for plotting, saves memory)
      if (p < 1e-5 || g != "." || c % 5 == 0) print $1"\t"$2"\t"p"\t"g > man
      if ($3 in sig) {
        print sc"\t"arm"\t"rep"\t"$3"\t"sig[$3]"\t"p"\t"$14"\t"((p>0)?-log(p)/log(10):"NA")
      }
    }
    END{
      if (m>0) {
        k1=int((m+1)/2); med=quickselect(v,1,m,k1)
        if (m%2==0) med=(med+quickselect(v,1,m,k1+1))/2
        printf "LAMBDA\t%s\t%s\t%s\t%.6f\n", sc, arm, rep, med/0.4549
      }
    }' "$annot" - >> "$raw"
}
export -f one_file

: > "$ST/_raw.tsv"
mkdir -p "$ST/manhattan"
ls "$GW"/*.glm.linear.gz 2>/dev/null | xargs -P "$PAR" -I{} bash -c \
  'one_file "$1" "$2" "$3" "$4"' _ {} "$ST/_raw.tsv" "$IN/signal_annot.tsv" "$ST/manhattan"
grep '^LAMBDA' "$ST/_raw.tsv" | sed 's/^LAMBDA\t//' | \
  awk 'BEGIN{print "sc\tarm\trep\tlambda"}{print}' > "$ST/lambda.tsv"
grep -v '^LAMBDA' "$ST/_raw.tsv" | awk 'BEGIN{print "sc\tarm\trep\tsnp\tgroup\tP\tZ\tneglogP"}{print}' \
  > "$ST/signal_paired.tsv"
rm -f "$ST/_raw.tsv"
echo "Signal-variant rows: $(( $(wc -l < "$ST/signal_paired.tsv") - 1 ))"

# ---- [2/3] R summary + figures ----
RFILE="$ST/_summary.R"
cat > "$RFILE" <<'RS'
a <- commandArgs(TRUE); ST <- a[1]; IN <- a[2]; REP <- as.integer(a[3])
sp <- read.delim(file.path(ST, "signal_paired.tsv"))
lm <- read.delim(file.path(ST, "lambda.tsv"))
truth <- read.delim(file.path(a[4], "truth.tsv"))

# TP/FP (5e-8 and 1e-5)
sp$tp5 <- as.integer(sp$P < 5e-8); sp$fp5 <- as.integer(!sp$tp5 & sp$P < 5e-8)
sp$tp1 <- as.integer(sp$P < 1e-5); sp$fp1 <- as.integer(!sp$tp1 & sp$P < 1e-5)
cnt <- aggregate(cbind(tp5, fp5, tp1, fp1) ~ sc + arm + rep, sp, sum)

# Summary: per scenario per arm
s1 <- aggregate(cbind(tp5, fp5, tp1, fp1) ~ sc + arm, cnt, mean)
s1 <- merge(s1, aggregate(neglogP ~ sc + arm, sp, mean),
            by = c("sc","arm"), suffixes = c("_rep", ""))
s2 <- merge(lm, aggregate(lambda ~ sc + arm, lm, mean),
            by = c("sc","arm"), suffixes = c("_rep", ""))
summ <- merge(s1, s2, by = c("sc","arm"))
summ <- summ[order(summ$sc, summ$arm), ]
write.table(summ, file.path(ST, "summary.tsv"), sep="\t", quote=FALSE, row.names=FALSE)

# Cross-arm paired tests: per scenario, pairwise Wilcoxon tests on signal-variant
# -log10P (pooled, stratified by rep)
arms <- unique(sp$arm)
cmp <- NULL
for (sc in unique(sp$sc)) for (i in 1:(length(arms)-1)) for (j in (i+1):length(arms)) {
  x <- sp[sp$sc==sc & sp$arm==arms[i], ]; y <- sp[sp$sc==sc & sp$arm==arms[j], ]
  m <- merge(x[,c("rep","snp","neglogP")], y[,c("rep","snp","neglogP")],
             by = c("rep","snp"), suffixes = c("_a","_b"))
  wt <- wilcox.test(m$neglogP_a, m$neglogP_b, paired = TRUE)
  cmp <- rbind(cmp, data.frame(sc=sc, arm_a=arms[i], arm_b=arms[j],
    n=nrow(m), median_diff=median(m$neglogP_a - m$neglogP_b), p=wt$p.value))
}
write.table(cmp, file.path(ST, "arm_comparisons.tsv"), sep="\t", quote=FALSE, row.names=FALSE)

# ---- Figures ----
library(ggplot2)
sp$arm <- factor(sp$arm, c("minusOwn","full","minusLiu"))
lm$arm <- factor(lm$arm, c("minusOwn","full","minusLiu"))
summ$arm <- factor(summ$arm, c("minusOwn","full","minusLiu"))
theme_set(theme_bw(base_family="Liberation Sans") + theme(legend.position="top"))

p1 <- ggplot(lm, aes(sc, lambda, fill=arm)) +
  geom_col(position=position_dodge(0.9), width=0.85) +
  geom_hline(yintercept=1, linetype=2, color="grey40") +
  labs(x=NULL, y="lambda_GC", fill=NULL, title="Inflation factor by scenario and arm") +
  theme(panel.grid=element_blank())
ggsave(file.path(ST, "fig_lambda.png"), p1, width=8, height=5, dpi=200)

p2 <- ggplot(summ, aes(sc, tp5, fill=arm)) +
  geom_col(position=position_dodge(0.9), width=0.85) +
  labs(x=NULL, y="True positives (P<5e-8)", fill=NULL, title="True positives at genome-wide threshold") +
  theme(panel.grid=element_blank())
ggsave(file.path(ST, "fig_tp.png"), p2, width=8, height=5, dpi=200)

scat <- sp[sp$arm %in% c("minusOwn","minusLiu"), ]
scat_w <- reshape(scat[,c("sc","rep","snp","group","arm","Z")],
                  idvar=c("sc","rep","snp","group"), timevar="arm", direction="wide")
p3 <- ggplot(scat_w, aes(Z.minusOwn, Z.minusLiu, color=group)) +
  geom_abline(slope=1, intercept=0, linetype=2, color="grey55") +
  geom_point(size=1.6, alpha=0.8) +
  facet_wrap(~sc, scales="free") +
  scale_color_manual(values = c(`in` = "#FF9400", `out` = "#0279EE")) +
  labs(x="Z (minusOwn)", y="Z (minusLiu)", color=NULL,
       title="Signal-site Z: minusOwn vs minusLiu (diagonal = identical)") +
  theme(panel.grid=element_blank())
ggsave(file.path(ST, "fig_z_scatter.png"), p3, width=9, height=7, dpi=200)

# ---- Manhattan plots: one per scenario x rep, the three arms
#      (minusOwn/full/minusLiu) stacked vertically, shared axis ranges ----
mdir <- file.path(ST, "manhattan")
arms3 <- c("minusOwn", "full", "minusLiu")
fls <- list.files(mdir, pattern="\\.tsv$")
if (length(fls)) {
  info <- data.frame(f = fls,
    sc  = sub("_(minusOwn|full|minusLiu)\\.P[0-9]+\\.tsv$", "", fls),
    arm = sub("^.*_(minusOwn|full|minusLiu)\\.P[0-9]+\\.tsv$", "\\1", fls),
    rep = sub("^.*\\.P([0-9]+)\\.tsv$", "\\1", fls), stringsAsFactors = FALSE)
  for (sr in unique(paste(info$sc, info$rep, sep = "|"))) {
    sc <- sub("\\|.*$", "", sr); rp <- sub("^.*\\|", "", sr)
    sel <- info[info$sc == sc & info$rep == rp, ]
    sel <- sel[order(match(sel$arm, arms3)), ]
    dlist <- lapply(sel$f, function(f) read.delim(file.path(mdir, f), header = FALSE,
      col.names = c("chr","pos","p","sig"),
      colClasses = c("character","numeric","numeric","character")))
    # Chromosome order and offsets (same panel for all three arms; compute once from the first)
    chrv <- unique(dlist[[1]]$chr)
    chrv <- chrv[order(suppressWarnings(as.numeric(chrv)), chrv)]  # numeric chromosomes first
    chrn1 <- match(dlist[[1]]$chr, chrv)
    maxp <- tapply(dlist[[1]]$pos, chrn1, max)
    offv <- c(0, cumsum(as.numeric(maxp))[-length(maxp)])
    ymax <- max(unlist(lapply(dlist, function(d) {
      y <- -log10(d$p); y[is.finite(y)] })), 5)
    ytop <- max(ymax + 1, -log10(5e-8) * 1.05)   # y axis must include the 5e-8 threshold line
    png(file.path(mdir, sprintf("manhattan_%s.P%s.png", sc, rp)),
        width = 1600, height = 1500, res = 150)
    par(mfrow = c(3, 1), mar = c(3.2, 4, 1.5, 1), oma = c(0, 0, 2, 0),
        family = "Liberation Sans")
    for (k in seq_len(nrow(sel))) {
      d <- dlist[[k]]
      d$chrn <- match(d$chr, chrv)
      d$x <- d$pos + offv[d$chrn]
      y <- -log10(d$p); y[!is.finite(y)] <- ymax + 1
      colv <- ifelse(d$chrn %% 2 == 1, "#0279EE", "#8FBCE6")
      plot(d$x, y, pch = 16, cex = 0.3, col = colv, xaxt = "n", ylim = c(0, ytop),
           xlab = "", ylab = "-log10(P)", main = sel$arm[k], cex.main = 1.1)
      abline(h = -log10(5e-8), lty = 2, col = "grey40")
      si <- !is.na(d$sig) & d$sig != "."
      if (any(si)) points(d$x[si], y[si], pch = 18, cex = 0.9,
                          col = ifelse(d$sig[si] == "in", "#FF9400", "#FD9BED"))
      if (k == nrow(sel)) {
        axis(1, at = offv + as.numeric(maxp) / 2, labels = chrv, cex.axis = 0.8)
        mtext("Chromosome", side = 1, line = 2, cex = 0.9)
      }
    }
    mtext(sprintf("%s   rep %s   (orange = in-region signal, purple = out-region signal)",
                  sc, rp), 3, 0.3, outer = TRUE, cex = 1.1)
    dev.off()
  }
}
cat("Summary complete\n"); print(summ, row.names=FALSE)
RS
# Note: run via -e 'source(...)' rather than Rscript <file> -- with some conda R
# builds, cairo font initialization fails in file mode (invalid font type);
# source mode works
Rscript -e "source('$RFILE')" "$ST" "$IN" "$REP" "$W/pheno"
rm -f "$ST"/manhattan/*.tsv   # intermediate tsv files are deleted once plotted (rerunning 05 regenerates them from the glm files)

echo "Done -> $ST/"
