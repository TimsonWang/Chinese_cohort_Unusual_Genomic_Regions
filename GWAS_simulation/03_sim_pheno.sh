#!/usr/bin/env bash
# ============================================================
# 03_sim_pheno.sh -- GCTA genetic term + PC structure term C -> synthetic phenotypes
# Usage: source env.sh && bash 03_sim_pheno.sh
# Main scenario     C: PCs of the minusLiu PCA, standardized then weighted by
#                      WEIGHTS and rescaled to Var(C)/Var(y) = PC_VAR_PCT
# Sensitivity       C: as above, PCs from the minusOwn PCA
# Supplementary     C: as above, PCs from the full PCA (no regions removed)
#                      -- the three C definitions complete the 3x3 design
# Output: work/pheno/{main,sens,fullC}_{in,out}.pheno  (FID IID P1..PREP)
#         work/pheno/truth.tsv
# ============================================================
set -euo pipefail
W="$RUN_ROOT/work"; IN="$W/input"; PH="$W/pheno"
mkdir -p "$PH"
REP=${REP:-1}; H2SQ=${H2SQ:-0.5}; EFFECT=${EFFECT:-0.3}
read -ra WS <<< "${WEIGHTS:-0.5 0.4 0.3 0.2 0.1}"

# ---- [1/3] GCTA simulation of the genetic term (once for in-region / out-of-region) ----
for exp in in out; do
  if [[ ! -f "$PH/gcta_${exp}.phen" ]]; then
    echo "[GCTA] exp=$exp: $(wc -l < "$IN/signal_${exp}.txt") signal variants, hsq=$H2SQ, rep=$REP"
    "$GCTA" --bfile "$IN/gwas_ldsc_bed" \
      --simu-qt --simu-causal-loci "$IN/signal_${exp}.txt" \
      --simu-hsq "$H2SQ" --simu-rep "$REP" \
      --out "$PH/gcta_${exp}" 2>&1 | tail -3
  else echo "[GCTA] exp=$exp already exists, skipping"; fi
done

# ---- [2/3] R synthesis of phenotypes + truth table ----
Rscript - "$W" "$REP" "$H2SQ" <<'RS'
a <- commandArgs(TRUE); W <- a[1]; REP <- as.integer(a[2]); H2SQ <- as.numeric(a[3])
EFFECT <- as.numeric(Sys.getenv("EFFECT", "0.3"))
IN <- file.path(W, "input"); PH <- file.path(W, "pheno")
weights <- as.numeric(strsplit(Sys.getenv("WEIGHTS", "5 4 3 2 1"), " ")[[1]])
npcs <- length(weights)
PCT <- as.numeric(Sys.getenv("PC_VAR_PCT", "5")) / 100   # target Var(C)/Var(y)

csrc <- c(main = "minusLiu", sens = "minusOwn", fullC = "full")   # PC source for C (fullC = full PCA, no regions removed)
# Read the PC matrix from an eigenvec file: identify PC columns by name,
# tolerating presence/absence of a FID column, of a header, and tab/space separators
read_ev_pcs <- function(f, npcs) {
  ev <- read.table(f, header = TRUE, comment.char = "")
  pcn <- paste0("PC", seq_len(npcs))
  if (all(pcn %in% names(ev))) return(as.matrix(ev[, pcn]))
  ev2 <- read.table(f, header = FALSE, comment.char = "")  # no header: PCs are the last npcs columns
  if (ncol(ev2) >= npcs) return(as.matrix(ev2[, (ncol(ev2) - npcs + 1):ncol(ev2)]))
  stop("Unrecognized eigenvec format (cannot find PC1..", npcs, "): ", f)
}
C <- lapply(names(csrc), function(v) {
  P <- read_ev_pcs(file.path(W, "pca", paste0(csrc[v], ".eigenvec")), npcs)
  P <- sweep(P, 2, apply(P, 2, sd), "/")   # standardize PCs to variance 1 (plink2 default variance = 1/n; weighting raw PCs would give ~0)
  as.vector(P %*% weights)
})
names(C) <- names(csrc)

ns <- read.delim(Sys.getenv("NS_LABELS"), header = TRUE)   # used to record the correlation between C and S
truth <- NULL
for (v in names(csrc)) for (exp in c("in", "out")) {
  phen <- read.table(file.path(PH, paste0("gcta_", exp, ".phen")),
                     header = FALSE, sep = "", comment.char = "",
                     colClasses = c("character", "character", rep("numeric", REP)))
  ids <- phen[, 1:2]
  G <- as.matrix(phen[, 3:(2 + REP), drop = FALSE])     # GCTA output: genetic term + noise
  # Rescale C so that Var(C)/Var(y) = PCT (exact solution of the quadratic,
  # accounting for the G-C covariance)
  cr <- C[[v]]; vc <- var(cr)
  vg0 <- apply(G, 2, var)
  cg <- apply(G, 2, cov, y = cr)
  s <- (PCT * cg + sqrt(PCT^2 * cg^2 + vc * (1 - PCT) * PCT * vg0)) / (vc * (1 - PCT))
  cf <- G + outer(cr, s)                                 # one scaling factor per replicate column
  y <- cf
  out <- data.frame(ids, y); names(out) <- c("FID", "IID", paste0("P", seq_len(REP)))
  write.table(out, file.path(PH, sprintf("%s_%s.pheno", v, exp)),
              sep = "\t", quote = FALSE, row.names = FALSE)
  par <- read.table(file.path(PH, paste0("gcta_", exp, ".par")), header = TRUE)
  if ("Qsq" %in% names(par)) { qsq <- par$Qsq } else {   # with fixed effects there is no Qsq column; use 2p(1-p) instead
    qsq <- par$Effect^2 * 2 * par$Frequency * (1 - par$Frequency) }
  vg <- H2SQ * apply(G, 2, var)                          # genetic variance (calibrated by hsq)
  h2t <- vg / apply(y, 2, var)                           # realized h2_true
  pcsh <- apply(cf - G, 2, var) / apply(y, 2, var)       # realized Var(C)/Var(y)
  cS <- tryCatch({
    m <- match(ids[[2]], ns$IID)         # ids has no column names (header=FALSE); IID is column 2
    s2 <- ns[[2]][m]                     # column 2 = population label (e.g. North/South)
    if (is.character(s2) || is.factor(s2)) s2 <- as.numeric(as.factor(s2))
    cor(cf[, 1], s2) }, error = function(e) NA)
  truth <- rbind(truth, data.frame(
    scenario = paste0(v, "_", exp), rep = seq_len(REP),
    h2_true = h2t, pc_share = pcsh, corr_C_S = cS,
    n_signal = nrow(par), effect_true = EFFECT,
    sum_qsq = sum(qsq)))
}
write.table(truth, file.path(PH, "truth.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("Phenotype synthesis complete:\n"); print(truth, row.names = FALSE)
RS

echo "Done -> $PH/"
