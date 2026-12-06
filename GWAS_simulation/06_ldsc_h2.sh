#!/usr/bin/env bash
# ============================================================================
# 06_ldsc_h2.sh -- LDSC heritability estimation (standalone script: run inside
# the LDSC environment, separately if preferred)
# Usage: cd SimuGWAS_PCeffect && source env.sh && bash 06_ldsc_h2.sh
# Reuses the existing LDSC reference panel (L2_REF); scenario naming
# {main|sens|fullC}_{in|out}, arms minusOwn/full/minusLiu
# Output: work/ldsc_h2/*.log + ldsc_summary.txt (h2 vs truth deviation, three-arm comparison)
# ============================================================================
set -euo pipefail
W="$RUN_ROOT/work"; GW="$W/gwas"; OUT="$W/ldsc_h2"
LDSC_DIR=${LDSC_DIR:-/ldsc}
PAR=${PAR:-16}
L2DIR=${L2DIR:-$L2_REF}
LDPREFIX=${LDPREFIX:-bfile}
# Prefix auto-detection: if the default LDPREFIX does not resolve, infer it from
# the {prefix}{chr}.l2.ldscore.gz files present in the directory
if ! ls "$L2DIR/${LDPREFIX}1.l2.ldscore.gz" >/dev/null 2>&1; then
  cand=$(ls "$L2DIR" 2>/dev/null | grep '1\.l2\.ldscore\.gz$' | head -1 || true)
  if [[ -n "$cand" ]]; then
    det=${cand%1.l2.ldscore.gz}
    if [[ -f "$L2DIR/${det}2.l2.ldscore.gz" ]]; then
      echo "Note: '$L2DIR/${LDPREFIX}1.l2.ldscore.gz' does not exist, switching to prefix '$det'"
      LDPREFIX=$det
    fi
  fi
fi
ls "$L2DIR/${LDPREFIX}1.l2.ldscore.gz" >/dev/null 2>&1 || {
  echo "FATAL: cannot find $L2DIR/${LDPREFIX}1.l2.ldscore.gz (LDSC needs {prefix}{1-22}.l2.ldscore.gz)"
  echo "The directory actually contains (first 10 entries):"; ls "$L2DIR" 2>/dev/null | head -10 | sed 's/^/  /'
  echo "If the suffix is not .gz (e.g. .bz2) or the naming differs, set LDPREFIX=xxx and rerun"
  exit 1
}
mkdir -p "$OUT"
export LDPREFIX

# ---- ldsc + python2 ----
if [[ -f "$LDSC_DIR/ldsc.py" ]]; then LDSC="$LDSC_DIR/ldsc.py"
elif [[ -f "$LDSC_DIR/bin/ldsc.py" ]]; then LDSC="$LDSC_DIR/bin/ldsc.py"
else echo "FATAL: cannot find ldsc.py under $LDSC_DIR"; exit 1; fi
if ! command -v python2 >/dev/null 2>&1; then
  for csh in ~/anaconda3/etc/profile.d/conda.sh ~/miniconda3/etc/profile.d/conda.sh; do
    [[ -f "$csh" ]] && { source "$csh"; conda activate ldsc 2>/dev/null || true; }
  done
  source activate ldsc 2>/dev/null || true
fi
PYTHON=$(command -v python2 || true)
[[ -n "$PYTHON" ]] || { echo "FATAL: python2 unavailable, run 'source activate ldsc' first"; exit 1; }
echo "ldsc=$LDSC | L2DIR=$L2DIR"

run_h2() { # $1..$4 = sumstats.gz sc arm rep; $5..$8 = OUT L2DIR LDSC PYTHON
  set -euo pipefail
  local f="$1" sc="$2" arm="$3" rep="$4" OUT="$5" L2DIR="$6" LDSC="$7" PYTHON="$8"
  local tmp; tmp=$(mktemp -d)
  set +o pipefail; zcat "$f" | head -1 | tr '\t' '\n' | nl > "$tmp/hdr"; set -o pipefail
  local c_id c_a1 c_test c_obs c_t c_err
  c_id=$(awk -v n="ID" '$2==n{print $1}' "$tmp/hdr" | head -1)
  c_a1=$(awk -v n="A1" '$2==n{print $1}' "$tmp/hdr" | head -1)
  c_test=$(awk -v n="TEST" '$2==n{print $1}' "$tmp/hdr" | head -1)
  c_obs=$(awk -v n="OBS_CT" '$2==n{print $1}' "$tmp/hdr" | head -1)
  c_t=$(awk -v n="T_STAT" '$2==n{print $1}' "$tmp/hdr" | head -1)
  c_err=$(awk -v n="ERRCODE" '$2==n{print $1}' "$tmp/hdr" | head -1)
  [[ -n "$c_id" && -n "$c_a1" && -n "$c_test" && -n "$c_obs" && -n "$c_t" ]] \
    || { echo "FMT_FAIL $f"; echo "FMT_FAIL $f" >> "$OUT/failures.txt"; return 1; }
  zcat "$f" | awk -F'\t' -v OFS="\t" \
    -v c_id="$c_id" -v c_a1="$c_a1" -v c_test="$c_test" -v c_obs="$c_obs" \
    -v c_t="$c_t" -v c_err="$c_err" '
    NR==1{next}
    $c_test!="ADD"{next}
    (c_err!="" && $c_err!="" && $c_err!="." && $c_err!="NA"){next}
    {
      z=$c_t; if (z=="NA"||z==""||z==".") next
      n = split(toupper($c_id), p, "_")
      if (n != 4 || p[3]=="" || p[4]=="" || p[3]==p[4]) { deg++; next }
      a1g = toupper($c_a1)
      if (a1g == p[4]) z = z; else if (a1g == p[3]) z = -z; else { deg++; next }
      print $c_id, p[4], p[3], $c_obs, z
    }' > "$tmp/sumstats.txt"
  local n; n=$(wc -l < "$tmp/sumstats.txt")
  [[ "$n" -gt 1000 ]] || { echo "EMPTY $f ($n snps)"; echo "EMPTY $f ($n snps)" >> "$OUT/failures.txt"; rm -rf "$tmp"; return 1; }
  (echo "SNP A1 A2 N Z"; cat "$tmp/sumstats.txt") > "$tmp/fmt.sumstats"
  "$PYTHON" "$LDSC" --h2 "$tmp/fmt.sumstats" \
    --ref-ld-chr "$L2DIR/${LDPREFIX}" --w-ld-chr "$L2DIR/${LDPREFIX}" \
    --out "$OUT/$sc.$arm.r$rep" > /dev/null 2>&1
  grep -q "Total Observed scale h2" "$OUT/$sc.$arm.r$rep.log" 2>/dev/null \
    || { echo "LDSC_FAIL $sc.$arm.r$rep"; echo "LDSC_FAIL $sc.$arm.r$rep" >> "$OUT/failures.txt"; rm -rf "$tmp"; return 1; }
  rm -rf "$tmp"
}

# ---- Job list (breakpoint-safe: skip runs whose results already exist) ----
: > "$OUT/jobs.txt"
for f in "$GW"/*.P*.glm.linear.gz; do
  b=$(basename "$f"); b=${b%.glm.linear.gz}          # {sc}_{arm}.P{r}
  rep=${b##*.}; rep=${rep#P}
  rest=${b%.*}; arm=${rest##*_}; sc=${rest%_*}
  grep -qs "Total Observed scale h2" "$OUT/$sc.$arm.r$rep.log" || \
    echo "$f $sc $arm $rep" >> "$OUT/jobs.txt"
done
n_jobs=$(wc -l < "$OUT/jobs.txt")
echo "h2 jobs: $n_jobs, parallel $PAR"
if [[ "$n_jobs" -gt 0 ]]; then
  : > "$OUT/failures.txt"
  export -f run_h2
  xargs -P "$PAR" -L 1 -a "$OUT/jobs.txt" \
    bash -c 'run_h2 "$5" "$6" "$7" "$8" "$1" "$2" "$3" "$4"' _ \
    "$OUT" "$L2DIR" "$LDSC" "$PYTHON" || true
fi

# ---- Summary (runs if R is available inside the image/container) ----
if ! command -v Rscript >/dev/null 2>&1; then
  echo "No Rscript in this environment, skipping the summary (rerun this script in an R environment; existing results are skipped automatically)"
  exit 0
fi
Rscript - "$W" "$OUT" <<'RS'
a <- commandArgs(TRUE); W <- a[1]; OUT <- a[2]
gv <- function(x) c(est = as.numeric(sub("^[^:]+:\\s*([0-9.eE+-]+).+", "\\1", x)),
                    se  = as.numeric(sub(".+\\(([0-9.eE+-]+)\\).*", "\\1", x)))
parse_log <- function(f) {
  L <- readLines(f, warn = FALSE)
  h <- grep("^Total Observed scale h2:", L, value = TRUE)
  i <- grep("^Intercept:", L, value = TRUE)
  if (!length(h) || !length(i)) return(NULL)
  data.frame(h2 = gv(h)["est"], h2_se = gv(h)["se"],
             intercept = gv(i)["est"], intercept_se = gv(i)["se"], row.names = NULL)
}
fs <- sort(list.files(OUT, pattern = "\\.log$", full.names = TRUE))
if (!length(fs)) {
  cat("FATAL: no .log files under ", OUT, " -- the LDSC step produced no output.\n", sep = "")
  cat("Troubleshooting: the per-job LDSC_FAIL/EMPTY/FMT_FAIL messages above; L2DIR/LDPREFIX paths; whether the python2/LDSC environment is active.\n")
  quit(status = 1)
}
res_list <- list(); bad <- list(); k <- 0
for (f in fs) {
  b <- sub("\\.log$", "", basename(f))
  m <- regmatches(b, regexec("^(.+)\\.(minusOwn|full|minusLiu)\\.r([0-9]+)$", b))[[1]]
  d <- NULL
  if (length(m) == 4) d <- parse_log(f)
  if (is.null(d)) bad[[basename(f)]] <- tail(readLines(f, warn = FALSE), 2)
  else { k <- k + 1; d$sc <- m[2]; d$arm <- m[3]; d$rep <- as.integer(m[4]); res_list[[k]] <- d }
}
cat(sprintf("LDSC logs: %d total, %d successful, %d failed\n", length(fs), k, length(bad)))
for (nm in names(bad)) {
  cat("---- failed:", nm, "(end of log):\n"); cat(paste0("  ", bad[[nm]]), sep = "\n"); cat("\n")
}
if (k == 0) {
  cat("FATAL: all LDSC runs failed (reasons above).\n")
  cat("Common causes: 1) L2DIR/LDPREFIX do not resolve to the reference panel; 2) the python2/LDSC environment is not active;\n")
  cat("          3) SNP naming after sumstats conversion does not match the reference panel (EMPTY/FMT_FAIL).\n")
  quit(status = 1)
}
res <- do.call(rbind, res_list)
res <- res[, c("sc", "arm", "rep", "h2", "h2_se", "intercept", "intercept_se")]
tr_file <- file.path(W, "pheno", "truth.tsv")
if (file.exists(tr_file)) {
  tr <- read.delim(tr_file)
  if (all(c("scenario", "rep", "h2_true") %in% names(tr))) {
    r <- match(paste(res$sc, res$rep), paste(tr$scenario, tr$rep))
    m2 <- match(res$sc, tr$scenario)
    res$h2_true <- tr$h2_true[ifelse(!is.na(r), r, m2)]
  } else {
    cat("Warning: truth.tsv lacks scenario/rep/h2_true columns, not merging truth values (h2_true=NA)\n")
    res$h2_true <- NA_real_
  }
} else res$h2_true <- NA_real_
res$bias <- res$h2 - res$h2_true
summ <- do.call(rbind, lapply(split(res, paste(res$sc, res$arm)), function(x)
  data.frame(sc = x$sc[1], arm = x$arm[1], n = nrow(x), h2_true = x$h2_true[1],
             mean_h2 = mean(x$h2), bias = mean(x$bias), rmse = sqrt(mean(x$bias^2)),
             mean_intercept = mean(x$intercept))))
summ <- summ[order(summ$sc, summ$arm), ]
write.table(summ, file.path(OUT, "ldsc_summary.txt"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("LDSC summary:\n"); print(summ, row.names = FALSE)
RS
echo "Done -> $OUT/"
