## clump2region.R <round_dir> <base_pvar> <gap_bp>
## NUM>=5 filter -> [corr-4] intervals = SP2 members only (min/max) -> overlap merging
library(data.table)
args <- commandArgs(TRUE); rdir <- args[1]
pvar_path <- args[2]; gap_bp <- as.numeric(args[3])

cl <- fread(file.path(rdir, "clumped.clumps"))
if (names(cl)[1] == "#CHROM") setnames(cl, 1, "CHROM")

mem <- lapply(cl$SP2, function(x) {
  if (is.na(x) || x %in% c("", ".", "NONE")) return(character(0))
  sub("\\(.*\\)", "", strsplit(x, ",", fixed=TRUE)[[1]])
})

## NUM = S0.001 + S0.0001 (plink2 column names; plink1.9 uses S001/S0001;
## mutually exclusive bins, index SNP not included)
if (all(c("S0.001","S0.0001") %in% names(cl))) {
  cl[, NUM := S0.001 + S0.0001]
} else if (all(c("S001","S0001") %in% names(cl))) {
  cl[, NUM := S001 + S0001]
} else {
  cl[, NUM := lengths(mem)]
}

keep <- which(cl$NUM >= 5)         # paper threshold
cl <- cl[keep]; mem <- mem[keep]
if (nrow(cl) == 0) stop("No clump with NUM>=5")

pvar <- fread(pvar_path, skip="#CHROM")
setnames(pvar, 1:5, c("CHROM","POS","ID","REF","ALT"))

rng <- rbindlist(lapply(seq_len(nrow(cl)), function(i) {
  d <- pvar[ID %in% mem[[i]]]      # [corr-4] SP2 members only, index SNP not included
  if (!nrow(d)) return(NULL)
  data.table(CHROM=d$CHROM[1], START=min(d$POS), END=max(d$POS))
}))
if (nrow(rng) == 0) stop("All clumps have empty SP2")

## Unmerged clump intervals (for cross-round accumulation, [corr-3])
fwrite(rng, file.path(rdir, "clump_intervals.bed"), sep="\t", col.names=FALSE)

## Sweep-line merging: join intervals that overlap or lie less than gap_bp apart
## (gap_bp=1 is equivalent to the paper's bedtools merge)
setorder(rng, CHROM, START)
rng[, cmax := cummax(END), by=CHROM]
rng[, grp  := cumsum(START - shift(cmax, fill=-1L) >= gap_bp), by=CHROM]
merged <- rng[, .(START=min(START), END=max(END), NCLUMP=.N),
              by=.(CHROM,grp)][, grp:=NULL]
setorder(merged, CHROM, START)

merged[, NSNP := pvar[pvar$CHROM == .BY$CHROM & pvar$POS >= START & pvar$POS <= END, .N],
       by = .(CHROM, START, END)]
fwrite(merged, file.path(rdir, "regions.bed"), sep="\t", col.names=FALSE)
cat("Clumps with NUM>=5:", nrow(cl), "; regions after merging (gap <", gap_bp, "bp):", nrow(merged), "\n")
print(merged)
