## sidak_gc.R <round_dir> -- read the GC column of the gwas_PC*.PC*.glm.linear.adjusted
## files and combine P values across PCs by Sidak
library(data.table)
rdir <- commandArgs(TRUE)[1]
fs <- list.files(rdir, pattern="\\.glm\\.linear\\.adjusted$", full.names=TRUE)
stopifnot(length(fs) >= 1)

res <- lapply(fs, function(f) {
  d <- fread(f, select=c("ID","GC"), na.strings=c("NA","NaN","."))
  if (!is.numeric(d$GC)) d[, GC := suppressWarnings(as.numeric(GC))]
  d <- d[!is.na(GC) & GC >= 0]   # [corr-6] the original GC>0 dropped the most significant SNP lost to underflow
  d[GC == 0, GC := 1e-300]       # [corr-6] underflow protection: keep its index eligibility
  pc <- regmatches(basename(f), regexpr("PC\\d+", basename(f)))
  setnames(d, "GC", pc)
  d
})

mg <- Reduce(function(x,y) merge(x, y, by="ID"), res)
pcols <- setdiff(names(mg), "ID")
k <- length(pcols)
mg[, Psidak := apply(.SD, 1, function(p) {
      p0 <- min(p)
      x <- 1 - (1 - p0)^k
      if (x == 0) x <- p0 * k    # [corr-5] underflow fallback (paper sidak.R)
      x
    }), .SDcols=pcols]
fwrite(mg[, list(ID, Psidak)], file.path(rdir, "psidak.txt"), sep="\t")
cat("Merged:", nrow(mg), "SNPs across", k, "PCs; number of SNPs with Psidak<5e-8:",
    sum(mg$Psidak < 5e-8), "\n")
