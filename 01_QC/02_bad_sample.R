## 02_bad_sample.R -- build the sample-exclusion list for the sample-QC step.
## Run from the QC working directory: reads 02_sample_missing.smiss and
## 02_sample_het.het, writes 02_bad_samples.list (FID IID per line, no header).
## Rules: missingness F_MISS > 0.05; heterozygosity coefficient F outside
## mean +/- 3 SD (two-sided).
library(data.table)
miss <- fread("02_sample_missing.smiss")
het  <- fread("02_sample_het.het")

bad1 <- miss$IID[miss$F_MISS > 0.05]
f <- het$F
bad2 <- het$IID[abs(f - mean(f, na.rm=TRUE)) > 3*sd(f, na.rm=TRUE)]

bad <- union(bad1, bad2)
fid <- miss[["#FID"]][match(bad, miss$IID)]   ## take FID by column name ("#FID")
write.table(data.frame(fid, bad), "02_bad_samples.list",
            quote=FALSE, row.names=FALSE, col.names=FALSE)
cat("Removed by missingness:", length(bad1), "; by heterozygosity:", length(bad2),
    "; total:", length(bad), "\n")
