## make_excl.R <base_pvar> <regions_bed> <out_txt> -- exclusion list of SNPs
## inside the accumulated regions
library(data.table)
args <- commandArgs(TRUE)
pvar <- fread(args[1], skip="#CHROM"); setnames(pvar, 1:5, c("CHROM","POS","ID","REF","ALT"))
reg  <- fread(args[2], header=FALSE, col.names=c("CHROM","START","END"))
excl <- unique(pvar[reg, .(ID), on=.(CHROM=CHROM, POS>=START, POS<=END), nomatch=NULL])
fwrite(excl, args[3], col.names=FALSE)
cat("Excluded SNPs:", nrow(excl), "\n")
