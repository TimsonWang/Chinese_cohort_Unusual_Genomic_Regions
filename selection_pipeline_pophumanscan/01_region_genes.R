# ============================================================
# 01_region_genes.R -- annotate the 51 unusual regions with genes
# from GENCODE v47 basic (GRCh38): any-bp overlap of gene records
# with region intervals, all gene types
#
# Output mirrors the original Table S3:
#   Region_ID, Chromosome, Region_Start_GRCh38, Region_End_GRCh38,
#   N_unusual_subregions, Ensembl_gene_ID_with_version, Gene_symbol,
#   Gene_type_GENCODE_v47, Gene_Start_GRCh38, Gene_End_GRCh38,
#   Strand, Overlap_bp
# N_unusual_subregions comes from the region screen (not part of
# Table 1) and is left empty in the reconstruction.
# Usage: Rscript 01_region_genes.R   (paths from env.sh)
# ============================================================
suppressPackageStartupMessages(library(data.table))

gtf      <- Sys.getenv("GENCODE_V47_GTF")
results  <- Sys.getenv("RESULTS_DIR")
stopifnot(nzchar(gtf), nzchar(results))

regions <- fread(file.path(results, "regions.tsv"))

# ---- read GENCODE v47 basic gene records ----
gtf_dt <- fread(cmd = sprintf("zcat %s | awk '$3==\"gene\"'", shQuote(gtf)),
                header = FALSE, sep = "\t")
stopifnot(nrow(gtf_dt) > 0)
attrs <- gtf_dt[[9]]
get_attr <- function(key) {
  sub(sprintf('.*%s "([^"]*)".*', key), "\\1", attrs)
}
genes <- data.table(
  Chromosome   = gtf_dt[[1]],
  Start        = as.integer(gtf_dt[[4]]),   # GTF is 1-based inclusive
  End          = as.integer(gtf_dt[[5]]),
  Strand       = gtf_dt[[7]],
  gene_id      = get_attr("gene_id"),
  gene_name    = get_attr("gene_name"),
  gene_type    = get_attr("gene_type")
)
cat(sprintf("GENCODE v47 basic gene records: %d\n", nrow(genes)))

# ---- any-bp overlap per region ----
out_list <- vector("list", nrow(regions))
for (i in seq_len(nrow(regions))) {
  r  <- regions[i]
  ov <- genes[Chromosome == r$Chromosome & Start <= r$End_bp & End >= r$Start_bp]
  if (nrow(ov) == 0) next
  out_list[[i]] <- data.table(
    Region_ID                    = r$Region_ID,
    Chromosome                   = r$Chromosome,
    Region_Start_GRCh38          = r$Start_bp,
    Region_End_GRCh38            = r$End_bp,
    N_unusual_subregions         = NA_integer_,
    Ensembl_gene_ID_with_version = ov$gene_id,
    Gene_symbol                  = ov$gene_name,
    Gene_type_GENCODE_v47        = ov$gene_type,
    Gene_Start_GRCh38            = ov$Start,
    Gene_End_GRCh38              = ov$End,
    Strand                       = ov$Strand,
    Overlap_bp                   = pmin(ov$End, r$End_bp) - pmax(ov$Start, r$Start_bp) + 1L
  )[order(Gene_Start_GRCh38)]
}
s3 <- rbindlist(out_list, use.names = TRUE)

# region order: genomic (chromosome, start); gene order: start (as in S3)
region_order <- regions[order(Chromosome, Start_bp), Region_ID]
s3[, Region_ID := factor(Region_ID, levels = region_order)]
setorder(s3, Region_ID, Gene_Start_GRCh38)
s3[, Region_ID := as.character(Region_ID)]

# ---- summary against the manuscript numbers ----
n_rec      <- nrow(s3)
n_genes    <- uniqueN(s3$Ensembl_gene_ID_with_version)
n_pc_linc  <- s3[Gene_type_GENCODE_v47 %in% c("protein_coding", "lncRNA"), uniqueN(Ensembl_gene_ID_with_version)]
cat(sprintf("Region-gene records:            %d (manuscript: 2,786)\n", n_rec))
cat(sprintf("Unique overlapping genes:       %d\n", n_genes))
cat(sprintf("Protein-coding or lncRNA genes: %d (manuscript: 1,610)\n", n_pc_linc))

fwrite(s3, file.path(results, "tableS3_reconstructed.csv"))
cat(sprintf("Wrote %s/tableS3_reconstructed.csv\n", results))
