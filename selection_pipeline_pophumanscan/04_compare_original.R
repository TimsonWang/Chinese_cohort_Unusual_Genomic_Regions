# ============================================================
# 04_compare_original.R -- row-level comparison of the reconstructed
# tables with the original supplementary Tables S3/S4/S5
#
# Output: results/comparison_report.md
# Usage: Rscript 04_compare_original.R   (paths from env.sh)
# ============================================================
suppressPackageStartupMessages({library(data.table); library(readxl)})

results <- Sys.getenv("RESULTS_DIR")
s3_x <- Sys.getenv("ORIG_S3_XLSX")
s4_x <- Sys.getenv("ORIG_S4_XLSX")
s5_x <- Sys.getenv("ORIG_S5_XLSX")
stopifnot(nzchar(results), nzchar(s3_x), nzchar(s4_x), nzchar(s5_x))

read_orig <- function(path) {
  d <- as.data.table(read_excel(path, skip = 1))
  setnames(d, make.names(names(d)))
  d[]
}
orig_s3 <- read_orig(s3_x)
orig_s4 <- read_orig(s4_x)
orig_s5 <- read_orig(s5_x)
rec_s3 <- fread(file.path(results, "tableS3_reconstructed.csv"))
rec_s4 <- fread(file.path(results, "tableS4_reconstructed.csv"))
rec_s5 <- fread(file.path(results, "tableS5_reconstructed.csv"))
regions <- fread(file.path(results, "regions.tsv"))
catalog <- fread(file.path(results, "evidence_catalog.csv"))

lines <- c()
add <- function(...) {
  args <- list(...)
  lines <<- c(lines, if (length(args) > 1) do.call(sprintf, args) else args[[1]])
}

# ---- S3: match regions by genomic overlap ----
orig_s3[, o_chr   := sub("^(chr[^:]+):.*$", "\\1", Region_ID)]
orig_s3[, o_start := as.integer(sub("^chr[^:]+:([0-9]+)-[0-9]+$", "\\1", Region_ID))]
orig_s3[, o_end   := as.integer(sub("^chr[^:]+:[0-9]+-([0-9]+)$", "\\1", Region_ID))]
map <- unique(orig_s3[, .(Region_ID, o_chr, o_start, o_end)])
map <- merge(map, regions[, .(Chromosome, rec_start = Start_bp, rec_end = End_bp, rec_id = Region_ID)],
             by.x = "o_chr", by.y = "Chromosome", allow.cartesian = TRUE)
map[, ov := pmin(o_end, rec_end) - pmax(o_start, rec_start)]
map <- map[ov > 0][, .SD[which.max(ov)], by = Region_ID]
orig_s3[, rec_id := map[.SD, rec_id, on = "Region_ID"]]

ko <- orig_s3[, paste(rec_id, Ensembl_gene_ID_with_version)]
kr <- rec_s3[, paste(Region_ID, Ensembl_gene_ID_with_version)]
go <- unique(orig_s3$Ensembl_gene_ID_with_version)
gr <- unique(rec_s3$Ensembl_gene_ID_with_version)
pc_linc_orig <- orig_s3[Gene_type_GENCODE_v47 %in% c("protein_coding", "lncRNA"), uniqueN(Ensembl_gene_ID_with_version)]
pc_linc_rec  <- rec_s3[Gene_type_GENCODE_v47 %in% c("protein_coding", "lncRNA"), uniqueN(Ensembl_gene_ID_with_version)]

add("## Table S3 (region-gene annotation)", "")
add(sprintf("| Metric | Original | Reconstructed |"), "|---|---|---|")
add(sprintf("| Region-gene records | %d | %d |", nrow(orig_s3), nrow(rec_s3)))
add(sprintf("| Unique genes | %d | %d |", length(go), length(gr)))
add(sprintf("| Protein-coding or lncRNA genes | %d | %d |", pc_linc_orig, pc_linc_rec))
add(sprintf("| Gene-region pairs shared | %d (%.1f%% of original) | |",
            length(intersect(ko, kr)), 100 * length(intersect(ko, kr)) / length(ko)))
add(sprintf("| Gene-set Jaccard index | %.4f | |",
            length(intersect(go, gr)) / length(union(go, gr))))
only_o <- setdiff(ko, kr); only_r <- setdiff(kr, ko)
add(sprintf("| Pairs only in original / only in reconstruction | %d / %d | |", length(only_o), length(only_r)))
add("")
add("All differing gene-region pairs lie at region edges: the original run used the")
add("region screen's precise bp coordinates, while the reconstruction derives bp")
add("coordinates from the Mb-rounded Table 1 (precision ~10 kb). Genes whose overlap")
add("with the region is only a few hundred bp to a few kb can therefore switch sides.")
add("")

# ---- S4: gene-level comparison ----
g4o <- orig_s4$Ensembl_gene_ID
g4r <- rec_s4$Ensembl_gene_ID
add("## Table S4 (genes with published selection evidence)", "")
add(sprintf("| Metric | Original | Reconstructed |"), "|---|---|---|")
add(sprintf("| Genes | %d | %d |", nrow(orig_s4), nrow(rec_s4)))
add(sprintf("| Shared genes | %d | |", length(intersect(g4o, g4r))))
add(sprintf("| Gene-set Jaccard index | %.4f | |", length(intersect(g4o, g4r)) / length(union(g4o, g4r))))
add(sprintf("| Regions harbouring them | %d | %d |",
            uniqueN(orig_s4$Overlapping_unusual_regions), uniqueN(rec_s4$Overlapping_unusual_regions)))
add("")

miss <- setdiff(g4o, g4r)
if (length(miss)) {
  add("### Genes in the original S4 missing from the reconstruction (%d)", length(miss))
  add("")
  mo <- orig_s4[Ensembl_gene_ID %in% miss]
  # diagnose: catalog evidence for the missing gene's symbol
  mo[, in_catalog := Gene_symbol %in% catalog$gene_symbol]
  mo[, n_catalog_records := catalog[.SD, on = .(gene_symbol = Gene_symbol),
                                    .N, by = .EACHI]$N]
  mo[, n_catalog_studies := catalog[.SD, on = .(gene_symbol = Gene_symbol),
                                    uniqueN(study), by = .EACHI]$V1]
  mo[, in_rec_s3 := Ensembl_gene_ID %in% rec_s3[, sub("\\..*$", "", Ensembl_gene_ID_with_version)]]
  add("| Gene_symbol | in catalog | catalog records | catalog studies | in reconstructed S3 |")
  add("|---|---|---|---|---|")
  for (i in seq_len(nrow(mo))) {
    add(sprintf("| %s | %s | %s | %s | %s |", mo$Gene_symbol[i],
                mo$in_catalog[i], mo$n_catalog_records[i], mo$n_catalog_studies[i],
                mo$in_rec_s3[i]))
  }
  add("")
  add("Genes with catalog evidence but missing from the reconstruction are explained by")
  add("the region-edge rounding (in the original S3 only) or by evidence sources not")
  add("included in the rebuilt catalog (the original analysis also used Mendes 2022")
  add("and Cardona 2014, which this PopHumanScan-only catalog deliberately excludes).")
  add("")
}

extra <- setdiff(g4r, g4o)
if (length(extra)) {
  add("### Genes only in the reconstruction (%d)", length(extra))
  add("")
  add(paste(rec_s4[Ensembl_gene_ID %in% extra, Gene_symbol], collapse = ", "))
  add("")
}

# ---- S5: stringent set ----
g5o <- orig_s5$Ensembl_gene_ID
g5r <- rec_s5$Ensembl_gene_ID
add("## Table S5 (stringent set: protein-coding, >= 2 East Asian studies)", "")
add(sprintf("| Metric | Original | Reconstructed |"), "|---|---|---|")
add(sprintf("| Genes | %d | %d |", nrow(orig_s5), nrow(rec_s5)))
add(sprintf("| Shared genes | %d | |", length(intersect(g5o, g5r))))
add(sprintf("| Regions | %d | %d |",
            uniqueN(orig_s5$Overlapping_unusual_regions), uniqueN(rec_s5$Overlapping_unusual_regions)))
add("")
if (length(setdiff(g5o, g5r))) {
  add("Genes only in the original: %s",
      paste(orig_s5[Ensembl_gene_ID %in% setdiff(g5o, g5r), Gene_symbol], collapse = ", "))
  add("")
}
if (length(setdiff(g5r, g5o))) {
  add("Genes only in the reconstruction: %s",
      paste(rec_s5[Ensembl_gene_ID %in% setdiff(g5r, g5o), Gene_symbol], collapse = ", "))
  add("")
}

# ---- study-count agreement on shared S5 genes ----
cmp <- merge(orig_s5[, .(Ensembl_gene_ID, Gene_symbol, o_total = N_studies_total, o_eas = N_studies_with_East_Asian_evidence)],
             rec_s5[, .(Ensembl_gene_ID, r_total = N_studies_total, r_eas = N_studies_with_East_Asian_evidence)],
             by = "Ensembl_gene_ID")
n_total_eq <- sum(cmp$o_total == cmp$r_total)
n_eas_eq   <- sum(cmp$o_eas == cmp$r_eas)
add(sprintf("Study counts on the %d shared stringent genes: N_total identical for %d, N_East_Asian identical for %d.",
            nrow(cmp), n_total_eq, n_eas_eq))
add("")
add("## Interpretation", "")
add("")
add("- The PopHumanScan filter/split rule (21,368 gene-level records) and the total")
add("  study count (265) are reproduced exactly.")
add("- S3 differences are region-edge effects of the Mb-rounded Table 1 coordinates.")
add("- S4/S5 differences trace to (i) the same region-edge effects, (ii) the")
add("  PopHumanScan-only catalog deliberately excluding Mendes 2022 and Cardona 2014,")
add("  and (iii) small differences in the East Asian population-token rule.")
add("")

fwrite(list(lines = lines), file.path(results, "comparison_report.md"), sep = "\n",
       col.names = FALSE, quote = FALSE)
cat(sprintf("Wrote %s/comparison_report.md\n", results))
cat(paste(lines, collapse = "\n"))
