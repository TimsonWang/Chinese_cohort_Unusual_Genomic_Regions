# ============================================================
# 03_map_intersect.R -- map catalog genes to GRCh38 Ensembl IDs and
# intersect with the genes overlapping the 51 unusual regions
#
# Mapping: direct GENCODE v47 symbol match first; unmapped symbols are
# rescued through org.Hs.eg.db (ALIAS -> ENTREZID -> ENSEMBL).
# Intersections use version-stripped Ensembl gene IDs.
#
# East Asian evidence: a catalog record counts as East Asian if its
# population string contains an East Asian token (1000 Genomes codes
# CHB/CHS/JPT/KHV/CDX/CHD, continental ASN/EAS, or names Han, Chinese,
# Japanese, Korean, Vietnamese, East Asian). Mixed-population strings
# count when they contain such a token (e.g. "YRI-JPT-CHB-CEU"). The
# PopHumanScan abbreviation "Easia" (mostly in continent compounds such
# as "Europe-Easia") is NOT counted, matching the original tables
# (e.g. SNTG1: 6 East Asian studies, excluding PMID:19924308).
#
# Outputs (mirroring the original Tables S4/S5):
#   tableS4_reconstructed.csv  genes with published selection evidence
#   tableS5_reconstructed.csv  stringent set: protein-coding genes with
#                              East Asian evidence in >= 2 independent studies
# Usage: Rscript 03_map_intersect.R   (paths from env.sh)
# ============================================================
suppressPackageStartupMessages({library(data.table); library(org.Hs.eg.db); library(AnnotationDbi)})

gtf     <- Sys.getenv("GENCODE_V47_GTF")
results <- Sys.getenv("RESULTS_DIR")
stopifnot(nzchar(gtf), nzchar(results))

# ---- GENCODE v47 gene records ----
gtf_dt <- fread(cmd = sprintf("zcat %s | awk '$3==\"gene\"'", shQuote(gtf)),
                header = FALSE, sep = "\t")
attrs <- gtf_dt[[9]]
get_attr <- function(key) sub(sprintf('.*%s "([^"]*)".*', key), "\\1", attrs)
gencode <- data.table(
  ensembl_version = get_attr("gene_id"),
  ensembl = sub("\\..*$", "", get_attr("gene_id")),
  symbol  = get_attr("gene_name"),
  gene_type = get_attr("gene_type"),
  Chromosome = gtf_dt[[1]],
  Start = as.integer(gtf_dt[[4]]),
  End   = as.integer(gtf_dt[[5]])
)

# symbol -> Ensembl (unique matches only)
sym_map <- gencode[, .(ensembl = ensembl[1]), by = symbol][
  gencode[, .(n = uniqueN(ensembl)), by = symbol], on = "symbol"][n == 1, .(symbol, ensembl)]

# ---- catalog ----
catalog <- fread(file.path(results, "evidence_catalog.csv"))
# fread reads empty CSV fields as "" -- normalise to NA so that records
# without an Ensembl ID (PopHumanScan, Mendes) are treated as unmapped
catalog[ensembl_gene_id == "", ensembl_gene_id := NA_character_]

# direct symbol match
catalog[, ensembl_mapped := sym_map[catalog, on = .(symbol = gene_symbol), ensembl]]

# alias rescue for still-unmapped symbols (org.Hs.eg.db)
unmapped <- catalog[is.na(ensembl_mapped) & !is.na(gene_symbol), unique(gene_symbol)]
if (length(unmapped) > 0) {
  eg <- unlist(mapIds(org.Hs.eg.db, keys = unmapped, keytype = "ALIAS",
                      column = "ENTREZID", multiVals = "first"), use.names = FALSE)
  ok <- !is.na(eg)                       # NA keys would make mapIds return a list
  ens <- rep(NA_character_, length(eg))
  if (any(ok)) {
    ens[ok] <- unlist(mapIds(org.Hs.eg.db, keys = eg[ok], keytype = "ENTREZID",
                             column = "ENSEMBL", multiVals = "first"), use.names = FALSE)
  }
  alias_map <- data.table(symbol = unmapped, ensembl_alias = ens)[!is.na(ensembl_alias)]
  cat(sprintf("Alias rescue: %d of %d unmapped symbols recovered\n",
              nrow(alias_map), length(unmapped)))
  if (nrow(alias_map) > 0) {
    # fill only rows still lacking an ID
    na_idx  <- which(is.na(catalog$ensembl_mapped))
    fill_id <- alias_map$ensembl_alias[match(catalog$gene_symbol[na_idx], alias_map$symbol)]
    catalog[na_idx, ensembl_mapped := fill_id]
  }
}
cat(sprintf("Catalog genes mapped to Ensembl: %d of %d unique symbols\n",
            uniqueN(catalog[!is.na(ensembl_mapped)]$gene_symbol), uniqueN(catalog$gene_symbol)))

# ---- East Asian evidence rule ----
eas_codes <- "CHB|CHS|JPT|KHV|CDX|CHD|ASN|EAS"
eas_names <- "Han|Chinese|Japanese|Korean|Vietnamese|East[ ._-]?Asian"
catalog[, is_eas := grepl(eas_codes, population) |
          grepl(eas_names, population, ignore.case = TRUE)]

# ---- per-gene study counts ----
gene_ev <- catalog[!is.na(ensembl_mapped) & ensembl_mapped != "" & gene_symbol != ""]
gene_ev <- gene_ev[!grepl("^ENSG\\d+$", gene_symbol) | ensembl_mapped == gene_symbol]
gene_sum <- gene_ev[, .(
  N_studies_total = uniqueN(study),
  N_studies_with_East_Asian_evidence = uniqueN(study[is_eas == TRUE]),
  Evidence_sources = paste(sort(unique(source)), collapse = ";"),
  East_Asian_evidence_detail = {
    d <- .SD[is_eas == TRUE, .(study, population)]
    d <- d[!duplicated(d)]
    paste(sprintf("PMID:%s (%s)", d$study, d$population), collapse = "; ")
  }
), by = .(ensembl = ensembl_mapped)]

# ---- intersect with region genes ----
s3 <- fread(file.path(results, "tableS3_reconstructed.csv"))
s3[, ensembl := sub("\\..*$", "", Ensembl_gene_ID_with_version)]
region_genes <- s3[, .(ensembl, Gene_symbol, Gene_type_GENCODE_v47, Chromosome,
                       Gene_Start_GRCh38, Gene_End_GRCh38, Region_ID)]
region_genes <- region_genes[!duplicated(region_genes[, .(ensembl, Region_ID)])]

s4 <- region_genes[gene_sum, on = "ensembl", nomatch = NULL]
s4 <- s4[, .(
  Ensembl_gene_ID = ensembl,
  Gene_symbol = Gene_symbol[1],
  Gene_type = Gene_type_GENCODE_v47[1],
  Chromosome = Chromosome[1],
  Start_GRCh38 = Gene_Start_GRCh38[1],
  End_GRCh38 = Gene_End_GRCh38[1],
  N_studies_total,
  N_studies_with_East_Asian_evidence,
  Evidence_sources = Evidence_sources[1],
  East_Asian_evidence_detail = East_Asian_evidence_detail[1],
  Overlapping_unusual_regions = paste(sort(unique(Region_ID)), collapse = ";")
), by = ensembl]
setorder(s4, -N_studies_total, Ensembl_gene_ID)

# number of distinct regions harbouring evidence genes (explode the
# semicolon-joined per-gene lists before counting)
n_regions_s4 <- uniqueN(unlist(strsplit(s4$Overlapping_unusual_regions, ";", fixed = TRUE)))
cat(sprintf("Genes with evidence overlapping the 51 regions: %d (manuscript: 447)\n", nrow(s4)))
cat(sprintf("Regions harbouring them: %d (manuscript: 40)\n", n_regions_s4))
fwrite(s4, file.path(results, "tableS4_reconstructed.csv"))

# ---- stringent set: protein-coding, >= 2 East Asian studies ----
s5 <- s4[Gene_type == "protein_coding" & N_studies_with_East_Asian_evidence >= 2]
s5 <- s5[, .(Ensembl_gene_ID, Gene_symbol, Chromosome, Start_GRCh38, End_GRCh38,
             N_studies_total, N_studies_with_East_Asian_evidence,
             Evidence_sources, Overlapping_unusual_regions, East_Asian_evidence_detail)]
setorder(s5, -N_studies_total, Ensembl_gene_ID)
n_regions_s5 <- uniqueN(unlist(strsplit(s5$Overlapping_unusual_regions, ";", fixed = TRUE)))
cat(sprintf("Stringent set (protein-coding, >=2 East Asian studies): %d genes (manuscript: 43), %d regions (manuscript: 15)\n",
            nrow(s5), n_regions_s5))
fwrite(s5, file.path(results, "tableS5_reconstructed.csv"))

# ---- spot checks against the manuscript ----
cat("\n-- spot checks --\n")
# known East Asian selection loci: verify the catalog mapping recovers them
# (they lie outside the 51 unusual regions, so they cannot appear in S4/S5)
for (g in c("EPAS1", "LCT", "EDAR")) {
  hit <- catalog[gene_symbol == g & !is.na(ensembl_mapped)]
  if (nrow(hit)) cat(sprintf("%s: mapped to %s, %d record(s) from %d study(ies) [%s]\n",
                             g, hit$ensembl_mapped[1], nrow(hit), uniqueN(hit$study),
                             paste(sort(unique(hit$source)), collapse = ";")))
  else cat(sprintf("%s: not recovered in the mapped catalog\n", g))
}
for (g in c("SNTG1", "HEXA")) {
  hit <- s4[Gene_symbol == g]
  if (nrow(hit)) cat(sprintf("%s: %d studies total / %d East Asian (manuscript: SNTG1 9/6, HEXA 7/3)\n",
                             g, hit$N_studies_total, hit$N_studies_with_East_Asian_evidence))
}
