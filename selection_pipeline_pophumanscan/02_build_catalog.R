# ============================================================
# 02_build_catalog.R -- build the gene-level literature-curated
# positive-selection evidence catalog from PopHumanScan Table S2
# (123,301 region-level records cross-referenced from 268
# publications, 1954-2018):
#
#   multi-gene records are split on ",", records without a gene
#   ("-" placeholder) are dropped -> 21,368 gene-level records
#   from 263 studies; study = PubmedID
#
# Output: results/evidence_catalog.csv
#   source, study, gene_symbol, ensembl_gene_id, population, statistic
# Usage: Rscript 02_build_catalog.R   (paths from env.sh)
# ============================================================
suppressPackageStartupMessages({library(data.table); library(readxl)})

ph_x   <- Sys.getenv("POPHUMANSCAN_XLSX")
results <- Sys.getenv("RESULTS_DIR")
stopifnot(nzchar(ph_x), nzchar(results))

# split a comma-separated gene column into long format, one row per gene,
# recycling all other columns (by-group, so rows stay aligned)
split_long <- function(d, gene_col) {
  d[, .(gene_symbol = trimws(unlist(strsplit(get(gene_col), ",", fixed = TRUE)))),
    by = setdiff(names(d), gene_col)]
}

# ---- PopHumanScan ----
ph <- as.data.table(read_excel(ph_x, sheet = "Candidate regions extracted", col_types = "text"))
setnames(ph, make.names(names(ph)))
stopifnot(all(c("PubmedID", "Population", "Statistic", "Gene") %in% names(ph)))
ph <- ph[, .(study = as.character(PubmedID), population = Population,
             statistic = Statistic, gene = Gene)]
ph_long <- split_long(ph, "gene")[gene_symbol != "-" & gene_symbol != ""]
ph_long[, source := "PopHumanScan"]
ph_long[, ensembl_gene_id := NA_character_]
cat(sprintf("PopHumanScan: %d gene-level records, %d studies (manuscript: 21,368 records)\n",
            nrow(ph_long), uniqueN(ph_long$study)))

catalog <- ph_long
setcolorder(catalog, c("source", "study", "gene_symbol", "ensembl_gene_id", "population", "statistic"))
fwrite(catalog, file.path(results, "evidence_catalog.csv"))
cat(sprintf("Total catalog: %d records, %d studies -> %s/evidence_catalog.csv\n",
            nrow(catalog), uniqueN(catalog$study), results))
