# ============================================================
# 00_prepare_regions.R -- parse the 51 unusual genomic regions from
# manuscript Table 1 and write regions.tsv with bp coordinates
#
# Table 1 stores coordinates as "chrN:s.ee-ff.gg" in Mb with two
# decimals; bp = Mb * 1e6. The published Mb values are rounded
# displays of the screen's precise bp coordinates, so reconstructed
# region intervals can differ from the original run by up to ~10 kb
# at the region edges (quantified in 04_compare_original.R).
# Usage: Rscript 00_prepare_regions.R   (paths from env.sh)
# ============================================================
suppressPackageStartupMessages(library(readxl))
suppressPackageStartupMessages(library(data.table))

table1   <- Sys.getenv("TABLE1")
results  <- Sys.getenv("RESULTS_DIR")

stopifnot(nzchar(table1), nzchar(results))

t1 <- as.data.table(read_excel(table1))
setnames(t1, make.names(names(t1)))

# Region_Mb: "chr1:45.34-46.14" -> chromosome, start bp, end bp
regions <- t1[, .(
  Index                        = as.integer(Index),
  Chromosome                   = sub("^(chr[0-9XYM]+):.*$", "\\1", Region_Mb),
  Start_bp                     = as.integer(round(as.numeric(sub("^chr[0-9XYM]+:([0-9.]+)-[0-9.]+$", "\\1", Region_Mb)) * 1e6)),
  End_bp                       = as.integer(round(as.numeric(sub("^chr[0-9XYM]+:[0-9.]+-([0-9.]+)$", "\\1", Region_Mb)) * 1e6)),
  Region_Mb,
  Size_Mb,
  Structural_annotation,
  Selection_related_annotation,
  Cross_assembly_status,
  In_Liu_catalog
)]

regions[, Region_ID := sprintf("%s:%d-%d", Chromosome, Start_bp, End_bp)]

stopifnot(nrow(regions) == 51)
stopifnot(!any(is.na(regions$Start_bp)), !any(is.na(regions$End_bp)))
stopifnot(all(regions$End_bp > regions$Start_bp))

fwrite(regions, file.path(results, "regions.tsv"), sep = "\t")
cat(sprintf("Wrote %d regions -> %s/regions.tsv\n", nrow(regions), results))
