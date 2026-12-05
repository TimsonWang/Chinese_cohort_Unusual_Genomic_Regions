# 02_figure3.R
#
# Figure 3: reproducibility of GRCh38 unusual regions across three reference
# assemblies. Three horizontal tracks (CHM13 top, GRCh38 middle, CN1 bottom)
# over concatenated chromosomes 1-22 (GRCh38 primary assembly coordinates).
#
#   - GRCh38 track (middle): one bar per input region.
#       blue : reproduced with strict overlap in at least one of CHM13 / CN1
#       orange: no strict overlap, but at least one assembly reproduces the
#               region shifted by <= SHIFT_MB
#       red  : reproduced by neither assembly (candidate GRCh38 assembly problem)
#   - CHM13 / CN1 tracks: bars drawn at the lifted-back block positions.
#       blue : block overlaps the GRCh38 region
#       orange: block lies within SHIFT_MB of the region (shifted)
#       nothing when the region was not reproduced by that assembly.
#
# Usage:
#   Rscript scripts/02_figure3.R \
#     --summary results/replication_summary.tsv \
#     --chm13   data/chm13_to_hg38.tsv \
#     --cn1     data/cn1_to_hg38.tsv \
#     --out-prefix results/Figure3

suppressMessages(library(optparse))
suppressMessages(library(ggplot2))

option_list <- list(
  make_option("--summary", default = "results/replication_summary.tsv"),
  make_option("--chm13",   default = "data/chm13_to_hg38.tsv"),
  make_option("--cn1",     default = "data/cn1_to_hg38.tsv"),
  make_option("--out-prefix", default = "results/Figure3", dest = "out_prefix"),
  make_option("--shift-mb", default = 1, dest = "shift_mb")
)
opt <- parse_args(OptionParser(option_list = option_list))
SHIFT_BP <- as.numeric(opt$shift_mb) * 1e6

# GRCh38 (primary assembly) chromosome lengths, chr1-chr22
CHR_LEN <- c(chr1 = 248956422, chr2 = 242193529, chr3 = 198295559,
             chr4 = 190214555, chr5 = 181538259, chr6 = 170805979,
             chr7 = 159345973, chr8 = 145138636, chr9 = 138394717,
             chr10 = 133797422, chr11 = 135086622, chr12 = 133275309,
             chr13 = 114364328, chr14 = 107043718, chr15 = 101991189,
             chr16 = 90338398, chr17 = 83257441, chr18 = 80373285,
             chr19 = 58617616, chr20 = 64444167, chr21 = 46709983,
             chr22 = 50818468)
GAP <- 0  # no inter-chromosome gap; chromosomes are separated by alternating panel fill

# concatenated coordinates: offset per chromosome
offsets <- c(0, cumsum(CHR_LEN + GAP)[-length(CHR_LEN)])
names(offsets) <- names(CHR_LEN)
to_x <- function(chr, pos) as.numeric(offsets[paste0("chr", sub("^chr", "", chr))]) + pos

COL <- c(overlap = "#1F77B4", Shifted = "#FF7F0E", No = "#D62728")

# ---- inputs ----
summary_df <- read.delim(opt$summary, stringsAsFactors = FALSE)
summary_df$chr <- paste0("chr", sub("^chr", "", summary_df$chr))

read_blocks <- function(path) {
  x <- read.delim(path, header = FALSE, stringsAsFactors = FALSE)
  data.frame(chr = paste0("chr", x[[1]]), start = as.numeric(x[[2]]),
             end = as.numeric(x[[3]]), stringsAsFactors = FALSE)
}
blocks_chm13 <- read_blocks(opt$chm13)
blocks_cn1   <- read_blocks(opt$cn1)

# ---- GRCh38 middle track ----
grc38 <- summary_df
grc38$color <- ifelse(grc38$Replicate_in_chm13 == "overlap" | grc38$Replicate_in_cn1 == "overlap", "overlap",
               ifelse(grc38$Replicate_in_chm13 == "Shifted" | grc38$Replicate_in_cn1 == "Shifted", "Shifted", "No"))
grc38$x    <- to_x(grc38$chr, grc38$start)
grc38$xend <- to_x(grc38$chr, grc38$end)

# ---- CHM13 / CN1 tracks: blocks that overlap (blue) or are nearest (orange) ----
track_blocks <- function(summary_df, blocks, asm_col) {
  do.call(rbind, lapply(seq_len(nrow(summary_df)), function(i) {
    r <- summary_df[i, ]
    b <- blocks[blocks$chr == r$chr, ]
    if (nrow(b) == 0 || r[[asm_col]] == "No") return(NULL)
    ov <- b$start <= r$end & b$end >= r$start
    if (r[[asm_col]] == "overlap") {
      sel <- b[ov, , drop = FALSE]; sel$color <- "overlap"
    } else {  # Shifted: draw only the nearest block
      dist <- ifelse(b$end < r$start, r$start - b$end,
              ifelse(b$start > r$end, b$start - r$end, 0))
      sel <- b[which.min(dist), , drop = FALSE]; sel$color <- "Shifted"
    }
    data.frame(chr = r$chr, x = to_x(sel$chr, sel$start), xend = to_x(sel$chr, sel$end),
               color = sel$color, stringsAsFactors = FALSE)
  }))
}
chm13_bars <- track_blocks(summary_df, blocks_chm13, "Replicate_in_chm13")
cn1_bars   <- track_blocks(summary_df, blocks_cn1,   "Replicate_in_cn1")

# ---- chromosome background panels (alternating, fixed fill - no aes) ----
panels <- data.frame(
  chr = names(CHR_LEN),
  xmin = unname(offsets), xmax = unname(offsets + CHR_LEN),
  fill = ifelse(seq_along(CHR_LEN) %% 2 == 0, "#E8E6E1", "white"),
  stringsAsFactors = FALSE)
X_END <- max(offsets + CHR_LEN)

# track layout (y): CHM13 top, GRCh38 middle, CN1 bottom
TRACK_H <- 0.8
tracks <- data.frame(name = c("CHM13", "GRCh38", "CN1"),
                     y = c(3, 2, 1))

# per-chromosome alternating fill inside each track (as in the reference figure)
track_panels <- do.call(rbind, lapply(seq_len(nrow(tracks)), function(i) {
  data.frame(xmin = unname(offsets), xmax = unname(offsets + CHR_LEN),
             ymin = tracks$y[i] - TRACK_H / 2, ymax = tracks$y[i] + TRACK_H / 2,
             fill = ifelse(seq_along(CHR_LEN) %% 2 == 0, "#ECEAE4", "white"))
}))

p <- ggplot() +
  # chromosome segments inside the tracks (fixed fill, outside aes)
  geom_rect(data = track_panels,
            aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
            fill = track_panels$fill, color = NA) +
  # strip borders on top (outline only)
  geom_rect(data = tracks, aes(xmin = -GAP / 2, xmax = X_END + GAP / 2,
                               ymin = y - TRACK_H / 2, ymax = y + TRACK_H / 2),
            fill = NA, color = "black", linewidth = 0.3) +
  # bars
  geom_rect(data = chm13_bars, aes(xmin = x, xmax = xend, ymin = 3 - TRACK_H / 2, ymax = 3 + TRACK_H / 2, fill = color)) +
  geom_rect(data = grc38,      aes(xmin = x, xmax = xend, ymin = 2 - TRACK_H / 2, ymax = 2 + TRACK_H / 2, fill = color)) +
  geom_rect(data = cn1_bars,   aes(xmin = x, xmax = xend, ymin = 1 - TRACK_H / 2, ymax = 1 + TRACK_H / 2, fill = color)) +
  scale_fill_manual(name = NULL, values = COL,
                    labels = c(overlap = "Reproduced (strict overlap)",
                               Shifted = "Reproduced (shifted)",
                               No = "Not reproduced (assembly problem)"),
                    breaks = c("overlap", "Shifted", "No")) +
  # track labels
  geom_text(data = tracks, aes(x = -0.012 * sum(CHR_LEN), y = y, label = name), hjust = 1, size = 3.2) +
  # chromosome labels
  geom_text(data = panels, aes(x = (xmin + xmax) / 2, y = 0.3, label = seq_len(22)), size = 2.6, color = "grey30") +
  scale_x_continuous(expand = expansion(mult = c(0.09, 0.01))) +
  scale_y_continuous(limits = c(0, 3.6), expand = c(0, 0)) +
  labs(x = NULL, y = NULL) +
  theme_minimal(base_size = 11) +
  theme(
    axis.text = element_blank(), axis.ticks = element_blank(),
    panel.grid = element_blank(),
    legend.position = "top", legend.justification = "left",
    legend.text = element_text(size = 9),
    plot.margin = margin(5, 10, 5, 2)
  )

dir.create(dirname(opt$out_prefix), showWarnings = FALSE, recursive = TRUE)
ggsave(paste0(opt$out_prefix, ".png"), p, width = 10, height = 3.2, dpi = 300, bg = "white")
ggsave(paste0(opt$out_prefix, ".svg"), p, width = 10, height = 3.2)
cat("wrote", paste0(opt$out_prefix, ".png"), "and", paste0(opt$out_prefix, ".svg"), "\n")
