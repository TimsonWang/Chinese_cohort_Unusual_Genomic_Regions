#!/usr/bin/env Rscript
## =====================================================================
## plot_smcpp.R
##
## Plot SMC++ effective-population-size history on log-log axes,
## styled after the reference figure: x = Time (kya), y = Ne (x10^4).
## The piecewise-constant SMC++ history is drawn as a smooth curve
## (monotone cubic / PCHIP through epoch midpoints, cf. `smc++ plot -c`).
##
## Usage:
##   Rscript plot_smcpp_ne.R [input.csv] [outdir]
##
##   input.csv : SMC++ `smc++ plot --csv` output
##               (columns: label, x, y, plot_type, plot_num;
##                x in generations, y in diploid individuals)
##   outdir    : output directory for smcpp_ne_plot.png/.svg (default ".")
## =====================================================================

suppressPackageStartupMessages(library(ggplot2))

args      <- commandArgs(trailingOnly = TRUE)
input_csv <- if (length(args) >= 1) args[1] else "rep_2.csv"
outdir    <- if (length(args) >= 2) args[2] else "."

gen_time  <- 29            # years per generation (user-specified)
x_lim     <- c(1, 1000)    # kya, fixed to reference figure
y_lim     <- c(0.1, 20)    # Ne x10^4, fixed to reference figure

## ---- read & transform -------------------------------------------------
d <- read.csv(input_csv)

## Anchor epochs to the axis edges. The SMC++ history is piecewise
## constant, so the first epoch (starting at generation 0, which cannot
## be drawn on a log axis) is drawn from the left edge, and the final
## epoch (extending to +Inf) is anchored at the right edge.
d$x[d$x == 0] <- x_lim[1] * 1000 / gen_time          # 1 kya in generations
x_right <- x_lim[2] * 1000 / gen_time                # 1000 kya in generations
if (max(d$x) < x_right)
  d <- rbind(d, data.frame(label    = d$label[1], x = x_right,
                           y        = tail(d$y, 1), plot_type = "path",
                           plot_num = tail(d$plot_num, 1)))

d$time_kya <- d$x * gen_time / 1000     # generations -> kya
d$ne       <- d$y / 1e4                 # Ne in units of 10^4

## ---- smooth the step history ------------------------------------------
## Epochs = runs of constant y. Take each epoch's midpoint on the log
## time axis and interpolate with a monotone cubic (PCHIP): smooth,
## passes through every epoch level, and cannot overshoot.
seg_id <- rep(seq_along(rle(d$ne)$lengths), rle(d$ne)$lengths)
segs <- do.call(rbind, lapply(split(d, seg_id), function(g)
  data.frame(x0 = min(g$time_kya), x1 = max(g$time_kya), ne = g$ne[1])))
kx <- c(x_lim[1], sqrt(segs$x0 * segs$x1), x_lim[2])  # log-space midpoints
ky <- c(segs$ne[1], segs$ne, tail(segs$ne, 1))
f  <- splinefun(log10(kx), log10(ky), method = "monoH.FC")
xg <- seq(log10(x_lim[1]), log10(x_lim[2]), length.out = 600)
smooth <- data.frame(time_kya = 10^xg, ne = 10^f(xg))

## ---- plot --------------------------------------------------------------
p <- ggplot(smooth, aes(x = time_kya, y = ne, colour = "Average")) +
  geom_line(linewidth = 1.2) +
  ## for the exact (unsmoothed) SMC++ step history, replace the line above with:
  ## geom_step(data = d, direction = "hv", linewidth = 1.2) +
  scale_colour_manual(values = c(Average = "#F00000"), name = NULL) +
  scale_x_log10(limits = x_lim, breaks = c(1, 10, 100, 1000)) +
  scale_y_log10(limits = y_lim, breaks = c(0.1, 1, 10, 20),
                labels = c("0.1", "1", "10", "20")) +
  annotation_logticks(sides = "bl", colour = "black") +
  labs(x = "Time (kya)",
       y = expression("Effective population size (" * x * 10^4 * ")")) +
  theme_bw(base_size = 15, base_family = "Liberation Sans") +
  theme(
    panel.grid          = element_blank(),
    panel.border        = element_rect(colour = "black", fill = NA, linewidth = 1.1),
    axis.text           = element_text(colour = "black"),
    axis.ticks          = element_line(colour = "black"),
    legend.position     = c(0.5, 0.98),
    legend.justification = c(0.5, 1),
    legend.background   = element_blank(),
    legend.key          = element_blank(),
    legend.text         = element_text(size = 13)
  )

ggsave(file.path(outdir, "smcpp_ne_plot.png"), p,
       width = 5.2, height = 4.6, dpi = 300)
ggsave(file.path(outdir, "smcpp_ne_plot.svg"), p,
       width = 5.2, height = 4.6, device = svglite::svglite)

cat("Saved:", file.path(outdir, "smcpp_ne_plot.png"), "and .svg\n")

