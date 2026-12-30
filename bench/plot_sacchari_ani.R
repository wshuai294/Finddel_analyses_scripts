#!/usr/bin/env Rscript
# Fig2_supp_sacchari_ani: pairwise ANI (a, lower triangle) and aligned fraction (b, full matrix; row genome = query,
# column genome = reference) of the six curated Saccharibacteria A genomes. Reads ONLY the source data CSV written by
# bench/sacchari_ani_data.py (one row per ordered pair). The length of every genome stands under its name on the rows of
# panel a (grey). Style: every text 7 pt Arial, panel letters 9 pt bold, 183 mm wide; rounded cells (ggforce), one
# light single-hue ramp per panel (towards the Okabe-Ito blue in a, the Okabe-Ito vermillion in b), light enough that
# every number is black; the diagonal (a genome against itself) is an empty grey cell.
#
# usage: /home/shuaiw/miniconda3/envs/r_env/bin/Rscript bench/plot_sacchari_ani.R

suppressPackageStartupMessages({library(ggplot2); library(patchwork); library(grid); library(ggforce)})

args <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("^--file=", "", args[grep("^--file=", args)])))
outdir <- file.path(here, "figures/paper_final_v2/fig2_indel_landscape")
stem <- "Fig2_supp_sacchari_ani"
src <- file.path(outdir, "source_data", paste0(stem, "_source_data.csv"))

FONT <- "Arial"; PT <- 7; LETTER <- 9
LEFT <- 21                             # mm left of panel a for the genome names and lengths
HALF <- 0.465                          # half side of a cell (cells are 1 apart: a narrow gap between them)
RADIUS <- unit(1.1, "mm")
GREY <- "#F2F2F2"
COLS_A <- c("#DCE9F5", "#B0CFE8", "#6FA8D6")      # low to high, tints of the Okabe-Ito blue
COLS_B <- c("#FDF0E6", "#F7C7A3", "#EC9560")      # low to high, tints of the Okabe-Ito vermillion

d <- read.csv(src, stringsAsFactors = FALSE)
names_ <- unique(d$query_name)
n <- length(names_)
len <- setNames(d$query_length_bp[match(names_, d$query_name)], names_)
short <- sub("^Sacchari ", "", names_)
d$i <- match(d$query_name, names_); d$j <- match(d$reference_name, names_)
stopifnot(all(abs(d$ani_percent - d$ani_percent[match(paste(d$j, d$i), paste(d$i, d$j))]) < 5e-4))   # a is symmetric

base <- theme_void(base_size = PT, base_family = FONT) +
  theme(text = element_text(size = PT, family = FONT, colour = "black"),
        axis.text.x = element_text(size = PT, colour = "black", margin = margin(t = 1.5)),
        axis.text.y = element_text(size = PT, colour = "black", hjust = 1, margin = margin(r = 2)),
        axis.title.x = element_text(size = PT, margin = margin(t = 3)),
        axis.title.y = element_text(size = PT, angle = 90, margin = margin(r = 3)),
        legend.title = element_text(size = PT), legend.text = element_text(size = PT),
        plot.tag = element_text(size = LETTER, face = "bold", family = FONT),
        plot.tag.position = c(0, 1), plot.margin = margin(4, 2, 1, 2))

# the four corners of every cell (geom_shape rounds them)
corners <- function(df) {
  k <- seq_len(nrow(df))
  out <- df[rep(k, each = 4), , drop = FALSE]
  out$x <- out$j + rep(c(-1, 1, 1, -1), length(k)) * HALF
  out$y <- out$i + rep(c(-1, -1, 1, 1), length(k)) * HALF
  out$cell <- rep(k, each = 4)
  out
}
diag_df <- corners(data.frame(i = seq_len(n), j = seq_len(n)))
cells <- function(df, value, fmt) {
  df$v <- df[[value]]
  df$lab <- sprintf(fmt, df$v)
  if ("exact" %in% names(df)) df$lab[df$exact] <- "100"      # no mismatch at all: written without decimals
  list(geom_shape(data = diag_df, aes(x, y, group = cell), fill = GREY, radius = RADIUS),
       geom_shape(data = corners(df), aes(x, y, group = cell, fill = v), radius = RADIUS),
       geom_text(data = df, aes(j, i, label = lab), size = PT / .pt, family = FONT, colour = "black"),
       scale_x_continuous(breaks = seq_len(n), labels = short),
       coord_fixed(xlim = c(0.5, n + 0.5), ylim = c(n + 0.5, 0.5), expand = FALSE, clip = "off"))
}
bar <- function(horizontal) if (horizontal)
  guide_colourbar(direction = "horizontal", title.position = "top", barwidth = unit(27, "mm"), barheight = unit(2, "mm"),
                  ticks = FALSE, frame.colour = NA) else
  guide_colourbar(barwidth = unit(2, "mm"), barheight = unit(27, "mm"), ticks = FALSE, frame.colour = NA)

# a: ANI, lower triangle; the row labels carry the genome lengths, the colour bar sits in the empty upper corner
da <- d[d$i > d$j, ]; da$exact <- da$mismatch_bp == 0
pa <- ggplot() + cells(da, "ani_percent", "%.4f") + labs(x = NULL, y = NULL) +
  scale_y_reverse(breaks = seq_len(n)) +
  annotate("text", x = 0.5 - 0.15, y = seq_len(n) - 0.17, label = names_, hjust = 1, size = PT / .pt, family = FONT) +
  annotate("text", x = 0.5 - 0.15, y = seq_len(n) + 0.17, label = paste(format(len, big.mark = ","), "bp"), hjust = 1,
           size = PT / .pt, family = FONT, colour = "grey45") +
  scale_fill_gradientn(colours = COLS_A, limits = c(99.995, 100), breaks = c(99.995, 99.9975, 100),
                       labels = c("99.995", "99.9975", "100"), name = "ANI (%)", guide = bar(TRUE)) +
  base + theme(legend.position = c(0.975, 0.99), legend.justification = c(1, 1), axis.text.y = element_blank(),
               plot.margin = margin(4, 2, 1, LEFT, unit = "mm"))

# b: aligned fraction, the full matrix
pb <- ggplot() + cells(d, "aligned_fraction_percent", "%.2f") +
  scale_y_reverse(breaks = seq_len(n), labels = short) +
  scale_fill_gradientn(colours = COLS_B, limits = c(94, 100), breaks = seq(94, 100, 2), name = "Aligned\nfraction (%)",
                       guide = bar(FALSE)) +
  labs(x = "Reference genome", y = "Query genome") + base + theme(legend.position = "right")

fig <- pa + pb + plot_layout(widths = c(1, 1)) + plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(size = LETTER, face = "bold", family = FONT))
W <- 183; H <- 83
cairo_pdf(file.path(outdir, paste0(stem, ".pdf")), width = W / 25.4, height = H / 25.4, family = FONT); print(fig); invisible(dev.off())
png(file.path(outdir, paste0(stem, ".png")), width = W, height = H, units = "mm", res = 300, type = "cairo", family = FONT)
print(fig); invisible(dev.off())

off <- d$aligned_fraction_percent
cat("figure:", file.path(outdir, paste0(stem, ".pdf")), "\nsource data:", src, "\n")
cat(sprintf("genomes: %d; lengths %s to %s bp\n", n, format(min(len), big.mark = ","), format(max(len), big.mark = ",")))
cat(sprintf("ANI %.4f to %.4f %%; mismatches per pair %d to %d\n", min(d$ani_percent), max(d$ani_percent), min(d$mismatch_bp), max(d$mismatch_bp)))
cat(sprintf("aligned fraction %.2f to %.2f %% (median %.2f)\n", min(off), max(off), median(off)))
