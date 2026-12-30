#!/usr/bin/env Rscript
# Circos-style figure with circlize (/groups/banfield/projects/multienv/findel/bench/figures/tree_mob): the tree drawn in the innermost track from its own branch
# lengths (no ultrametric conversion), then rings outward: environment, the three cargo rings (defense / metal /
# IS200-IS605), record type, element length (bar), allele fraction (bar), T4SS, tip labels.
# One colour family per ring (shuai 2026-11-05). The element-class ring was replaced by the three cargo rings
# (shuai 2026-11-06): the class label is the only property with NO phylogenetic signal on this tree (p = 1.0),
# the cargo categories carry it (CPR_edge_tree/README_function.md).
# Reads only the newick and the source data CSV of bench/plot_tree_mob_circos.py (one row per tip).
# usage: Rscript bench/plot_tree_mob_circos_circlize.R <family.nwk> <source_data.csv> <out prefix>   (env ggtree_env: circlize + ape)
suppressPackageStartupMessages({library(circlize); library(ape)})
args <- commandArgs(trailingOnly = TRUE); nwk <- args[1]; csv <- args[2]; out <- args[3]; style <- if (length(args) >= 4) args[4] else "compact"
# style "compact" (default, shuai 2026-11-05: ONE glyph ring for every category: C = ICE conjugative, D = defense island,
# S = IS transposon, star = T4SS genes inside; the rest are integrative elements; record type dropped), "binary" (one
# presence strip per category) or "color" (one colour family per categorical ring)
tr <- ladderize(read.tree(nwk)); n <- Ntip(tr)
d <- read.csv(csv, stringsAsFactors = FALSE); d$t4ss <- as.logical(d$t4ss)
# --- tree layout: tips in ladderized plotting order (x = 1..n), internal nodes at the mean of their children, y = depth
depth <- node.depth.edgelength(tr)
kids <- split(tr$edge[, 2], tr$edge[, 1])
x <- rep(NA_real_, n + Nnode(tr)); order_tips <- c()
walk <- function(v) { if (v <= n) { order_tips <<- c(order_tips, v); x[v] <<- length(order_tips) } else { for (k in kids[[as.character(v)]]) walk(k); x[v] <<- mean(x[kids[[as.character(v)]]]) } }
walk(n + 1)
d <- d[match(tr$tip.label[order_tips], d$tag), ]; d$x <- seq_len(n)
support <- suppressWarnings(as.numeric(tr$node.label)); names(support) <- as.character((n + 1):(n + Nnode(tr)))
# --- colours: one family per ring
env_col <- c(mine = "#8C510A", soil = "#DFC27D", `human gut` = "#C7EAE5")
class_col <- c(integrative_element = "#440154", ICE_conjugative = "#3B528B", defense_island = "#21918C", IS_transposon = "#5EC962", phage_satellite = "#882255", prophage = "#FDE725", other_accessory = "#BBBBBB", unclassified = "#E5E5E5")
type_col <- c(INS = "#E7298A", DEL = "#1A1A1A", REP = "#B2B2B2")
len_col <- "#4292C6"; af_col <- "#E6550D"; t4ss_col <- "#984EA3"
# the three cargo rings (shuai 2026-11-06), one Okabe-Ito hue each; the columns come from the source data CSV
cargo_col <- c(defense = "#009E73", metal = "#D55E00", is200 = "#CC79A7")
cargo_name <- c(defense = "defense / RM / MTase", metal = "metal regulator (arsR / merR / merA)", is200 = "IS200/IS605 transposase")
d$cargo_defense <- as.logical(d$cargo_defense); d$cargo_metal <- as.logical(d$cargo_metal); d$cargo_is200 <- as.logical(d$cargo_is200)
# host taxonomy ring: one colour per order (GTDB), legend grouped by class (shuai 2026-11-05)
ord_levels <- unique(d$host_order[order(d$host_class, d$host_order)])
ord_pal <- c("#56B4E9", "#0072B2", "#332288", "#882255", "#999999", "#DDCC77", "#E69F00", "#44AA99", "#661100", "#6699CC", "#117733", "#AA4499")   # blues / purples / greys: the cargo-ring hues (#009E73 green, #D55E00 orange, #CC79A7 pink) and anything close to them stay out of this palette (2026-11-06)
ord_col <- setNames(ord_pal[seq_along(ord_levels)], ord_levels)
d$tip <- paste(d$genome, sub("^findd?el_", "", d$record))
draw <- function() {
  circos.clear(); par(mar = c(1, 7, 2, 13), xpd = NA)
  circos.par(gap.after = 34, start.degree = 163, cell.padding = c(0, 0, 0, 0), track.margin = c(0.004, 0.004), points.overflow.warning = FALSE)
  circos.initialize(sectors = "tree", xlim = c(0.5, n + 0.5))
  rect_ring <- function(cols, h = 0.035) circos.track(ylim = c(0, 1), track.height = h, bg.border = "grey55", bg.lwd = 0.35, panel.fun = function(x_, y_) circos.rect(d$x - 0.45, 0, d$x + 0.45, 1, col = cols, border = NA))
  # 1 labels (outermost)
  circos.track(ylim = c(0, 1), track.height = 0.17, bg.border = NA, panel.fun = function(x_, y_)
    circos.text(d$x, 0.02, d$tip, facing = "clockwise", niceFacing = TRUE, adj = c(0, 0.5), cex = 0.36, col = env_col[d$environment]))
  # 2 T4SS
  if (style != "compact") rect_ring(ifelse(d$t4ss, if (style == "color") t4ss_col else "#2B2B2B", "white"), 0.028)
  # 3 allele fraction (bar 0-1): not in the compact style (shuai 2026-11-05: not important), the value stays in the source data
  if (style != "compact") circos.track(ylim = c(0, 1), track.height = 0.07, bg.border = "grey55", bg.lwd = 0.35, panel.fun = function(x_, y_) {
    circos.rect(d$x - 0.4, 0, d$x + 0.4, d$af, col = af_col, border = NA); circos.yaxis(side = "left", at = c(0, 0.5, 1), labels.cex = 0.3, lwd = 0.3, tick.length = 0.15) })
  # 4 element length (bar, kb)
  maxkb <- ceiling(max(d$element_bp) / 10000) * 10
  circos.track(ylim = c(0, maxkb), track.height = 0.09, bg.border = "grey55", bg.lwd = 0.35, panel.fun = function(x_, y_) {
    circos.rect(d$x - 0.4, 0, d$x + 0.4, d$element_bp / 1000, col = len_col, border = NA); circos.yaxis(side = "left", at = seq(0, maxkb, 20), labels.cex = 0.3, lwd = 0.3, tick.length = 0.15) })
  cargo_rings <- function(cols) for (k in names(cargo_col)) rect_ring(ifelse(d[[paste0("cargo_", k)]], if (identical(cols, "strip")) "#2B2B2B" else cargo_col[[k]], "white"), 0.028)
  if (style == "compact") { # 5 T4SS glyph, 6-8 cargo, 9 host order, 10 environment
    circos.track(ylim = c(0, 1), track.height = 0.045, bg.border = "grey55", bg.lwd = 0.35, panel.fun = function(x_, y_)
      circos.points(d$x[d$t4ss], rep(0.5, sum(d$t4ss)), pch = 8, cex = 0.5, col = t4ss_col))
    cargo_rings("colour")   # one hue per cargo ring; three dark strips side by side would merge into one block where a tip carries two categories
    rect_ring(ord_col[d$host_order], 0.035)   # host order
    rect_ring(env_col[d$environment], 0.028)
  } else if (style == "color") {   # 5 record type, 6-8 cargo, 9 environment
    rect_ring(type_col[d$record_type]); cargo_rings("colour"); rect_ring(env_col[d$environment])
  } else {                  # 5-7 cargo presence strips in one colour, 8 present in the reference (a DEL), 9 environment
    strip <- "#2B2B2B"
    cargo_rings("strip")
    rect_ring(ifelse(d$record_type == "DEL", strip, "white"), 0.028)
    rect_ring(env_col[d$environment], 0.028)
  }
  # 8 the tree (innermost): root at the centre, y = distance from the root
  circos.track(ylim = c(0, max(depth) * 1.02), track.height = if (style == "compact") 0.40 else 0.36, bg.border = NA, panel.fun = function(x_, y_) {
    for (e in seq_len(nrow(tr$edge))) { p <- tr$edge[e, 1]; c_ <- tr$edge[e, 2]
      circos.lines(c(x[c_], x[c_]), c(depth[p], depth[c_]), col = "grey20", lwd = 0.5, straight = TRUE) }
    for (p in (n + 1):(n + Nnode(tr))) { ch <- kids[[as.character(p)]]
      circos.lines(c(min(x[ch]), max(x[ch])), c(depth[p], depth[p]), col = "grey20", lwd = 0.5)
      if (!is.na(support[as.character(p)]) && support[as.character(p)] >= 0.9) circos.points(x[p], depth[p], pch = 16, cex = 0.35, col = "black") }
    circos.yaxis(side = "left", at = c(0, 1, 2), labels.cex = 0.3, lwd = 0.3, tick.length = 0.15) })
  # ring names: a fan of leader lines from each ring (at 180 degrees, the middle of the gap) to a stacked list on the left
  cargo_labels <- c("defense / RM / MTase", "metal regulator", "IS200/IS605")
  ring_names <- if (style == "compact") c("", "length (kb)", "T4SS", cargo_labels, "host order", "environment", "") else if (style == "color") c("", "T4SS", "AF", "length (kb)", "type", cargo_labels, "environment", "") else c("", "T4SS genes", "allele fraction", "length (kb)", cargo_labels, "in the reference (DEL)", "environment", "")
  named <- which(ring_names != ""); k <- length(ring_names); ys <- rep(NA, k); ys[named] <- seq(0.3, -0.3, length.out = length(named)); xt <- -1.22   # the tip labels and the tree need no name (shuai 2026-11-05)
  # the ring borders continue across the gap (light grey arcs), so each dot visibly sits inside its own ring
  gap_th <- seq(circos.par("start.degree"), circos.par("start.degree") + circos.par("gap.after"), length.out = 60) * pi / 180
  for (i in named) for (rr in c(get.cell.meta.data("cell.bottom.radius", sector.index = "tree", track.index = i), get.cell.meta.data("cell.top.radius", sector.index = "tree", track.index = i)))
    lines(rr * cos(gap_th), rr * sin(gap_th), col = "grey55", lwd = 0.35, lty = 1)
  for (i in named) { rou <- mean(c(get.cell.meta.data("cell.bottom.radius", sector.index = "tree", track.index = i), get.cell.meta.data("cell.top.radius", sector.index = "tree", track.index = i)))
    segments(-rou, 0, xt + 0.02, ys[i], col = "grey55", lwd = 0.35); points(-rou, 0, pch = 16, cex = 0.3, col = "grey40")
    text(xt, ys[i], ring_names[i], cex = 0.45, adj = c(1, 0.5)) }
  legend(1.46, 1.0, title = "environment", legend = names(env_col)[names(env_col) %in% d$environment], fill = env_col[names(env_col) %in% d$environment], bty = "n", cex = 0.5, border = NA)
  if (style == "color") {
    legend(1.46, 0.78, title = "cargo inside the element", legend = unname(cargo_name), fill = unname(cargo_col), bty = "n", cex = 0.5, border = NA)
    legend(1.46, 0.46, title = "record type", legend = names(type_col), fill = type_col, bty = "n", cex = 0.5, border = NA)
    legend(1.46, 0.2, legend = c("element length (kb)", "allele fraction", "T4SS genes inside", "support >= 0.9"), fill = c(len_col, af_col, t4ss_col, NA), border = NA, pch = c(NA, NA, NA, 16), bty = "n", cex = 0.5)
  } else if (style == "compact") {
    cls <- sapply(ord_levels, function(o) d$host_class[match(o, d$host_order)])
    legend(1.46, 0.79, title = "host order (GTDB), by class", legend = paste0(cls, ": ", ord_levels), fill = ord_col, bty = "n", cex = 0.45, border = NA)
    legend(1.46, 0.25, legend = c("element length (kb)", "support >= 0.9", "T4SS genes inside"), fill = c(len_col, NA, NA), border = NA, pch = c(NA, 16, 8), col = c(NA, "black", t4ss_col), bty = "n", cex = 0.5)
    legend(1.46, 0.06, title = "cargo inside the element", legend = unname(cargo_name), fill = unname(cargo_col), bty = "n", cex = 0.45, border = NA)
  } else {
    legend(1.46, 0.74, legend = c("element length (kb)", "allele fraction", "dark block = the property holds", "support >= 0.9"), fill = c(len_col, af_col, "#2B2B2B", NA), border = NA, pch = c(NA, NA, NA, 16), bty = "n", cex = 0.5)
    text(1.46, 0.40, "strips (dark = yes), cargo inside\nthe element:\n  defense / RM / methyltransferase\n  metal regulator (arsR / merR / merA)\n  IS200/IS605 transposase\n  element in the reference genome\n  (a DEL record)\n  T4SS genes inside", adj = c(0, 1), cex = 0.45)
  }
  title(main = sprintf("serine recombinases at the edges of CPR long InDels (>= 10 kb), batch run 2026-11-05_a2a5675: %d genes", n), cex.main = 0.6, line = 0.5)
  circos.clear()
}
pdf(paste0(out, ".pdf"), width = 205 / 25.4, height = 160 / 25.4); draw(); dev.off()
png(paste0(out, ".png"), width = 205, height = 160, units = "mm", res = 300); draw(); dev.off()
cat("figure", paste0(out, ".pdf"), "\nsource data", csv, "\ntips", n, "T4SS", sum(d$t4ss), "max length kb", max(d$element_bp) / 1000, "\n")
