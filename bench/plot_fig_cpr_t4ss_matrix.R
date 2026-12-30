#!/usr/bin/env Rscript
# STYLE SINCE 2026-12-09 (shuai): every text of the panel is 7 pt Arial (cairo_pdf finds Arial through fontconfig); the layout was re-laid out for
# it: square cells of 2.6 mm (the record ids under the columns are 7 pt, one column must be as wide as the text is high), the panel is as wide
# as its layout (no 102 mm minimum), taller room for the slanted class names and the keys. Sizes quoted below are the earlier DejaVu form.
# The T4SS genes of the CPR LSR elements as a presence matrix: panel b of the CPR LSR profile figure (Figure 4 b), drawn with R
# (shuai 2026-11-20: "更新T4SS的heatmap图 ... side bar 标记是self-sufficient 还是 machine-less。another side bar是CPR的class，同一个
# class的画在一起"; then "rotate it， 用R画这个热图，放在fig 4b" and, of the row of element counts, "去除").
#
# Rows = the eight conjugation genes (names in italics) grouped by component, a bar at the left: MPF (B2, B6, prgI, trsD, B1), VirB4
# (B4), T4CP (D4), MOB; columns = the
# LSR elements that hold at least one T4SS gene (30 of 271), a filled cell = the element has a gene of the kind (B6 includes the
# TrbL-type channel genes, trsD the prgF / orf17a accessory genes, B1 = CHAP / M23 hydrolases in the T4SS locus, MOB the relaxases
# recovered by family alignment: the legend of shuai's slide, 2026-11-20). Definitions,
# evidence and the column order are those of bench/cpr_t4ss_matrix_genes.py, which writes the one table read here
# (<fig dir>/t4ss_matrix/t4ss_matrix_source_data.csv, one row per drawn element in the order of the figure). Two bars on top: the CPR
# class (GTDB class of the genome; the columns of one class stand together, a small gap between classes) and the system
# (self-sufficient = every gene of the machine, B2, B6, prgI, trsD, B1, B4 and D4, MOB not asked; machine-less = the rest). The class name stands
# on its segment of the class bar (shuai 2026-11-20: "mark the class name on each bar"), the key of the system under the matrix.
# The record id of the element stands under its column; a gene with weak evidence is a paler cell.
# No counts, no bars at the row ends.
#
# Writes t4ss_matrix.pdf (vector) and t4ss_matrix.png (1200 dpi) of exactly W x H mm into <fig dir>/t4ss_matrix;
# bench/plot_fig_cpr_lsr_profile.py places the PNG as its panel b. With a second argument the figure and the table are copied there.
#
# --wide=<mm> (shuai 2026-12-18, of the two-panel supplementary figure: "layout 优化一下，怎么这么多空白"): the form for a panel that has a page row of its
# own (bench/plot_fig_cpr_lsr_profile.py --panels supp2). The lineage names stand horizontally over their segments of the bar (no 17.5 mm band for
# slanted names; every name must fit its segment, asserted), the three keys stand in one column at the right of the matrix instead of two lines
# under it, the cells grow from 2.6 mm up to CELLMAX so that the panel is <mm> wide, and the panel is as high as its layout. Without the flag the
# panel is drawn as before.
#
# usage: Rscript bench/plot_fig_cpr_t4ss_matrix.R <fig dir> [<copy dir>] [--wide=<mm>]   (env r_env)
suppressPackageStartupMessages({library(ComplexHeatmap); library(grid)})

args <- commandArgs(trailingOnly = TRUE)
WIDE <- any(grepl("^--wide=", args))
WIDE_W <- if (WIDE) as.numeric(sub("^--wide=", "", args[grepl("^--wide=", args)][1])) else NA
stopifnot(all(grepl("^--wide=", args[grepl("^--", args)])), !WIDE || is.finite(WIDE_W))
args <- args[!grepl("^--", args)]
dir <- file.path(args[1], "t4ss_matrix")
TOPLAB <- if (WIDE) 3.8 else 17.5                  # room over the class bar for the class names (slanted; --wide: horizontal), mm
H <- 64                                            # mm: the height of the panel (--wide: measured below)
CELL <- 2.6; GAP <- 0.8                            # square cells and the gap between classes, mm
CELLMAX <- 3.2                                     # --wide: the largest cell, mm
# panel width: W0 = 102 mm, the left column of the profile figure, as long as the drawn layout fits in it (release 2026-11-20, 30 columns:
# the layout is 75 mm and stands centred in the 102 mm). A wider matrix (release 2026-11-24: 42 columns) takes the width of its own layout,
# measured below on a scratch device (ComplexHeatmap's size of the heatmap with its keys and padding), so no blank margin is added to it.
W0 <- 0
# the genes by component of the conjugation machinery, in the order of the slide (shuai 2026-11-20: "基因也按照这个划分类别，加个bar":
# MPF = mating-pair formation, the channel and the pilus; VirB4 = the ATPase; T4CP = the coupling protein VirD4; MOB = the relaxase)
COMP <- c(B2 = "MPF", B6 = "MPF", prgI = "MPF", trsD = "MPF", B1 = "MPF", B4 = "VirB4", D4 = "T4CP", MOB = "MOB")
COMP_COL <- c(MPF = "#447A2E", VirB4 = "#1F4E9A", T4CP = "#3A8BC2", MOB = "#D9501E")       # the colours of the slide
GENES <- names(COMP)
# the bar shows the ggKbase group (shuai 2026-12-18: every CPR lineage name is the ggKbase group; a GTDB class is not a group under another
# name). Names, colours and order come from t4ss_matrix_lineages.csv, written by bench/cpr_t4ss_matrix_genes.py from bench/cpr_names.py (the one
# rule and palette of Figures 2, 3 and 4): this script holds no list of its own. The palette keeps the CPR orange of the gene cells (#D55E00)
# free: no lineage colour of the bar may be that orange (cpr_names.GROUP_COLOR guarantees it).
FONT <- "Arial"                                   # the font of the paper figures (7 pt)
SYS_COL <- c("self-sufficient" = "#5E3C99", "machine-less" = "#CDBFE6")

d <- read.csv(file.path(dir, "t4ss_matrix_source_data.csv"), check.names = FALSE, stringsAsFactors = FALSE)
lin <- read.csv(file.path(dir, "t4ss_matrix_lineages.csv"), stringsAsFactors = FALSE)
CLASS_COL <- setNames(lin$colour, lin$lineage)
stopifnot(all(GENES %in% names(d)), all(d$lineage_drawn %in% names(CLASS_COL)), all(d$system %in% names(SYS_COL)),
          all(d$column == seq_len(nrow(d))))
cls <- factor(d$lineage_drawn, levels = lin$lineage[order(lin$order)])
stopifnot(!is.unsorted(as.integer(cls)))           # the columns of one class stand together
m <- t(as.matrix(d[, GENES])); storage.mode(m) <- "character"; colnames(m) <- d$rec
# partially matched (legend; "weak evidence" until shuai 2026-11-24) = a paler cell with its own key (column weak_cells of the table): a relaxase known only from the alignment with the
# relaxase gene of another element (shuai 2026-11-20: "R22981 也标记一下，不确定是否是MOB"), or a gene of the locus rescued below the
# calling threshold of its profile
for (i in seq_len(nrow(d))) for (g in strsplit(ifelse(is.na(d$weak_cells[i]), "", d$weak_cells[i]), ";")[[1]]) { stopifnot(m[g, i] == "1"); m[g, i] <- "2" }
CELL_COL <- c("0" = "#F3F3F3", "1" = "#D55E00", "2" = "#F4C29B")
comp <- factor(COMP, levels = names(COMP_COL))

lg <- function(...) list(title_gp = gpar(fontfamily = FONT, fontsize = 7, fontface = "plain"), labels_gp = gpar(fontfamily = FONT, fontsize = 7),
                         grid_height = unit(2.4, "mm"), grid_width = unit(2.4, "mm"), column_gap = unit(2, "mm"), ...)
# built inside the open device: the legends are packed with the text widths of the device font
# rpad = the right padding, mm. measure = TRUE: only the width of the layout is returned (scratch device). bg = the background of the
# layout: transparent in the PDF, because that page is laid over the profile figure and a white page would hide what stands beside the
# panel inside its padding (the first letter of the volcano's x label, with the 103 mm panel of release 2026-11-24).
plot_it <- function(rpad = 1, measure = FALSE, bg = "white") {
top <- HeatmapAnnotation(
  lineage = d$lineage_drawn, system = d$system,
  col = list(lineage = CLASS_COL[levels(cls)], system = SYS_COL),
  simple_anno_size = unit(2.0, "mm"), gap = unit(0.5, "mm"), border = FALSE,
  annotation_name_side = "left", annotation_name_gp = gpar(fontfamily = FONT, fontsize = 7),
  show_legend = FALSE)
left <- rowAnnotation(component = as.character(comp), col = list(component = COMP_COL), simple_anno_size = unit(2.0, "mm"),
                      show_annotation_name = FALSE, show_legend = FALSE)
# the keys, written by hand so that they stand in two tight lines: component and cells, then the system
key <- function(title, cols, labels = names(cols)) do.call(Legend, c(list(labels = labels, legend_gp = gpar(fill = unname(cols), col = NA)),
                                                                    lg(nrow = 1, title = title, title_position = "leftcenter")))
keys <- packLegend(packLegend(key("component", COMP_COL), key("cell", CELL_COL[c("1", "2")], c("gene", "partially matched")),
                              direction = "horizontal", column_gap = unit(4, "mm")),
                   key("system", SYS_COL), direction = "vertical", row_gap = unit(1.2, "mm"))
if (WIDE) {                                        # the keys at the right, the title over its entries: the component, beside it the cell over the system
  vkey <- function(title, cols, labels = names(cols)) do.call(Legend, c(list(labels = labels, legend_gp = gpar(fill = unname(cols), col = NA)),
                                                                        lg(ncol = 1, title = title, title_position = "topleft", title_gap = unit(1.0, "mm"))))
  keys <- packLegend(vkey("component", COMP_COL),
                     packLegend(vkey("cell", CELL_COL[c("1", "2")], c("gene", "partially matched")), vkey("system", SYS_COL), direction = "vertical", row_gap = unit(2.0, "mm")),
                     direction = "horizontal", column_gap = unit(4, "mm"))
  if (measure) KEYH <<- convertHeight(ComplexHeatmap:::height(keys), "mm", valueOnly = TRUE)   # on the scratch device only (see below: nothing before draw() on an output device)
}
ht <- Heatmap(m, col = CELL_COL, rect_gp = gpar(col = "white", lwd = 0.8),
              cluster_rows = FALSE, cluster_columns = FALSE, column_split = cls, column_gap = unit(GAP, "mm"), column_title = NULL,
              show_column_names = TRUE, column_names_side = "bottom", column_names_rot = 90,       # the element (record) ids, shuai: "把element的编号加上"
              column_names_gp = gpar(fontfamily = FONT, fontsize = 7), row_names_side = "left", row_names_gp = gpar(fontfamily = FONT, fontsize = 7, fontface = "italic"),
              row_split = comp, row_gap = unit(0, "mm"), row_title = NULL,     # no gap between the components (shuai: "行之间不要加gap")
              width = unit(ncol(m) * CELL + (nlevels(cls) - 1) * GAP, "mm"), height = unit(nrow(m) * CELL, "mm"),
              top_annotation = top, left_annotation = left, show_heatmap_legend = FALSE)

hl <- if (WIDE) draw(ht, heatmap_legend_list = keys, heatmap_legend_side = "right", align_heatmap_legend = "heatmap_top", padding = unit(c(1, 1, TOPLAB, rpad), "mm"), background = bg)
      else draw(ht, heatmap_legend_list = keys, heatmap_legend_side = "bottom", padding = unit(c(1, 1, TOPLAB, rpad), "mm"), background = bg)
if (measure) return(c(convertX(ComplexHeatmap:::width(hl), "mm", valueOnly = TRUE), convertY(ComplexHeatmap:::height(hl), "mm", valueOnly = TRUE)))
for (i in seq_len(nlevels(cls)))                   # the class name on its segment of the class bar (shuai: "mark the class name on each bar")
  if (WIDE) decorate_annotation("lineage", slice = i, grid.text(levels(cls)[i], x = unit(0.5, "npc"), y = unit(1, "npc") + unit(0.7, "mm"),
                                                                just = c("centre", "bottom"), gp = gpar(fontfamily = FONT, fontsize = 7)))
  else decorate_annotation("lineage", slice = i, grid.text(levels(cls)[i], x = unit(0.5, "npc") - unit(0.6, "mm"), y = unit(1, "npc") + unit(0.6, "mm"),
                                                    rot = 45, just = c("left", "bottom"), gp = gpar(fontfamily = FONT, fontsize = 7)))
}
# Everything that is measured is measured on a scratch device. On the output devices nothing may happen before draw(): any grid call there
# (a text width asked for) uses the first page, draw() then opens a second one, and the PDF's first page, the one the profile figure places
# as its panel b, is empty (the PNG device keeps only the last page, so the PNG does not show it; 2026-11-26).
cairo_pdf(tempfile(fileext = ".pdf"), width = 12, height = H / 25.4, family = FONT)
# the slanted class names are drawn outside the layout: the right padding holds what the name of a class reaches beyond the matrix
n <- as.integer(table(cls)); mw <- ncol(m) * CELL + (nlevels(cls) - 1) * GAP
reach <- cumsum(n * CELL + GAP) - GAP - n * CELL / 2 - 0.6 + cos(pi / 4) * sapply(levels(cls), function(s)
  convertWidth(grobWidth(textGrob(s, gp = gpar(fontfamily = FONT, fontsize = 7))), "mm", valueOnly = TRUE))
RPAD <- max(1, max(reach) - mw + 0.5)
if (WIDE) {                                        # horizontal names: nothing reaches beyond the matrix; the cells take the free width
  RPAD <- 1
  CELL <- min(CELLMAX, max(CELL, floor((CELL + (WIDE_W - plot_it(RPAD, measure = TRUE)[1]) / ncol(m)) * 100) / 100))
  namew <- sapply(levels(cls), function(s) convertWidth(grobWidth(textGrob(s, gp = gpar(fontfamily = FONT, fontsize = 7))), "mm", valueOnly = TRUE))
  if (any(namew > n * CELL)) stop("--wide: a lineage name is wider than its segment of the bar: ", paste(levels(cls)[namew > n * CELL], collapse = ", "))
}
LAYOUT <- plot_it(RPAD, measure = TRUE); invisible(dev.off())
if (WIDE) {                                        # --wide: the panel is as high as its layout; the keys must stand inside it
  H <- ceiling(LAYOUT[2] * 10) / 10
  stopifnot(KEYH <= H - TOPLAB - 6)                # the keys start at the top of the matrix (under the two bars, 4.5 mm)
}
LAYOUT <- LAYOUT[1]
W <- max(W0, ceiling(LAYOUT * 10) / 10)            # mm
cat(sprintf("t4ss matrix: %d columns, layout %.1f mm, panel %.1f x %g mm\n", ncol(m), LAYOUT, W, H))
cairo_pdf(file.path(dir, "t4ss_matrix.pdf"), width = W / 25.4, height = H / 25.4, family = FONT, bg = "transparent"); plot_it(RPAD, bg = "transparent"); invisible(dev.off())
png(file.path(dir, "t4ss_matrix.png"), width = W, height = H, units = "mm", res = 1200, type = "cairo", family = FONT)
plot_it(RPAD); invisible(dev.off())
if (length(args) > 1) {
  dir.create(args[2], recursive = TRUE, showWarnings = FALSE)
  for (f in c("t4ss_matrix.pdf", "t4ss_matrix.png", "t4ss_matrix_source_data.csv")) file.copy(file.path(dir, f), args[2], overwrite = TRUE)
}
cat(sprintf("%d elements, %d classes; %s; panel %g x %g mm\n", ncol(m), nlevels(cls),
            paste(names(table(d$system)), table(d$system), collapse = ", "), W, H))
cat("figure:", file.path(dir, "t4ss_matrix.png"), "\n")
