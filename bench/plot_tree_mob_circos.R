#!/usr/bin/env Rscript
# Circular tree of the mobility genes at the edges of long InDels with ggtree + ggtreeExtra (/groups/banfield/projects/multienv/findel/bench/figures/tree_mob).
# Inside: the tree (FastTree, support >= 0.9 as dots). Rings outward: environment, the three cargo rings
# (defense / metal / IS200-IS605), record type, element length (bar), allele fraction (bar), T4SS (filled ring);
# tip labels outermost (the 50 % cluster ring was dropped, shuai 2026-11-05; the element-class ring was replaced by
# the cargo rings, shuai 2026-11-06: the class label has no phylogenetic signal on this tree, the cargo has).
# Reads only the newick and the source data CSV written by bench/plot_tree_mob_circos.py (one row per tip).
# usage: Rscript bench/plot_tree_mob_circos.R <family.nwk> <source_data.csv> <out prefix>   (env ggtree_env)
suppressPackageStartupMessages({library(ggtree); library(ggtreeExtra); library(treeio); library(ape); library(ggplot2); library(ggnewscale); library(dplyr)})
args <- commandArgs(trailingOnly = TRUE)
nwk <- args[1]; csv <- args[2]; out <- args[3]
tr <- read.tree(nwk)
d <- read.csv(csv, stringsAsFactors = FALSE)
d <- d[, c("tag", setdiff(names(d), "tag"))]   # ggtree joins on the FIRST column (it becomes "label")
d$ring <- "1"   # geom_tile inside geom_fruit needs a (constant) x
d$t4ss <- as.logical(d$t4ss); d$t4ss_label <- ifelse(d$t4ss, "T4SS genes inside", "none")
d$element_kb <- d$element_bp / 1000
d$tip <- paste(d$genome, sub("^findd?el_", "", d$record))
multi <- d %>% count(cluster50) %>% filter(n > 1, cluster50 != "") %>% pull(cluster50)
d$cluster <- ifelse(d$cluster50 %in% multi, paste0(sub("\\|.*", "", d$cluster50), " ", sub("^findd?el_", "", sub("^[^|]*\\|([^|]*)\\|.*", "\\1", d$cluster50)), " (", d$cluster50_size, ")"), NA)
okabe <- c("#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2", "#D55E00", "#CC79A7", "#000000", "#999999", "#882255")
env_col <- c(mine = "#8C510A", soil = "#DFC27D", `human gut` = "#C7EAE5")   # ring 1 = environment type, not the sample name (shuai 2026-11-05)
class_col <- c(integrative_element = "#440154", ICE_conjugative = "#3B528B", defense_island = "#21918C", IS_transposon = "#5EC962", phage_satellite = "#882255", prophage = "#FDE725", other_accessory = "#BBBBBB", unclassified = "#E5E5E5")   # viridis, no longer a ring
cargo_col <- c(defense = "#009E73", metal = "#D55E00", is200 = "#CC79A7")   # the three cargo rings (shuai 2026-11-06)
cargo_name <- c(defense = "defense / RM / MTase", metal = "metal regulator (arsR / merR / merA)", is200 = "IS200/IS605 transposase")
for (k in names(cargo_col)) d[[paste0("lab_", k)]] <- ifelse(as.logical(d[[paste0("cargo_", k)]]), cargo_name[[k]], "none")
type_col <- c(INS = "#E7298A", DEL = "#1A1A1A", REP = "#B2B2B2")
clu_levels <- sort(unique(na.omit(d$cluster))); clu_col <- setNames(okabe[seq_along(clu_levels)], clu_levels)
# support values are the internal node labels of the FastTree newick (ggtree keeps them in `label` of the internal nodes)
p <- ggtree(tr, layout = "circular", size = 0.3, open.angle = 12) %<+% d
p <- p + geom_point2(aes(subset = !isTip & !is.na(suppressWarnings(as.numeric(label))) & suppressWarnings(as.numeric(label)) >= 0.9), size = 0.9, colour = "black")
w <- 0.05; off <- 0.02
p <- p + geom_fruit(geom = geom_tile, mapping = aes(y = label, x = ring, fill = environment), width = w, offset = off) + scale_fill_manual(values = env_col, name = "environment") + new_scale_fill()
for (k in names(cargo_col)) {
  vals <- setNames(c(cargo_col[[k]], "white"), c(cargo_name[[k]], "none"))
  p <- p + geom_fruit(geom = geom_tile, mapping = aes(y = label, x = ring, fill = .data[[paste0("lab_", k)]]), width = w, offset = off) +
    scale_fill_manual(values = vals, breaks = cargo_name[[k]], name = NULL) + new_scale_fill()
}
p <- p + geom_fruit(geom = geom_tile, mapping = aes(y = label, x = ring, fill = record_type), width = w, offset = off) + scale_fill_manual(values = type_col, name = "record type") + new_scale_fill()
p <- p + geom_fruit(geom = geom_bar, mapping = aes(y = label, x = element_kb), stat = "identity", orientation = "y", fill = "#4292C6", width = 0.7, offset = off, pwidth = 0.22,
                    axis.params = list(axis = "x", text.size = 1.3, hjust = 1, nbreak = 3), grid.params = list(colour = "grey85", linewidth = 0.15))
p <- p + geom_fruit(geom = geom_bar, mapping = aes(y = label, x = af), stat = "identity", orientation = "y", fill = "#E6550D", width = 0.7, offset = off, pwidth = 0.14,
                    axis.params = list(axis = "x", text.size = 1.3, hjust = 1, nbreak = 2), grid.params = list(colour = "grey85", linewidth = 0.15))
p <- p + geom_fruit(geom = geom_tile, mapping = aes(y = label, x = ring, fill = t4ss_label), width = w, offset = off) + scale_fill_manual(values = c("T4SS genes inside" = "#984EA3", none = "white"), breaks = "T4SS genes inside", name = NULL) + new_scale_fill()
# tip labels outside the rings: the rings take about 0.8 of the tree depth (3 tiles 0.05 + bars 0.22 + 0.14 + point ring + 7 offsets 0.02)
xmax <- max(node.depth.edgelength(tr))
p <- p + geom_tiplab(aes(label = tip, colour = environment), size = 1.4, offset = 0.80 * xmax, align = TRUE, linetype = "blank", show.legend = FALSE)   # align = TRUE puts every label at the same radius (the tree is not ultrametric) + scale_colour_manual(values = env_col, guide = "none")
p <- p + ggtitle(sprintf("serine recombinases at the edges of CPR long InDels (>= 10 kb), batch run 2026-11-05_a2a5675: %d genes; dots = support >= 0.9; bars = element length (kb) and allele fraction", Ntip(tr))) +
  theme(plot.title = element_text(size = 6), legend.text = element_text(size = 5), legend.title = element_text(size = 5.5), legend.key.size = unit(2.5, "mm"), legend.position = "right", legend.box = "vertical", legend.spacing.y = unit(0.5, "mm"))
ggsave(paste0(out, ".pdf"), p, width = 183, height = 160, units = "mm")
ggsave(paste0(out, ".png"), p, width = 183, height = 160, units = "mm", dpi = 300)
cat("figure", paste0(out, ".pdf"), "\nsource data", csv, "\ntips", Ntip(tr), "multi-member clusters", length(clu_levels), "T4SS", sum(d$t4ss), "\n")
