#!/usr/bin/env Rscript
# Chord ("ring") figure of the nine CPR / non-CPR shared large-serine-recombinase elements (base R graphics).
#
# What it shows: a nearly closed ring. Left half = 9 CPR (Patescibacteriota) arcs, right half = 8 non-CPR arcs
# (candidate hosts only; no pair is a demonstrated host). Arcs are NOT to genome scale: every ribbon end has the same
# angular width (the Microthrix arc, which receives two ribbons, is two units wide). Outer band = group colour.
# The pair ids of the hand-over folder (L1 .. L12) are NOT drawn (shuai 2026-12-06: a reader does not know what they
# are); a pair is named by its CPR lineage in the figure and in the caption, and pair_id stays a source-data column.
# The sequences of an arc are not drawn (shuai 2026-12-03: a tile band read as if a tile belonged to the ribbon below
# it); they are in the sequences source data. One ribbon per pair: fill = maximum nucleotide identity of
# the shared block (mako, light = 95 %, dark = 100 %), edge line type = evidence tier (from read_level of
# pairs_summary.tsv). The ribbons are drawn here (cubic Bezier edges, see y_mid and bez), not by a chord package: the
# two halves mirror each other, so the ribbons stack without crossing. All labels are horizontal and outside the ring.
# Same-sample status, environments and identity values are in the source data and the caption.
#
# Inputs (read only): <share>/pairs_summary.tsv, pairs.tsv, sequences.tsv
#   default share = /groups/banfield/projects/multienv/findel/share/cpr_host_pairs_2026-11-27
# Outputs in --out (default /groups/banfield/projects/multienv/findel/bench/figures/cpr_host_pairs_ring):
#   cpr_host_pairs_ring.pdf / .png (300 dpi), cpr_host_pairs_ring_source_data.csv (one row per ribbon),
#   cpr_host_pairs_ring_source_data_blocks.csv (all rows of pairs.tsv), cpr_host_pairs_ring_source_data_sequences.csv
#   (one row per sequence of an arc), cpr_host_pairs_ring_caption.txt (figure legend).
# Command line:
#   cd /home/shuaiw/Finddel && /home/shuaiw/miniconda3/envs/r_env/bin/Rscript bench/plot_cpr_host_pairs_ring.R \
#       --repo-copy bench/figures/cpr_host_pairs_ring
# As a panel of a larger page (panel a of Figure 5, called by bench/plot_fig5_lsr_host.py): --panel-pdf FILE
#   --panel-geom W,H,cx,cy,R (page size, ring centre from the left and from the top edge, outer radius, all mm)
#   [--panel-family "DejaVu Sans"] writes the ring alone on a transparent page, legend at its right. That page is
#   PANEL_S = 10 times larger than W x H (see "Text and the PDF devices" below): the caller scales it by 1 / 10.
#   [--panel-anchors FILE] also writes where the outside labels and the legend lie on the caller's page (mm from its
#   left and top edge): the caller draws its link arrows from a label to a gene map with these numbers.
suppressPackageStartupMessages({library(viridisLite); library(ragg)})

NAME <- "cpr_host_pairs_ring"
share <- "/groups/banfield/projects/multienv/findel/share/cpr_host_pairs_2026-11-27"
out <- "/groups/banfield/projects/multienv/findel/bench/figures/cpr_host_pairs_ring"
repo_copy <- NULL
panel_pdf <- NULL; panel_geom <- NULL; panel_family <- "DejaVu Sans"; panel_anchors <- NULL
args <- commandArgs(trailingOnly = TRUE)
i <- 1
while (i <= length(args)) {
  if (args[i] == "--share") { share <- args[i + 1]; i <- i + 2 }
  else if (args[i] == "--out") { out <- args[i + 1]; i <- i + 2 }
  else if (args[i] == "--repo-copy") { repo_copy <- args[i + 1]; i <- i + 2 }
  else if (args[i] == "--panel-pdf") { panel_pdf <- args[i + 1]; i <- i + 2 }
  else if (args[i] == "--panel-geom") { panel_geom <- args[i + 1]; i <- i + 2 }
  else if (args[i] == "--panel-family") { panel_family <- args[i + 1]; i <- i + 2 }
  else if (args[i] == "--panel-anchors") { panel_anchors <- args[i + 1]; i <- i + 2 }
  else stop("unknown argument ", args[i])
}
stopifnot(is.null(panel_pdf) == is.null(panel_geom), is.null(panel_anchors) || !is.null(panel_pdf))
script_dir <- {
  a <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(a)) dirname(normalizePath(sub("^--file=", "", a[1]))) else "/home/shuaiw/Finddel/bench"
}

PAIR_ORDER <- c("L1", "L2", "L3", "L4", "L6", "L7", "L10", "L11", "L12")
# name, class or phylum, italic: species and genus names are italic (GTDB placeholder genera too, as in the gene-map
# figures of the paper), a family (L3) and every higher rank upright
CPR_LAB <- list(L1 = c("DAISWL01", "Saccharimonadia", "TRUE"), L2 = c("CAZWBG01", "Saccharimonadia", "TRUE"),
                L3 = c("GWA2-44-9", "Minisyncoccia", "FALSE"), L4 = c("UBA5272", "Minisyncoccia", "TRUE"),
                L6 = c("JAGXIT01", "Saccharimonadia", "TRUE"), L7 = c("CAIXDN01", "Patescibacteriia", "TRUE"),
                L10 = c("JAMDEL01", "Doudnabacteria", "TRUE"), L11 = c("UBA5232", "Dojkabacteria", "TRUE"),
                L12 = c("CAZPFW01", "Minisyncoccia", "TRUE"))
NC_LAB <- list(Microthrix = c("Microthrix parvicella", "Actinomycetota", "TRUE"),
               JAGPDB01 = c("JAGPDB01", "Actinomycetota", "TRUE"),
               Syntrophorhabdus = c("Syntrophorhabdus", "Desulfobacterota", "TRUE"),
               UBA2353 = c("UBA2353", "Bacteroidota", "TRUE"),
               JAFLCL01 = c("JAFLCL01", "Myxococcota", "TRUE"),
               Pluralincolimonas = c("Pluralincolimonas", "Omnitrophota", "TRUE"),
               Weimeria = c("Weimeria", "Bacillota", "TRUE"),
               Methanosarcina = c("Methanosarcina", "Halobacteriota", "TRUE"))
# tier "few marker genes" (shuai 2026-12-06; "weak CPR label" until then): the CPR contig is placed by GTDB-Tk on about a tenth of the
# marker genes (10.4 % and 12.9 % of the alignment for the two pairs; ladder/reports/L7_L12_read_check_2026-11-27.md)
TIER_RULES <- list(c("CPR side a circular genome", "firm"), c("CPR side a linear contig, label weak", "few marker genes"),
                   c("CPR side one testable boundary", "one boundary tested"))

TYPE_ORDER <- c(circular_genome = 1, circular_contig = 2, linear_contig = 3)

# A tier set by a later check of one pair, against the read_level text of the hand-over table (which is not rewritten).
# L7 (shuai 2026-12-06: "改成实线"): the 226 kb CPR contig overlaps both ends of the 1.01 Mb contig madison_191009a_8_L (CheckM2 93 %,
# GTDB-Tk on 67.5 % of the markers); the two close a circle, reads join the element to it at two sites
# (ladder/reports/L7_element_recheck_2026-12-06.md). The override is refused when the table's text has changed.
TIER_OVERRIDE <- list(L7 = c(was = "few marker genes", now = "firm", source = "recheck 2026-12-06: CPR genome closed by the overlap of two contigs, 93 % complete"))
tier_of <- function(rl) {
  for (r in TIER_RULES) if (grepl(r[1], rl, fixed = TRUE)) return(r[2])
  stop("read_level matches no evidence tier: ", rl)
}
ident_text <- function(lo, hi) {
  a <- round(lo * 100, 2); b <- round(hi * 100, 2)
  if (a == b) sprintf("%.2f %%", a) else sprintf("%.2f-%.2f %%", a, b)
}
# The four sludge groups are one word, "wastewater treatment" (shuai 2026-12-06 asked what they are; "activated sludge", the word
# until then, fits only the Madison plant: sludge_1 is an anammox reactor, bnr_1 a biological nutrient removal pilot plant, wwtp_slu*
# wastewater sludge of the sul4 study; docs/DATASETS.md)
env_words <- c(sludge_madison = "wastewater treatment", sludge = "wastewater treatment", sludge_wwtp = "wastewater treatment",
               wastewater_bnr = "wastewater treatment", "mine (CoronaMine)" = "mine", pig_gut = "pig gut",
               anaerobic_digester = "anaerobic digester")

# ------------------------------------------------------------------------------------------------ build
build <- function() {
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  summ <- read.delim(file.path(share, "pairs_summary.tsv"), stringsAsFactors = FALSE, check.names = FALSE)
  pairs <- read.delim(file.path(share, "pairs.tsv"), stringsAsFactors = FALSE, check.names = FALSE)
  seqs <- read.delim(file.path(share, "sequences.tsv"), stringsAsFactors = FALSE, check.names = FALSE)
  line <- grep("^EXCLUDED_SAMPLE_PREFIXES", readLines(file.path(script_dir, "release_complete_indels.py")),
               value = TRUE)[1]
  pre <- regmatches(line, gregexpr('"[^"]*"', line))[[1]]
  pre <- gsub('"', "", pre)
  stopifnot(length(pre) >= 1)
  for (p in pre) stopifnot(!any(startsWith(as.character(seqs$sample), p)))
  stopifnot(identical(summ$pair_id, PAIR_ORDER), setequal(names(NC_LAB), pairs$host_genus), nrow(pairs) == 38)
  pid <- strsplit(seqs$pair_ids, ",")
  tiles_for <- function(role, pids) {
    m <- seqs[seqs$role == role & vapply(pid, function(l) any(l %in% pids), logical(1)), ]
    m[order(TYPE_ORDER[m$type], m$sequence_id), ]
  }
  host_of <- tapply(pairs$host_genus, pairs$pair_id, function(v) unique(v))
  stopifnot(all(lengths(host_of) == 1))
  phy_of <- tapply(pairs$host_phylum, pairs$pair_id, function(v) v[1])
  cls_of <- tapply(pairs$cpr_class, pairs$pair_id, function(v) v[1])
  nc_pairs <- split(PAIR_ORDER, unlist(host_of[PAIR_ORDER]))
  rows <- list(); tiles <- list()
  for (p in PAIR_ORDER) {
    r <- summ[summ$pair_id == p, ]
    key <- host_of[[p]]
    ct <- tiles_for("CPR", p); ht <- tiles_for("host", nc_pairs[[key]])
    stopifnot(nrow(ct) == r$n_cpr_sequences)
    envs <- function(d) paste(unique(env_words[match(d$environment, names(env_words))]), collapse = " / ")
    stopifnot(!anyNA(match(c(ct$environment, ht$environment), names(env_words))))
    arch <- all(startsWith(ht$taxonomy, "d__Archaea"))
    stopifnot(arch == (key == "Methanosarcina"))
    rows[[p]] <- data.frame(
      pair_id = p, cpr_arc_label = CPR_LAB[[p]][1], cpr_arc_italic = CPR_LAB[[p]][3], cpr_class = cls_of[[p]], cpr_arc_environment = envs(ct),
      nonCPR_arc_key = key, nonCPR_arc_label = NC_LAB[[key]][1], nonCPR_arc_italic = NC_LAB[[key]][3],
      nonCPR_phylum = phy_of[[p]], nonCPR_arc_environment = envs(ht),
      nonCPR_group = if (arch) "archaeon" else "bacterium",
      max_block_length = r$max_block_length, min_identity = r$min_identity, max_identity = r$max_identity,
      same_sample = if (startsWith(r$same_sample, "Yes")) "yes" else "no",
      evidence_tier = if (!is.null(TIER_OVERRIDE[[p]])) { stopifnot(tier_of(r$read_level) == TIER_OVERRIDE[[p]][["was"]]); TIER_OVERRIDE[[p]][["now"]] } else tier_of(r$read_level),
      evidence_tier_source = if (!is.null(TIER_OVERRIDE[[p]])) TIER_OVERRIDE[[p]][["source"]] else "read_level of the hand-over table",
      read_level = r$read_level,
      n_cpr_sequences = r$n_cpr_sequences, n_nonCPR_sequences = r$n_host_sequences,
      cpr_sequence_ids = r$cpr_sequences, nonCPR_sequence_ids = r$host_sequences,
      label_row1_cpr = CPR_LAB[[p]][1],
      label_row2_cpr = sprintf("%s \u00b7 %.1f kb", CPR_LAB[[p]][2], r$max_block_length / 1000),
      label_row2_nonCPR = NC_LAB[[key]][2], stringsAsFactors = FALSE)
    mk <- function(d, side, arc) data.frame(arc = arc, side = side, sequence_id = d$sequence_id, type = d$type,
                                            sample = d$sample, environment = d$environment, taxonomy = d$taxonomy,
                                            length = d$length, stringsAsFactors = FALSE)
    tiles[[paste0("c", p)]] <- mk(ct, "CPR", p)
  }
  for (k in names(nc_pairs)) tiles[[paste0("h", k)]] <- {
    d <- tiles_for("host", nc_pairs[[k]]); data.frame(arc = k, side = "non-CPR", sequence_id = d$sequence_id,
      type = d$type, sample = d$sample, environment = d$environment, taxonomy = d$taxonomy, length = d$length,
      stringsAsFactors = FALSE) }
  rib <- do.call(rbind, rows); til <- do.call(rbind, tiles)
  stopifnot(nrow(rib) == 9, length(unique(rib$nonCPR_arc_key)) == 8, sum(til$side == "CPR") == 15,
            sum(til$side == "non-CPR") == 17, nrow(til) == 32)
  write.csv(rib, file.path(out, paste0(NAME, "_source_data.csv")), row.names = FALSE)
  write.csv(pairs, file.path(out, paste0(NAME, "_source_data_blocks.csv")), row.names = FALSE)
  write.csv(til, file.path(out, paste0(NAME, "_source_data_sequences.csv")), row.names = FALSE)
  # the caption names a pair by its CPR lineage (the label drawn at its arc), never by the pair id
  nm <- function(v) if (length(v) > 1) paste0(paste(v[-length(v)], collapse = ", "), " and ", v[length(v)]) else v
  cpr_of <- function(sel) rib$cpr_arc_label[sel]
  two <- names(which(table(rib$nonCPR_arc_key) > 1))
  stopifnot(length(two) == 1, sum(rib$nonCPR_arc_key == two) == 2)
  env_cpr <- function(e) { v <- cpr_of(rib$cpr_arc_environment == e); stopifnot(length(v) >= 1); v }
  stopifnot(setequal(rib$cpr_arc_environment, c("wastewater treatment", "mine", "pig gut", "anaerobic digester")),
            identical(rib$cpr_arc_environment, rib$nonCPR_arc_environment))
  w <- grep("wwtp_slu1_18528_L", rib$cpr_sequence_ids, fixed = TRUE)
  stopifnot(length(w) == 1)
  cap <- paste0(
    "Large-serine-recombinase elements shared between CPR bacteria and organisms of other phyla. ",
    "The ring holds nine CPR arcs (Patescibacteriota, left) and eight non-CPR arcs (right; the ", NC_LAB[[two]][1],
    " arc receives two ribbons, those of ", nm(cpr_of(rib$nonCPR_arc_key == two)),
    "); arcs are not drawn to genome scale (sequence lengths span 18 kb to 10.5 Mb), every ribbon end has the ",
    "same angular width, and an arc stands for one to six sequences (15 CPR and 17 non-CPR sequences in all). ",
    "Each ribbon is one pair, coloured by the maximum nucleotide identity of the shared block (light, ",
    "95 %; dark, 100 %), with the edge line type giving the evidence tier (solid, read support on both sides and a circular genome on the ",
    "CPR side; dashed, read support on both sides but the CPR side is one linear contig classified on few marker genes; dotted, only one boundary of ",
    "the CPR side could be tested). Outside labels give, for CPR arcs, the genus or family, the class and the length ",
    "of the shared block, and, for non-CPR arcs, the lineage and phylum; a pair is named here by its CPR lineage. ",
    "A pair is listed when a block of at least 2 kb at 95 % nucleotide identity or more holds a full large serine recombinase ",
    "gene on both sides; the non-CPR side is a candidate host and no pair is a demonstrated host. ",
    "Both copies were seen in the same sample for the pairs of ", nm(cpr_of(rib$same_sample == "yes")), " (not for ",
    nm(cpr_of(rib$same_sample == "no")), "). ",
    "The sequences come from wastewater treatment systems (", nm(env_cpr("wastewater treatment")),
    "; activated sludge of one plant at several dates, wastewater sludge, an anammox reactor and a nutrient removal pilot plant), a mine metagenome (", nm(env_cpr("mine")),
    "), pig gut (", nm(env_cpr("pig gut")), ") and an anaerobic digester (", nm(env_cpr("anaerobic digester")), "). ",
    "One CPR sequence of the ", rib$cpr_arc_label[w], " pair (wwtp_slu1_18528_L, a linear contig) carries the per-contig GTDB-Tk label WWE3 while the two ",
    "circular genomes of the pair are Minisyncoccia, genus UBA5272.\n")
  writeLines(cap, file.path(out, paste0(NAME, "_caption.txt")), sep = "")
}

# ------------------------------------------------------------------------------------------------ draw
# Base graphics, user coordinates = millimetres, origin = the ring centre. t = degrees from the top of a half,
# downward (the left half is the CPR side, the right half its mirror image).
# A geometry g: page W x H (mm), ring centre (cx from the left edge, cy from the TOP edge), outer radius R, legend
# "below" (stand-alone figure) or "right" (panel of a larger page), background, text sizes fs (pt: label row 1, row 2,
# the two headings, legend) and S, the factor by which the device is larger than the page.
# Text and the PDF devices: cairo_pdf places glyphs on whole device units (Pango), which at 6 pt shows as uneven
# letter spacing. So the stand-alone PDF is written by pdf() (Helvetica; one string = one text object), and the panel,
# which must carry the font of the figure it goes into, by cairo_pdf on a page S = 10 times too large that the caller
# scales down when it lays it over its own page (the rounding is then a tenth of a point of the final page).
GEOM_ALONE <- list(W = 150, H = 120.5, cx = 75, cy = 54.5, R = 40, legend = "below", bg = "white", fs = c(6.5, 5.5, 8, 6), S = 1)
PANEL_S <- 10
LAB_SEP <- 7.0                                # least distance between two label centres, mm
GAP_OPEN <- 8; GAP_ARC <- 2.0                 # degrees: opening between the halves (top, bottom), gap between arcs
U <- (180 - GAP_OPEN - 8 * GAP_ARC) / 9       # one ribbon end, degrees
K_NAT <- 0.80; Y_EVEN <- 0.75; W_NAT <- 0.5   # where a ribbon edge crosses the vertical mid line (see y_mid)
MID_INSET <- 0.3                              # mm taken off each ribbon edge at the mid line: neighbouring edge styles stay apart
CX <- 0.8                                     # Bezier control points at CX times the x of the ribbon end
COL_CPR <- "#D55E00"; COL_NC <- "#8C8C8C"; INK <- "#1A1A1A"; MUTED <- "#6B6B6B"
TIER_LTY <- c("firm" = "solid", "few marker genes" = "42", "one boundary tested" = "13")
PT <- function(x) x / 12                      # point size -> cex at the 12 pt device default
ID_COLS <- viridisLite::mako(256, begin = 0.50, end = 0.95, direction = -1)   # light = 95 %, mid blue = 100 %: the dark edge styles stay readable on every fill
id_col <- function(f) ID_COLS[pmin(256, pmax(1, round(1 + 255 * (f * 100 - 95) / 5)))]   # identity fraction, 95-100 %

xy <- function(side, t, r) {
  a <- (if (side == "L") 90 + t else 90 - t) * pi / 180
  cbind(r * cos(a), r * sin(a))
}
arc_band <- function(side, t0, t1, r0, r1, ...) {
  tt <- seq(t0, t1, length.out = max(2, ceiling(abs(t1 - t0) * 3)))
  polygon(rbind(xy(side, tt, r1), xy(side, rev(tt), r0)), ...)
}
unit_t0 <- function(i) GAP_OPEN / 2 + (i - 1) * (U + GAP_ARC)
# cubic Bezier from P to Q with both control points at one height, solved to pass y_b at t = 0.5
bez <- function(P, Q, yb, n = 120) {
  yc <- (yb - 0.125 * (P[2] + Q[2])) / 0.75
  s <- seq(0, 1, length.out = n)
  cbind((1 - s)^3 * P[1] + 3 * (1 - s)^2 * s * CX * P[1] + 3 * (1 - s) * s^2 * CX * Q[1] + s^3 * Q[1],
        (1 - s)^3 * P[2] + 3 * (1 - s)^2 * s * yc + 3 * (1 - s) * s^2 * yc + s^3 * Q[2])
}

draw_ring <- function(rib, g, family, pdf_device = FALSE) {
  S <- g$S; fs <- g$fs
  # pdf() draws the character "-" as a minus sign; the soft hyphen (0xAD) is the hyphen glyph of its encoding
  hyp <- function(x) if (pdf_device) gsub("-", "\u00ad", x, fixed = TRUE) else x
  for (k in c("cpr_arc_label", "nonCPR_arc_label")) rib[[k]] <- hyp(rib[[k]])
  R_OUT <- g$R; R_BAND <- R_OUT - 2.0; R_RIB <- R_OUT - 2.7; R_LAB <- R_OUT + 2.2
  # height at which the ribbon edge that ends at angle t crosses x = 0: half a straight chord pulled towards the
  # centre (K_NAT), half an even division of the mid line (Y_EVEN): the first and the last ribbon keep a visible width
  y_mid <- function(t) R_RIB * (W_NAT * K_NAT * cos(t * pi / 180) + (1 - W_NAT) * Y_EVEN * (90 - t) / 90)
  par(mar = c(0, 0, 0, 0), xaxs = "i", yaxs = "i", ps = 12 * S, bg = g$bg, lend = "butt", ljoin = "round", family = family)
  plot.new()
  plot.window(xlim = c(-g$cx, g$W - g$cx), ylim = c(g$cy - g$H, g$cy), asp = 1)
  n <- nrow(rib)
  t0 <- unit_t0(seq_len(n)); t1 <- t0 + U
  # ribbons: unit i of the left half to unit i of the right half
  for (i in seq_len(n)) {
    top <- bez(xy("L", t0[i], R_RIB), xy("R", t0[i], R_RIB), y_mid(t0[i]) - MID_INSET)
    bot <- bez(xy("R", t1[i], R_RIB), xy("L", t1[i], R_RIB), y_mid(t1[i]) + MID_INSET)
    tt <- seq(t0[i], t1[i], length.out = 40)
    polygon(rbind(top, xy("R", tt, R_RIB), bot, xy("L", rev(tt), R_RIB)), col = id_col(rib$max_identity[i]), border = NA)
    lty <- TIER_LTY[[rib$evidence_tier[i]]]
    lines(top, col = INK, lwd = 0.9 * S, lty = lty); lines(bot, col = INK, lwd = 0.9 * S, lty = lty)
  }
  # arcs: colour band and labels
  # label heights: the arc middle, moved outwards from the equator where two labels would be closer than LAB_SEP
  spread <- function(y) {
    m <- which.min(abs(y))
    for (k in rev(seq_len(m - 1))) y[k] <- max(y[k], y[k + 1] + LAB_SEP)
    for (k in seq_len(length(y) - m) + m) y[k] <- min(y[k], y[k - 1] - LAB_SEP)
    y
  }
  label <- function(side, a0, a1, y, row1, row2, font1 = 1) {
    p <- xy(side, (a0 + a1) / 2, R_LAB)
    if (abs(y) < R_LAB) p[1] <- sign(p[1]) * max(abs(p[1]), sqrt(R_LAB^2 - y^2))
    p[2] <- y
    adj <- c(if (side == "L") 1 else 0, 0.5)
    text(p[1], p[2] + 1.3, row1, adj = adj, cex = PT(fs[1]), font = font1, col = INK)
    text(p[1], p[2] - 1.45, row2, adj = adj, cex = PT(fs[2]), col = MUTED)
    w <- max(strwidth(row1, cex = PT(fs[1]), font = font1), strwidth(row2, cex = PT(fs[2])))
    c(x_ring = p[1], x_outer = p[1] + (if (side == "L") -w else w), y = p[2])     # the label's end at the ring, its far end, its middle
  }
  anchors <- list()
  page <- function(side, key, b) data.frame(side = side, arc = key, x_ring_mm = g$cx + b[["x_ring"]], x_outer_mm = g$cx + b[["x_outer"]],
                                            y_mm = g$cy - b[["y"]], stringsAsFactors = FALSE)
  ital <- function(v) if (isTRUE(as.logical(v))) 3 else 1
  yl <- spread(xy("L", (t0 + t1) / 2, R_LAB)[, 2])
  for (i in seq_len(n)) {
    arc_band("L", t0[i], t1[i], R_BAND, R_OUT, col = COL_CPR, border = NA)
    b <- label("L", t0[i], t1[i], yl[i], rib$cpr_arc_label[i], rib$label_row2_cpr[i], font1 = ital(rib$cpr_arc_italic[i]))
    anchors[[length(anchors) + 1]] <- page("CPR", rib$pair_id[i], b)
  }
  keys <- unique(rib$nonCPR_arc_key)
  span <- t(sapply(keys, function(k) {
    u <- which(rib$nonCPR_arc_key == k)
    stopifnot(all(diff(u) == 1))             # the pairs of one non-CPR arc are neighbours in the ring
    c(t0[min(u)], t1[max(u)], u[1])
  }))
  yr <- spread(xy("R", (span[, 1] + span[, 2]) / 2, R_LAB)[, 2])
  for (j in seq_along(keys)) {
    arc_band("R", span[j, 1], span[j, 2], R_BAND, R_OUT, col = COL_NC, border = NA)
    u <- span[j, 3]
    b <- label("R", span[j, 1], span[j, 2], yr[j], rib$nonCPR_arc_label[u], rib$label_row2_nonCPR[u],
               font1 = ital(rib$nonCPR_arc_italic[u]))
    anchors[[length(anchors) + 1]] <- page("non-CPR", keys[j], b)
  }
  hx <- abs(xy("L", t0[1] + U / 2, R_LAB)[1]); hy <- max(yl[1], yr[1]) + 7.4
  text(-hx, hy, "CPR", adj = c(1, 0.5), cex = PT(fs[3]), font = 2, col = COL_CPR)
  text(hx, hy, hyp("non-CPR"), adj = c(0, 0.5), cex = PT(fs[3]), font = 2, col = "#6E6E6E")
  # legend: ribbon edges, identity; a strip under the ring, or a block at its right
  if (g$legend == "below") {
    ly <- -(R_OUT + 13.5) - c(0, 4.2, 8.4); lx <- -46; bx <- 18; by <- ly[2] - 0.4
  } else {
    ly <- 12 - c(0, 4.2, 8.4); lx <- R_OUT + 30; bx <- lx; by <- -11.5
  }
  edge <- c("circular CPR genome" = "firm", "CPR contig, few marker genes" = "few marker genes",
            "CPR contig, one junction tested" = "one boundary tested")
  stopifnot(setequal(edge, names(TIER_LTY)))
  for (q in seq_along(edge)) {
    rect(lx, ly[q] - 1.2, lx + 6.5, ly[q] + 1.2, col = "#DDDDDD", border = NA)
    segments(lx, ly[q] + c(-1.2, 1.2), lx + 6.5, ly[q] + c(-1.2, 1.2), col = INK, lwd = 0.9 * S, lty = TIER_LTY[[edge[q]]])
    text(lx + 8.3, ly[q], names(edge)[q], adj = c(0, 0.5), cex = PT(fs[4]), col = INK)
  }
  bw <- 28; bh <- 2.6
  xs <- seq(bx, bx + bw, length.out = 257)
  rect(xs[-257], by, xs[-1], by + bh, col = ID_COLS, border = NA)
  for (v in 95:100) segments(bx + bw * (v - 95) / 5, by, bx + bw * (v - 95) / 5, by - 0.8, col = INK, lwd = 0.5 * S)
  text(bx + c(0, bw), by - 2.4, c("95", "100"), adj = c(0.5, 0.5), cex = PT(fs[4]), col = INK)
  text(bx + bw / 2, by + bh + 1.9, "identity (%)", adj = c(0.5, 0.5), cex = PT(fs[4]), col = INK)
  lw_ <- max(lx + 8.3 + max(strwidth(names(edge), cex = PT(fs[4]))), bx + bw + strwidth("100", cex = PT(fs[4])) / 2)
  anchors[[length(anchors) + 1]] <- data.frame(side = "legend", arc = "", x_ring_mm = g$cx + min(lx, bx), x_outer_mm = g$cx + lw_,
                                               y_mm = g$cy - ly[1], stringsAsFactors = FALSE)
  invisible(do.call(rbind, anchors))
}

main <- function() {
  build()
  rib <- read.csv(file.path(out, paste0(NAME, "_source_data.csv")), stringsAsFactors = FALSE)
  g <- GEOM_ALONE
  grDevices::pdf(file.path(out, paste0(NAME, ".pdf")), width = g$W / 25.4, height = g$H / 25.4, useDingbats = FALSE)
  draw_ring(rib, g, "Helvetica", pdf_device = TRUE); dev.off()
  grDevices::embedFonts(file.path(out, paste0(NAME, ".pdf")), options = "-dPDFSETTINGS=/prepress")   # ghostscript embeds the Helvetica metric clone (the base 14 fonts are embedded only under this setting)
  ragg::agg_png(file.path(out, paste0(NAME, ".png")), width = g$W, height = g$H, units = "mm", res = 300)
  draw_ring(rib, g, "Arial"); dev.off()
  if (!is.null(panel_pdf)) {
    v <- as.numeric(strsplit(panel_geom, ",")[[1]])
    stopifnot(length(v) == 5, !anyNA(v))
    gp <- list(W = v[1], H = v[2], cx = v[3], cy = v[4], R = v[5], legend = "right", bg = "transparent",
               fs = c(6, 5.4, 7, 5.7), S = PANEL_S)
    grDevices::cairo_pdf(panel_pdf, width = PANEL_S * gp$W / 25.4, height = PANEL_S * gp$H / 25.4, bg = "transparent")
    anc <- draw_ring(rib, gp, panel_family); dev.off()
    if (!is.null(panel_anchors)) write.csv(anc, panel_anchors, row.names = FALSE)
    cat("panel:", panel_pdf, "(page", PANEL_S, "times too large, to be scaled down)\n")
  }
  files <- paste0(NAME, c(".pdf", ".png", "_source_data.csv", "_source_data_blocks.csv", "_source_data_sequences.csv",
                          "_caption.txt"))
  if (!is.null(repo_copy)) {
    dir.create(repo_copy, recursive = TRUE, showWarnings = FALSE)
    file.copy(file.path(out, files), repo_copy, overwrite = TRUE)
  }
  cat(file.path(out, files), sep = "\n")
  for (r in seq_len(nrow(rib)))
    cat(sprintf("%s\t%.1f kb\t%s\tsame_sample=%s\t%s\tn_CPR=%d\tn_nonCPR=%d\t%s\n", rib$pair_id[r],
                rib$max_block_length[r] / 1000, ident_text(rib$min_identity[r], rib$max_identity[r]),
                rib$same_sample[r], rib$evidence_tier[r], rib$n_cpr_sequences[r], rib$n_nonCPR_sequences[r],
                rib$nonCPR_arc_key[r]))
  cat(readLines(file.path(out, paste0(NAME, "_caption.txt"))), sep = "\n")
}
main()
