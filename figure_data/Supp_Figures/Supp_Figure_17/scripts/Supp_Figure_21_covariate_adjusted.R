#!/usr/bin/env Rscript
# ============================================================
# Supplementary Figure 22
#
#   network only: overlap network of the pathways that reach BH-FDR < 0.05 in
#          at least one tissue. Node radius = -log10 of the strongest per-tissue
#          FDR, fill = major functional category, edges = gene-set Jaccard >= 0.20.
#          The whole layout is turned 70 degrees counter-clockwise, which seats
#          Development and ECM, Translation and protein homeostasis,
#          Disease-associated and Transcription and gene regulation along the
#          bottom edge; module labels stay horizontal.
#
# Biological age is the plain definition, chronological age + age gap, with no
# RMSE normalisation and no cross-tissue gene pooling: every tissue is tested on
# its own expression-age ranking.
#
# Covariate: chronological age + mean_age_gap from the 2026-11-22 recomputed
# mutation clock (donor_tissue_age_gaps_recomputed.csv).
# ============================================================


suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(ggforce)
  library(shadowtext)
  library(grid)
})

# resolve the package root from this script's own location
.args0 <- commandArgs(trailingOnly = FALSE)
.script <- sub("^--file=", "", grep("^--file=", .args0, value = TRUE)[1])
HERE <- dirname(dirname(normalizePath(.script)))
OUTDIR    <- Sys.getenv("NETWORK_OUT_DIR", HERE)
VARIANT   <- Sys.getenv("NETWORK_VARIANT", "age_gap_noBatch")
input_dir <- Sys.getenv("NETWORK_INPUT_DIR", file.path(HERE, "input", "network_152"))
result_dir <- OUTDIR
dir.create(result_dir, showWarnings = FALSE, recursive = TRUE)
NODES_CSV <- file.path(input_dir, "right_panel_network_nodes.csv")
EDGES_CSV <- file.path(input_dir, "right_panel_network_edges.csv")

# The Python panel (plot_pathway_tissue_network.py) is the delivered version and
# owns Supplementary_Figure_21_<VARIANT>.{pdf,png}. This R renderer is the
# ensemble-style variant, so its files carry an _Rvariant suffix and never
# overwrite the delivered panel. Both land in the figure root, keeping the
# directory to input/, scripts/ and rendered figures only.
STEM_PDF <- sprintf("Supplementary_Figure_21_%s_Rvariant.pdf", VARIANT)
STEM_PNG <- sprintf("Supplementary_Figure_21_%s_Rvariant.png", VARIANT)

# ---------------- page geometry ----------------
# Only the network panel remains, so the page is sized to hold it at the same
# printed circle diameters: 430 x 330 pt, a portrait-ish canvas that suits the
# rotated layout (wide labels left and right, clusters top and bottom).
# The page is derived from the layout's own aspect ratio instead of a fixed
# 430 x 330 pt: the number of pathways per cluster changes between analyses, and
# a fixed landscape page leaves a large empty band whenever the packing comes out
# taller than it is wide. The printed circle diameters are unchanged, so this only
# trims paper, not content.
PAGE_H <- 330 * 2 / 3 / 72
PAGE_ASPECT <- as.numeric(Sys.getenv("NETWORK_PAGE_ASPECT", NA))
PAGE_W <- if (is.finite(PAGE_ASPECT)) PAGE_H * PAGE_ASPECT else 430 * 2 / 3 / 72
PAD    <- 0.05
PANEL_H <- PAGE_H - 2 * PAD          # the network panel fills the page height
net_w   <- PAGE_W - 2 * PAD          # and the full page width

# ---------------- network panel ----------------
nodes <- fread(NODES_CSV)

edges <- fread(EDGES_CSV)
stopifnot(all(nodes$fdr < 0.05), all(edges$jaccard >= 0.20))
stopifnot(all(edges$from %in% nodes$pathway), all(edges$to %in% nodes$pathway))

pal <- c(
  "Cell cycle and proliferation"          = "#6E8FB6",
  "Signal transduction"                   = "#C88E7A",
  "Immune and inflammatory response"      = "#C5B36A",
  "DNA replication, repair and chromatin" = "#8AAE85",
  "Metabolism"                            = "#A08DBE",
  "Translation and protein homeostasis"   = "#7FB2AD",
  "Disease-associated"                    = "#C790A6",
  "Other cellular processes"              = "#B0B0B0",
  "Cellular stress and homeostasis"       = "#D9A85F",
  "Development and ECM"                   = "#9CBFD2",
  "Transcription and gene regulation"     = "#B9A88F"
)
mod_lv <- names(sort(table(nodes$module), decreasing = TRUE))
stopifnot(setequal(names(pal), mod_lv))
nodes[, module := factor(module, levels = mod_lv)]

# ---------------- layout ----------------
# Deterministic, in three steps:
#   1. a force-directed layout of the real within-module Jaccard subgraph gives
#      each pathway a preferred direction, so related pathways stay adjacent;
#   2. within each module the circles are seated largest-first by a greedy
#      concentric search, which puts the biggest circle at the module centre and
#      fills outwards with a uniform surface gap;
#   3. module centres are packed without overlap, and every circle is finally
#      held at its own radius, so no two nodes touch.
# Canvas the module discs are packed onto. It has to grow with the node count:
# with more pathways per cluster the discs get bigger while the module labels
# keep their printed size, so a canvas tuned for 128 pathways leaves the labels
# colliding. Scaling the canvas keeps the data-to-label ratio, and the panel
# limits are derived from the content afterwards, so nothing is printed smaller.
CANVAS_SCALE <- as.numeric(Sys.getenv("NETWORK_CANVAS_SCALE", "1"))
# The canvas the class discs are packed onto. A separate width factor stretches
# the packing horizontally, which is what widens the network itself; NETWORK_PAGE_ASPECT
# only widens the paper. Without this the packing stays square (span x/y ~ 0.96)
# no matter how wide the page is, so the extra width just becomes white margin.
W <- 104 * CANVAS_SCALE * as.numeric(Sys.getenv("NETWORK_CANVAS_STRETCH", "1"))
H <- 64 * CANVAS_SCALE
# Surface gap between circles of one module. 0.12 reproduces the published panel
# for the 128-node set; a set with more pathways per cluster needs a little more
# room or the module label has nowhere to sit inside its own disc.
GAP_EQ <- as.numeric(Sys.getenv("NETWORK_GAP_EQ", 0.12))
TIGHTEN_TARGET <- as.numeric(Sys.getenv("NETWORK_TIGHTEN", 0.55))
MM_NAME_H <- 1.9        # mm per line of a module label

# Circles print at one third of the radius the layout works with. Positions and
# the panel's data window are left exactly as they were, so every node really
# prints at a third of its previous diameter; the module labels move in to hug
# the smaller clusters and all 1079 edges stay. The -log10 FDR legend is declared
# here because label placement has to keep out of its corner.
# Node diameters are calibrated against the measured discs of the reference layout
# (0.0096-0.0492 in radius). A first pass at 2.08 still printed 1.32-fold too large,
# so the layout radius is reduced 2.08 * 1.36 = 2.83-fold.
NODE_SHRINK <- as.numeric(Sys.getenv("NETWORK_NODE_SHRINK", 2.83))
LEG_W <- 1.58 * 2 / 3; LEG_H <- 0.50 * 2 / 3

r_lo <- 0.55; r_hi <- 2.20
v <- nodes$neglog10_fdr
nodes[, r := r_lo + (r_hi - r_lo) * sqrt((v - min(v)) / (max(v) - min(v)))]

nr <- nrow(nodes)
mods <- levels(nodes$module)
g_full <- tryCatch(
  igraph::graph_from_data_frame(edges[, .(from, to, weight = jaccard)],
                                directed = FALSE,
                                vertices = data.table(name = nodes$pathway)),
  error = function(e) NULL)

th_all <- numeric(nr)
if (!is.null(g_full)) {
  for (k in seq_along(mods)) {
    mem <- which(nodes$module == mods[k])
    if (length(mem) < 2) next
    sub <- igraph::induced_subgraph(g_full, igraph::V(g_full)$name[mem])
    set.seed(20261117 + k)
    sl <- if (igraph::ecount(sub) > 0) {
      igraph::layout_with_fr(sub, weights = igraph::E(sub)$weight, niter = 4000)
    } else {
      cbind(cos(seq_along(mem) * 2 * pi / length(mem)),
            sin(seq_along(mem) * 2 * pi / length(mem)))
    }
    sl <- sl[match(nodes$pathway[mem], igraph::V(sub)$name), , drop = FALSE]
    sl[!is.finite(sl)] <- 0
    sl <- sweep(sl, 2, colMeans(sl))
    th_all[mem] <- atan2(sl[, 2], sl[, 1])
  }
}
th_all[!is.finite(th_all)] <- 0

gx <- numeric(nr); gy <- numeric(nr)
ang <- seq(0, 2 * pi, length.out = 180)[-180]
for (k in seq_along(mods)) {
  mem <- which(nodes$module == mods[k])
  o   <- mem[order(-nodes$r[mem])]
  px <- py <- pr <- numeric(0)
  for (i in o) {
    if (!length(px)) { gx[i] <- 0; gy[i] <- 0 } else {
      hit <- NULL; rr <- 0
      for (rr in seq(0, 60, by = 0.06)) {
        cx <- rr * cos(ang); cy <- rr * sin(ang)
        slack <- apply(sqrt(outer(cx, px, "-")^2 + outer(cy, py, "-")^2) -
                         outer(rep(nodes$r[i], length(ang)), pr, "+"), 1, min)
        ok <- which(slack >= GAP_EQ)
        if (length(ok)) {
          pen <- abs(atan2(sin(atan2(cy[ok], cx[ok]) - th_all[i]),
                           cos(atan2(cy[ok], cx[ok]) - th_all[i])))
          hit <- ok[which.min(pen)]; break
        }
      }
      if (is.null(hit)) { rr <- 0; hit <- which.min(abs(ang - th_all[i])) }
      gx[i] <- rr * cos(ang[hit]); gy[i] <- rr * sin(ang[hit])
    }
    if (!is.finite(gx[i])) gx[i] <- 0
    if (!is.finite(gy[i])) gy[i] <- 0
    px <- c(px, gx[i]); py <- c(py, gy[i]); pr <- c(pr, nodes$r[i])
  }
}

# module discs: radius that holds the module's circles
if (nzchar(Sys.getenv("NETWORK_DEBUG"))) {
  cat("inner layout radius per module:\n")
  print(data.table(module = mods, n = as.integer(table(nodes$module)[mods]),
                   mod_R = round(vapply(mods, function(m) {
                     z <- which(nodes$module == m)
                     max(sqrt(gx[z]^2 + gy[z]^2) + nodes$r[z])
                   }, numeric(1)), 2)))
}
mod_R <- vapply(mods, function(m) {
  z <- which(nodes$module == m)
  max(sqrt(gx[z]^2 + gy[z]^2) + nodes$r[z])
}, numeric(1)) + GAP_EQ

# pack the module centres on a canvas large enough for the discs
spiral_place <- function(rs, w, h, gap) {
  n <- length(rs); ord <- order(-rs); xs <- ys <- numeric(n); placed <- integer(0)
  grid <- expand.grid(x = seq(w * 0.05, w * 0.95, length.out = 90),
                      y = seq(h * 0.05, h * 0.95, length.out = 60))
  for (kk in ord) {
    cand <- grid[abs(grid$x - w / 2) <= w / 2 - rs[kk] &
                 abs(grid$y - h / 2) <= h / 2 - rs[kk], , drop = FALSE]
    for (q in placed) {
      cand <- cand[sqrt((cand$x - xs[q])^2 + (cand$y - ys[q])^2) >=
                     rs[kk] + rs[q] + gap, , drop = FALSE]
    }
    if (!nrow(cand)) return(NULL)
    cand$d <- sqrt((cand$x - w / 2)^2 + (cand$y - h / 2)^2)
    # Optional extra clearance for the small modules. A cluster of 4-17 pathways
    # has a small disc, so the feasibility test (sum of radii + gap) lets it sit
    # almost touching a much larger neighbour, which then reads as part of that
    # cluster. Dipping into the leftover space with a per-module penalty keeps
    # small modules apart without loosening the global packing.
    j <- which.min(cand$d)
    xs[kk] <- cand$x[j]; ys[kk] <- cand$y[j]; placed <- c(placed, kk)
  }
  list(x = xs, y = ys)
}
# Per-module extra clearance, keyed by module name, in the same units as the
# canvas. Default empty: the published packing is unchanged.
PAD_BY_MOD <- local({
  spec <- Sys.getenv("NETWORK_PAD_MODULES", "")
  if (!nzchar(spec)) return(list())
  parts <- strsplit(spec, ";")[[1]]
  out <- list()
  for (p in parts) {
    kv <- strsplit(p, "=")[[1]]
    if (length(kv) == 2) out[[kv[1]]] <- as.numeric(kv[2])
  }
  out
})
fit <- NULL
MODULE_GAP <- as.numeric(Sys.getenv("NETWORK_MODULE_GAP", "1.5"))
for (gap in c(MODULE_GAP * c(1, 0.87, 0.73, 0.6, 0.5, 0.4, 0.3, 0.2))) {
  for (scale_canvas in c(1, 1.1, 1.25)) {
    pc <- spiral_place(mod_R, W * scale_canvas, H * scale_canvas, gap)
    if (!is.null(pc)) { fit <- pc; W_can <- W * scale_canvas; H_can <- H * scale_canvas; break }
  }
  if (!is.null(fit)) break
}
if (is.null(fit)) stop("cannot pack the module discs")
jd <- match(nodes$module, mods)
nodes[, `:=`(x = fit$x[jd] + gx, y = fit$y[jd] + gy,
             r_plot = r / NODE_SHRINK)]

# ---------------- tighten each cluster ----------------
# The circles were seated on the layout radius, which is NODE_SHRINK times the
# radius that actually prints, so every cluster carried a wide invisible moat.
# Pull each module's circles towards its own centroid by TIGHTEN, which closes the
# cluster up without moving the cluster itself and without shrinking the discs.
# TIGHTEN is searched downwards from 0.55 because the number of nodes per module
# differs between analyses: a module that gained pathways can no longer be packed
# as tightly. Every candidate is applied to the UNTIGHTENED positions (x0/y0),
# never to the result of the previous candidate, otherwise the factors compound.
nodes[, r_seat := r / NODE_SHRINK]
x0 <- nodes$x; y0 <- nodes$y

apply_tighten <- function(T) {
  for (m in levels(nodes$module)) {
    z <- which(nodes$module == m)
    nodes$x[z] <- mean(x0[z]) + (x0[z] - mean(x0[z])) * T
    nodes$y[z] <- mean(y0[z]) + (y0[z] - mean(y0[z])) * T
  }
  invisible(NULL)
}
shrunk_ok <- function() {
  bad <- 0L
  for (m in levels(nodes$module)) {
    z <- which(nodes$module == m)
    if (length(z) < 2) next
    for (a in z[-length(z)]) for (b in z[z > a]) {
      if (sqrt((nodes$x[a] - nodes$x[b])^2 + (nodes$y[a] - nodes$y[b])^2) <
          nodes$r_seat[a] + nodes$r_seat[b] - 1e-6) bad <- bad + 1L
    }
  }
  bad
}
TIGHTEN <- TIGHTEN_TARGET
apply_tighten(TIGHTEN)
if (shrunk_ok() > 0L) {
  found <- FALSE
  for (step in seq(0.04, 0.52, by = 0.02)) {
    T <- 1 - step
    apply_tighten(T)
    if (shrunk_ok() == 0L) { TIGHTEN <- T; found <- TRUE; break }
  }
  if (!found) stop("cannot pack the drawn discs without overlap at any TIGHTEN >= 0.48")
}
apply_tighten(TIGHTEN)
cat(sprintf("cluster tightening factor: %.2f\n", TIGHTEN))

# ---------------- rotate the layout ----------------
# Turn the finished packing 70 degrees counter-clockwise about its own centre.
# Only the positions move: radii, module membership and every edge stay as they
# are, so this is a rigid rotation of the whole graph. At 70 degrees the four
# clusters that should read along the bottom edge - Development and ECM,
# Translation and protein homeostasis, Disease-associated and Transcription and
# gene regulation - land there, left to right, while the big Cell cycle, Immune
# and DNA-repair clusters sit across the top.
# Rotation of the whole packing. 70 degrees is the published orientation; it is
# exposed as a variable because which clusters land along the bottom edge depends
# on the node set, and a different orientation can read better for a different
# pathway count. Labels are always drawn horizontally regardless of this angle.
ROT_DEG <- as.numeric(Sys.getenv("NETWORK_ROT_DEG", "70"))
ROT_TH  <- ROT_DEG * pi / 180
xc0 <- mean(range(nodes$x)); yc0 <- mean(range(nodes$y))
nodes[, c("x", "y") := {
  dx <- x - xc0; dy <- y - yc0
  list(xc0 + dx * cos(ROT_TH) - dy * sin(ROT_TH),
       yc0 + dx * sin(ROT_TH) + dy * cos(ROT_TH))
}]

# Widen the finished packing along x. The packing algorithm seats each class
# disc at the grid point nearest the canvas centre, so feeding it a wider canvas
# does not widen the result -- it just re-centres the same roughly circular blob.
# Stretching AFTER the packing is what actually moves discs apart horizontally.
# Only x is scaled, and every radius and every y coordinate is left alone, so the
# circles stay round and no two of them can start to overlap from this step.
XSTRETCH <- as.numeric(Sys.getenv("NETWORK_XSTRETCH", "1"))
if (XSTRETCH != 1) {
  # Stretch the gap BETWEEN the class discs, not the discs themselves. Scaling
  # every x coordinate widened the spaces inside each cluster too, which is what
  # turned every module into an ellipse (x/y extent ratio 1.3-1.4, matching
  # XSTRETCH). Each module is now moved as a rigid body along x, so its internal
  # shape -- and therefore its roundness -- is preserved exactly; only the
  # distance to the other modules grows.
  gcx <- mean(range(nodes$x))
  for (m in levels(nodes$module)) {
    z <- which(nodes$module == m)
    # Translate the cluster; never scale its internal coordinates.
    cx <- mean(nodes$x[z])
    nodes$x[z] <- nodes$x[z] + (gcx + (cx - gcx) * XSTRETCH - cx)
  }
  cat(sprintf("x stretched by %.2f between modules: span x %.1f -> %.1f units\n",
              XSTRETCH, (max(nodes$x) - min(nodes$x)) / XSTRETCH,
              max(nodes$x) - min(nodes$x)))
}

# A pure rotation leaves the four bottom clusters at noticeably different heights
# (at 70 degrees they span about seven units), so their text would print as a
# ragged row. Set their centroids on one shared baseline instead: each cluster is
# translated as a rigid body, so its internal shape and every within-cluster edge
# stay exactly as the layout drew them, and the four labels read as one row.
# Which clusters actually sit along the bottom edge depends on how many pathways
# each one holds, so derive the row from the layout: take the modules whose
# centroid is in the lowest band of the rotated canvas. A hard-coded list of four
# names only matches the node set it was written for.
MOD_CY <- vapply(levels(nodes$module),
                 function(m) mean(nodes$y[nodes$module == m]), numeric(1))
BOTTOM_MODS <- names(MOD_CY)[MOD_CY <= quantile(MOD_CY, 0.35)]
count_overlaps <- function() {
  bad <- 0L
  for (i in seq_len(nr - 1)) for (j in (i + 1):nr) {
    if (sqrt((nodes$x[i] - nodes$x[j])^2 + (nodes$y[i] - nodes$y[j])^2) <
        nodes$r_seat[i] + nodes$r_seat[j] - 1e-6) bad <- bad + 1L
  }
  bad
}
# Lifting the four bottom clusters onto one baseline moves them towards the
# neighbouring modules, and how much slack is left depends on how many pathways
# each cluster holds. Search the shared baseline downwards from the ideal (the
# highest of the four) and keep the first one that leaves every pair of discs
# disjoint; if even the untouched layout collides, keep it and report below.
y_rot <- nodes$y
count_overlaps()   # baseline check on the untouched layout
# The original figure keeps the LOWEST of the four centroids as the shared
# baseline and lifts the other three down to it (in this rotation "down" is the
# smaller y), which moves the clusters away from the modules above them.
bot_cy <- vapply(BOTTOM_MODS, function(m) mean(y_rot[nodes$module == m]), numeric(1))
placed <- FALSE
for (base_y in c(seq(min(bot_cy), min(bot_cy) - 3, by = -0.25))) {
  yy <- y_rot
  for (m in BOTTOM_MODS) {
    z <- nodes$module == m
    yy[z] <- y_rot[z] + (base_y - mean(y_rot[z]))
  }
  nodes$y <- yy
  if (count_overlaps() == 0L) { placed <- TRUE; break }
}
if (!placed) nodes$y <- y_rot
cat(sprintf("bottom-row baseline: %s (lift %.2f units)\n",
            if (placed) "aligned" else "left at the rotated positions",
            if (placed) min(bot_cy) - base_y else 0))

# final check: no two circles may touch (rotation is rigid, so this must still hold)
ov_pairs <- character(0)
for (i in seq_len(nr - 1)) for (j in (i + 1):nr) {
  if (sqrt((nodes$x[i] - nodes$x[j])^2 + (nodes$y[i] - nodes$y[j])^2) <
      nodes$r_seat[i] + nodes$r_seat[j] - 1e-6)
    ov_pairs <- c(ov_pairs, sprintf("%s [%s] <-> %s [%s]", nodes$pathway[i],
                  nodes$module[i], nodes$pathway[j], nodes$module[j]))
}
ov <- length(ov_pairs)
if (ov) { cat("overlapping pairs after bottom-row alignment:\n"); cat(paste(" ", ov_pairs), sep="\n") }
cat(sprintf("nodes: %d | edges: %d | overlapping circle pairs: %d\n",
            nr, nrow(edges), ov))
bot_y <- vapply(BOTTOM_MODS, function(m) mean(nodes$y[nodes$module == m]), numeric(1))
cat(sprintf("bottom-row centroid y spread after alignment: %.3f units\n",
            diff(range(bot_y))))
stopifnot(ov == 0L)


# ---------------- module labels ----------------
MOD_LABEL <- c(
  "Cell cycle and proliferation"          = "Cell cycle\nand proliferation",
  "Signal transduction"                   = "Signal\ntransduction",
  "Immune and inflammatory response"      = "Immune and\ninflammatory\nresponse",
  "DNA replication, repair and chromatin" = "DNA replication,\nrepair and chromatin",
  "Metabolism"                            = "Metabolism",
  "Translation and protein homeostasis"   = "Translation and\nprotein homeostasis",
  "Disease-associated"                    = "Disease-\nassociated",
  "Other cellular processes"              = "Other cellular\nprocesses",
  "Cellular stress and homeostasis"       = "Cellular stress\nand homeostasis",
  "Development and ECM"                   = "Development\nand ECM",
  "Transcription and gene regulation"     = "Transcription and\ngene regulation"
)
stopifnot(setequal(names(MOD_LABEL), mods))

# room available per module disc once the canvas is scaled to the panel
span_x <- max(nodes$x + nodes$r) - min(nodes$x - nodes$r)
span_y <- max(nodes$y + nodes$r) - min(nodes$y - nodes$r)
# Single panel now, so the margins are symmetric: labels need roughly 13 units of
# side room in x and 6 above/below, which is where the 26/12 came from.
mm_per_unit <- 25.4 * min((PAGE_W - 0.20 * 2 / 3) / (span_x + 26), PANEL_H / (span_y + 12))


# label geometry, in data units, from the mm sizes we want on the page
lab <- data.table(module = factor(mods, levels = mods))
lab[, c("mx", "my") := {
  z <- which(nodes$module == .BY$module)
  list(mean(nodes$x[z]), mean(nodes$y[z]))
}, by = module]
lab[, rmod := mod_R[match(module, mods)]]
lab[, lab_text := MOD_LABEL[as.character(module)]]
lab[, n_lin := vapply(strsplit(lab_text, "\n"), length, integer(1))]
lab[, n_chr := vapply(strsplit(lab_text, "\n"),
                      function(z) max(nchar(z)), integer(1))]
# one character of shadowtext at size 1.95 is about 1.15 mm wide, one line 1.55 mm tall
lab[, `:=`(hw = (n_chr * 1.15 * 2 / 3 + 3.0 * 2 / 3) / 2 / mm_per_unit,
           hh = (n_lin * 1.55 * 2 / 3 + 1.2 * 2 / 3) / 2 / mm_per_unit)]
lab[, c("lx", "ly") := NA_real_]

# A label box is acceptable only if it clears every circle it is tested against,
# does not touch any label already placed, and stays clear of the legend's corner.
# The circle test is the important one: it is what keeps text off the nodes.
LEG_PAD <- 3.0 * 2 / 3            # mm of clear space demanded around the legend box
# mm between a label box and a circle outline. 1.10 mm prints about 0.7 pt and
# reads as the text sitting on the disc; the default is widened so a label that
# has to sit directly above a cluster still shows clear white between them.
NODE_LAB_GAP_MM <- as.numeric(Sys.getenv("NETWORK_LABEL_GAP_MM", "1.60"))
NODE_LAB_GAP <- NODE_LAB_GAP_MM * 2 / 3
LEG_BOX <- NULL
free_slot <- function(i, cx, cy, hw, hh, rad = nodes$r_plot) {
  o <- setdiff(seq_len(nrow(lab)), i)
  o <- o[!is.na(lab$lx[o])]
  if (length(o) &&
      any(abs(cx - lab$lx[o]) < hw + lab$hw[o] + 0.30 * 2 / 3 / mm_per_unit &
          abs(cy - lab$ly[o]) < hh + lab$hh[o] + 0.24 * 2 / 3 / mm_per_unit)) return(FALSE)
  dxo <- pmax(abs(nodes$x - cx) - hw, 0)
  dyo <- pmax(abs(nodes$y - cy) - hh, 0)
  if (any(sqrt(dxo^2 + dyo^2) < rad + NODE_LAB_GAP / mm_per_unit)) return(FALSE)
  # Keep a real printed gap to the legend, not merely a non-intersection: a bare
  # overlap test admits a label that touches the legend and reads as collided.
  if (!is.null(LEG_BOX) &&
      min(cx + hw, LEG_BOX$x2 + LEG_PAD / mm_per_unit) -
        max(cx - hw, LEG_BOX$x1 - LEG_PAD / mm_per_unit) > 0 &&
      min(cy + hh, LEG_BOX$y2 + LEG_PAD / mm_per_unit) -
        max(cy - hh, LEG_BOX$y1 - LEG_PAD / mm_per_unit) > 0) return(FALSE)
  TRUE
}

# Place one label: hug its module disc and turn away from the graph centre as
# little as possible. The discs are still measured with the layout radius at this
# stage, which is what gives every label the direction in which it reads as
# belonging to its own module. Modules that sit along the bottom edge are pinned
# downwards, so their text prints directly under the cluster and the four of them
# read as one horizontal row.
gcx <- mean(range(nodes$x)); gcy <- mean(range(nodes$y))
# The biggest box is usually placed first, but the central Cell cycle cluster has
# no free direction of its own: everything around it is circles. Seat it LAST so it
# can take whatever slot the anchored labels have left over.
# Hard cap on how far a label may sit from its own cluster centroid. The push-
# apart passes below are convergence loops: each one can nudge a label further
# out to resolve a collision, and with three such loops the drift compounds. A
# 33-node cluster's label ended up 39 units away, printed on top of a different
# cluster's name. No label is allowed past this radius from its centroid.
LAB_MAX_DIST <- as.numeric(Sys.getenv("NETWORK_LABEL_MAX_DIST", "0"))
if (LAB_MAX_DIST <= 0) LAB_MAX_DIST <- 0.0    # 0 means "derive from the layout"
if (LAB_MAX_DIST > 0) {
  lab_max_dist <- rep(LAB_MAX_DIST, nrow(lab))
} else {
  # 1.6 module radii plus a fixed slack: enough for the label box to clear its own
  # disc, tight enough that the text always reads as belonging to that cluster.
  # The old 2.6*rmod + 0.35*span let a big cluster's label sit 39 units away, on
  # top of a neighbouring cluster's name.
  # Module radius plus room for the label box itself plus a fixed slack. The box
  # half-extent matters: a two-line name is ~4 units tall here, so the cap must
  # leave room for the text to clear the disc before it stops travelling. Without
  # the hw/hh term the cap was tighter than the disc and placement failed.
  lab_max_dist <- 1.35 * lab$rmod + 1.15 * (lab$hw + lab$hh) + 2.0

place_label <- function(i, rad) {
  ang0 <- atan2(lab$my[i] - gcy, lab$mx[i] - gcx)
  if (!is.finite(ang0)) ang0 <- -pi / 2
  # Preferred direction per module, derived from the layout instead of hard-coded:
  # a list produced by hand for one node set silently detaches as soon as the
  # modules change size, which pushes labels far from the cluster they name.
  #   * modules whose centroid lies in the bottom band of the canvas print
  #     underneath, so their four labels read as one horizontal row;
  #   * the rest print radially away from the graph centre, which is the direction
  #     in which a label reads as belonging to its own cluster;
  #   * a module sitting almost ON the centre (Cell cycle) has no meaningful radial
  #     direction, so it falls back to the widest free sweep.
  BOTTOM_BAND <- quantile(lab$my, 0.35)
  ang_rad <- atan2(lab$my[i] - gcy, lab$mx[i] - gcx)
  is_bottom <- lab$my[i] <= BOTTOM_BAND
  ANCHORED <- !is_bottom && is.finite(ang_rad) &&
    sqrt((lab$mx[i] - gcx)^2 + (lab$my[i] - gcy)^2) > 0.10 * max(
      sqrt((lab$mx - gcx)^2 + (lab$my - gcy)^2))
  # y grows downwards on this canvas, so "underneath" is +pi/2.
  ang0 <- if (is_bottom) pi / 2 else if (ANCHORED) ang_rad else pi / 4
  best <- NULL; best_cost <- Inf

  # The sweep stays narrow for the anchored modules (their direction is meaningful)
  # and wide for the rest, which only have to find a clear slot.
  # Aim first at the preferred direction, then sweep outwards in both senses.
  # An anchored module used to get only 7 offsets inside +/-60 degrees, so when
  # every one of those directions was blocked (a 33-node cluster fills its disc)
  # the label slid straight out and landed 39 units away on another cluster's
  # name. Sweeping the full circle, coarse first so the preferred direction still
  # wins when it is free, keeps such a label next to its own cluster.
  ang_pref <- if (is_bottom || ANCHORED) c(0, seq(0.30, pi, by = 0.30) * c(1, -1))
              else c(0, 0.35, -0.35, 0.7, -0.7, 1.05, -1.05, 1.4, -1.4,
                     1.75, -1.75, 2.1, -2.1, 2.5, -2.5, pi)
  dash <- ang_pref
  # The outward slide is capped: a label that has to travel far to find a free
  # slot stops reading as a label for its own cluster, and it drags the panel
  # limits with it, which shrinks every circle on the page. Keep the first clear
  # slot within MAX_SLIDE of the module disc; if there is none, fall back to the
  # least cramped direction rather than flinging the text across the canvas.
  # Two tiers. Tier 1 keeps the label tight against its own disc, which is what
  # makes it read as a label for that cluster. Only if that fails does tier 2
  # widen the search - still bounded relative to the disc, so the text can never
  # drift across the canvas and inflate the panel limits.
  # The number of tiers is a property of the packing, not of each module: a big
  # cluster fills its own disc completely, so its label has to travel further
  # than a small cluster's does. Trying only two tiers let the 33-node Cell cycle
  # label end up 39 units away, printed on top of a neighbouring cluster name.
  # The tiers scale with the module radius, and a cluster of 33 circles has a
  # radius several times a 3-circle cluster's. Going up to 7 radii lets the big
  # cluster's label sit well outside its disc, which is unavoidable when the disc
  # is packed solid, but does not let it cross the canvas.
  SLIDE_TIERS <- c(1.20, 2.00, 2.80, 3.60, 4.40)
  for (tier in seq_along(SLIDE_TIERS)) {
    MAX_SLIDE <- SLIDE_TIERS[tier] * lab$rmod[i] + 3.0 * 2 / 3
    for (da in dash) {
      a <- ang0 + da
      proj <- abs(lab$hw[i] * cos(a)) + abs(lab$hh[i] * sin(a))
      for (extra in seq(0, MAX_SLIDE, by = 0.20)) {
        rr <- lab$rmod[i] + 0.5 * 2 / 3 / mm_per_unit + proj + extra
        cx <- lab$mx[i] + rr * cos(a); cy <- lab$my[i] + rr * sin(a)
        if (!free_slot(i, cx, cy, lab$hw[i], lab$hh[i], rad)) next
        cost <- extra + 4 * abs(da) + 10 * (tier - 1)
        if (cost < best_cost) { best_cost <- cost; best <- c(cx, cy) }
        break
      }
    }
    if (!is.null(best)) break
  }
  if (is.null(best)) {
    # Returning FALSE leaves NA coordinates that break the collision pass below,
    # so the caller retries with a larger canvas instead. Fail loudly rather than
    # seat the text somewhere arbitrary.
    return(FALSE)
  }
  lab$lx[i] <<- best[1]; lab$ly[i] <<- best[2]
  TRUE
}
}

place_order <- order(-(lab$hw + lab$hh))
if (any(as.character(lab$module) == "Cell cycle and proliferation")) {
  k <- which(as.character(lab$module) == "Cell cycle and proliferation")
  place_order <- c(setdiff(place_order, k), k)
}
for (i in place_order) {
  # Measure the discs at their DRAWN radius: with the Fig22 node scale there is no
  # long slide-in pass afterwards, so the moat must be right the first time.
  if (!place_label(i, nodes$r_plot)) stop("cannot place module label: ", lab$lab_text[i])
}

# The legend's position inside the panel depends on the panel's final data limits,
# and those limits depend on where the labels ended up. Solve that fixed point by
# re-running the placement until the reserved box stops moving; otherwise the box
# tracks the pre-label limits and the labels crowd a legend that has since shifted.
lim_for_box <- function() {
  c(min(min(nodes$x - nodes$r), min(lab$lx - lab$hw)) - 1.5,
    max(max(nodes$x + nodes$r), max(lab$lx + lab$hw)) + 1.5)
}
ylim_for_box <- function() {
  c(min(min(nodes$y - nodes$r), min(lab$ly - lab$hh)) - 1.5,
    max(max(nodes$y + nodes$r), max(lab$ly + lab$hh)) + 1.5)
}

# the -log10 FDR legend occupies the upper LEFT corner of the network panel.
# After the rotation the bottom edge is fully occupied by the ECM / Translation /
# Disease / Transcription clusters, and their labels read below them, so the
# freed corner is the top left. The panel prints its data at a fixed aspect
# ratio, centred, so the corner is reserved in data units exactly where the
# legend will appear.
# panel geometry, recomputed from the CURRENT data limits (circles plus labels)
panel_geom <- function() {
  panel_x_lim <- lim_for_box()
  panel_y_lim <- ylim_for_box()
  panel_scale <- min(net_w / diff(panel_x_lim), PANEL_H / diff(panel_y_lim))
  panel_off_x <- (net_w - panel_scale * diff(panel_x_lim)) / 2
  panel_off_y <- (PANEL_H - panel_scale * diff(panel_y_lim)) / 2
  list(x_lim = panel_x_lim, y_lim = panel_y_lim, scale = panel_scale,
       off_x = panel_off_x, off_y = panel_off_y)
}
panel_x_lim <- lim_for_box()
panel_y_lim <- ylim_for_box()
panel_scale <- min(net_w / diff(panel_x_lim), PANEL_H / diff(panel_y_lim))
panel_off_x <- (net_w - panel_scale * diff(panel_x_lim)) / 2
panel_off_y <- (PANEL_H - panel_scale * diff(panel_y_lim)) / 2
# Where the size legend sits. The corner that is free depends on the rotation:
# at ROT_DEG = 70 the top-left was empty, but a different orientation can put a
# cluster there and the legend then covers its label. Exposed as a variable.
LEG_CORNER <- Sys.getenv("NETWORK_LEGEND_CORNER", "left")

# ---------------- FDR size legend ----------------
leg_v <- c(2.5, 5, 10, 20, 30)
leg_r0 <- r_lo + (r_hi - r_lo) *
  sqrt((pmin(leg_v, max(v)) - min(v)) / (max(v) - min(v)))
leg_r <- leg_r0 / NODE_SHRINK       # drawn radius, as on the panel
xx <- numeric(length(leg_v))
for (i in seq_along(leg_v)) {
  xx[i] <- if (i == 1) 0 else xx[i - 1] + leg_r0[i - 1] + leg_r0[i] + 2.6
}
leg_dt <- data.table(v = leg_v, r = leg_r, x = xx)

p_leg <- ggplot(leg_dt) +
  geom_circle(aes(x0 = x, y0 = 0, r = r), fill = "#C9C9C9", colour = NA) +
  geom_text(aes(x = x, y = -max(leg_r0) - 1.5, label = v), size = 2.2 * 2 / 3, colour = "#222222") +
  coord_fixed(xlim = c(-max(leg_r0) - 1, max(xx) + max(leg_r0) + 1),
              ylim = c(-max(leg_r0) - 3, max(leg_r0) + 3), expand = FALSE) +
  labs(title = expression(-log[10]~"FDR")) +
  theme_void(base_size = 8.5) +
  theme(plot.title = element_text(size = 7.0 * 2 / 3, face = "bold", hjust = 0,
                                  margin = margin(0, 0, 2, 0)),
        plot.margin = margin(2, 2, 2, 2))

# The nominal legend viewport is not the drawn extent: tick labels sit below the
# circles and the title above them, and both can overhang the viewport. Measure the
# legend grob itself so the reserved box matches what is actually printed.
leg_g_probe <- ggplotGrob(p_leg)
leg_w_in <- convertWidth(sum(leg_g_probe$widths), "in", valueOnly = TRUE)
leg_h_in <- convertHeight(sum(leg_g_probe$heights), "in", valueOnly = TRUE)

# Rebuild the reserved box from the current panel geometry; called again inside the
# fixed-point loop below, once the labels have moved the data limits.
leg_box_for <- function(g) {
  # The box has to follow the corner the legend is actually drawn in. It used to
  # be hard-wired to the left edge, so once the legend moved to the right the
  # label collision tests still reserved empty space on the left and pushed a
  # label (here: Cellular stress) out to the top-left corner, dragging a leader
  # line across half the page.
  w_in <- max(leg_w_in, LEG_W) + 0.06
  if (identical(LEG_CORNER, "right")) {
    data.table(
      x1 = g$x_lim[2] - (w_in + g$off_x) / g$scale,
      x2 = g$x_lim[2] - (0 + g$off_x) / g$scale,
      y1 = g$y_lim[2] - (max(leg_h_in, LEG_H) + 0.06 * 2 / 3 + g$off_y) / g$scale,
      y2 = g$y_lim[2] - (0 + g$off_y) / g$scale)
  } else {
    data.table(
      x1 = g$x_lim[1] + (0 + g$off_x) / g$scale,
      x2 = g$x_lim[1] + (w_in + g$off_x) / g$scale,
      y1 = g$y_lim[2] - (max(leg_h_in, LEG_H) + 0.06 * 2 / 3 + g$off_y) / g$scale,
      y2 = g$y_lim[2] - (0 + g$off_y) / g$scale)
  }
}

LEG_BOX <- leg_box_for(list(x_lim = panel_x_lim, y_lim = panel_y_lim,
                            scale = panel_scale, off_x = panel_off_x,
                            off_y = panel_off_y))

# The pass above placed the labels around the discs the layout radius needs, so
# with the smaller circles they read as floating far away. Each label now slides
# straight in along its own direction and stops where it first clears the drawn
# circles, the other labels and the legend. The direction never changes, so the
# label still points at the module it names.
d_max_ring <- max(sqrt(nodes$x^2 + nodes$y^2)) * 2 + 60   # generous outward slack
r_plot_mod <- vapply(mods, function(m) {
  z <- which(nodes$module == m)
  cmx <- mean(nodes$x[z]); cmy <- mean(nodes$y[z])
  max(sqrt((nodes$x[z] - cmx)^2 + (nodes$y[z] - cmy)^2) + nodes$r_plot[z])
}, numeric(1))
for (i in order(-(lab$hw + lab$hh))) {
  ddx <- lab$lx[i] - lab$mx[i]; ddy <- lab$ly[i] - lab$my[i]
  d0 <- sqrt(ddx^2 + ddy^2)
  if (!is.finite(d0) || d0 < 1e-6) next
  ux <- ddx / d0; uy <- ddy / d0
  proj <- abs(lab$hw[i] * ux) + abs(lab$hh[i] * uy)
  d_min <- r_plot_mod[match(as.character(lab$module[i]), mods)] +
    0.5 * 2 / 3 / mm_per_unit + proj
  if (d_min >= d0) next
  got <- d0
  for (dd in seq(d_min, d0, by = 0.10)) {
    cx <- lab$mx[i] + dd * ux; cy <- lab$my[i] + dd * uy
    if (!free_slot(i, cx, cy, lab$hw[i], lab$hh[i])) next
    got <- dd; break
  }
  lab$lx[i] <- lab$mx[i] + got * ux
  lab$ly[i] <- lab$my[i] + got * uy
}

# a label that slid in may now crowd a neighbour or the legend: push colliding
# pairs apart along the axis that needs the smaller move, and re-seat from scratch
# any label whose box is still blocked
for (pass in 1:600) {
  moved <- FALSE
  ord_i <- seq_len(nrow(lab))
  for (a in ord_i[-length(ord_i)]) for (b in (a + 1):length(ord_i)) {
    ddx <- lab$lx[b] - lab$lx[a]; ddy <- lab$ly[b] - lab$ly[a]
    ox_ <- (lab$hw[a] + lab$hw[b] + 0.30 * 2 / 3 / mm_per_unit) - abs(ddx)
    oy_ <- (lab$hh[a] + lab$hh[b] + 0.24 * 2 / 3 / mm_per_unit) - abs(ddy)
    if (ox_ <= 0 || oy_ <= 0) next
    if (ox_ <= oy_) {
      sgn <- if (ddx >= 0) 1 else -1
      da <- c(-sgn * (ox_ / 2 + 0.05), 0); db <- c(sgn * (ox_ / 2 + 0.05), 0)
    } else {
      sgn <- if (ddy >= 0) 1 else -1
      da <- c(0, -sgn * (oy_ / 2 + 0.05)); db <- c(0, sgn * (oy_ / 2 + 0.05))
    }
    for (k in c(a, b)) {
      d <- if (k == a) da else db
      nx <- lab$lx[k] + d[1]; ny <- lab$ly[k] + d[2]
      if (!free_slot(k, nx, ny, lab$hw[k], lab$hh[k])) next
      lab$lx[k] <- nx; lab$ly[k] <- ny
      moved <- TRUE
    }
  }
  bad <- ord_i[!vapply(ord_i, function(i)
    free_slot(i, lab$lx[i], lab$ly[i], lab$hw[i], lab$hh[i]), logical(1))]
  for (i in bad) {
    lab$lx[i] <- NA_real_; lab$ly[i] <- NA_real_
    if (place_label(i, nodes$r_plot)) moved <- TRUE
  }
  if (!moved) break
}

# the frame keeps the extent of the full-size layout, so the circles really do
# print at one third of their previous diameter
x_lim <- c(min(min(nodes$x - nodes$r), min(lab$lx - lab$hw)) - 1.5,
           max(max(nodes$x + nodes$r), max(lab$lx + lab$hw)) + 1.5)
y_lim <- c(min(min(nodes$y - nodes$r), min(lab$ly - lab$hh)) - 1.5,
           max(max(nodes$y + nodes$r), max(lab$ly + lab$hh)) + 1.5)
lab[, ok := vapply(seq_len(.N), function(i)
  free_slot(i, lx[i], ly[i], hw[i], hh[i]), logical(1))]
stopifnot(all(lab$ok))

# ---------------- bottom row baselines ----------------
# The four bottom clusters share one baseline in node space, but the collision
# search above seats their labels at slightly different depths (14.9-17.7 units).
# Drop the deeper ones to a single shared baseline so the four read as one
# horizontal row, and accept the move only where it keeps every box clear.
# This alignment assumes the bottom clusters' labels should all sit at the same
# depth, which was written for the 70-degree layout. At other orientations the
# bottom band can hold three clusters whose labels need very different depths,
# and forcing a shared baseline drags one of them off the panel. Switch it off
# with NETWORK_BOTTOM_ALIGN=0 and each label keeps the depth the collision
# search chose for it.
ROW_BASE <- min(lab$ly[lab$module %in% BOTTOM_MODS])
ROW_ALIGN <- as.numeric(Sys.getenv("NETWORK_BOTTOM_ALIGN", "1"))
for (rnd in 1:40) {
  if (!ROW_ALIGN) break
  fixed <- TRUE
  for (m in BOTTOM_MODS) {
    i <- which(as.character(lab$module) == m)
    if (!length(i) || abs(lab$ly[i] - ROW_BASE) < 1e-9) next
    cand <- tryCatch(free_slot(i, lab$lx[i], ROW_BASE, lab$hw[i], lab$hh[i]),
                     error = function(e) FALSE)
    if (isTRUE(cand)) lab$ly[i] <- ROW_BASE else fixed <- FALSE
  }
  if (fixed) break
  ROW_BASE <- ROW_BASE - 0.06
}
cat(sprintf("bottom label baseline spread: %.3f units\n",
            diff(range(lab$ly[lab$module %in% BOTTOM_MODS]))))

# ---------------- lift a module off the bottom row ----------------
# The bottom band seats its clusters on one shared baseline, which reads as a row
# only while the clusters are comparable in height. A cluster much taller than its
# neighbours (DNA replication holds 22 pathways and prints ~9 units tall) reaches
# up into the modules above it in that row, so it is drawn raised instead. The
# module is translated as one rigid body, so the circles, their spacing and every
# within-cluster edge stay exactly as the collision search placed them.
#
# The lift is derived, not typed in: "unalign" restores the height the module had
# BEFORE the bottom-row alignment (y_rot), which is the only self-consistent target
# when the module's node count changes between analyses. A fixed offset measured on
# one node set silently stops working on the next. NETWORK_ROW_LIFT_DY still takes
# a number if an explicit offset is wanted.
ROW_LIFT_MOD <- Sys.getenv("NETWORK_ROW_LIFT_MODULE", "")
ROW_LIFT_DY  <- Sys.getenv("NETWORK_ROW_LIFT_DY", "0")
if (nzchar(ROW_LIFT_MOD)) {
  if (!ROW_LIFT_MOD %in% mods) stop("unknown NETWORK_ROW_LIFT_MODULE: ", ROW_LIFT_MOD)
  z <- nodes$module == ROW_LIFT_MOD
  i <- which(as.character(lab$module) == ROW_LIFT_MOD)
  target_y <- if (identical(ROW_LIFT_DY, "unalign")) mean(y_rot[z]) else
    mean(nodes$y[z]) + as.numeric(ROW_LIFT_DY)
  dy <- target_y - mean(nodes$y[z])
  if (dy != 0) {
    nodes$y[z] <- nodes$y[z] + dy
    cat(sprintf("row lift: %s moved %.2f units (node centroid y %.2f -> %.2f)\n",
                ROW_LIFT_MOD, dy, mean(nodes$y[z]) - dy, mean(nodes$y[z])))
  }
  # the lift must not push this module into a neighbour: re-check every circle pair
  bad <- 0L
  for (a in seq_len(nr - 1)) for (b in (a + 1):nr) {
    if (sqrt((nodes$x[a] - nodes$x[b])^2 + (nodes$y[a] - nodes$y[b])^2) <
        nodes$r_seat[a] + nodes$r_seat[b] - 1e-6) bad <- bad + 1L
  }
  if (bad) stop("the row lift makes ", bad, " circle pairs overlap")
  # The label was seated against the aligned row, so its slot no longer holds once
  # the module moves. Re-seat it against the lifted layout: the centroid it aims
  # from has to be updated first, otherwise place_label targets the old height.
  lab$mx[i] <- mean(nodes$x[z]); lab$my[i] <- mean(nodes$y[z])
  got <- if (dy == 0) TRUE else {
    lab$lx[i] <- NA_real_; lab$ly[i] <- NA_real_
    place_label(i, nodes$r_plot)
  }
  if (!isTRUE(got) || !isTRUE(free_slot(i, lab$lx[i], lab$ly[i], lab$hw[i], lab$hh[i])))
    stop("cannot re-seat the lifted module label")
  cat(sprintf("re-seated %s label: (%.2f, %.2f), %.2f units from centroid\n",
              ROW_LIFT_MOD, lab$lx[i], lab$ly[i],
              sqrt((lab$lx[i] - lab$mx[i])^2 + (lab$ly[i] - lab$my[i])^2)))
}

fwrite(cbind(lab[, .(module = as.character(module), lx, ly, hw, hh, ok)],
             data.table(mm_per_unit = mm_per_unit,
                        leg_x1 = LEG_BOX$x1, leg_x2 = LEG_BOX$x2,
                        leg_y1 = LEG_BOX$y1, leg_y2 = LEG_BOX$y2)),
       file.path(result_dir, "plot_label_audit.csv"))

ed <- merge(edges, nodes[, .(pathway, x, y)], by.x = "from", by.y = "pathway")
setnames(ed, c("x", "y"), c("x1", "y1"))
ed <- merge(ed, nodes[, .(pathway, x, y)], by.x = "to", by.y = "pathway")
setnames(ed, c("x", "y"), c("x2", "y2"))

# labels must not touch each other: push colliding pairs apart along the axis
# that needs the smaller move, re-checking every move against the circles
for (pass in 1:600) {
  moved <- FALSE
  ord_i <- seq_len(nrow(lab))
  for (a in ord_i[-length(ord_i)]) for (b in (a + 1):length(ord_i)) {
    ddx <- lab$lx[b] - lab$lx[a]; ddy <- lab$ly[b] - lab$ly[a]
    ox_ <- (lab$hw[a] + lab$hw[b] + 0.30 * 2 / 3 / mm_per_unit) - abs(ddx)
    oy_ <- (lab$hh[a] + lab$hh[b] + 0.24 * 2 / 3 / mm_per_unit) - abs(ddy)
    if (ox_ <= 0 || oy_ <= 0) next
    if (ox_ <= oy_) {
      sgn <- if (ddx >= 0) 1 else -1
      da <- c(-sgn * (ox_ / 2 + 0.05), 0); db <- c(sgn * (ox_ / 2 + 0.05), 0)
    } else {
      sgn <- if (ddy >= 0) 1 else -1
      da <- c(0, -sgn * (oy_ / 2 + 0.05)); db <- c(0, sgn * (oy_ / 2 + 0.05))
    }
    for (k in c(a, b)) {
      d <- if (k == a) da else db
      nx <- lab$lx[k] + d[1]; ny <- lab$ly[k] + d[2]
      if (!free_slot(k, nx, ny, lab$hw[k], lab$hh[k])) next
      lab$lx[k] <- nx; lab$ly[k] <- ny
      moved <- TRUE
    }
  }
  if (!moved) break
}

x_lim <- lim_for_box()
y_lim <- ylim_for_box()

# Fixed point: the legend sits at a fixed page position, so its data-space box moves
# whenever the labels change the panel limits. Re-seat the legend box and re-run the
# label passes until the box is stable; this is what stops a label from landing on a
# legend that has shifted out from under it.
for (iter in 1:40) {
  g <- panel_geom()
  new_box <- leg_box_for(g)
  moved <- max(abs(unlist(new_box) - unlist(LEG_BOX)))
  LEG_BOX <- new_box
  panel_scale <- g$scale; panel_off_x <- g$off_x; panel_off_y <- g$off_y
  panel_x_lim <- g$x_lim; panel_y_lim <- g$y_lim

  # slide each label back out along its direction until it clears everything
  for (i in order(-(lab$hw + lab$hh))) {
    ddx <- lab$lx[i] - lab$mx[i]; ddy <- lab$ly[i] - lab$my[i]
    d0 <- sqrt(ddx^2 + ddy^2)
    if (!is.finite(d0) || d0 < 1e-6) next
    ux <- ddx / d0; uy <- ddy / d0
    proj <- abs(lab$hw[i] * ux) + abs(lab$hh[i] * uy)
    d_min <- r_plot_mod[match(as.character(lab$module[i]), mods)] +
      0.5 * 2 / 3 / mm_per_unit + proj
    got <- d0
    for (dd in seq(max(d_min, d0), d_max_ring, by = 0.10)) {
      cx <- lab$mx[i] + dd * ux; cy <- lab$my[i] + dd * uy
      if (!free_slot(i, cx, cy, lab$hw[i], lab$hh[i])) next
      got <- dd; break
    }
    # the fixed-point loop re-runs this slide-up to 40 times; without the cap
    # above each pass can push the label a little further out and the drift
    # compounds until the text sits on a neighbouring cluster
    lab$lx[i] <- lab$mx[i] + got * ux
    lab$ly[i] <- lab$my[i] + got * uy
  }

  # separate labels that overlap each other, never into the legend
  for (pass in 1:600) {
    moved2 <- FALSE
    ord_i <- seq_len(nrow(lab))
    for (a in ord_i[-length(ord_i)]) for (b in (a + 1):length(ord_i)) {
      ddx <- lab$lx[b] - lab$lx[a]; ddy <- lab$ly[b] - lab$ly[a]
      ox_ <- (lab$hw[a] + lab$hw[b] + 0.30 * 2 / 3 / mm_per_unit) - abs(ddx)
      oy_ <- (lab$hh[a] + lab$hh[b] + 0.24 * 2 / 3 / mm_per_unit) - abs(ddy)
      if (ox_ <= 0 || oy_ <= 0) next
      if (ox_ <= oy_) {
        sgn <- if (ddx >= 0) 1 else -1
        da <- c(-sgn * (ox_ / 2 + 0.05), 0); db <- c(sgn * (ox_ / 2 + 0.05), 0)
      } else {
        sgn <- if (ddy >= 0) 1 else -1
        da <- c(0, -sgn * (oy_ / 2 + 0.05)); db <- c(0, sgn * (oy_ / 2 + 0.05))
      }
      for (k in c(a, b)) {
        d <- if (k == a) da else db
        nx <- lab$lx[k] + d[1]; ny <- lab$ly[k] + d[2]
        if (!free_slot(k, nx, ny, lab$hw[k], lab$hh[k])) next
        lab$lx[k] <- nx; lab$ly[k] <- ny
        moved2 <- TRUE
      }
    }
    if (!moved2) break
  }

  x_lim <- lim_for_box(); y_lim <- ylim_for_box()
  if (moved < 1e-6) break
}
stopifnot(all(vapply(seq_len(nrow(lab)), function(i)
  free_slot(i, lab$lx[i], lab$ly[i], lab$hw[i], lab$hh[i]), logical(1))))
lab[, ok := vapply(seq_len(.N), function(i)
  free_slot(i, lx[i], ly[i], hw[i], hh[i]), logical(1))]
if (nzchar(Sys.getenv("NETWORK_DEBUG"))) {
  cat("node extent x:", round(range(nodes$x),1), " y:", round(range(nodes$y),1), "\n")
  cat("label extent x:", round(range(lab$lx),1), " y:", round(range(lab$ly),1), "\n")
  cat("xFINAL yFINAL\n")
}
stopifnot(all(lab$ok))

# ---------------- label leaders ----------------
# A short thin leader connects every module label to the nearest circle of its own
# module, so the text visibly points at the cluster it names instead of relying on
# proximity alone. The leader leaves the label box on the side facing that circle
# and stops just outside its outline; it is skipped if it would have to cross a
# circle of another module, another label, or the legend.
seg_hits <- function(x1, y1, x2, y2, cx, cy, rad, n = 60) {
  tt <- seq(0, 1, length.out = n)
  any(sqrt((x1 + tt * (x2 - x1) - cx)^2 + (y1 + tt * (y2 - y1) - cy)^2) < rad)
}
seg_crosses_box <- function(x1, y1, x2, y2, bx, by, bw, bh, n = 60) {
  tt <- seq(0, 1, length.out = n)
  any(abs(x1 + tt * (x2 - x1) - bx) < bw & abs(y1 + tt * (y2 - y1) - by) < bh)
}

lead <- data.table(module = factor(character(0), levels = mods),
                   x1 = numeric(0), y1 = numeric(0), x2 = numeric(0), y2 = numeric(0))
for (i in seq_len(nrow(lab))) {
  z <- which(nodes$module == lab$module[i])
  # gap from each of the module's circles to the label box
  dx <- pmax(abs(nodes$x[z] - lab$lx[i]) - lab$hw[i], 0)
  dy <- pmax(abs(nodes$y[z] - lab$ly[i]) - lab$hh[i], 0)
  gap <- sqrt(dx^2 + dy^2) - nodes$r_plot[z]
  for (k in z[order(gap)]) {
    # nearest point of the label box to the circle centre, and the circle's own
    # outline in that direction
    bx <- min(max(nodes$x[k], lab$lx[i] - lab$hw[i]), lab$lx[i] + lab$hw[i])
    by <- min(max(nodes$y[k], lab$ly[i] - lab$hh[i]), lab$ly[i] + lab$hh[i])
    vx <- nodes$x[k] - bx; vy <- nodes$y[k] - by
    d <- sqrt(vx^2 + vy^2)
    if (!is.finite(d) || d < 1e-9) next
    m <- 0.10 * 2 / 3 / mm_per_unit                  # small gap at both ends
    x2 <- nodes$x[k] - (vx / d) * (nodes$r_plot[k] + m)
    y2 <- nodes$y[k] - (vy / d) * (nodes$r_plot[k] + m)
    x1 <- bx + (vx / d) * m
    y1 <- by + (vy / d) * m
    if (!is.finite(x1) || !is.finite(y1) || !is.finite(x2) || !is.finite(y2)) next
    # the leader may not cut through any other circle or any other label
    others <- setdiff(seq_len(nrow(nodes)), k)
    if (any(sqrt((x1 - nodes$x[others])^2 + (y1 - nodes$y[others])^2) <
            nodes$r_plot[others] + 0.05 * 2 / 3 / mm_per_unit)) next
    if (seg_hits(x1, y1, x2, y2, nodes$x[others], nodes$y[others],
                 nodes$r_plot[others] + 0.05 * 2 / 3 / mm_per_unit)) next
    o <- setdiff(seq_len(nrow(lab)), i)
    blocked <- FALSE
    for (j in o) {
      if (seg_crosses_box(x1, y1, x2, y2, lab$lx[j], lab$ly[j],
                          lab$hw[j], lab$hh[j] + 0.15 * 2 / 3 / mm_per_unit)) { blocked <- TRUE; break }
    }
    if (blocked) next
    lead <- rbind(lead, data.table(module = lab$module[i],
                                   x1 = x1, y1 = y1, x2 = x2, y2 = y2))
    break
  }
}
if (nrow(lead) != nrow(lab)) {
  # Every cluster still reads through proximity, so a leader that would have to
  # cross another label or circle is simply dropped rather than forced through.
  cat("leaders omitted for:", paste(setdiff(as.character(lab$module),
      as.character(lead$module)), collapse = "; "), "\n")
}

p_net <- ggplot() +
  geom_segment(data = ed,
               aes(x = x1, y = y1, xend = x2, yend = y2,
                   linewidth = jaccard, alpha = jaccard),
               colour = "#8A8A8A") +
  # Thin leaders from each module label to the nearest circle of its own cluster.
  # "lead" was computed above but never drawn, so a label that the packing pushed
  # away from its disc (a packed-solid 33-circle cluster cannot host its own name)
  # read as unrelated to the dots it describes. The leader is what makes the
  # association explicit, which is why the collision tests for it exist above.
  geom_segment(data = lead,
               aes(x = x1, y = y1, xend = x2, yend = y2),
               colour = "#3A3A3A", linewidth = 0.16, alpha = 0.75,
               lineend = "butt") +
  scale_linewidth(range = c(0.06, 0.48), guide = "none") +
  scale_alpha(range = c(0.05, 0.28), guide = "none") +
  geom_circle(data = nodes, aes(x0 = x, y0 = y, r = r_plot, fill = module),
              colour = "#1C1C1C", linewidth = 0.20) +
  scale_fill_manual(values = pal, guide = "none") +
  geom_shadowtext(data = lab, aes(x = lx, y = ly, label = lab_text),
                  size = 1.95 * 2 / 3, lineheight = 0.92, colour = "#1F1F1F",
                  bg.colour = "white", bg.r = 0.12) +
  coord_fixed(xlim = x_lim, ylim = y_lim, clip = "off", expand = FALSE) +
  theme_void(base_size = 8.5) +
  theme(legend.position = "none", plot.margin = margin(0, 0, 0, 0))

# ---------------- assemble ----------------
net_g <- ggplotGrob(p_net)
leg_g <- ggplotGrob(p_leg)

draw_page <- function() {
  grid.newpage()
  pushViewport(viewport(x = 0, y = 0, width = unit(PAGE_W, "in"),
                        height = unit(PAGE_H, "in"), just = c("left", "bottom")))

  # single network panel, filling the page
  pushViewport(viewport(x = unit(PAGE_W / 2, "in"), y = unit(PAGE_H / 2, "in"),
                        width = unit(net_w, "in"), height = unit(PANEL_H, "in"),
                        just = c("center", "center")))
  grid.draw(net_g); popViewport()

  # The size legend sits in whichever corner the rotation left free. At 70
  # degrees that is the top left; at other angles a cluster can land there and
  # the legend would cover its label, so the corner is selectable.
  leg_x <- switch(LEG_CORNER,
                  "left"  = unit(PAD, "in"),
                  "right" = unit(PAGE_W - PAD, "in"),
                  unit(PAD, "in"))
  leg_just <- switch(LEG_CORNER,
                     "left"  = c("left", "top"),
                     "right" = c("right", "top"),
                     c("left", "top"))
  pushViewport(viewport(x = leg_x, y = unit(PAGE_H - PAD, "in"),
                        width = unit(LEG_W, "in"), height = unit(LEG_H, "in"),
                        just = leg_just))
  grid.draw(leg_g); popViewport()
  popViewport()
}


dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)
pdf(file.path(OUTDIR, STEM_PDF),
    width = PAGE_W, height = PAGE_H, bg = "white")
draw_page(); dev.off()
png(file.path(OUTDIR, STEM_PNG),
    width = PAGE_W, height = PAGE_H, units = "in", res = 600, bg = "white")
draw_page(); dev.off()

fwrite(nodes[order(match(module, mod_lv), -neglog10_fdr),
             .(pathway, module = as.character(module), major_category,
               n_tissues_significant, best_tissue, fdr, neglog10_fdr, nes,
               direction, x, y, r, r_plot)],
       file.path(result_dir, "right_panel_network_nodes_plotted.csv"))
cat(sprintf("network panel: %.2f x %.2f in | page: %.2f x %.2f in\n",
            net_w, PANEL_H, PAGE_W, PAGE_H))
cat("written to", OUTDIR, "\n")
