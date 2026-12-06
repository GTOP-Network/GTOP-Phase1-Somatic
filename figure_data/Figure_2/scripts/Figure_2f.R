rm(list = ls())

suppressPackageStartupMessages({
  library(data.table)
  library(ape)
  library(ggplot2)
})

.script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
figure_dir <- dirname(dirname(normalizePath(.script_file)))

load(file.path(figure_dir, "input", "Figure_2f.RData"))

if (!"star" %in% names(non_object$edges)) non_object$edges[, star := NA_character_]
if (!"q_value" %in% names(non_object$edges)) non_object$edges[, q_value := NA_real_]
if (!"null_median" %in% names(non_object$edges)) non_object$edges[, null_median := NA_real_]
if (!"n_desc" %in% names(non_object$edges)) non_object$edges[, n_desc := 0L]
if (!"label" %in% names(non_object$edges)) non_object$edges[, label := NA_character_]

topology_support <- bootstrap_support[, .(node, arm = "Noninfiltrating",
                                           support_percent = support, fixed_by_prior = FALSE)]

tree_layout <- function(arm, mirror = FALSE, shift = 0, reference_order = NULL) {
  tr <- arm$tree
  n <- ape::Ntip(tr)
  heights <- numeric(n + tr$Nnode)
  tr <- ape::reorder.phylo(tr, order = "cladewise")
  for (i in seq_len(nrow(tr$edge))) {
    child <- tr$edge[i, 2]
    parent <- tr$edge[i, 1]
    heights[child] <- heights[parent] + tr$edge.length[i]
  }
  max_height <- max(heights[seq_len(n)])
  y <- numeric(length(heights))
  root <- tr$edge[1L, 1L]
  tip_order <- function(node) {
    if (node <= n) return(node)
    children <- tr$edge[tr$edge[, 1] == node, 2]
    orders <- lapply(children, tip_order)
    if (!is.null(reference_order)) {
      ranks <- vapply(orders, function(ids)
        median(match(tr$tip.label[ids], reference_order)), numeric(1))
      orders <- orders[order(ranks)]
    }
    unlist(orders, use.names = FALSE)
  }
  ordered_tips <- tip_order(root)
  y[ordered_tips] <- seq_len(n)
  set_internal_y <- function(node) {
    if (node <= n) return(y[node])
    children <- tr$edge[tr$edge[, 1] == node, 2]
    y[node] <<- mean(range(vapply(children, set_internal_y, numeric(1))))
    y[node]
  }
  set_internal_y(root)
  x <- if (mirror) shift - heights else heights
  edge <- data.table(parent = tr$edge[, 1], node = tr$edge[, 2])
  edge[, `:=`(x0 = x[parent], x1 = x[node], y0 = y[parent], y1 = y[node])]
  edge <- merge(edge, arm$edges[, .(node, star, q_value, edge_weight, null_median)],
                by = "node", all.x = TRUE)
  arm_label <- arm$label
  edge <- merge(edge, topology_support[arm == arm_label,
    .(node, bootstrap_support_percent = support_percent, fixed_by_prior)],
    by = "node", all.x = TRUE)
  edge[is.na(edge_weight), edge_weight := 0]
  list(edge = edge, tips = data.table(tissue = tr$tip.label,
    x = x[seq_len(n)], y = y[seq_len(n)]), max_height = max_height,
    tip_order = tr$tip.label[ordered_tips])
}

object <- non_object
layout <- tree_layout(object)
edge <- copy(layout$edge)
tips <- copy(layout$tips)

plot_spectra <- as.data.table(as.table(object$spectra))
setnames(plot_spectra, c("node", "sbs", "count"))
plot_spectra[, node := as.integer(as.character(node))]
plot_spectra[, proportion := if (sum(count) > 0) count / sum(count) else NA_real_, by = node]

pie <- dcast(plot_spectra[!is.na(proportion)], node ~ sbs, value.var = "proportion", fill = 0)
pie <- merge(pie, edge[, .(node, x1, y1)], by = "node")
pie[, radius := 0.25]

stars <- edge[!is.na(star) & nzchar(star)]
if (nrow(stars) > 0) stars[, label_plot := star]

height_scale <- 7 / layout$max_height
edge[, `:=`(plot_x0 = y0, plot_x1 = y1,
  plot_y0 = 7 - x0 * height_scale, plot_y1 = 7 - x1 * height_scale)]
tips[, `:=`(plot_x = y, plot_y = 7 - x * height_scale)]
pie[, `:=`(plot_x = y1, plot_y = 7 - x1 * height_scale)]

pie_long <- melt(pie, id.vars = c("node", "plot_x", "plot_y", "radius"),
  measure.vars = SBS_LEVELS, variable.name = "sbs", value.name = "proportion")
pie_long[, `:=`(
  sbs = factor(sbs, levels = SBS_LEVELS),
  start = 2 * pi * cumsum(data.table::shift(proportion, fill = 0)),
  end = 2 * pi * cumsum(proportion)
), by = node]
pie_polygons <- pie_long[is.finite(proportion) & proportion > 0, {
  theta <- seq(start, end, length.out = max(2L, ceiling((end - start) / (2 * pi) * 40) + 1L))
  data.table(
    x = c(plot_x, plot_x + radius * cos(theta)),
    y = c(plot_y, plot_y + radius * sin(theta)),
    pie_group = paste(node, sbs, sep = "-")
  )
}, by = .(node, sbs, plot_x, plot_y, radius)]

named <- merge(edge[, .(node, plot_x = plot_x1, plot_y = plot_y1)],
  object$edges[n_desc > 1L, .(node, label)], by = "node")
named <- named[label %in% c("Endoderm", "Mesoderm", "Ectoderm", "HepaticBud", "CardioBlood")]

scale_len <- 10 ^ floor(log10(layout$max_height / 4))
if (!is.finite(scale_len) || scale_len <= 0) scale_len <- layout$max_height / 5
if (scale_len > layout$max_height / 3) scale_len <- scale_len / 2
scale_x <- 0.78
scale_y0 <- -1.68
scale_bar <- data.table(x = scale_x, xend = scale_x,
  y = scale_y0, yend = scale_y0 + scale_len * height_scale)
scale_label <- data.table(x = scale_x + 0.18,
  y = scale_y0 + scale_len * height_scale / 2,
  label = paste0("branch length = ", format(scale_len, trim = TRUE, scientific = FALSE)))

tips[, abbreviation := tissue_key$abbreviation[match(tissue, tissue_key$tissue)]]
tips[, color := tissue_key$color[match(tissue, tissue_key$tissue)]]

p <- ggplot() +
  geom_segment(data = edge, aes(x = plot_x0, xend = plot_x1, y = plot_y0, yend = plot_y0),
    linewidth = 0.15, color = "#222222") +
  geom_segment(data = edge, aes(x = plot_x1, xend = plot_x1, y = plot_y0, yend = plot_y1),
    linewidth = 0.15, color = "#222222") +
  geom_polygon(data = pie_polygons,
    aes(x = x, y = y, group = pie_group, fill = sbs),
    color = "#333333", linewidth = 0.2, inherit.aes = FALSE) +
  geom_point(data = data.table(
    plot_x = 0.7, plot_y = -1.8,
    sbs = factor(SBS_LEVELS, levels = SBS_LEVELS)),
    aes(x = plot_x, y = plot_y, fill = sbs), inherit.aes = FALSE,
    shape = 22, size = 2, color = "#333333", alpha = 0, show.legend = TRUE) +
  geom_text(data = named, aes(x = plot_x, y = plot_y + 0.53, label = label),
    size = 2.5, color = "#333333") +
  geom_point(data = tips, aes(x = plot_x, y = plot_y, color = color), size = 2.8, show.legend = FALSE) +
  geom_text(data = tips, aes(x = plot_x, y = plot_y - 0.32, label = abbreviation),
    angle = 90, hjust = 1, size = 2.6) +
  geom_segment(data = scale_bar, aes(x = x, y = y, xend = x, yend = yend),
    inherit.aes = FALSE, linewidth = 0.2, color = "#222222") +
  geom_segment(data = scale_bar, aes(x = x - 0.08, xend = x + 0.08, y = y, yend = y),
    inherit.aes = FALSE, linewidth = 0.2, color = "#222222") +
  geom_segment(data = scale_bar, aes(x = x - 0.08, xend = x + 0.08, y = yend, yend = yend),
    inherit.aes = FALSE, linewidth = 0.2, color = "#222222") +
  geom_text(data = scale_label, aes(x = x, y = y, label = label),
    inherit.aes = FALSE, hjust = 0, size = 2.7, color = "#222222") +
  scale_fill_manual(values = SBS_COLORS, drop = FALSE, name = NULL) +
  guides(fill = guide_legend(override.aes = list(alpha = 1))) +
  scale_color_identity() +
  coord_fixed(xlim = c(0.65, object$n_tips + 0.35), ylim = c(-1.9, 7.5),
    ratio = 1, clip = "off") +
  labs(title = NULL, subtitle = NULL, caption = NULL) +
  theme_void(base_size = 11) +
  theme(legend.position = "bottom", plot.margin = margin(5, 12, 4, 6))

# ---- output (added by figure_data packaging) ----
dir.create(figure_dir, showWarnings=FALSE, recursive=TRUE)
p_out <- p
pdf(file.path(figure_dir, "Figure_2f.pdf"), width=7, height=6)
print(p_out)
dev.off()
cat("[wrote] Figure_2f.pdf\n")
