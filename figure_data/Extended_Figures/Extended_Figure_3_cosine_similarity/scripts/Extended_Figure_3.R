library(ComplexHeatmap)
library(circlize)
library(grid)

.script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
figure_dir <- dirname(dirname(normalizePath(.script_file)))

load(file.path(figure_dir, "input", "Extended_Figure_3.RData"))

legend_breaks <- c(.5, .75, .9, 1)
heat_colors <- c("#f7fcfd", "#e0ecf4", "#bfd3e6", "#9ebcda", "#8c96c6",
                 "#8c6bb1", "#88419d", "#810f7c", "#4d004b")
pairwise_colors <- list(
  "SPE vs HDP" = colorRamp2(legend_breaks, heat_colors[c(1, 3, 6, 9)]),
  "SPE vs MuSiCal" = colorRamp2(c(.5, .75, 1), heat_colors[c(1, 6, 9)])
)

extended_figure_3 <- list(pairwise = list(), cross_tissue = list())

# Open the interactive plotting window when needed, without creating Rplots.pdf.
if (grDevices::dev.cur() == 1L && interactive() &&
    (grDevices::dev.interactive(orNone = TRUE) ||
     identical(getOption("device"), "RStudioGD") ||
     identical(.Platform$GUI, "RStudio"))) {
  grDevices::dev.new()
}
temporary_device <- grDevices::dev.cur() == 1L
if (temporary_device) grDevices::pdf(NULL)

for (comparison in names(extended_figure_3_data$pairwise)) {
  matrices <- extended_figure_3_data$pairwise[[comparison]]
  is_musical <- comparison == "SPE vs MuSiCal"
  for (tissue in names(matrices)) {
    mat <- matrices[[tissue]]
    row_labels <- rownames(mat)
    column_labels <- colnames(mat)
    legend_params <- list(title = "Cosine\nSimilarity", at = legend_breaks,
                          labels = sprintf("%.2f", legend_breaks))
    if (is_musical) {
      cell_w <- cell_h <- max(16, min(34, floor(420 / max(dim(mat)))))
      names_size <- max(7, min(11, cell_w * .42))
      text_size <- max(6, min(10, cell_w * .32))
      column_rotation <- if (ncol(mat) <= 3) 0 else 45
      border_width <- .5
      row_labels <- sub("^SPE_", "SPE ", row_labels)
      column_labels <- sub("^MuSiCal_.*Sig([0-9]+)$", "M\\1", column_labels)
      page_width <- max(7.5, (cell_w * ncol(mat) + 260) / 72)
      page_height <- max(4.5, (cell_h * nrow(mat) + 170) / 72)
    } else {
      cell_w <- max(20, min(40, floor(180 / ncol(mat))))
      cell_h <- max(20, min(40, floor(180 / nrow(mat))))
      names_size <- 10
      text_size <- max(6, min(10, cell_w * .28))
      column_rotation <- 45
      border_width <- .6
      page_width <- max(5, (cell_w * ncol(mat) + 260) / 72)
      page_height <- max(4, (cell_h * nrow(mat) + 160) / 72)
      legend_params$title_gp <- gpar(fontsize = 10, fontface = "bold")
      legend_params$labels_gp <- gpar(fontsize = 9)
      legend_params$legend_height <- unit(4, "cm")
    }

    extended_figure_3$pairwise[[comparison]][[tissue]] <- grid.grabExpr({
      ht <- Heatmap(mat, name = "Cosine", col = pairwise_colors[[comparison]],
        row_names_side = "left", column_names_side = "top",
        row_labels = row_labels, column_labels = column_labels,
        row_names_gp = gpar(fontsize = names_size, fontface = "bold"),
        column_names_gp = gpar(fontsize = names_size, fontface = "bold"),
        row_names_rot = 0, column_names_rot = column_rotation,
        cluster_rows = FALSE, cluster_columns = FALSE,
        width = unit(cell_w * ncol(mat), "pt"),
        height = unit(cell_h * nrow(mat), "pt"),
        layer_fun = function(j, i, x, y, width, height, fill) {
          values <- mat[cbind(i, j)]
          grid.text(sprintf("%.3f", values), x, y,
                    gp = gpar(fontsize = text_size,
                              col = ifelse(values >= .75, "white", "black")))
        },
        heatmap_legend_param = legend_params,
        rect_gp = gpar(col = "grey70", lwd = border_width))
      draw(ht, column_title = paste0(gsub("_", " ", tissue), ": ", comparison),
           column_title_gp = gpar(fontsize = 13, fontface = "bold"),
           padding = unit(rep(10, 4), "pt"), heatmap_legend_side = "right")
    }, width = page_width, height = page_height)
    if (!temporary_device) {
      grid.newpage()
      grid.draw(extended_figure_3$pairwise[[comparison]][[tissue]])
    }
  }
}

cross_col_fun <- colorRamp2(seq(.5, 1, length.out = length(heat_colors)), heat_colors)
for (method in names(extended_figure_3_data$cross_tissue)) {
  x <- extended_figure_3_data$cross_tissue[[method]]
  n <- nrow(x$matrix)
  cell_pt <- max(12, min(24, floor(360 / n)))
  heat_inch <- max(6, (cell_pt * n + 220) / 72)
  groups <- factor(x$group, levels = unique(x$group))

  extended_figure_3$cross_tissue[[method]] <- grid.grabExpr({
    annotation <- rowAnnotation(Tissue = x$tissue, Cluster = as.character(x$group),
      col = list(Tissue = x$tissue_colors, Cluster = x$group_colors),
      annotation_name_gp = gpar(fontsize = 9, fontface = "bold"),
      annotation_legend_param = list(
        Tissue = list(title_gp = gpar(fontsize = 9, fontface = "bold"),
                      labels_gp = gpar(fontsize = 8)),
        Cluster = list(title_gp = gpar(fontsize = 9, fontface = "bold"),
                       labels_gp = gpar(fontsize = 8))),
      gap = unit(2, "pt"))
    ht <- Heatmap(x$matrix, name = "Cosine\nSimilarity", col = cross_col_fun,
      cluster_rows = FALSE, cluster_columns = FALSE,
      row_split = groups, column_split = groups,
      row_title = NULL, column_title = NULL,
      row_labels = x$labels, column_labels = x$labels,
      row_names_gp = gpar(fontsize = 9, fontface = "bold"),
      column_names_gp = gpar(fontsize = 9, fontface = "bold"),
      column_names_rot = 45, row_names_side = "left",
      width = unit(cell_pt * n, "pt"), height = unit(cell_pt * n, "pt"),
      right_annotation = annotation,
      row_gap = unit(4, "mm"), column_gap = unit(4, "mm"),
      rect_gp = gpar(col = "grey88", lwd = .35),
      border = TRUE, border_gp = gpar(col = "grey35", lwd = 1.2),
      heatmap_legend_param = list(at = seq(.5, 1, .1),
        labels = c("<=0.5", "0.6", "0.7", "0.8", "0.9", "1.0"),
        title_gp = gpar(fontsize = 9, fontface = "bold"),
        labels_gp = gpar(fontsize = 8), legend_height = unit(4, "cm")))
    draw(ht, column_title = paste0(method, "  -  Cross-tissue cosine similarity"),
         column_title_gp = gpar(fontsize = 11, fontface = "bold"),
         padding = unit(rep(12, 4), "pt"), heatmap_legend_side = "right")
  }, width = heat_inch + 5, height = heat_inch + 1.5)
  if (!temporary_device) {
    grid.newpage()
    grid.draw(extended_figure_3$cross_tissue[[method]])
  }
}

if (temporary_device) invisible(grDevices::dev.off())

# ---- output (added by figure_data packaging) ----
# Panels are grabbed grobs, so each needs its own device; nesting follows the
# source objects: pairwise is comparison -> tissue -> grob, cross_tissue is
# method -> grob.
out_dir <- figure_dir
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
save_grob <- function(grob, name, width, height) {
  pdf(file.path(out_dir, name), width = width, height = height)
  grid.newpage()
  grid.draw(grob)
  invisible(dev.off())
  cat("[wrote]", name, "\n")
}
for (comparison in names(extended_figure_3$pairwise)) {
  panels <- extended_figure_3$pairwise[[comparison]]
  for (tissue in names(panels)) {
    save_grob(panels[[tissue]],
              paste0("Extended_Figure3_cosine_similarity_", comparison,
                     "_", tissue, ".pdf"),
              10, 8)
  }
}
heat_inch <- 7
for (method in names(extended_figure_3$cross_tissue)) {
  save_grob(extended_figure_3$cross_tissue[[method]],
            paste0("Extended_Figure3_cosine_similarity_", method, ".pdf"),
            heat_inch + 5, heat_inch + 1.5)
}
