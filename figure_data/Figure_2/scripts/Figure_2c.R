rm(list = ls())

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

.script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
figure_dir <- dirname(dirname(normalizePath(.script_file)))

load(file.path(figure_dir, "input", "Figure_2c.RData"))

pt_mm <- 1 / ggplot2::.pt

p <- ggplot() +
  geom_polygon(data = circles,
               aes(x, y, group = cluster, fill = scales::alpha(color, 0.13), color = color),
               linewidth = 0.15, show.legend = FALSE) +

  geom_segment(data = source_edges,
               aes(x = source_x, y = source_y, xend = x, yend = y),
               color = "#ACB3BA", linewidth = 0.05, alpha = 0.30) +

  geom_segment(data = plot_edges,
               aes(x = x, y = y, xend = x_tissue, yend = y_tissue),
               color = "#AEB6BD", linewidth = 0.05, alpha = 0.30) +

  geom_text(data = cluster_info,
            aes(x = x0, y = label_y, label = cluster_label),
            size = 6 * pt_mm, family = "Helvetica", fontface = "bold",
            vjust = 0, lineheight = 0.95) +

  geom_point(data = gene_nodes,
             aes(x, y),
             shape = 21, size = 0.85, stroke = 0.07, fill = "#8B9299",
             color = "white", show.legend = FALSE) +

  geom_polygon(data = terminals,
               aes(x, y, group = id, fill = fill),
               color = "#66717A", linewidth = 0.12, show.legend = FALSE) +

  annotate("text", x = source_x, y = source_y, label = "Whole\nblood",
           family = "Helvetica", size = 5 * pt_mm, color = "white",
           lineheight = 0.9) +

  geom_text(data = tissue_pos,
            aes(x = x_tissue, y = y_tissue - tissue_radius - 0.35, label = label),
            family = "Helvetica", size = 5 * pt_mm, vjust = 1, lineheight = 0.95) +

  scale_fill_identity() +
  scale_color_identity() +
  coord_fixed(xlim = c(0, width_mm), ylim = c(0, height_mm), expand = FALSE, clip = "on") +
  theme_void(base_family = "Helvetica", base_size = 5) +
  theme(
    legend.position = "none",
    plot.margin = margin(0, 0, 0, 0, "mm")
  ) +
  annotate("text", x = focus_annotation$x, y = focus_annotation$y,
           label = focus_annotation$label, family = "Helvetica",
           size = 5 * pt_mm, color = "#555555")

# ---- output (added by figure_data packaging) ----
dir.create(figure_dir, showWarnings=FALSE, recursive=TRUE)
p_out <- p
pdf(file.path(figure_dir, "Figure_2c.pdf"), width=6, height=6)
print(p_out)
dev.off()
cat("[wrote] Figure_2c.pdf\n")
