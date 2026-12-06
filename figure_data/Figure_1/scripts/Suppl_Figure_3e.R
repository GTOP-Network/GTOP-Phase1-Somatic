rm(list = ls())

library(ggplot2)

.script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
figure_dir <- dirname(dirname(normalizePath(.script_file)))

# Rounded drawing coordinates for the comparison bar.
load(file.path(figure_dir, "input", "Suppl_Figure_3e.RData"))

p <- ggplot(plot_data) +
  geom_rect(
    aes(xmin = 0.72, xmax = 1.28, ymin = ymin, ymax = ymax, fill = category),
    colour = "white", linewidth = 0.3
  ) +
  scale_fill_manual(
    values = c(overlap = "#4C9BB5", `model-only` = "#D98E36", `alt3-only` = "#7A6BB1"),
    labels = c(overlap = "Overlap", `model-only` = "model-only", `alt3-only` = "alt3-only"),
    drop = FALSE
  ) +
  scale_x_continuous(
    breaks = 1, labels = "model / alt3", limits = c(0.05, 1.95), expand = c(0, 0)
  ) +
  scale_y_continuous(
    limits = range(c(plot_data$ymin, plot_data$ymax)), breaks = NULL, expand = c(0, 0)
  ) +
  labs(
    x = NULL, y = "Proportion of union mutations", fill = NULL,
    title = "Hard model-based comparison: model vs alt3"
  ) +
  theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5),
    legend.position = "top", plot.margin = margin(8, 8, 8, 8)
  )

# ---- output (added by figure_data packaging) ----
dir.create(figure_dir, showWarnings = FALSE, recursive = TRUE)
p_out <- p
pdf(file.path(figure_dir, "Suppl_Figure_3e.pdf"), width = 6, height = 5)
print(p_out)
dev.off()
cat("[wrote] out/Suppl_Figure_3e.pdf\n")
