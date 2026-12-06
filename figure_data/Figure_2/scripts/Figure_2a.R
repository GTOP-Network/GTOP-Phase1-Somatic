rm(list = ls())

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

.script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
figure_dir <- dirname(dirname(normalizePath(.script_file)))

load(file.path(figure_dir, "input", "Figure_2a.RData"))

BAR_WIDTH <- 0.40

# The snapshot contains only positive mean losses, with tissues ranked by the
# early development mean. Keep the plot in p without printing or saving it.
p <- ggplot(plot_data, aes(bar_x, mean_variants, fill = variant_type)) +
  geom_col(width = BAR_WIDTH, alpha = 0.85) +
  scale_fill_manual(values = COLORS, limits = TYPES) +
  scale_x_continuous(breaks = unname(x_positions[tissue_order]), labels = axis_labels[tissue_order],
                     limits = c(0.4, max(x_positions) + 0.6), expand = expansion(mult = 0)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  labs(x = NULL, y = "Tissue-shared variants per donor") +
  theme_classic(base_size = 11) +
  theme(
    axis.text = element_text(color = "black"),
    axis.text.x = element_text(angle = 60, hjust = 1, size = 9),
    legend.position = "top",
    legend.title = element_blank(),
    legend.key.size = grid::unit(0.35, "cm")
  )

# ---- output (added by figure_data packaging) ----
dir.create(figure_dir, showWarnings=FALSE, recursive=TRUE)
p_out <- p
pdf(file.path(figure_dir, "Figure_2a.pdf"), width=4, height=4)
print(p_out)
dev.off()
cat("[wrote] Figure_2a.pdf\n")
