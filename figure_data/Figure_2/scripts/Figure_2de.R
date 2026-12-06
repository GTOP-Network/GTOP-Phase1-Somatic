rm(list = ls())

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})

.script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
figure_dir <- dirname(dirname(normalizePath(.script_file)))

load(file.path(figure_dir, "input", "Figure_2de.RData"))

# Figure 2d: Individual VAF observations by tissue-sharing fraction
sharing_plot_title <- paste0("p = ", format(vaf_sharing_model_p, scientific = TRUE, digits = 3))
bin_colors <- c("0-25" = "#d4e1eb", "25-50" = "#a9c2d5", "50-75" = "#84a4c2", "75-100" = "#4d739f")

p_vaf_sharing <- ggplot(vaf_sharing_plot_df, aes(share_bin, VAF, fill = share_bin)) +
  geom_violin(trim = TRUE, scale = "width", width = 0.6) +
  geom_boxplot(width = 0.12, outlier.shape = NA, fill = "white") +
  scale_fill_manual(values = bin_colors, guide = "none") +
  coord_cartesian(ylim = c(0, 0.4)) +
  labs(x = "% tissues with multi-tissue mutation", y = "VAF", title = sharing_plot_title) +
  theme_classic() +
  theme(
    axis.text = element_text(color = "black"),
    plot.title = element_text(hjust = 0.5)
  )

# Figure 2e: VAF within and across germ layers
germ_layer_label <- paste0("p = ", format(germ_layer_model_p, scientific = TRUE, digits = 3))

p_germ_layer <- ggplot(germ_layer_plot_df, aes(germ_layer_pattern2, VAF)) +
  geom_violin(trim = TRUE, scale = "width", width = 0.4) +
  geom_boxplot(width = 0.12, outlier.shape = NA) +
  coord_cartesian(ylim = c(0, 0.4)) +
  labs(x = NULL, y = "VAF", title = germ_layer_label) +
  theme_classic() +
  theme(
    axis.text = element_text(color = "black"),
    plot.title = element_text(hjust = 0.5),
    legend.position = "none"
  )

p <- p_vaf_sharing + p_germ_layer +
  plot_layout(ncol = 2, widths = c(3.5, 2.5))

# ---- output (added by figure_data packaging) ----
dir.create(figure_dir, showWarnings=FALSE, recursive=TRUE)
p_out <- p
pdf(file.path(figure_dir, "Figure_2de.pdf"), width=9, height=4)
print(p_out)
dev.off()
cat("[wrote] Figure_2de.pdf\n")
