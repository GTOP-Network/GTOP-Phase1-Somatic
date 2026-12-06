rm(list = ls())

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})

.script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
figure_dir <- dirname(dirname(normalizePath(.script_file)))

load(file.path(figure_dir, "input", "Suppl_Figure_8.RData"))

arm_colors <- c(All = "#837190", Noninfiltrating = "#689d9b")
dodge <- position_dodge(width = 0.75)

p_rarefied <- ggplot(rarefied_plot, aes(x = branch_weight, y = lineage, fill = arm)) +
  geom_col(position = dodge, width = 0.68) +
  scale_fill_manual(values = arm_colors) +
  labs(x = "Branch weight per mutation", y = "Lineage", fill = NULL) +
  theme_classic(base_size = 10)

p_permutation <- ggplot(permutation_plot, aes(x = significance, y = lineage, fill = arm)) +
  geom_col(position = dodge, width = 0.68) +
  geom_vline(xintercept = -log10(0.05), linetype = "dashed", color = "#555555") +
  scale_fill_manual(values = arm_colors) +
  labs(x = "-log10(q)", y = "Lineage", fill = NULL) +
  theme_classic(base_size = 10)

p <- (p_rarefied + p_permutation + plot_layout(ncol = 2, guides = "collect")) &
  theme(legend.position = "bottom")

# ---- output (added by figure_data packaging) ----
dir.create(figure_dir, showWarnings=FALSE, recursive=TRUE)
p_out <- p
pdf(file.path(figure_dir, "Suppl_Figure_8.pdf"), width=5, height=4)
print(p_out)
dev.off()
cat("[wrote] Suppl_Figure_8.pdf\n")
