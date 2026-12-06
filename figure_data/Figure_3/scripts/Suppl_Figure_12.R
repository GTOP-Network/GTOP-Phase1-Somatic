library(ggplot2)
library(patchwork)

.script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
figure_dir <- dirname(dirname(normalizePath(.script_file)))

load(file.path(figure_dir, "input", "Suppl_Figure_12.RData"))

component_colors <- c(
  "Tissue identity" = "#1b9e77", "Age" = "#7570b3", "Sex" = "#666666",
  "Donor (random intercept)" = "#d95f02", "GC content (%)" = "#e7298a",
  "Mean coverage (x)" = "#66a61e", "Q30 (%)" = "#e6ab02",
  "Median base quality" = "#1f78b4", "Mean insert size" = "#b2df8a",
  "Callable sequence (Mb)" = "#fb9a99", "Germline PC1" = "#8c6d31",
  "Germline PC2" = "#17becf", "Unexplained variation" = "#c7c7c7"
)

suppl_figure_12a <- ggplot(
  suppl_figure_12_data$process,
  aes(Signature, Proportion_explained_percent, fill = Component)
) +
  geom_col(position = position_dodge(width = 0.88), width = 0.8,
           colour = "white", linewidth = 0.15) +
  scale_fill_manual(values = component_colors, drop = FALSE) +
  scale_y_continuous(
    transform = scales::pseudo_log_trans(base = 10, sigma = 0.05),
    breaks = c(0, 0.1, 1, 5, 10, 20, 50, 100),
    labels = c("0", "0.1", "1", "5", "10", "20", "50", "100"),
    expand = expansion(mult = c(0, 0.08))
  ) +
  labs(x = NULL, y = "Proportion explained (%)") +
  theme_classic(base_size = 10) +
  theme(
    legend.position = "bottom", legend.title = element_blank(),
    axis.text = element_text(colour = "#222222"), legend.text = element_text(size = 8),
    legend.key.height = grid::unit(0.35, "cm")
  )

group_labels <- c(
  SD_DT = "Same person\nDifferent tissues",
  DD_ST = "Different people\nSame tissue",
  DD_DT = "Different people\nDifferent tissues"
)
comparison_labels <- suppl_figure_12_data$comparisons

suppl_figure_12b <- ggplot(
  suppl_figure_12_data$similarity, aes(Group, Similarity, fill = Group)
) +
  geom_violin(trim = TRUE, width = 0.75, alpha = 0.48, colour = NA, scale = "width") +
  geom_boxplot(width = 0.22, outlier.shape = NA, fill = "white",
               colour = "#333333", linewidth = 0.5) +
  scale_fill_manual(values = c(SD_DT = "#829FB7", DD_ST = "#54A79A", DD_DT = "#C2B3A6")) +
  scale_x_discrete(labels = group_labels) +
  scale_y_continuous(breaks = seq(0, 1, 0.1), expand = expansion(mult = c(0.04, 0.08))) +
  geom_segment(data = comparison_labels, aes(x = x1, xend = x2, y = y, yend = y),
               inherit.aes = FALSE, linewidth = 0.4) +
  geom_segment(data = comparison_labels, aes(x = x1, xend = x1, y = y, yend = tick_y),
               inherit.aes = FALSE, linewidth = 0.4) +
  geom_segment(data = comparison_labels, aes(x = x2, xend = x2, y = y, yend = tick_y),
               inherit.aes = FALSE, linewidth = 0.4) +
  geom_text(data = comparison_labels, aes(x = (x1 + x2) / 2, y = label_y, label = P_label),
            inherit.aes = FALSE, size = 3.6) +
  labs(x = NULL, y = "SBS96 cosine similarity") +
  theme_classic(base_size = 12) +
  theme(
    axis.text = element_text(colour = "#222222"),
    axis.text.x = element_text(size = 11, lineheight = 1.1, margin = margin(t = 8)),
    axis.line = element_line(linewidth = 0.45),
    axis.ticks = element_line(linewidth = 0.4),
    plot.margin = margin(12, 18, 10, 35),
    legend.position = "none"
  )

suppl_figure_12 <- wrap_plots(suppl_figure_12a, suppl_figure_12b, ncol = 1) +
  plot_annotation(tag_levels = "a")

# ---- output (added by figure_data packaging) ----
dir.create(figure_dir, showWarnings = FALSE, recursive = TRUE)
p_out <- suppl_figure_12
pdf(file.path(figure_dir, "Suppl_Figure_12.pdf"), width = 8, height = 5)
print(p_out)
dev.off()
cat("[wrote] out/Suppl_Figure_12.pdf\n")
