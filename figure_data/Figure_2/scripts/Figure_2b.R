rm(list = ls())

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

.script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
figure_dir <- dirname(dirname(normalizePath(.script_file)))

load(file.path(figure_dir, "input", "Figure_2b.RData"))

p <- ggplot(mean_plot_data, aes(variant_type, mean, fill = ch_status)) +
  geom_col(position = position_dodge(width = 0.9), width = 0.5) +
  geom_errorbar(
    aes(ymin = mean - se, ymax = mean + se),
    position = position_dodge(width = 0.9),
    width = 0.25
  ) +
  geom_point(
    data = scatter_data,
    aes(x = variant_type, y = count, group = ch_status),
    position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.9),
    color = "black",
    alpha = 1,
    size = 1.5
  ) +
  geom_text(
    data = anno_data,
    aes(x = variant_type, y = y_pos, label = p_label),
    inherit.aes = FALSE,
    size = 3.5,
    fontface = "bold"
  ) +
  scale_fill_manual(values = c("CH- (blood)" = "#7fa5c0", "CH+ (blood)" = "#ba623a")) +
  scale_y_continuous(transform = "log10", labels = function(x) round(x, 1),
                     expand = c(0, 0), limits = c(NA, 1200)) +
  labs(
    x = NULL,
    y = "Variant count (log10 scale, ± SE)",
    fill = "CH status"
  ) +
  theme_classic(base_size = 11) +
  theme(
    legend.position = "top",
    axis.text = element_text(color = "black")
  )

# ---- output (added by figure_data packaging) ----
dir.create(figure_dir, showWarnings=FALSE, recursive=TRUE)
p_out <- p
pdf(file.path(figure_dir, "Figure_2b.pdf"), width=4, height=4)
print(p_out)
dev.off()
cat("[wrote] Figure_2b.pdf\n")
