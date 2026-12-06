library(ggplot2)

.script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
figure_dir <- dirname(dirname(normalizePath(.script_file)))

load(file.path(figure_dir, "input", "Figure_3b.RData"))

# Keep the component order from the reference figure.
figure_3b_data$Component <- factor(
  figure_3b_data$Component, levels = figure_3b_data$Component
)

figure_3b <- ggplot(
  figure_3b_data, aes(Component, Proportion_explained_percent)
) +
  geom_col(width = 0.72, fill = "#808080", colour = "white", linewidth = 0.2) +
  scale_y_continuous(
    transform = scales::pseudo_log_trans(base = 10, sigma = 0.05),
    breaks = c(0, 0.1, 1, 5, 10, 20, 50, 100),
    labels = c("0", "0.1", "1", "5", "10", "20", "50", "100"),
    expand = expansion(mult = c(0, 0.08))
  ) +
  labs(x = NULL, y = "Proportion explained (%)") +
  theme_classic(base_size = 12) +
  theme(
    axis.text = element_text(colour = "#222222"),
    axis.text.x = element_text(angle = 35, hjust = 1, vjust = 1, size = 10),
    axis.line = element_line(linewidth = 0.45),
    axis.ticks = element_line(linewidth = 0.4),
    plot.margin = margin(12, 18, 10, 35),
    plot.title = element_blank(),
    plot.subtitle = element_blank(),
    plot.caption = element_blank(),
    legend.position = "none"
  )

# ---- output (added by figure_data packaging) ----
dir.create(figure_dir, showWarnings = FALSE, recursive = TRUE)
p_out <- figure_3b
pdf(file.path(figure_dir, "Figure_3b.pdf"), width = 8, height = 5)
print(p_out)
dev.off()
cat("[wrote] out/Figure_3b.pdf\n")
