suppressPackageStartupMessages(library(ggplot2))

.script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
figure_dir <- dirname(dirname(normalizePath(.script_file)))
load(file.path(figure_dir, "input", "Suppl_Figure_3a.RData"))

.script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])

p_vaf <- ggplot(vaf, aes(x = 1, y = value, group = 1)) +
  geom_violin(fill = "#B3B3B3", colour = "#B3B3B3", alpha = 0.8,
              linewidth = 0.45, adjust = 4, trim = TRUE, na.rm = TRUE) +
  geom_boxplot(width = 0.12, fill = "white", colour = "#333333",
               linewidth = 0.35, outlier.shape = NA, na.rm = TRUE) +
  scale_x_continuous(breaks = NULL) +
  labs(title = "VAF", x = NULL, y = "VAF") +
  theme_classic(base_size = 11) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5),
        plot.margin = margin(5, 5, 5, 5))

# ---- output (added by figure_data packaging) ----
dir.create(figure_dir, showWarnings=FALSE, recursive=TRUE)
p_out <- p_vaf
pdf(file.path(figure_dir, "Suppl_Figure_3a.pdf"), width=6, height=5)
print(p_out)
dev.off()
cat("[wrote] Suppl_Figure_3a.pdf\n")
