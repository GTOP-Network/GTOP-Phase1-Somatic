library(ggplot2)

.script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
figure_dir <- dirname(dirname(normalizePath(.script_file)))

load(file.path(figure_dir, "input", "Suppl_Figure_11b.RData"))

suppl_figure_11b <- ggplot(suppl_figure_11b_data, aes(Signature, Cosine)) +
  geom_col(fill = "#404040", width = 0.8) +
  scale_y_continuous(limits = c(0, 1), expand = c(0, 0)) +
  labs(x = "COSMIC signature", y = "Cosine similarity to SBSN") +
  theme_classic(base_size = 11) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

# ---- output (added by figure_data packaging) ----
dir.create(figure_dir, showWarnings = FALSE, recursive = TRUE)
p_out <- suppl_figure_11b
pdf(file.path(figure_dir, "Suppl_Figure_11b.pdf"), width = 5, height = 4)
print(p_out)
dev.off()
cat("[wrote] out/Suppl_Figure_11b.pdf\n")
