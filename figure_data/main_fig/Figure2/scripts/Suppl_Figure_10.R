
rm(list = ls())

.script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
figure_dir <- dirname(dirname(normalizePath(.script_file)))

suppressPackageStartupMessages(library(ggplot2))

load(file.path(figure_dir, "input", "Suppl_Figure_10.RData"))

p <- ggplot(tissue_pair_age, aes(age, mean_ratio)) +
  geom_linerange(aes(ymin = error_lower, ymax = error_upper),
                 color = "gray60", linewidth = 0.5, na.rm = TRUE) +
  geom_point(color = "gray60", size = 0.6, stroke = 1, shape = 19) +
  geom_smooth(method = "lm", formula = y ~ x,
              se = FALSE, color = "black", linewidth = 1) +
  facet_wrap(~ label, scales = "free_y", ncol = 3) +
  labs(
    x = "Age (years)",
    y = "Mean |log2(VAF ratio)| per donor"
  ) +
  theme_classic(base_size = 10) +
  theme(
    strip.background = element_rect(fill = "gray95", color = "gray70"),
    strip.text = element_text(size = 8, face = "bold"),
    panel.spacing = unit(0.8, "lines")
  )

# ---- output (added by figure_data packaging) ----
dir.create(figure_dir, showWarnings = FALSE, recursive = TRUE)
p_out <- p
pdf(file.path(figure_dir, "Suppl_Figure_10.pdf"), width = 5, height = 4)
print(p_out)
dev.off()
cat("[wrote] out/Suppl_Figure_10.pdf\n")
