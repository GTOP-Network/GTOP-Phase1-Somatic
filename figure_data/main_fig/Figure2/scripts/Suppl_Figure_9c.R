
rm(list = ls())

.script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
figure_dir <- dirname(dirname(normalizePath(.script_file)))

suppressPackageStartupMessages(library(ggplot2))

load(file.path(figure_dir, "input", "Suppl_Figure_9c.RData"))

early_color <- "#6BA29F"

p <- ggplot(donor_counts, aes(age, log2_count)) +
  geom_ribbon(data = adjusted_predictions, aes(x = age, ymin = ci_low, ymax = ci_high),
              inherit.aes = FALSE, fill = early_color, alpha = 0.18) +
  geom_line(data = adjusted_predictions, aes(y = fitted_log2_count),
            color = early_color, linewidth = 0.85) +
  geom_point(color = early_color, size = 2, alpha = 0.8) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.20))) +
  labs(x = "Donor age (years)", y = "log2(early variant count)") +
  theme_classic(base_size = 11) +
  theme(axis.text = element_text(color = "black"), plot.margin = margin(8, 10, 6, 6))

# ---- output (added by figure_data packaging) ----
dir.create(figure_dir, showWarnings = FALSE, recursive = TRUE)
p_out <- p
pdf(file.path(figure_dir, "Suppl_Figure_9c.pdf"), width = 5, height = 4)
print(p_out)
dev.off()
cat("[wrote] out/Suppl_Figure_9c.pdf\n")
