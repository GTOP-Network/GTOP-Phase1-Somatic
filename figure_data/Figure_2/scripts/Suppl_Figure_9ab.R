rm(list = ls())

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})

.script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
figure_dir <- dirname(dirname(normalizePath(.script_file)))

load(file.path(figure_dir, "input", "Suppl_Figure_9ab.RData"))

panel_theme <- theme_classic(base_size = 11) +
  theme(axis.text = element_text(color = "black"),
        axis.title = element_text(color = "black"))

p_variant_dist <- ggplot() +
  geom_ribbon(data = plot_envelope,
              aes(x = mean_rank, ymin = null_q025, ymax = null_q975),
              fill = "gray80", alpha = 0.6) +
  geom_point(data = plot_data_obs, aes(x = rank, y = VAF),
             color = "#8B0000", alpha = 0.3, size = 0.8) +
  geom_line(data = variance_curve, aes(x = rank, y = VAF),
            color = "gray30", linewidth = 1) +
  labs(x = "Variant (ranked by mean VAF)", y = "VAF") +
  panel_theme

p_age <- ggplot(donor_asymmetry_null, aes(x = age, y = mean_asymmetry, color = variant_type)) +
  geom_errorbar(aes(ymin = mean_asymmetry - se_asymmetry,
                    ymax = mean_asymmetry + se_asymmetry),
                width = 0, alpha = 0.5, na.rm = TRUE) +
  geom_point(size = 2) +
  geom_smooth(method = "lm", formula = y ~ x, se = TRUE, linewidth = 1) +
  scale_color_manual(values = colors, name = "") +
  labs(x = "Age (years)", y = "|log2(VAF ratio)|") +
  panel_theme +
  theme(legend.position = "top")

p <- p_variant_dist + p_age + plot_layout(ncol = 2, widths = c(8, 6))

# ---- output (added by figure_data packaging) ----
dir.create(figure_dir, showWarnings=FALSE, recursive=TRUE)
p_out <- p
pdf(file.path(figure_dir, "Suppl_Figure_9ab.pdf"), width=8, height=4)
print(p_out)
dev.off()
cat("[wrote] Suppl_Figure_9ab.pdf\n")
