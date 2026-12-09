# Source: ../../2026.10.24_amplicon/plot_validation.R
suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})

.script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
figure_dir <- dirname(dirname(normalizePath(.script_file)))

load(file.path(figure_dir, "input", "Suppl_Figure_3bc.RData"))

validation_plot <- function(data, width) {
  data$group <- factor(seq_len(nrow(data)))
  segments <- rbind(
    data.frame(group = data$group, status = "TP", value = data$rate),
    data.frame(group = data$group, status = "FP", value = 100 - data$rate)
  )
  segments$status <- factor(segments$status, levels = c("TP", "FP"))

  ggplot(segments, aes(x = group)) +
    geom_col(aes(y = value, fill = status), width = width,
             position = position_stack(reverse = TRUE)) +
    geom_text(data = data, aes(y = 100, label = sprintf("%.0f%%", rate)),
              vjust = -0.45, size = 3.6) +
    scale_x_discrete(labels = data$label) +
    scale_fill_manual(values = c(TP = "#FBB363", FP = "#DAD9D7")) +
    scale_y_continuous(
      breaks = seq(0, 100, 25), labels = function(x) paste0(x, "%"),
      expand = expansion(mult = c(0, 0.12))
    ) +
    labs(x = NULL, y = "Fraction of variants", fill = NULL) +
    theme_classic(base_size = 11) +
    theme(legend.position = "top", axis.ticks.x = element_blank())
}

p_tissue_validation <- validation_plot(tissue_validation, 0.7) +
  theme(axis.text.x = element_text(angle = 35, hjust = 1))
p_category_validation <- validation_plot(category_validation, 0.55)
p_b <- (p_tissue_validation | p_category_validation) +
  plot_layout(widths = c(7, 3.4), guides = "collect") &
  theme(legend.position = "top")

vaf_se <- subset(vaf, is.finite(amp_vaf_sqrt_se))
vaf_se$xmin <- vaf_se$wgs_vaf_sqrt - vaf_se$amp_vaf_sqrt_se
vaf_se$xmax <- vaf_se$wgs_vaf_sqrt + vaf_se$amp_vaf_sqrt_se
vaf_limits <- range(0, vaf$wgs_vaf_sqrt, vaf$amp_vaf_sqrt, vaf_se$xmin, vaf_se$xmax)

p_c <- ggplot(vaf, aes(x = wgs_vaf_sqrt, y = amp_vaf_sqrt)) +
  geom_segment(
    data = vaf_se, aes(x = xmin, xend = xmax, yend = amp_vaf_sqrt),
    linewidth = 0.24, colour = "black", alpha = 0.8
  ) +
  geom_point(colour = "black", size = 0.85) +
  coord_fixed(xlim = vaf_limits, ylim = vaf_limits) +
  labs(
    x = expression(sqrt(VAF) ~ "(WGS)"),
    y = expression(sqrt(VAF) ~ "(Amplicon)")
  ) +
  theme_classic(base_size = 11)

# ---- output (added by figure_data packaging) ----
dir.create(figure_dir, showWarnings = FALSE, recursive = TRUE)
pdf(file.path(figure_dir, "Supp_Figure_3b.pdf"), width = 8.4, height = 4.2)
print(p_b)
dev.off()
cat("[wrote] Supp_Figure_3b.pdf\n")
pdf(file.path(figure_dir, "Supp_Figure_3c.pdf"), width = 5, height = 5)
print(p_c)
dev.off()
cat("[wrote] Supp_Figure_3c.pdf\n")
