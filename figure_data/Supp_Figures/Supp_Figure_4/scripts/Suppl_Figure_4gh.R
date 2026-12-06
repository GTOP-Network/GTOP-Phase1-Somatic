rm(list = ls())

library(ggplot2)
library(patchwork)

.script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
figure_dir <- dirname(dirname(normalizePath(.script_file)))

# Pooled sensitivity estimates by VAF and genomic region.
load(file.path(figure_dir, "input", "Suppl_Figure_4gh.RData"))

# Define colors
color_map <- c(
  "paired" = "#CCD7E3",
  "TO" = "#859EBA",
  "union" = "#5F779D"
)

# Panel g: Sensitivity by VAF
# Create VAF bin order for proper plotting
vaf_order <- c("0.01-0.02", "0.02-0.03", "0.03-0.05", "0.05-0.10",
               "0.10-0.20", "0.20-0.35")

data_vaf$vaf_bin <- factor(data_vaf$vaf_bin, levels = vaf_order)

p_vaf <- ggplot(data_vaf, aes(x = vaf_bin, y = sensitivity,
                                color = method, group = method)) +
  geom_line(linewidth = 1) +
  geom_point(size = 3) +
  scale_color_manual(values = color_map) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2)) +
  labs(
    x = "VAF",
    y = "Sensitivity",
    color = "Method"
  ) +
  theme_classic() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
    axis.text.y = element_text(size = 10),
    axis.title = element_text(size = 12),
    legend.position = "right",
    legend.title = element_text(size = 11),
    legend.text = element_text(size = 10)
  )

# Panel h: Sensitivity by region
# Set region order
data_region$region <- factor(data_region$region, levels = c("easy", "difficult"))

p_region <- ggplot(data_region, aes(x = region, y = sensitivity,
                                fill = method, group = method)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.8), width = 0.7) +
  scale_fill_manual(values = color_map) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2)) +
  labs(
    x = "Region",
    y = "Sensitivity",
    fill = "Method"
  ) +
  theme_classic() +
  theme(
    axis.text.x = element_text(size = 10, color = "black"),
    axis.text.y = element_text(size = 10),
    axis.title = element_text(size = 12),
    legend.position = "right",
    legend.title = element_text(size = 11),
    legend.text = element_text(size = 10)
  )

# Combine panels
combined_plot <- p_vaf + p_region +
  plot_layout(guides = "collect")

pdf(file.path(figure_dir, "Supp_Figure_4gh.pdf"), width = 8, height = 6)
print(combined_plot)
dev.off()
