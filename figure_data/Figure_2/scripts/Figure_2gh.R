rm(list = ls())

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

.script_file <- sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1])
figure_dir <- dirname(dirname(normalizePath(.script_file)))

load(file.path(figure_dir, "input", "Figure_2gh.RData"))

colors <- c(Developmental = "#6ba29f", Infiltrating = "#867394")

label_positions <- gradient_summary[, .(label_y = max(mean + sd) * 1.05), by = percentile_label]

fdr_labels <- gradient_summary[variant_type == "Developmental", .(percentile_label, fdr)]
fdr_labels[, fdr_label := sprintf("%.2e", fdr)]
fdr_labels <- merge(fdr_labels, label_positions, by = "percentile_label")

p_2g <- ggplot(gradient_summary, aes(percentile_label, mean, fill = variant_type)) +
  geom_col(position = position_dodge(.8), width = .7) +
  geom_errorbar(aes(ymin = mean - sd, ymax = mean + sd),
                position = position_dodge(.8), width = .25) +
  geom_text(data = fdr_labels, aes(x = percentile_label, y = label_y, label = fdr_label),
            inherit.aes = FALSE, size = 3, vjust = -0.3) +
  scale_fill_manual(values = colors, name = "Variant type") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(
    x = "Percentile",
    y = "Mean |log2(VAF ratio)|"
  ) +
  theme_classic(base_size = 12)

main_data_for_plot <- asymmetry_data

dev_range <- range(main_data_for_plot[variant_type == "Developmental", mean_ratio], na.rm = TRUE)
inf_range <- range(main_data_for_plot[variant_type == "Infiltrating", mean_ratio], na.rm = TRUE)

y_min <- 1.0
y_max <- max(dev_range[2], inf_range[2]) * 1.05
break_point <- 1.3
compress_ratio <- 0.1

squash_trans <- function(break_val, y_min_val, y_max_val, factor) {
  trans <- function(x) {
    ifelse(x < break_val,
           (x - y_min_val) / (break_val - y_min_val) * factor,
           factor + (x - break_val) / (y_max_val - break_val) * (1 - factor))
  }

  inv <- function(y) {
    ifelse(y < factor,
           y_min_val + y / factor * (break_val - y_min_val),
           break_val + (y - factor) / (1 - factor) * (y_max_val - break_val))
  }

  scales::trans_new("squash", trans, inv)
}

y_breaks <- c(1.0, 1.1, 1.2, 1.3, 1.5, 1.7, 2.0)
y_breaks <- y_breaks[y_breaks >= y_min & y_breaks <= y_max]

p_2h <- ggplot(main_data_for_plot, aes(age, mean_ratio, color = variant_type)) +
  geom_hline(yintercept = break_point, linetype = "dotted", color = "gray70", linewidth = 0.4) +
  geom_pointrange(aes(ymin = error_lower, ymax = error_upper),
                  size = 0.4, fatten = 2.5) +
  geom_smooth(aes(color = variant_type), method = "lm", formula = y ~ x,
              se = FALSE, linewidth = 1.5) +
  scale_color_manual(values = colors, name = "Variant type") +
  scale_y_continuous(
    trans = squash_trans(break_point, y_min, y_max, compress_ratio),
    breaks = y_breaks,
    limits = c(y_min, y_max),
    expand = expansion(mult = c(0.02, 0.02))
  ) +
  labs(
    x = "Age (years)",
    y = "Mean |log2(VAF ratio)| per donor"
  ) +
  theme_classic(base_size = 12) +
  theme(legend.position = "top")

# ---- output (added by figure_data packaging) ----
dir.create(figure_dir, showWarnings = FALSE, recursive = TRUE)
if (!requireNamespace("patchwork", quietly = TRUE)) stop("patchwork required for Figure_2gh")
library(patchwork)

.script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])

p_out <- p_2g / p_2h + plot_layout(ncol = 2, widths = c(1, 1))
pdf(file.path(figure_dir, "Figure_2gh.pdf"), width = 10, height = 4)
print(p_out)
dev.off()
cat("[wrote] out/Figure_2gh.pdf\n")
