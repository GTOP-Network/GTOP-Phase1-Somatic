rm(list = ls())

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})

.script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
figure_dir <- dirname(dirname(normalizePath(.script_file)))

load(file.path(figure_dir, "input", "Suppl_Figure_11b.RData"))

dodge <- position_dodge(width = 0.7)

plot_metric <- function(metric_name, metric_label) {
  ggplot(sum_dt[sum_dt$metric == metric_name, ],
         aes(x = scenario_id, y = mean_performance, fill = method)) +
    geom_col(width = 0.48, position = dodge) +
    geom_errorbar(
      aes(ymin = pmax(0, mean_performance - sd_performance),
          ymax = pmin(1, mean_performance + sd_performance)),
      width = 0.08,
      linewidth = 0.4,
      position = dodge
    ) +
    scale_x_discrete(labels = scenario_labels) +
    scale_fill_manual(values = method_cols, breaks = method_levels, drop = FALSE) +
    scale_y_continuous(breaks = seq(0, 1, 0.25), expand = expansion(mult = c(0, 0.02))) +
    coord_cartesian(ylim = c(0, 1)) +
    labs(x = NULL, y = paste0(metric_label, " (mean +/- SD)"), fill = "Method") +
    theme_classic() +
    theme(
      panel.grid.major.x = element_blank(),
      panel.grid.minor = element_blank(),
      axis.text = element_text(color = "black"),
      legend.position = "bottom"
    )
}

p_f1 <- plot_metric("f1", "F1-score")
p_balanced_accuracy <- plot_metric("balanced_accuracy", "Balanced accuracy")

p <- (p_f1 + p_balanced_accuracy + plot_layout(ncol = 2, guides = "collect")) &
  theme(legend.position = "bottom")

pdf(file.path(figure_dir, "Supp_Figure_11b.pdf"), width = 5, height = 4)
print(p)
dev.off()
