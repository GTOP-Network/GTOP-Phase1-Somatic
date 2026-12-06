rm(list = ls())

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})

.script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
figure_dir <- dirname(dirname(normalizePath(.script_file)))

load(file.path(figure_dir, "input", "Suppl_Figure_7b.RData"))

method_labels <- c(
  SMOB_phylo_EM = "Model(w/ tree)",
  EM_no_tree = "Model(w/o tree)",
  Fixed_beta_ratio = "Fixed_beta_ratio",
  VAF_threshold = "VAF_threshold"
)

scenario_labels <- c(
  S1_nominal = "Baseline\nsimulation",
  S2_sequencing_noise = "Increased\nnoise",
  S3_cross_tissue_signal = "Broader tissue\nsharing",
  S4_blood_vaf_signal = "Altered blood\nVAF",
  S5_prevalence_shift = "Altered class\nproportions"
)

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
    scale_fill_manual(values = method_cols, breaks = method_levels,
                      labels = function(ids) unname(method_labels[ids]), drop = FALSE) +
    scale_y_continuous(breaks = seq(0, 1, 0.25), expand = expansion(mult = c(0, 0.02))) +
    coord_cartesian(ylim = c(0, 1)) +
    labs(x = NULL, y = paste0(metric_label, " (mean +/- SD)"), fill = "Method") +
    theme_classic() +
    theme(
      panel.grid.major.x = element_blank(),
      panel.grid.minor = element_blank(),
      axis.text = element_text(color = "black"),
      axis.text.x = element_text(size = 8),
      legend.position = "bottom"
    )
}

p_f1 <- plot_metric("f1", "F1-score")
p_balanced_accuracy <- plot_metric("balanced_accuracy", "Balanced accuracy")

p <- (p_f1 + p_balanced_accuracy + plot_layout(ncol = 2, guides = "collect")) &
  theme(legend.position = "bottom")

# ---- output (added by figure_data packaging) ----
dir.create(figure_dir, showWarnings=FALSE, recursive=TRUE)
p_out <- p
pdf(file.path(figure_dir, "Suppl_Figure_7b.pdf"), width=6, height=4)
print(p_out)
dev.off()
cat("[wrote] Suppl_Figure_7b.pdf\n")
