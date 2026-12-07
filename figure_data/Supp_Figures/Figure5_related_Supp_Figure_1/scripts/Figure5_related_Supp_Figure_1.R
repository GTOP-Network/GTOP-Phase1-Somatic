#!/usr/bin/env Rscript

#==============================================#
# Driver-gene enrichment and dNdScv significance
# Supplementary Figure 23
#==============================================#

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(ggplot2)
})

script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
figure_dir <- dirname(dirname(normalizePath(script_file)))
figure_data <- readRDS(file.path(figure_dir, "input", "Figure5_related_Supp_Figure_1.rds"))

# Supplementary Figure 23a ----------------------------------------------
plot_data <- data.table(overlap = figure_data$permutations$overlap)
observed_overlap <- figure_data$summary$n_deleterious_driver_genes
plot_label <- sprintf(
  "Empirical P = %.3f",
  figure_data$summary$empirical_p_overlap
)

p_empirical <- ggplot(plot_data, aes(x = overlap)) +
  geom_histogram(
    binwidth = 1,
    boundary = -0.5,
    colour = "white",
    linewidth = 0.3,
    fill = "#BDBDBD"
  ) +
  geom_vline(
    xintercept = observed_overlap,
    colour = "#D62728",
    linetype = "dashed",
    linewidth = 0.8
  ) +
  annotate(
    "text",
    x = Inf,
    y = Inf,
    label = plot_label,
    hjust = 1.08,
    vjust = 1.15,
    size = 3.2
  ) +
  scale_x_continuous(breaks = scales::pretty_breaks()) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.08))) +
  labs(
    x = "# Genes habouring deleterious somatic variants",
    y = "# Randomizations"
  ) +
  theme_classic(base_size = 11) +
  theme(plot.margin = margin(6, 8, 6, 6))

ggsave(
  file.path(figure_dir, "Supp_Figure_23a.pdf"),
  p_empirical,
  width = 4.5,
  height = 3.4,
  units = "in"
)

# Supplementary Figure 23b ----------------------------------------------
plot_df <- figure_data$dndscv %>%
  filter(
    !is.na(gene_name),
    !is.na(qallsubs_cv), qallsubs_cv >= 0,
    !is.na(wmis_cv), wmis_cv >= 0
  ) %>%
  mutate(
    neg_log10_q = -log10(pmax(qallsubs_cv, .Machine$double.xmin)),
    significance = if_else(
      qallsubs_cv < 0.1,
      "Significant (q < 0.1)",
      "Not significant"
    ),
    gene_name = factor(
      gene_name,
      levels = gene_name[order(neg_log10_q, decreasing = FALSE)]
    )
  )

if (nrow(plot_df) == 0) {
  stop("No valid gene_name and qallsubs_cv values were found.")
}

p_q <- ggplot(plot_df, aes(x = neg_log10_q, y = gene_name, fill = significance)) +
  geom_col(width = 0.72) +
  geom_vline(
    xintercept = -log10(0.1),
    linetype = "dashed",
    colour = "grey35",
    linewidth = 0.45
  ) +
  scale_x_continuous(expand = c(0, 0)) +
  scale_fill_manual(values = c(
    "Significant (q < 0.1)" = "#8C1D40",
    "Not significant" = "#BDBDBD"
  )) +
  labs(
    x = expression(-log[10](italic(q)~value)),
    y = "Gene",
    fill = NULL
  ) +
  theme_classic(base_size = 12) +
  theme(
    legend.position = "top",
    axis.text.y = element_text(face = "italic"),
    axis.ticks.y = element_blank()
  )

ggsave(
  file.path(figure_dir, "Supp_Figure_23b.pdf"),
  p_q,
  width = 3,
  height = max(3.5, 0.35 * nrow(plot_df) + 1),
  units = "in"
)
