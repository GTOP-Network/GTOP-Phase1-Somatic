# Source: 2025.08.04_sSNV/script/2026.09.08_overview_v13.R

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(scales)
  library(patchwork)
})

.script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
figure_dir <- dirname(dirname(normalizePath(.script_file)))

# Plotting values and shared sample positions, without sample or donor IDs.
load(file.path(figure_dir, "input", "Figure_1e.RData"))

sample_step <- 0.62
bar_width <- sample_step
point_size <- 0.5
median_line_fraction <- 1 / 4

x_scale <- scale_x_continuous(
  breaks = group_pos$xmid,
  labels = as.character(group_pos$Tissue_Ab),
  limits = c(min(sample_order$x) - bar_width / 2, max(sample_order$x) + bar_width / 2),
  expand = expansion(mult = 0)
)

mut6_cols <- c(
  "T>A" = "#a7aba9",
  "T>C" = "#92b361",
  "T>G" = "#c1b0c7",
  "C>A" = "#518ba7",
  "C>G" = "#1f1d1e",
  "C>T" = "#a56261"
)

p_spectrum <- ggplot(spectrum_df, aes(x = x, y = prop, fill = mut6)) +
  geom_col(width = bar_width, color = NA) +
  x_scale +
  scale_y_continuous(
    labels = percent_format(accuracy = 1),
    expand = c(0, 0)
  ) +
  scale_fill_manual(values = mut6_cols, drop = FALSE, name = NULL) +
  labs(y = "SBS\nproportion") +
  theme_classic(base_size = 11) +
  theme(
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
    axis.line = element_blank(),
    axis.title.x = element_blank(),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    plot.margin = margin(3, 8, 0, 8)
  )

plot_burden_panel <- function(
  dat,
  title,
  y_breaks,
  group_pos_data = group_pos,
  sep_df_data = sep_df,
  x_scale_data = x_scale,
  show_x_axis = FALSE
) {
  median_df <- dat %>%
    mutate(Tissue_Ab = as.character(Tissue_Ab)) %>%
    group_by(Tissue_Ab) %>%
    summarise(
      median_y = median(variants_per_mb, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    left_join(
      group_pos_data %>% mutate(Tissue_Ab = as.character(Tissue_Ab)),
      by = "Tissue_Ab"
    ) %>%
    mutate(
      group_width = pmax(xmax - xmin + bar_width, bar_width),
      median_line_width = pmax(group_width * median_line_fraction, bar_width * 0.65),
      x_start = xmid - median_line_width / 2,
      x_end = xmid + median_line_width / 2
    )

  ggplot(dat, aes(x = x, y = variants_per_mb, color = Tissue_Ab)) +
    geom_vline(
      data = sep_df_data,
      aes(xintercept = xintercept),
      linetype = "dashed",
      color = "black"
    ) +
    geom_point(size = point_size) +
    geom_segment(
      data = median_df,
      aes(
        x = x_start,
        xend = x_end,
        y = median_y,
        yend = median_y
      ),
      inherit.aes = FALSE,
      color = "grey25",
      linewidth = 1
    ) +
    x_scale_data +
    scale_color_manual(values = Tissue_Ab_color, guide = "none") +
    scale_y_continuous(
      trans = scales::pseudo_log_trans(sigma = 0.001),
      breaks = y_breaks
    ) +
    labs(title = title, y = "# Variants per Mb") +
    theme_classic(base_size = 11) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold"),
      axis.title.x = element_blank(),
      axis.text.x = if (show_x_axis) element_text(angle = 90, hjust = 1, vjust = 0.5) else element_blank(),
      axis.ticks.x = if (show_x_axis) element_line() else element_blank(),
      plot.margin = margin(0, 8, 0, 8)
    )
}

p_snv <- plot_burden_panel(
  burden_xy %>% filter(mut_type == "SNV"),
  "SNV",
  c(0.05, 0.15, 0.5, 1.5, 5, 10)
)

p_indel <- plot_burden_panel(
  burden_xy %>% filter(mut_type == "Indel"),
  "Indel",
  c(0, 0.01, 0.03, 0.1, 0.3, 0.6)
)

p_mtdna <- ggplot(mtdna_xy, aes(x = x, y = count, color = Tissue_Ab)) +
  geom_vline(
    data = sep_df,
    aes(xintercept = xintercept),
    linetype = "dashed",
    color = "black"
  ) +
  geom_point(size = point_size) +
  x_scale +
  scale_color_manual(values = Tissue_Ab_color, guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  labs(title = "mtDNA", y = "# Variants") +
  theme_classic(base_size = 11) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.title.x = element_blank(),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    plot.margin = margin(0, 8, 0, 8)
  )

CNA_type_colors <- c(
  "GAIN" = "#E80017",
  "LOSS" = "#0079B8",
  "CN-LOH" = "#DBA900"
)

p_cna_prop <- ggplot(cna_prop_xy, aes(x = x, y = prop, fill = copy_number_state)) +
  geom_col(width = bar_width, color = NA, position = "stack") +
  x_scale +
  scale_y_continuous(
    labels = percent_format(accuracy = 1),
    expand = c(0, 0)
  ) +
  scale_fill_manual(
    values = CNA_type_colors,
    drop = FALSE,
    guide = "none"
  ) +
  labs(y = "CNA\nproportion") +
  theme_classic(base_size = 11) +
  theme(
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
    axis.line = element_blank(),
    axis.title.x = element_blank(),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    plot.margin = margin(3, 8, 0, 8)
  )

p_cna <- ggplot(cna_xy, aes(x = x, y = count, color = Tissue_Ab)) +
  geom_vline(
    data = sep_df,
    aes(xintercept = xintercept),
    linetype = "dashed",
    color = "black"
  ) +
  geom_point(size = point_size) +
  x_scale +
  scale_color_manual(values = Tissue_Ab_color, guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  labs(title = "CNA", y = "# Events") +
  theme_classic(base_size = 11) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.title.x = element_blank(),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    plot.margin = margin(0, 8, 0, 8)
  )

whitePurple <- c(
  "9" = "#f7fcfd",
  "6" = "#e0ecf4",
  "8" = "#bfd3e6",
  "5" = "#9ebcda",
  "2" = "#8c96c6",
  "4" = "#8c6bb1",
  "7" = "#88419d",
  "3" = "#810f7c",
  "1" = "#4d004b"
)

p_age <- ggplot(anno_df, aes(x = x, y = 1, fill = age)) +
  geom_tile(width = bar_width, height = 0.9) +
  x_scale +
  scale_y_continuous(breaks = 1, labels = "Age") +
  scale_fill_gradientn(
    colors = unname(whitePurple),
    na.value = "grey90",
    name = "Age"
  ) +
  theme_classic(base_size = 11) +
  theme(
    axis.title = element_blank(),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.line = element_blank(),
    axis.ticks.y = element_blank(),
    plot.margin = margin(0, 8, 0, 8)
  )

p_sex <- ggplot(anno_df, aes(x = x, y = 1, fill = sex)) +
  geom_tile(width = bar_width, height = 0.9) +
  x_scale +
  scale_y_continuous(breaks = 1, labels = "Sex") +
  scale_fill_manual(
    values = c("Male" = "#8ba9c4", "Female" = "#ea9b8f"),
    na.value = "grey90",
    name = "Sex"
  ) +
  theme_classic(base_size = 11) +
  theme(
    axis.title = element_blank(),
    axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
    axis.line = element_blank(),
    axis.ticks.y = element_blank(),
    plot.margin = margin(0, 8, 3, 8)
  )

final_plot <- p_spectrum / p_snv / p_indel / p_mtdna / p_cna_prop / p_cna / p_age / p_sex +
  plot_layout(
    heights = c(0.6, 1, 1, 1, 0.24, 1, 0.24, 0.24)
  )

# ---- output (added by figure_data packaging) ----
dir.create(figure_dir, showWarnings = FALSE, recursive = TRUE)
p_out <- final_plot
pdf(file.path(figure_dir, "Figure_1e.pdf"), width = 13, height = 5.5)
print(p_out)
dev.off()
cat("[wrote] out/Figure_1e.pdf\n")
