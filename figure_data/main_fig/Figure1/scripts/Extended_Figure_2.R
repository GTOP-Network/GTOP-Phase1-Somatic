# Source: 2025.08.04_sSNV/script/2026.09.08_overview_new_tissues_v1.R

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(scales)
  library(patchwork)
})

.script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
figure_dir <- dirname(dirname(normalizePath(.script_file)))
# Plotting values and shared sample positions, without sample or donor IDs.
load(file.path(figure_dir, "input", "Extended_Figure_2.RData"))

# Panel a: Mutation burden, spectrum, and sample annotations.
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

plot_count_panel <- function(
  dat,
  title,
  y_label = "# Variants per Mb",
  y_breaks = waiver(),
  use_log_scale = FALSE,
  show_x_axis = FALSE
) {
  p <- ggplot(dat, aes(x = x, y = variants_per_mb, fill = Tissue_Ab)) +
    geom_vline(
      data = sep_df,
      aes(xintercept = xintercept),
      linetype = "dashed",
      color = "black"
    ) +
    geom_col(width = bar_width, color = NA) +
    x_scale +
    scale_fill_manual(values = Tissue_Ab_color, guide = "none")

  if (use_log_scale) {
    p <- p + scale_y_continuous(
      trans = scales::pseudo_log_trans(sigma = 0.001),
      breaks = y_breaks,
      expand = expansion(mult = c(0, 0.05))
    )
  } else {
    p <- p + scale_y_continuous(
      breaks = y_breaks,
      expand = expansion(mult = c(0, 0.05))
    )
  }

  p <- p +
    labs(title = title, y = y_label) +
    theme_classic(base_size = 11) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold"),
      axis.title.x = element_blank(),
      axis.text.x = if (show_x_axis) element_text(angle = 90, hjust = 1, vjust = 0.5) else element_blank(),
      axis.ticks.x = if (show_x_axis) element_line() else element_blank(),
      plot.margin = margin(4, 8, 2, 8)
    )

  return(p)
}

p_snv <- plot_count_panel(
  count_xy %>% filter(mut_type == "SNV"),
  "SNV",
  y_breaks = c(0, 0.01, 0.03, 0.1, 0.3, 1, 3, 10),
  use_log_scale = TRUE
)

p_indel <- plot_count_panel(
  count_xy %>% filter(mut_type == "Indel"),
  "Indel",
  y_breaks = c(0, 0.003, 0.01, 0.03, 0.1, 0.3),
  use_log_scale = TRUE
)

plot_event_count_panel <- function(dat, title, y_label) {
  ggplot(dat, aes(x = x, y = count, fill = Tissue_Ab)) +
    geom_vline(
      data = sep_df,
      aes(xintercept = xintercept),
      linetype = "dashed",
      color = "black"
    ) +
    geom_col(width = bar_width, color = NA) +
    x_scale +
    scale_fill_manual(values = Tissue_Ab_color, guide = "none") +
    scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
    labs(title = title, y = y_label) +
    theme_classic(base_size = 11) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold"),
      axis.title.x = element_blank(),
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank(),
      plot.margin = margin(4, 8, 2, 8)
    )
}

p_mtdna <- plot_event_count_panel(mtDNA_xy, "mtDNA", "# Variants")

p_cna <- plot_event_count_panel(CNA_xy, "CNA", "# Events")

CNA_type_colors <- c("GAIN" = "#E80017", "LOSS" = "#0079B8", "CN-LOH" = "#DBA900")

p_cna_prop <- ggplot(CNA_prop_xy, aes(x = x, y = prop, fill = copy_number_state)) +
  geom_vline(
    data = sep_df,
    aes(xintercept = xintercept),
    linetype = "dashed",
    color = "black"
  ) +
  geom_col(width = bar_width, color = NA) +
  x_scale +
  scale_fill_manual(values = CNA_type_colors, name = "CNA type", drop = FALSE) +
  scale_y_continuous(
    breaks = c(0, 1),
    labels = percent_format(accuracy = 1),
    limits = c(0, 1),
    expand = expansion(mult = 0)
  ) +
  labs(y = "CNA\nproportion") +
  theme_classic(base_size = 11) +
  theme(
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
    axis.line = element_blank(),
    axis.title.x = element_blank(),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    plot.margin = margin(4, 8, 2, 8)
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

p_a <- p_spectrum / p_snv / p_indel / p_mtdna / p_cna_prop / p_cna / p_age / p_sex +
  plot_layout(
    heights = c(0.8, 1.3, 1.3, 1.3, 0.65, 1.3, 0.25, 0.3),
    guides = "collect"
  ) &
  theme(legend.position = "right")

# Panel b: Variant and CNA shares in new tissues.
pie_colors <- c("New tissues" = "#E59276", "Other tissues" = "#76ADB8")

plot_variant_pie <- function(dat, title) {
  ggplot(dat, aes(x = "", y = count, fill = category)) +
    geom_bar(stat = "identity", width = 1, color = "white", linewidth = 1) +
    coord_polar("y", start = 0) +
    scale_fill_manual(values = pie_colors, name = NULL) +
    geom_text(aes(label = label), position = position_stack(vjust = 0.5), size = 3.5) +
    labs(title = title) +
    theme_void(base_size = 11) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold"),
      legend.position = "none"
    )
}

p_pie_snv <- plot_variant_pie(pie_data_snv_indel %>% filter(mut_type == "SNV"), "SNV")

p_pie_indel <- plot_variant_pie(pie_data_snv_indel %>% filter(mut_type == "Indel"), "Indel")

p_pie_mtdna <- plot_variant_pie(mtDNA_comparison, "mtDNA")

p_pie_cna <- plot_variant_pie(CNA_comparison, "CNA events")

p_b <- p_pie_snv | p_pie_indel | p_pie_mtdna | p_pie_cna

# ---- output (added by figure_data packaging) ----
dir.create(figure_dir, showWarnings = FALSE, recursive = TRUE)
p_out <- p_b
pdf(file.path(figure_dir, "Extended_Figure_2.pdf"), width = 16, height = 11)
print(p_out)
dev.off()
cat("[wrote] out/Extended_Figure_2.pdf\n")
