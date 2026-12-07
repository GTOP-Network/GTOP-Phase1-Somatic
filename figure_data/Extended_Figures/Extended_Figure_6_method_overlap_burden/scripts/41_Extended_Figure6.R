#!/usr/bin/env Rscript
# Extended Data Figure 6: method overlap and donor burden phenotypes
# One final plotting input; historical analyses are not executed.

#%% ------------------------ 0. Packages, input and output
suppressPackageStartupMessages({
    library(data.table)
    library(ggplot2)
    library(patchwork)
    library(scales)
    library(cowplot)
})
setDTthreads(1L)
script_file <- sub('^--file=', '', grep('^--file=', commandArgs(FALSE), value = TRUE)[1L])
# figure_data packaging: resolve script path, then use the figure directory as output root.
project_dir <- dirname(dirname(normalizePath(script_file, mustWork = TRUE)))
figure_data <- readRDS(file.path(project_dir, 'input', 'Extended_Figure6.rds'))
figure_dir <- project_dir
image_dir <- figure_dir
dir.create(image_dir, recursive = TRUE, showWarnings = FALSE)
plot_family <- 'Helvetica'
stopifnot(plot_family %in% names(grDevices::pdfFonts()))
save_panel <- function(plot, letter, width, height) {
    ggsave(file.path(image_dir, paste0('Extended_Figure6', letter, '.pdf')), plot,
        width = width, height = height, units = 'in', device = grDevices::pdf,
        family = plot_family, useDingbats = FALSE, limitsize = FALSE)
}

#%% ------------------------ 1. Current method intersections (user-selected version)
for (name in names(figure_data$method)) {
    value <- figure_data$method[[name]]
    if (is.data.frame(value)) value <- as.data.table(value)
    assign(name, value)
}
base_family <- plot_family
upset_bar_baseline <- 0.8
p_upset_top <- ggplot(intersections, aes(x = intersection)) +
  geom_rect(aes(xmin = intersection - 0.3, xmax = intersection + 0.3,
                ymin = upset_bar_baseline, ymax = N),
            fill = "grey30") +
  scale_x_continuous(
    breaks = intersections$intersection,
    limits = c(0.5, max(intersections$intersection) + 0.5),
    expand = expansion(mult = 0)
  ) +
  scale_y_log10(
    limits = c(upset_bar_baseline, max(100, intersections$N)),
    breaks = c(1, 10, 100), labels = c("1", "10", "100"),
    expand = expansion(mult = c(0, 0))
  ) +
  labs(y = "# Deleterious somatic variants", x = NULL, tag = NULL) +
  theme_classic(base_size = 12, base_family = base_family) +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
        plot.margin = margin(6, 6, 0, 120))
p_upset_matrix <- ggplot(intersection_long, aes(x = intersection, y = y)) +
  # Draw inactive dots first so that they remain below connecting lines.
  geom_point(colour = "#D9D9D9", size = 1) +
  geom_segment(data = segments, aes(x = intersection, xend = intersection,
                                    y = ymin, yend = ymax), inherit.aes = FALSE,
               linewidth = 0.55, colour = "black") +
  geom_point(data = intersection_long[hit == TRUE], colour = "black", size = 1) +
  scale_x_continuous(
    breaks = intersections$intersection,
    labels = NULL,
    limits = c(0.5, max(intersections$intersection) + 0.5),
    expand = expansion(mult = 0)
  ) +
  scale_y_continuous(breaks = seq_along(upset_method_names), labels = rev(upset_method_names)) +
  labs(x = NULL, y = NULL) +
  theme_classic(base_size = 12, base_family = base_family) +
  theme(axis.line.x = element_blank(), axis.ticks.x = element_blank(),
        axis.line.y = element_blank(), axis.ticks.y = element_blank(),
        plot.margin = margin(0, 6, 6, 120))
p_upset <- p_upset_top / p_upset_matrix + plot_layout(heights = c(2.8, 1.3))
upset_plot_width <- max(7, nrow(intersections) * 0.17 + 2)

save_panel(p_upset, 'a', upset_plot_width, 8)

#%% ------------------------ 2. Donut from the same current deleterious universe
pie <- as.data.table(figure_data$method$pie_data)
p_pie <- ggplot(pie, aes(ymax = ymax, ymin = ymin, xmax = 4, xmin = 2, fill = group)) +
    geom_rect(colour = 'white', linewidth = .7) + coord_polar(theta = 'y') + xlim(c(0, 4)) +
    scale_fill_manual(values = c('Found by >=1 of 7 other methods' = '#BD653A',
        'Not found by 7 other methods' = '#82ABC2'), guide = 'none') +
    theme_void(base_size = 12, base_family = plot_family)
not_validated <- 100 * pie[group == 'Not found by 7 other methods', percent]
validated <- 100 * pie[group == 'Found by >=1 of 7 other methods', percent]
p_donut <- cowplot::ggdraw(p_pie) +
    cowplot::draw_label(sprintf('Unsupported\n(%.1f%%)', not_validated), x = .5, y = .96,
        vjust = 1, size = 12, fontfamily = plot_family) +
    cowplot::draw_label(sprintf('Supported by other methods\n(%.1f%%)', validated), x = .5, y = .04,
        vjust = 0, size = 12, fontfamily = plot_family)
save_panel(p_donut, 'b', 6, 6)

#%% ------------------------ 3. Saved donor-tissue stacks and phenotype tracks
for (name in names(figure_data$phenotype)) {
    value <- figure_data$phenotype[[name]]
    if (is.data.frame(value)) value <- as.data.table(value)
    assign(name, value)
}
format_tissue_name <- function(x) {
    heart <- c(Heart_Left_Ventricle = 'Heart - ventricle (left)',
        Heart_Right_Ventricle = 'Heart - ventricle (right)',
        Heart_Left_Atrium = 'Heart - atrium (left)', Heart_Right_Atrium = 'Heart - atrium (right)',
        Heart_Mitral_Valve = 'Heart - mitral valve', Heart_Tricuspid_Valve = 'Heart - tricuspid valve')
    result <- gsub('_', ' ', as.character(x), fixed = TRUE)
    result <- paste0(toupper(substr(result, 1, 1)), tolower(substring(result, 2)))
    hit <- x %in% names(heart)
    result[hit] <- unname(heart[x[hit]])
    result
}
donor_labels <- paste("Column", seq_along(plot_order))
x_scale <- scale_x_discrete(limits = plot_order, expand = expansion(add = 0.3))
base_theme <- theme_classic(base_size = 11) + theme(
  plot.margin = margin(2, 6, 2, 6),
  axis.ticks.x = element_blank(),
  panel.grid = element_blank()
)

burden_plot <- ggplot(donor_tissue, aes(plot_column, count, fill = tissue)) +
  geom_col(width = 0.85) +
  scale_fill_manual(values = tissue_palette, breaks = tissue_levels, name = "Tissue") +
  x_scale +
  scale_y_continuous("Deleterious variant count", expand = expansion(mult = c(0, 0.05))) +
  base_theme +
  theme(axis.text.x = element_blank(), axis.title.x = element_blank())

tile_theme <- base_theme + theme(
  axis.text.y = element_text(size = 10, colour = "black"),
  axis.ticks.y = element_blank(),
  axis.line = element_blank(), axis.text.x = element_blank(),
  axis.title.x = element_blank(), axis.title.y = element_blank(),
  plot.margin = margin(0, 6, 0, 6)
)
make_tile_plot <- function(column, label, fill_scale, show_donors = FALSE) {
  plot <- ggplot(phenotype, aes(x = plot_column, y = label, fill = .data[[column]])) +
    geom_tile(width = 0.95, height = 0.85, show.legend = TRUE) +
    scale_y_discrete(limits = label, expand = expansion(add = 0.5)) +
    fill_scale +
    tile_theme
  if (show_donors) {
    plot <- plot + scale_x_discrete(
      limits = plot_order, labels = donor_labels,
      expand = expansion(add = 0.3)
    ) + theme(
      axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 6),
      axis.title.x = element_text(size = 10),
      plot.margin = margin(0, 6, 4, 6)
    ) + labs(x = "Donor")
  } else {
    plot <- plot + x_scale
  }
  plot
}

# Age and sex colours follow the supplied legend; unavailable values are grey.
age_plot <- make_tile_plot("age", "Age", scale_fill_gradientn(
  colours = c("#F6FBFF", "#CBD9E9", "#93AAC9", "#75629F", "#3C104F"),
  values = rescale(c(20, 30, 40, 55, 70), from = c(20, 70)),
  limits = c(20, 70), oob = squish, na.value = "#BDBDBD",
  breaks = seq(20, 70, 10), name = "Age"
))
sex_plot <- make_tile_plot("sex", "Sex", scale_fill_manual(
  values = c(Female = "#D89A8D", Male = "#91A6C2", Missing = "#BDBDBD"),
  breaks = c("Female", "Male"), name = "Sex"
))
smoking_plot <- make_tile_plot("smoking", "Smoking", scale_fill_manual(
  values = c(No = "#C8DBD2", Yes = "#4B8D79", Missing = "#BDBDBD"),
  breaks = c("No", "Yes"), name = "Smoking"
))
drinking_plot <- make_tile_plot("drinking", "Drinking", scale_fill_manual(
  values = c(No = "#E8D7BA", Yes = "#C48A55", Missing = "#BDBDBD"),
  breaks = c("No", "Yes"), name = "Drinking"
), show_donors = FALSE)

combined_plot <- (burden_plot / age_plot / sex_plot / smoking_plot / drinking_plot) +
  plot_layout(heights = c(6, 0.45, 0.45, 0.45, 0.45), guides = "collect") &
  theme(legend.position = "bottom", legend.box = "vertical")


burden_plot <- burden_plot + scale_fill_manual(values = tissue_palette,
    breaks = tissue_levels, labels = format_tissue_name(tissue_levels), name = 'Tissue') +
    labs(y = '# Deleterious somatic variants') + guides(fill = guide_legend(ncol = 7))
drinking_plot <- drinking_plot + labs(x = '68 donors') +
    theme(axis.title.x = element_text(size = 11))
combined_plot <- (burden_plot / age_plot / sex_plot / smoking_plot / drinking_plot) +
    plot_layout(heights = c(6, .45, .45, .45, .45), guides = 'collect') &
    theme(legend.position = 'bottom', legend.box = 'vertical', text = element_text(family = plot_family))
save_panel(combined_plot, 'd', 18, 11)

#%% ------------------------ 4. Mitochondrial variant function by gene, panel c
#%% ------------------------ 1. Final data and original drawing functions
# All tissues; unique plotting counts from prepare/41.1_set_unique_variant_counts.R.
stopifnot(identical(figure_data$mito$tissue_scope$mode, 'all_sampled_tissues'))
gene_counts <- as.data.table(figure_data$mito$gene_counts)
gene_summary <- as.data.table(figure_data$mito$gene_summary)
# Count the same CHROM/POS/REF/ALT allele once across donors and tissues.
stopifnot(all(gene_counts$counting_unit == 'unique_genomic_variant'),
    all(gene_summary$counting_unit == 'unique_genomic_variant'),
    all(gene_counts$plot_n_variants == gene_counts$n_unique_alleles),
    all(gene_summary$plot_n_variants == gene_summary$n_unique_alleles))
tissue_burden <- as.data.table(figure_data$mito$tissue_burden)
tissue_burden_summary <- as.data.table(figure_data$mito$tissue_burden_summary)
tissue_labels <- setNames(tissue_burden_summary$Tissue_label, tissue_burden_summary$Tissue)
protein_levels <- c('Benign', 'Likely benign', 'VUS\u2212', 'VUS', 'VUS+',
    'Likely pathogenic', 'Pathogenic', 'LoF')
trna_levels <- c('Possibly benign & likely benign', 'Possibly pathogenic', 'Likely pathogenic', 'Unknown')
theme_base <- theme_classic(base_size = 11, base_family = plot_family) + theme(legend.title = element_blank())
equal_bar_width <- function(grob, width_mm, orientation='vertical') {
  if (inherits(grob, 'rect') && grepl('^geom_rect', grob$name) && !isTRUE(grob$physical_bar_fixed)) {
    if (orientation=='horizontal') {
      grob$y <- grob$y-grob$height/2
      grob$height <- grid::unit(width_mm, 'mm')
      grob$just <- c('left', 'center')
    } else {
      grob$x <- grob$x + grob$width/2
      grob$width <- grid::unit(width_mm, 'mm')
      grob$just <- c('center', 'top')
    }
    grob$physical_bar_fixed <- TRUE
  }
  if (length(grob$grobs)) grob$grobs <- lapply(grob$grobs, equal_bar_width,
    width_mm=width_mm, orientation=orientation)
  if (length(grob$children)) {
    for (i in seq_along(grob$children))
      grob$children[[i]] <- equal_bar_width(grob$children[[i]], width_mm, orientation)
  }
  grob
}
fixed_category_grob <- function(plot, category_counts, spacing_mm=14, panel_height_mm=NULL) {
  grob <- if (inherits(plot, 'patchwork')) patchworkGrob(plot) else ggplotGrob(plot)
  panels <- which(grepl('^panel(-[0-9]+)?$', grob$layout$name))
  panels <- panels[order(grob$layout$l[panels])]
  stopifnot(length(panels)==length(category_counts),
    all(grob$layout$l[panels]==grob$layout$r[panels]))
  # Categories are centred at 1..n with an explicit 0.6-unit expansion at each
  # end. A panel therefore spans n+0.2 category units. Fixed physical panel
  # widths make adjacent category centres 14 mm apart in every panel.
  for (i in seq_along(panels)) {
    grob$widths[grob$layout$l[panels[i]]] <- grid::unit((category_counts[i]+.2)*spacing_mm, 'mm')
  }
  if (!is.null(panel_height_mm)) {
    stopifnot(all(grob$layout$t[panels]==grob$layout$b[panels]))
    grob$heights[unique(grob$layout$t[panels])] <- grid::unit(panel_height_mm, 'mm')
  }
  grob
}
save_pdf <- function(plot, name, width, height, bar_width_mm=NULL) {
  output_pdf <- file.path(image_dir, paste0(name, '.pdf'))
  if (is.null(bar_width_mm)) {
    ggsave(output_pdf, plot=plot, device=grDevices::pdf, width=width, height=height, units='in',
      family=plot_family, useDingbats=FALSE)
    return(invisible(NULL))
  }
  # Build grobs on the final device to preserve physical spacing and font metrics.
  grDevices::pdf(output_pdf, width=width, height=height, family=plot_family, useDingbats=FALSE)
  on.exit(grDevices::dev.off(), add=TRUE)
  grid::grid.newpage()
  if (is.function(plot)) plot <- plot()
  grob <- if (inherits(plot, 'gtable')) plot else if (inherits(plot, 'patchwork')) patchworkGrob(plot) else ggplotGrob(plot)
  grid::grid.draw(equal_bar_width(grob, bar_width_mm))
}
severity_palette <- c('Benign'='#69AE6A', 'Likely benign'='#aac79c',
  'Possibly benign & likely benign'='#aac79c', 'VUS\u2212'='#bdc9e1',
  'VUS'='#9aaac2', 'VUS+'='#7d8bad', 'Possibly pathogenic'='#ebd1bf',
  'Likely pathogenic'='#cf928f', 'Pathogenic'='#bd5a45', 'LoF'='#913628', 'Unknown'='grey80')
protein_palette <- severity_palette[protein_levels]
trna_palette <- severity_palette[trna_levels]
common_palette <- severity_palette[c(protein_levels, 'Unknown')]
common_legend_levels <- c(protein_levels, 'Unknown')
common_legend_levels <- common_legend_levels[common_legend_levels %chin%
  gene_counts[gene_panel %chin% c('Protein-coding genes', 'rRNA genes') & plot_n_variants>0L, prediction_class]]
plot_gene_panel <- function(panel, levels, palette, tag=NULL, legend_columns=4, legend_levels=NULL, title=panel) {
  z <- copy(gene_counts[gene_panel==panel & displayed==TRUE])
  totals <- copy(gene_summary[gene_panel==panel & displayed==TRUE])
  missing_classes <- setdiff(z[plot_n_variants > 0L, unique(prediction_class)], levels)
  if (length(missing_classes)) stop('Unmapped functional classes: ',
      paste(missing_classes, collapse = ', '))
  levels <- levels[levels %chin% z[plot_n_variants>0L, prediction_class]]
  if (is.null(legend_levels)) legend_levels <- levels
  z <- z[prediction_class %chin% levels]
  gene_order <- totals[order(plot_order), gene]
  z[, `:=`(gene=factor(gene, levels=gene_order), prediction_class=factor(prediction_class, levels=levels))]
  totals[, gene:=factor(gene, levels=gene_order)]
  ggplot(z, aes(x=gene, y=plot_n_variants, fill=prediction_class)) +
    geom_col(colour=NA, width=.75, position=position_stack(reverse=TRUE), show.legend=TRUE) +
    scale_x_discrete(drop=FALSE, expand=expansion(add=.6)) +
    scale_fill_manual(values=palette, limits=legend_levels, breaks=legend_levels, drop=FALSE,
      labels=function(x) gsub('Possibly benign & likely benign', 'Possibly benign &\nlikely benign',
        gsub('\u2212', '-', x, fixed=TRUE), fixed=TRUE)) +
    scale_y_continuous(breaks=function(x) pretty(x, n=4)[pretty(x, n=4)%%1==0],
      expand=expansion(mult=c(0, .12))) +
    labs(x=NULL, y='# mtDNA variants', title=title, tag=tag) + theme_base +
    theme(axis.text.x=element_text(angle=45, hjust=1, vjust=1, face='italic'),
      legend.position='top', legend.text=element_text(size=9.5),
      legend.key.size=grid::unit(.34, 'cm'), plot.title=element_text(size=11),
      plot.tag=element_text(face='bold', size=13)) +
    guides(fill=guide_legend(ncol=legend_columns, byrow=TRUE))
}

#%% ------------------------ 2. Unique protein-coding variants, panel c
protein_data <- copy(gene_counts[gene_panel == 'Protein-coding genes' & plot_n_variants > 0L])
protein_totals <- copy(gene_summary[gene_panel == 'Protein-coding genes' & displayed == TRUE])
gene_order <- protein_totals[order(-plot_n_variants, gene_start), gene]
classes <- protein_levels[protein_levels %chin% protein_data$prediction_class]
protein_data[, `:=`(gene = factor(gene, levels = rev(gene_order)),
    prediction_class = factor(prediction_class, levels = classes))]
protein_plot <- ggplot(protein_data,
    aes(x = plot_n_variants, y = gene, fill = prediction_class)) +
    geom_col(width = .75, colour = NA, orientation = 'y',
        position = position_stack(reverse = TRUE)) +
    scale_fill_manual(values = severity_palette[classes], breaks = classes, drop = FALSE) +
    scale_y_discrete(expand = expansion(add = .5)) +
    scale_x_continuous(breaks = function(x) pretty(x, n = 5),
        expand = expansion(mult = c(0, .04))) +
    labs(x = '# mtDNA variants', y = NULL, fill = NULL) + theme_base +
    theme(axis.text.y = element_text(face = 'italic', colour = 'black'),
        axis.text.x = element_text(colour = 'black'),
        legend.position = c(.82, .29), legend.justification = c(.5, .5),
        legend.text = element_text(size = 9.5),
        legend.key.size = grid::unit(.34, 'cm')) +
    guides(fill = guide_legend(ncol = 1))
save_pdf(protein_plot, 'Extended_Figure6c', 5.2, 4.7)

# Final output permissions
Sys.chmod(list.files(image_dir, pattern = "[.]pdf$", full.names = TRUE), "0755")
