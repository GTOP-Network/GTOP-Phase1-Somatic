#!/usr/bin/env Rscript
# Supplementary Figure 27: mitochondrial protein-coding variant impact
# Final plotting data only; no upstream analysis is run.

#%% ------------------------ 0. Packages, input and output
suppressPackageStartupMessages({
    library(data.table)
    library(ggplot2)
    library(patchwork)
})
setDTthreads(1L)
script_file <- sub('^--file=', '', grep('^--file=', commandArgs(FALSE), value = TRUE)[1L])
project_dir <- dirname(dirname(normalizePath(script_file, mustWork = TRUE)))
figure_data <- readRDS(file.path(project_dir, 'input', 'Supp_Figure_27.rds'))
image_dir <- project_dir
dir.create(image_dir, recursive = TRUE, showWarnings = FALSE)
plot_family <- 'Helvetica'
stopifnot(plot_family %in% names(grDevices::pdfFonts()))
save_panel <- function(plot, letter, width, height) {
    ggsave(file.path(image_dir, paste0('Supp_Figure_27', letter, '.pdf')), plot,
        width = width, height = height, units = 'in', device = grDevices::pdf,
        family = plot_family, useDingbats = FALSE)
}

#%% ------------------------ 1. Final data and original drawing functions
gene_counts <- as.data.table(figure_data$gene_counts)
gene_summary <- as.data.table(figure_data$gene_summary)
tissue_burden <- as.data.table(figure_data$tissue_burden)
tissue_burden_summary <- as.data.table(figure_data$tissue_burden_summary)
tissue_labels <- setNames(tissue_burden_summary$Tissue_label, tissue_burden_summary$Tissue)
protein_levels <- c('Benign', 'Likely benign', 'VUS\u2212', 'VUS', 'VUS+',
    'Likely pathogenic', 'Pathogenic', 'Truncating')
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
  'Likely pathogenic'='#cf928f', 'Pathogenic'='#bd5a45', 'Truncating'='#913628', 'Unknown'='grey80')
protein_palette <- severity_palette[protein_levels]
trna_palette <- severity_palette[trna_levels]
common_palette <- severity_palette[c(protein_levels, 'Unknown')]
common_legend_levels <- c(protein_levels, 'Unknown')
common_legend_levels <- common_legend_levels[common_legend_levels %chin%
  gene_counts[gene_panel %chin% c('Protein-coding genes', 'rRNA genes') & plot_n_variants>0L, prediction_class]]
plot_gene_panel <- function(panel, levels, palette, tag=NULL, legend_columns=4, legend_levels=NULL, title=panel) {
  z <- copy(gene_counts[gene_panel==panel & displayed==TRUE])
  totals <- copy(gene_summary[gene_panel==panel & displayed==TRUE])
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

#%% ------------------------ 2. Protein-coding genes, panel a
protein_plot <- plot_gene_panel('Protein-coding genes', protein_levels,
    severity_palette[protein_levels], title = NULL)
protein_grob <- function() fixed_category_grob(protein_plot,
    gene_summary[gene_panel == 'Protein-coding genes' & displayed == TRUE, .N],
    spacing_mm = 14, panel_height_mm = 65)
save_pdf(protein_grob, 'Supp_Figure_27a', 9, 4.5, bar_width_mm = 8.5)

#%% ------------------------ 3. Tissue percentages and donor-variant counts, panel b
variant_class_levels <- 'Protein-coding genes'
# GTOP Figure2 protein-coding fill and Figure1 count-point colour.
variant_class_palette <- c('Protein-coding genes'='#a7b2c5')
count_point_colour <- '#bd5a45'
displayed_tissues <- tissue_burden_summary[displayed_in_F==TRUE, Tissue]
tissue_burden_plot_data <- copy(tissue_burden[displayed_in_F==TRUE])
tissue_burden_plot_data[, `:=`(Tissue=factor(Tissue, levels=displayed_tissues),
  variant_class=factor(variant_class, levels=variant_class_levels),
  plot_percent=fifelse(is.na(percent), 0, percent))]
burden_count_points <- copy(tissue_burden_summary[displayed_in_F==TRUE])
burden_count_points[, Tissue:=factor(Tissue, levels=displayed_tissues)]
count_axis_breaks <- pretty(c(0, max(burden_count_points$n_total_donor_variants)), n=4)
percent_reference_max <- max(5, 5*ceiling(max(burden_count_points$percent_deleterious)/5))
count_axis_factor <- max(count_axis_breaks)/percent_reference_max
burden_plot <- ggplot(tissue_burden_plot_data, aes(x=Tissue, y=plot_percent, fill=variant_class)) +
  geom_col(colour=NA, width=.75, position=position_stack(reverse=TRUE)) +
  geom_point(data=burden_count_points,
    aes(x=Tissue, y=n_total_donor_variants/count_axis_factor, colour='# mtDNA variants'),
    inherit.aes=FALSE, size=2.1) +
  scale_x_discrete(labels=tissue_labels, drop=FALSE, expand=expansion(add=.6)) +
  scale_fill_manual(values=variant_class_palette, breaks=variant_class_levels, drop=FALSE) +
  scale_colour_manual(values=setNames(count_point_colour, '# mtDNA variants'), name=NULL) +
  scale_y_continuous(expand=expansion(mult=c(0, .15)),
    sec.axis=sec_axis(~ . * count_axis_factor, name='# mtDNA variants', breaks=count_axis_breaks)) +
  labs(x=NULL, y='Potentially pathogenic variants (%)', tag='F') + theme_base +
  theme(axis.text.x=element_text(angle=45, hjust=1, vjust=1), legend.position='top',
    plot.tag=element_text(face='bold', size=13), legend.text=element_text(size=10),
    axis.title.y.right=element_text(colour=count_point_colour), axis.text.y.right=element_text(colour=count_point_colour))

burden_plot <- burden_plot + labs(tag = NULL) +
    theme(legend.position = 'none')
burden_grob <- function() fixed_category_grob(burden_plot, length(displayed_tissues),
    spacing_mm = 12, panel_height_mm = 65)
save_pdf(burden_grob, 'Supp_Figure_27b', 9, 5, bar_width_mm = 8.5)
