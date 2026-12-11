# Self-contained plotting entry point; input data are bundled beside code.
args0<-commandArgs(trailingOnly=FALSE)
code_file<-normalizePath(sub('^--file=','',grep('^--file=',args0,value=TRUE)[1]))
PACKAGE<-dirname(dirname(normalizePath(code_file)));KEY<-'S15d'
input_dir<-file.path(PACKAGE,'input',KEY);out_dir<-PACKAGE;result_dir<-file.path(PACKAGE,'input',KEY)
dir.create(out_dir,recursive=TRUE,showWarnings=FALSE);dir.create(result_dir,recursive=TRUE,showWarnings=FALSE)
source(file.path(PACKAGE,'input/shared/common.R'))
figure_paths<-function(...)list(input=input_dir,output=out_dir,results=result_dir)
.paths<-figure_paths()
suppressPackageStartupMessages({library(data.table);library(ggplot2)})
root <- input_dir
selected <- fread(file.path(root,'tissue_clock_en_features_updated.csv'))
contrib <- fread(file.path(root,'tissue_feature_contributions_foldaggregated.csv'))
selected[, feature := region_feature_name(feature)]
contrib[, feature := region_feature_name(feature)]
perf <- fread(file.path(root,'donor_level_model_summary.csv'))
stopifnot(nrow(selected)==nrow(contrib),!anyDuplicated(contrib[,.(tissue,feature)]))
check <- merge(selected,contrib,by.x=c('clock','feature'),by.y=c('tissue','feature'))
stopifnot(nrow(check)==nrow(selected))
families <- c('Mutational spectrum','VAF summaries','Genomic context','Mutation counts','Mitochondrial')

stopifnot(all(contrib$feature_family %in% families))
count <- contrib[,.(value=as.numeric(.N)),by=.(tissue,feature_family)]
count[,value:=value/sum(value),by=tissue]
stopifnot(all(abs(count[,sum(value),by=tissue]$V1-1)<1e-8))
count[,metric:='Selected feature count']
weight <- contrib[,.(value=sum(contribution_score)),by=.(tissue,feature_family)]
stopifnot(all(abs(weight[,sum(value),by=tissue]$V1-1)<1e-8))
weight[,metric:='Model contribution']
plot_data <- rbind(count,weight)
plot_data[,tissue:=factor(tissue,levels=perf[order(-pearson_r),tissue])]
plot_data[,feature_family:=factor(feature_family,levels=families)]
plot_data[,metric:=factor(metric,levels=c('Selected feature count','Model contribution'))]
fwrite(plot_data,file.path(result_dir, 'family_feature_count_and_model_contribution_by_tissue.csv'))
cols <- c('Mutational spectrum'='#EE6C4D','VAF summaries'='#EA92AD',
          'Genomic context'='#FAC748','Mutation counts'='#212F6B',Mitochondrial='#2A9D8F')

suppressPackageStartupMessages(library(patchwork))
plot_dt <- contrib[, .(n_features=.N), by=.(tissue,feature_family)]
coef_plot_dt <- contrib[, .(percent=100*sum(contribution_score)), by=.(tissue,feature_family)]
fwrite(merge(plot_dt, coef_plot_dt, by=c('tissue','feature_family'), all=TRUE),
       file.path(result_dir, 'family_feature_count_and_model_contribution_by_tissue.csv'))
family_grid <- fread(file.path(input_dir,'family_selection_complete_grid.csv'))
stopifnot(nrow(family_grid)==length(unique(perf$tissue))*length(families))
plot_dt <- family_grid[,.(tissue,feature_family,n_features=n_selected)]
coef_plot_dt <- family_grid[,.(tissue,feature_family,percent=100*coefficient_fraction)]
fwrite(family_grid,file.path(result_dir,'family_feature_count_and_model_contribution_by_tissue.csv'))
tissue_levels <- perf[order(-pearson_r),tissue]
family_levels <- families
family_colors <- cols
family_labels <- setNames(families, families)
family_labels['Mutation counts'] <- 'Mutation counts'
x_lab_map <- setNames(gsub('_',' ',tissue_levels),tissue_levels)
draw_key_quarter_circle <- function(data, params, size) {
  theta <- seq(0, pi/2, length.out=40)
  grid::polygonGrob(
    x=grid::unit(c(.15, .15+.7*cos(theta), .15), 'npc'),
    y=grid::unit(c(.15, .15+.7*sin(theta), .15), 'npc'),
    gp=grid::gpar(fill=scales::alpha(data$fill, if(is.null(data$alpha) || is.na(data$alpha)) 1 else data$alpha),
                  col=NA))
}


bar_theme <- theme_classic(base_size=11)+theme(
 panel.grid=element_blank(),plot.background=element_rect(fill='white',colour=NA),
 panel.background=element_rect(fill='white',colour=NA),
 axis.text=element_text(colour='black',face='plain'),
 axis.title=element_text(colour='black',face='plain'),
 plot.title=element_text(face='plain'))
model_dir <- out_dir
  combined_levels <- family_levels[family_levels %in% union(
    as.character(unique(plot_dt$feature_family)),
    as.character(unique(coef_plot_dt$feature_family))
  )]
  combined_count_dt <- copy(plot_dt)
  combined_coef_dt <- copy(coef_plot_dt)
  combined_count_dt[, feature_family := factor(
    as.character(feature_family), levels = combined_levels)]
  combined_coef_dt[, feature_family := factor(
    as.character(feature_family), levels = combined_levels)]
  tissue_y_levels <- rev(tissue_levels)
  combined_count_dt[, tissue := factor(as.character(tissue),
                                       levels = tissue_y_levels)]
  combined_coef_dt[, tissue := factor(as.character(tissue),
                                      levels = tissue_y_levels)]

  combined_fill <- scale_fill_manual(
    values = family_colors[combined_levels],
    breaks = combined_levels,
    labels = family_labels[combined_levels],
    drop = FALSE
  )

  p_count_combined <- ggplot(
    combined_count_dt,
    aes(x = n_features, y = tissue, fill = feature_family)
  ) +
    geom_col(width = 0.70, color = "white", linewidth = 0.18, key_glyph = draw_key_quarter_circle) +
    combined_fill +
    scale_y_discrete(limits = tissue_y_levels,
                     expand = expansion(add = 0.6)) +
    scale_x_reverse(expand = expansion(mult = c(0, 0.03))) +
    labs(
      title = NULL,
      x = "#Feature",
      y = NULL,
      fill = "Feature family"
    ) +
    bar_theme +
    theme(
      plot.title = element_text(face = "plain", size = 10.5, hjust = 1),
      axis.text.x = element_text(face = "plain", color = "black", size = 10,
                                 angle = 0, hjust = 0.5, vjust = 0.5),
      axis.text.y = element_blank(),
      axis.ticks.x = element_line(color = "black"),
      axis.line.x = element_line(color = "black"),
      axis.ticks.y = element_blank(),
      axis.line.y = element_blank()
    ) +
    guides(fill = guide_legend(ncol = 1))

  p_contribution_combined <- ggplot(
    combined_coef_dt,
    aes(x = percent, y = tissue, fill = feature_family)
  ) +
    geom_col(width = 0.70, color = "white", linewidth = 0.18, key_glyph = draw_key_quarter_circle) +
    combined_fill +
    scale_y_discrete(limits = tissue_y_levels,
                     expand = expansion(add = 0.6)) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.03))) +
    labs(
      title = NULL,
      x = "Contribution (%)",
      y = NULL,
      fill = "Feature family"
    ) +
    bar_theme +
    theme(
      plot.title = element_text(face = "plain", size = 10.5, hjust = 0),
      axis.text.x = element_text(face = "plain", color = "black", size = 10,
                                 angle = 0, hjust = 0.5, vjust = 0.5),
      axis.text.y = element_blank(),
      axis.ticks.x = element_line(color = "black"),
      axis.line.x = element_line(color = "black"),
      axis.ticks.y = element_blank(),
      axis.line.y = element_blank()
    ) +
    guides(fill = guide_legend(ncol = 1))

  shared_axis_dt <- data.table(
    tissue = factor(tissue_y_levels, levels = tissue_y_levels),
    tissue_label = unname(x_lab_map[tissue_y_levels])
  )
  p_shared_tissue_axis <- ggplot(
    shared_axis_dt,
    aes(x = 0, y = tissue, label = tissue_label)
  ) +
    geom_text(color = "black", size = 11.5 / 2.845276) +
    scale_y_discrete(limits = tissue_y_levels,
                     expand = expansion(add = 0.6)) +
    scale_x_continuous(limits = c(-1, 1), breaks = NULL,
                       expand = expansion(mult = 0)) +
    labs(x = NULL, y = NULL) +
    theme_void() +
    theme(
      plot.title = element_text(face = "plain", size = 10.5, hjust = 0.5),
      plot.margin = margin(5.5, 0, 5.5, 0)
    )

  p_combined <- patchwork::wrap_plots(
    p_count_combined, p_shared_tissue_axis, p_contribution_combined,
    ncol = 3, widths = c(1, 0.42, 1), guides = "collect"
  ) & theme(
    legend.position = "right",
    legend.title = element_text(face = "plain", color = "black", size = 11.5),
    legend.text = element_text(face = "plain", color = "black", size = 10.5),
    legend.key.height = grid::unit(0.60, "cm")
  )
  combined_pdf <- file.path(
    model_dir,
    "S15c.pdf"
  )
  grDevices::pdf(combined_pdf, width = 8, height = 3.5, bg = "white")
  print(p_combined)
  dev.off()

