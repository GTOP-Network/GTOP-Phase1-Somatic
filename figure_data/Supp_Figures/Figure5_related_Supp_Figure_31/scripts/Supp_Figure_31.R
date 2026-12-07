#!/usr/bin/env Rscript
# Supplementary Figure 31: three saved coding-VAF model cohorts
# One final plotting input; historical analyses are not executed.

#%% ------------------------ 0. Packages, input and output
suppressPackageStartupMessages({
    library(data.table)
    library(ggplot2)
    library(ggrepel)
})
setDTthreads(1L)
script_file <- sub('^--file=', '', grep('^--file=', commandArgs(FALSE), value = TRUE)[1L])
project_dir <- dirname(dirname(normalizePath(script_file, mustWork = TRUE)))
figure_data <- readRDS(file.path(project_dir, 'input', 'Supp_Figure_31.rds'))
image_dir <- project_dir
dir.create(image_dir, recursive = TRUE, showWarnings = FALSE)
plot_family <- 'Helvetica'
stopifnot(plot_family %in% names(grDevices::pdfFonts()))
save_panel <- function(plot, letter, width, height) {
    ggsave(file.path(image_dir, paste0('Supp_Figure_31', letter, '.pdf')), plot,
        width = width, height = height, units = 'in', device = grDevices::pdf,
        family = plot_family, useDingbats = FALSE, limitsize = FALSE)
}

#%% ------------------------ 1. Complete saved model-panel geometry
group_colours <- figure_data$group_colours
groups <- figure_data$groups
make_vaf_panel <- function(panel, manuscript = TRUE, x_labels = c('Tissue-\nunmatched', 'Non-cancer', 'Tissue-\nmatched')) {
    d <- as.data.table(panel$data)
    d[, group := factor(group, levels = groups)]
    labels <- as.data.table(panel$labels)
    ann <- as.data.table(panel$tests)
    ymax <- max(d$log_VAF)
    ymin <- min(d$log_VAF)
    yspan <- max(ymax - ymin, 1)
    p_label <- if (manuscript) 'P' else 'Depth-adj. P'
    ann[, `:=`(x = ifelse(comparison == 'matched_vs_non_cancer', 2, 1),
        xend = ifelse(comparison == 'matched_vs_non_cancer', 3, 2),
        y = ymax + yspan * ifelse(comparison == 'matched_vs_non_cancer', .29, .12),
        label = sprintf('%s = %.3g', p_label, p_value))]
    p <- ggplot(d,aes(x,log_VAF)) +
     geom_boxplot(aes(group=group,fill=group),width=.5,outlier.shape=NA,
       linewidth=.4,alpha=.45,colour='grey30') +
     geom_point(aes(x=x_plot,colour=group),shape=16,size=1.65,alpha=.65) +
     ggrepel::geom_text_repel(data=labels,aes(x=x_plot,y=log_VAF,label=gene),
       inherit.aes=FALSE,size=3,fontface='italic',colour='grey15',
       family='Helvetica',seed=20261020,max.overlaps=Inf,min.segment.length=0,segment.color='grey50',
       segment.size=.3,box.padding=.35,point.padding=.15,
       nudge_x=ifelse(labels$x==1,-.18,.18),
       ylim=c(ymin-yspan*.03,ymax+yspan*.07),max.iter=20000) +
     geom_segment(data=ann,aes(x=x,xend=xend,y=y,yend=y),inherit.aes=FALSE,linewidth=.4) +
     geom_segment(data=ann,aes(x=x,xend=x,y=y,yend=y-yspan*.025),inherit.aes=FALSE,linewidth=.4) +
     geom_segment(data=ann,aes(x=xend,xend=xend,y=y,yend=y-yspan*.025),inherit.aes=FALSE,linewidth=.4) +
     geom_text(data=ann,aes(x=(x+xend)/2,y=y,label=label),inherit.aes=FALSE,vjust=-.5,size=3.2,family='Helvetica') +
     scale_fill_manual(values=group_colours,guide='none') +
     scale_colour_manual(values=group_colours,guide='none') +
     scale_x_continuous(breaks=1:3,labels=x_labels,limits=c(.48,3.52)) +
     scale_y_continuous(breaks=log(c(.005,.01,.02,.05,.1,.2,.5,1)),
       labels=c('0.005','0.01','0.02','0.05','0.1','0.2','0.5','1'),
       limits=c(ymin-yspan*.05,ymax+yspan*.48),expand=expansion(mult=c(0,0))) +
     labs(x=NULL,y='VAF') + theme_classic(base_size=11,base_family='Helvetica') +
     theme(axis.text.x=element_text(size=10,colour='grey15'),
       axis.text.y=element_text(colour='grey25'),axis.line=element_line(linewidth=.4),
       axis.ticks=element_line(linewidth=.35),plot.margin=margin(8,12,6,8))
    if (manuscript) {
        p$layers <- Filter(function(layer) !inherits(layer$geom, 'GeomTextRepel'), p$layers)
        for (i in seq_along(p$layers)) {
            if (inherits(p$layers[[i]]$geom, c('GeomBoxplot', 'GeomPoint')))
                p$layers[[i]]$aes_params$alpha <- 1
        }
        p <- p + scale_x_continuous(breaks = 1:3,
            labels = c('Other tissue', 'Background', 'Relevant tissue'), limits = c(.48, 3.52)) +
            theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1))
    }
    p
}

#%% ------------------------ 2. Fixed panel mapping (raw saved P values)
# a: deleterious, CHIP included, Selection regrouping.
# b: deleterious, CHIP excluded, original groups.
# c: non-deleterious, CHIP included, original groups.
for (letter in c('a', 'b', 'c')) save_panel(
    make_vaf_panel(figure_data$panels[[letter]]), letter, 4.2, 3.8)
