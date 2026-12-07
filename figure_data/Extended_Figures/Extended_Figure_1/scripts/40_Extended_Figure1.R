#!/usr/bin/env Rscript
# Extended Data Figure 1: mtDNA heteroplasmy, spectrum, function and somatic CNAs.
# One final plotting input; no upstream analysis or model fitting.

#%% ------------------------ 0. Packages, input and output
suppressPackageStartupMessages({
    library(data.table)
    library(ggplot2)
    library(circlize)
})
setDTthreads(1L)
script_file <- sub('^--file=', '', grep('^--file=', commandArgs(FALSE), value = TRUE)[1L])
# figure_data packaging: resolve script path, then use the figure directory as output root.
project_dir <- dirname(dirname(normalizePath(script_file, mustWork = TRUE)))
figure_data <- readRDS(file.path(project_dir, 'input', 'Extended_Figure1.rds'))
# LOY uses signed cell-fraction estimates, including negative values near zero.
# Require an updated input so an older nonnegative-only fit cannot be plotted.
if (!identical(figure_data$c$negative_value_policy, 'retain')) {
    stop('LOY plotting input is outdated: rebuild panel c retaining negative estimates.')
}
figure_dir <- project_dir
image_dir <- figure_dir
dir.create(image_dir, recursive = TRUE, showWarnings = FALSE)
plot_family <- 'Helvetica'
stopifnot(plot_family %in% names(grDevices::pdfFonts()))
state_colours <- c(LOSS = '#3A71A4', GAIN = '#E35656', 'CN-LOH' = '#E7C08D')
format_tissue_name <- function(x) {
    heart_labels <- c(
        Heart_Left_Ventricle = "Heart - ventricle (left)",
        Heart_Right_Ventricle = "Heart - ventricle (right)",
        Heart_Left_Atrium = "Heart - atrium (left)",
        Heart_Right_Atrium = "Heart - atrium (right)",
        Heart_Mitral_Valve = "Heart - mitral valve",
        Heart_Tricuspid_Valve = "Heart - tricuspid valve"
    )
    result <- gsub("_", " ", as.character(x), fixed = TRUE)
    result <- paste0(toupper(substr(result, 1, 1)), tolower(substring(result, 2)))
    matched <- x %in% names(heart_labels)
    result[matched] <- unname(heart_labels[x[matched]])
    result
}


#%% ------------------------ 1. mtDNA panels a-c from the supplied ZIP
# Panel a pools observations; panels b/c count each genomic allele once.
mito <- figure_data$mito
stopifnot(mito$n_observations == 903L, mito$n_alleles == 357L)
save_mito <- function(plot, letter, width, height) {
    ggsave(file.path(image_dir, paste0('Extended_Figure1', letter, '.pdf')),
        plot, width=width, height=height, units='in', device=grDevices::pdf,
        family=plot_family, useDingbats=FALSE)
}
density_data <- as.data.table(mito$density)
p_density <- ggplot(density_data, aes(heteroplasmy, density)) +
    geom_area(fill='#C5C5C5') + geom_line(colour='#404040', linewidth=.37) +
    scale_x_log10(breaks=c(.5,1,2,5,10,50), labels=c('0.5','1','2','5','10','50'),
        minor_breaks=NULL) +
    coord_cartesian(xlim=c(.4,100), ylim=c(-.055,1.06)*max(density_data$density),
        expand=FALSE) +
    labs(x='Heteroplasmy (%)', y='Density') +
    theme_classic(base_size=11, base_family=plot_family)
save_mito(p_density, 'a', 3.4, 3.1)
# Preserve spectrum colours and wedge order; use single-base legend labels.
spectrum_colours <- c('T>C'='#8EAD60','C>T'='#A0605F','C>A'='#5086A0',
    'C>G'='#1E1F1F','T>G'='#BEAEC5','T>A'='#C5C5C5')
spectrum_legend_order <- c('T>A','T>C','T>G','C>A','C>G','C>T')
function_colours <- c('D-loop'='#ADB5BD','Synonymous'='#2D898B','Missense'='#FFB703',
    'LoF'='#E5383B','rRNA'='#E4C1F9','tRNA'='#B9DCE8','Intergenic'='#E8E8E8')
make_mito_pie <- function(data, colours, labels=names(colours), legend_order=names(colours)) {
    d <- as.data.table(copy(data))
    d[, category:=factor(category, levels=names(colours))]
    setorder(d,category)
    d[, percent:=100*n/sum(n)]
    # Explicit clockwise polygons reproduce Matplotlib's startangle=90.
    d[, end:=cumsum(percent)/100*2*pi]
    d[, start:=shift(end,fill=0)]
    polygons <- rbindlist(lapply(seq_len(nrow(d)), function(i) {
        theta <- seq(d$start[i],d$end[i],length.out=300)
        data.table(category=d$category[i], x=c(0,sin(theta),0),y=c(0,cos(theta),0))
    }))
    d[, `:=`(x=.7*sin((start+end)/2),y=.7*cos((start+end)/2))]
    ggplot(polygons,aes(x,y,group=category,fill=category)) +
        geom_polygon(colour='white',linewidth=.2) +
        geom_text(data=d[percent>=5],aes(x,y,label=sprintf('%.1f%%',percent)),
            inherit.aes=FALSE,family=plot_family,size=3) +
        scale_fill_manual(values=colours,breaks=legend_order,
            labels=labels[match(legend_order,names(colours))],drop=FALSE) +
        coord_fixed(xlim=c(-1.03,1.03),ylim=c(-1.03,1.03),expand=FALSE) +
        theme_void(base_size=11,base_family=plot_family) +
        theme(legend.position='bottom',legend.title=element_blank(),legend.text=element_text(size=9)) +
        guides(fill=guide_legend(ncol=2,byrow=TRUE))
}
spectrum_plot <- make_mito_pie(mito$spectrum,spectrum_colours,
    legend_order=spectrum_legend_order) +
    theme(legend.position='right') + guides(fill=guide_legend(ncol=1))
save_mito(spectrum_plot, 'b', 3.2, 3.7)
save_mito(make_mito_pie(mito$function_counts,function_colours), 'c', 3.2, 3.9)

#%% ------------------------ 2. Original circos drawing functions, panel d
draw_circos <- function(data) {
    grDevices::pdf(file.path(image_dir, "Extended_Figure1d.pdf"),
        width = 8.5, height = 8.5, family = plot_family, useDingbats = FALSE)
    on.exit({circlize::circos.clear(); grDevices::dev.off()}, add = TRUE)
    par(mar = c(.5, .5, .5, .5), family = plot_family)
    circlize::circos.clear()
    circlize::circos.par(start.degree = 270, gap.after = c(rep(1.5, 21), 90),
        cell.padding = c(0, 0, 0, 0), track.margin = c(.004, .004),
        # Labels intentionally extend beyond their ideogram track; event coordinates are checked above.
        points.overflow.warning = FALSE,
        canvas.xlim = c(-1.25, 1.25), canvas.ylim = c(-1.25, 1.25))
    chromosomes <- data$chromosomes
    circlize::circos.initialize(factors = factor(chromosomes$chr, levels = chromosomes$chr),
        xlim = cbind(rep(0, 22), chromosomes$length))
    circlize::circos.trackPlotRegion(ylim = c(0, 1), track.height = .04,
        bg.border = "grey60", panel.fun = function(x, y) {
            sector_chr <- circlize::get.cell.meta.data("sector.index")
            chr_length <- chromosomes[chr == sector_chr, length]
            bands <- data$bands[chr == sector_chr]
            for (i in seq_len(nrow(bands))) {
                shade <- if (bands$stain[i] == "acen") "grey55" else
                    if (grepl("^gpos", bands$stain[i])) "grey85" else "white"
                circlize::circos.rect(bands$start[i], 0, bands$end[i], 1,
                    col = shade, border = NA)
            }
            circlize::circos.text(chr_length / 2, 4.3, sector_chr,
                facing = "bending.outside", niceFacing = TRUE, cex = .8, adj = c(.5, 0))

        })
    label_radii <- numeric(nrow(data$tracks))
    for (track_number in data$tracks$track) {
        tissue_key <- data$tracks[track == track_number, tissue]
        tissue_colour <- data$tracks[track == track_number, tissue_colour]
        tissue_height <- data$tracks[track == track_number, track_height]
        tissue_events <- data$events[tissue == tissue_key]
        top <- max(c(2, tissue_events$lane)) + 1
        circlize::circos.trackPlotRegion(ylim = c(0, top), track.height = tissue_height,
            bg.col = NA, bg.border = "grey88", bg.lwd = .35,
            panel.fun = function(x, y) {
                sector_chr <- circlize::get.cell.meta.data("sector.index")
                centro <- data$centromeres[chr == sector_chr]
                circlize::circos.rect(centro$start, 0, centro$end, top,
                    col = "grey92", border = NA)
                segments <- tissue_events[chr == sector_chr]
                for (i in seq_len(nrow(segments))) {
                    circlize::circos.lines(c(segments$bpStart[i], segments$bpEnd[i]),
                        rep(segments$lane[i], 2),
                        col = state_colours[[segments$copy_number_state[i]]], lwd = .75)
                }
            })
        label_radii[track_number] <- mean(c(
            circlize::get.cell.meta.data("cell.top.radius", sector.index = "22"),
            circlize::get.cell.meta.data("cell.bottom.radius", sector.index = "22")))
    }
    # Label tracks and place the legend in the lower-right chromosome-free quarter.
    label_y <- seq(max(label_radii), min(label_radii), length.out = length(label_radii))
    tissue_labels <- format_tissue_name(data$tracks$tissue)
    link_end <- .33 - strwidth(tissue_labels, cex = .78, font = 1) - .025
    segments(0, -label_radii, link_end, -label_y, col = "black", lwd = .5)
    text(.33, -label_y, tissue_labels, adj = c(1, .5),
        col = "black", font = 1, cex = .78)
    text(.33, -.21, "Tissue", adj = c(1, .5), cex = .85)
    draw_tissue_event_counts(data, label_y)
    legend(x = .05, y = -.035,
        legend = names(state_colours), fill = state_colours, border = NA,
        horiz = TRUE, bty = "n", cex = .72, x.intersp = .65)
    legend(x = .05, y = -.10, legend = "Centromere", fill = "grey92",
        border = "grey70", bty = "n", cex = .72, x.intersp = .65)
}

#%% ------------------------ 3. Stack event counts beside the corresponding tissue labels
draw_tissue_event_counts <- function(data, label_y) {
    bar_start <- .38
    bar_width <- .60
    axis_max <- max(1, max(data$tracks$n_events))
    bar_scale <- bar_width / axis_max
    bar_half_height <- .026
    for (i in seq_len(nrow(data$tracks))) {
        tissue_key <- data$tracks$tissue[i]
        counts <- data$event_counts[tissue == tissue_key]
        state_counts <- counts$n_events[match(names(state_colours), counts$copy_number_state)]
        ends <- bar_start + cumsum(state_counts) * bar_scale
        starts <- c(bar_start, head(ends, -1L))
        rect(starts, -label_y[i] - bar_half_height,
            ends, -label_y[i] + bar_half_height,
            col = state_colours, border = NA)
    }
    axis_y <- -max(label_y) - .055
    segments(bar_start, axis_y, bar_start + bar_width, axis_y, lwd = .6)
    segments(bar_start, axis_y, bar_start, -min(label_y) + .04, lwd = .6)
    segments(bar_start - .012, -label_y, bar_start, -label_y, lwd = .6)
    ticks <- pretty(c(0, axis_max), n = 4)
    ticks <- ticks[ticks >= 0 & ticks <= axis_max]
    tick_x <- bar_start + ticks * bar_scale
    segments(tick_x, axis_y, tick_x, axis_y - .012, lwd = .6)
    text(tick_x, axis_y - .035, ticks, cex = .65)
    text(bar_start + bar_width / 2, axis_y - .095, "# mCA events", cex = .8)

}


#%% ------------------------ 4. Saved tissue-adjusted age fits, panels e-f
make_age_panel <- function(panel, y_label) {
    data <- as.data.table(panel$data)
    prediction <- as.data.table(panel$prediction)
    result <- as.data.table(panel$result)
    # Preserve the original fitted geometry; only the manuscript P label is displayed.
    ggplot(data, aes(age_years, value * 100)) +
        annotate('text', x = -Inf, y = Inf,
            label = sprintf('P = %#.3g', result$p_age),
            hjust = -.03, vjust = 1.1, size = 3, family = plot_family) +
        labs(x = 'Age (years)', y = y_label) +
        theme_classic(base_size = 11, base_family = plot_family) +
        scale_y_continuous(expand = expansion(mult = c(.06, .28))) +
        geom_ribbon(data = prediction,
            aes(x = age_years, ymin = lower * 100, ymax = upper * 100),
            inherit.aes = FALSE, fill = 'grey80', alpha = 1) +
        geom_line(data = prediction, aes(age_years, fit * 100),
            inherit.aes = FALSE, colour = '#3A71A4', linewidth = .7) +
        geom_point(colour = 'black', size = 1.5, alpha = 1)
}
save_age_panel <- function(letter, y_label) {
    ggsave(file.path(image_dir, paste0('Extended_Figure1', letter, '.pdf')),
        make_age_panel(figure_data[[c(e = 'b', f = 'c')[[letter]]]], y_label), width = 4.2, height = 3.5,
        units = 'in', device = grDevices::pdf, family = plot_family, useDingbats = FALSE)
}

#%% ------------------------ 5. Export CNA panels d-f
draw_circos(figure_data$a)
save_age_panel('e', 'Median cell fraction of
autosomal somatic CNA (%)')
save_age_panel('f', 'LOY cell fraction (%)')
Sys.chmod(c(image_dir, list.files(image_dir, pattern = '[.]pdf$', full.names = TRUE)), '0755')
