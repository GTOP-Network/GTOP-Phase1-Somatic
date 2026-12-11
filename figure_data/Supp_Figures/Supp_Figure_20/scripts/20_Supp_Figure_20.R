#!/usr/bin/env Rscript
# Supplementary Figure 20: exact SCIFER samples and gene lollipops
# One final plotting input; historical analyses are not executed.

#%% ------------------------ 0. Packages, input and output
suppressPackageStartupMessages({
    library(data.table)
    library(ggplot2)
    library(ggrepel)
    library(ggnewscale)
})
setDTthreads(1L)
script_file <- sub('^--file=', '', grep('^--file=', commandArgs(FALSE), value = TRUE)[1L])
project_dir <- dirname(dirname(normalizePath(script_file, mustWork = TRUE)))
figure_data <- readRDS(file.path(project_dir, 'input', 'Supp_Figure_20.rds'))
image_dir <- project_dir
dir.create(image_dir, recursive = TRUE, showWarnings = FALSE)
plot_family <- 'Helvetica'
stopifnot(plot_family %in% names(grDevices::pdfFonts()))
save_panel <- function(plot, letter, width, height) {
    ggsave(file.path(image_dir, paste0('Supp_Figure_20', letter, '.pdf')), plot,
        width = width, height = height, units = 'in', device = grDevices::pdf,
        family = plot_family, useDingbats = FALSE, limitsize = FALSE)
}

# Display labels follow the manuscript; analytical tissue keys stay unchanged.
format_tissue_name <- function(x) {
    manuscript_labels <- c(
        Heart_Left_Ventricle = 'Heart left ventricle',
        Heart_Right_Ventricle = 'Heart right ventricle',
        Heart_Left_Atrium = 'Heart left atrium',
        Heart_Right_Atrium = 'Heart right atrium',
        Heart_Mitral_Valve = 'Heart mitral valve',
        Heart_Tricuspid_Valve = 'Heart tricuspid valve',
        Thoracic = 'Thoracic aorta'
    )
    labels <- gsub('_', ' ', as.character(x), fixed = TRUE)
    labels <- paste0(toupper(substr(labels, 1L, 1L)), tolower(substring(labels, 2L)))
    matched <- x %in% names(manuscript_labels)
    labels[matched] <- unname(manuscript_labels[x[matched]])
    labels
}

#%% ------------------------ 1. Rebuild complete SCIFER prediction panels
make_scifer_panel <- function(d, manuscript = TRUE) {
    fit_plot_data <- as.data.table(d$prediction)
    sample_driver_marks <- as.data.table(d$drivers)
    # Rebuild source plotmath strings from plain labels: the saved TSV quotes
    # embedded double quotes twice, which must not be parsed as R syntax.
    sample_driver_marks[, mutation_label_plot := vapply(
        strsplit(mutation_label, '/', fixed = TRUE), function(parts) {
            expressions <- lapply(parts, function(label) {
                gene <- sub(' .*$', '', label)
                detail <- substring(label, nchar(gene) + 2L)
                if (nzchar(detail)) bquote(italic(.(gene)) ~ .(detail)) else bquote(italic(.(gene)))
            })
            expression <- Reduce(function(left, right) bquote(.(left) * '/' * .(right)), expressions)
            paste(deparse(expression), collapse = '')
        }, character(1))]
    if (manuscript) {
        # Retain only the displayed target-gene annotations.
        sample_driver_marks <- sample_driver_marks[genes == d$target_gene]
        sample_driver_marks[, mutation_label_plot := gsub('splice_donor_variant',
            'splice donor variant', mutation_label_plot, fixed = TRUE)]
    }
    selected_clone_interval <- d$clone_interval
    max_y <- d$maximum_y
    sample_metadata <- list(tissue = d$tissue)
    format_scifer_tissue <- format_tissue_name
    estimated_selection_age <- NA_real_
    median_clone_size <- d$conditional_median_clone
    plot_inverse_max <- d$inverse_max
    plot_inv_breaks <- d$inverse_breaks
    plot_vaf_breaks <- 1 / plot_inv_breaks
    inverse_fit_plot <- ggplot(
      fit_plot_data,
      aes(
        x = 1 / VAF,
        y = mean.data,
        ymin = mean.data - sd.data,
        ymax = mean.data + sd.data
      )
    )

    if (all(is.finite(selected_clone_interval))) {
      clone_xmin <- 2 / selected_clone_interval[["upper"]]
      clone_xmax <- 2 / selected_clone_interval[["lower"]]
      inverse_fit_plot <- inverse_fit_plot +
        annotate(
          "rect",
          xmin = clone_xmin,
          xmax = clone_xmax,
          ymin = 0,
          ymax = max_y,
          fill = "grey30",
          alpha = 0.28,
          color = "grey30",
          linewidth = 0
        )
    }

    sample_title <- paste(
      d$display_label,
      format_scifer_tissue(sample_metadata$tissue),
      sep = " | "
    )
    selection_age_text <- if (is.finite(estimated_selection_age)) {
      sprintf("%.1f", estimated_selection_age)
    } else {
      "NA"
    }
    clone_size_text <- if (is.finite(median_clone_size)) {
      sprintf("%.2f", median_clone_size)
    } else {
      "NA"
    }
    sample_subtitle <- paste0(
      sprintf("Clone size (median): %s", clone_size_text)
    )

    inverse_fit_plot <- inverse_fit_plot +
      geom_ribbon(
        aes(ymin = min.model, ymax = max.model, fill = "Model"),
        alpha = 0.62,
        colour = NA
      ) +
      geom_pointrange(
        aes(color = "Data"),
        linewidth = 0.25,
        shape = 16,
        size = 0.2
      )

    if (nrow(sample_driver_marks)) {
      inverse_fit_plot <- inverse_fit_plot +
        geom_segment(
          data = sample_driver_marks,
          aes(
            x = inverse_CI_lower_plot,
            xend = inverse_CI_upper_plot,
            y = annotation_y,
            yend = annotation_y,
            color = tissue_distribution
          ),
          linewidth = 1,
          inherit.aes = FALSE,
          show.legend = FALSE
        ) +
        geom_point(
          data = sample_driver_marks,
          aes(
            x = inverse_VAF,
            y = annotation_y,
            color = tissue_distribution
          ),
          shape = 16,
          size = 2.8,
          inherit.aes = FALSE,
          show.legend = TRUE
        ) +
        ggrepel::geom_text_repel(
          data = sample_driver_marks[label_gene == TRUE],
          aes(
            x = gene_label_x,
            y = annotation_y,
            label = mutation_label_plot
          ),
          parse = TRUE,
          color = "black",
          angle = 0,
          hjust = 0,
          vjust = 0.5,
          size = 3.5,
          direction = "y",
          box.padding = 0.25,
          point.padding = 0.15,
          min.segment.length = 0,
          max.overlaps = Inf,
          seed = 20260724,
          inherit.aes = FALSE,
          show.legend = FALSE
        )
    }

    inverse_fit_plot <- inverse_fit_plot +
      scale_fill_manual(
        values = c("Model" = "mediumpurple1"),
        name = NULL
      ) +
      scale_color_manual(
        values = c(
          "Data" = "#4D4D4D",
          "Single tissue" = "#D7301F",
          "Tissue share" = "#2166AC"
        ),
        breaks = c(
          "Data",
          "Single tissue",
          "Tissue share"
        ),
        limits = c(
          "Data",
          "Single tissue",
          "Tissue share"
        ),
        drop = FALSE,
        name = "Tissue distribution"
      ) +
      scale_y_continuous(name = "Cumulative number of somatic variants") +
      scale_x_continuous(
        name = "VAF",
        breaks = plot_inv_breaks,
        labels = vapply(plot_vaf_breaks, function(x) format(x, digits = 3, trim = TRUE, scientific = FALSE), character(1))
      ) +
      coord_cartesian(xlim = c(0, plot_inverse_max), ylim = c(0, max_y)) +
      theme_classic() +
      labs(title = sample_title, subtitle = sample_subtitle) +
      theme(
        plot.title = element_text(face = "bold",size = 13),
        plot.subtitle = element_text(size = 11)
      )


    if (!manuscript) return(inverse_fit_plot)
    # The selected-overview helper supplies these manuscript colours.
    inverse_fit_plot$scales$add(scale_fill_manual(values = c(Model = '#B1B2B2'),
        labels = c(Model = '95% posterior probabilities\nof the model fit'), name = NULL))
    inverse_fit_plot$scales$add(scale_colour_manual(
        values = c(Data = '#4D4D4D', 'Single tissue' = '#B65844', 'Tissue share' = '#E2C396'),
        breaks = 'Data', name = NULL))
    for (i in seq_along(inverse_fit_plot$layers)) {
        layer <- inverse_fit_plot$layers[[i]]
        if (inherits(layer$geom, 'GeomRect')) {
            layer$aes_params$fill <- '#F0D5C4'
            layer$aes_params$colour <- 'black'
            layer$aes_params$alpha <- 1
            layer$aes_params$linewidth <- .35
        }
        if (inherits(layer$geom, 'GeomRibbon')) layer$aes_params$alpha <- 1
        if (inherits(layer$geom, 'GeomTextRepel')) layer$aes_params$family <- plot_family
        inverse_fit_plot$layers[[i]] <- layer
    }
    inverse_fit_plot + labs(subtitle = NULL) +
        theme(text = element_text(family = plot_family), legend.position = 'none',
            plot.title = element_text(size = 12, face = 'bold'),
            plot.margin = margin(3, 4, 3, 4))
}

#%% ------------------------ 2. Rebuild all exon, domain and COSMIC layers
tissue_values <- figure_data$lollipop$tissue_colours
tissue_labels <- setNames(format_tissue_name(names(tissue_values)), names(tissue_values))
domain_values <- figure_data$lollipop$domain_colours
domain_labels <- figure_data$lollipop$domain_labels
make_lollipop_panel <- function(gene) {
    panel <- figure_data$lollipop$panels[[gene]]
    gene_d <- as.data.table(panel$variants)
    splice_d <- as.data.table(panel$splice_variants)
    domains <- as.data.table(panel$domains)
    exons <- as.data.table(panel$exons)
    cosmic <- as.data.table(panel$cosmic)
    aa_length <- panel$protein_length
    setorder(domains, Start, End, Label)
  ymax <- max(5, ceiling(max(c(gene_d$vaf_percent, splice_d$vaf_percent)) / 5) * 5)
  track_height <- ymax * .11
  exon_high <- -track_height * .25
  exon_low <- exon_high - track_height
  domain_high <- exon_low - track_height * .18
  domain_low <- domain_high - track_height
  cosmic_top <- domain_low - track_height * .35
  cosmic_max <- if (nrow(cosmic)) max(1, ceiling(max(cosmic$cosmic_sample_count) / 5) * 5) else 1
  cosmic_scale <- ymax / cosmic_max
  cosmic_bottom <- cosmic_top - ymax * 1.12
  cosmic_ticks <- if (nrow(cosmic)) pretty(c(0, cosmic_max)) else c(0, 1)
  cosmic_ticks <- cosmic_ticks[cosmic_ticks >= 0 & cosmic_ticks <= cosmic_max]
  vaf_ticks <- pretty(c(0, ymax)); vaf_ticks <- vaf_ticks[vaf_ticks >= 0 & vaf_ticks <= ymax]
  axis_breaks <- c(cosmic_top - cosmic_ticks * cosmic_scale, vaf_ticks)
  axis_labels <- c(as.character(cosmic_ticks), as.character(vaf_ticks))

  labels <- gene_d[, .(vaf_percent = max(vaf_percent)), by = .(protein_x, Protein_Change)]
  splice_labels <- if (nrow(splice_d)) splice_d[
    , .(vaf_percent = max(vaf_percent)), by = .(exon_x, variant_label)] else NULL
  plot_labels <- data.table(label_x = labels$protein_x, vaf_percent = labels$vaf_percent,
                            label = labels$Protein_Change)
  if (nrow(splice_d)) plot_labels <- rbind(plot_labels,
    data.table(label_x = splice_labels$exon_x, vaf_percent = splice_labels$vaf_percent,
               label = splice_labels$variant_label))
  plot_labels[nchar(label) > 34L, label := sub("^([^:]+:[^:]+:)", "\\1\n", label)]
  p <- ggplot() +
    geom_rect(aes(xmin = 0, xmax = aa_length, ymin = domain_low, ymax = domain_high),
              fill = "grey84", colour = "grey35", linewidth = .25) +
    # Both tracks use precisely 0..protein_length on the same amino acid axis.
    geom_rect(aes(xmin = 0, xmax = aa_length, ymin = exon_low, ymax = exon_high),
              fill = "grey93", colour = "grey35", linewidth = .25) +
    geom_rect(data = exons,
              aes(xmin = plot_start, xmax = plot_end, ymin = exon_low, ymax = exon_high),
              inherit.aes = FALSE, fill = "#AFAFAF", colour = "grey35", linewidth = .18)
  if (nrow(domains)) {
    p <- p + geom_rect(data = domains,
      aes(xmin = Start, xmax = End, ymin = domain_low, ymax = domain_high, fill = Label),
      inherit.aes = FALSE, colour = "grey35", linewidth = .2) +
      scale_fill_manual(values = domain_values[[gene]],
                        labels = domain_labels,
                        name = "Protein domains") + new_scale_fill()
  }
  p <- p +
    geom_hline(yintercept = cosmic_top, colour = "grey55", linewidth = .25) +
    geom_segment(data = gene_d,
      aes(x = protein_x, xend = protein_x, y = 0, yend = vaf_percent),
      colour = "grey45", linewidth = .35) +
    geom_point(data = gene_d, aes(x = protein_x, y = vaf_percent, fill = tissue),
               shape = 21, colour = "black", size = 1.8, stroke = .25) +
    geom_text_repel(data = plot_labels,
      aes(x = label_x, y = vaf_percent, label = label),
      seed = 20260918, direction = "both", box.padding = .4, point.padding = .25,
      ylim = c(ymax * .08, ymax * 1.12), xlim = c(0, aa_length),
      min.segment.length = 0, max.overlaps = Inf, size = 3.1,
      family = plot_family,
      colour = "#222222", segment.colour = "grey50") +
    scale_fill_manual(values = tissue_values, limits = names(tissue_values),
                      breaks = names(tissue_values), labels = tissue_labels,
                      drop = FALSE, name = "Tissue", guide = "none") +
    scale_x_continuous(limits = c(0, aa_length), breaks = pretty(c(0, aa_length)),
                       expand = c(0, 0)) +
    scale_y_continuous(limits = c(cosmic_bottom, ymax * 1.15), breaks = axis_breaks,
      labels = axis_labels, expand = expansion(mult = c(.02, .02))) +
    labs(title = gene, x = "Protein position (amino acid)",
         y = "COSMIC samples / VAF (%)") +
    coord_cartesian(clip = "off") +
    theme_classic(base_size = 11, base_family = plot_family) +
    theme(plot.title = element_text(hjust = .5, face = "italic"),
          legend.position = "right", legend.title = element_text(size = 9),
          legend.text = element_text(size = 8),
          plot.margin = margin(5, 7, 5, 7))
  if (nrow(cosmic)) p <- p +
    geom_segment(data = cosmic,
      aes(x = protein_position, xend = protein_position, y = cosmic_top,
          yend = cosmic_top - cosmic_sample_count * cosmic_scale),
      colour = "#B0B0B0", linewidth = .23) +
    geom_point(data = cosmic,
      aes(x = protein_position, y = cosmic_top - cosmic_sample_count * cosmic_scale),
      shape = 21, fill = "#B0B0B0", colour = "grey45", size = .85, stroke = .15)
  if (nrow(splice_d)) p <- p +
    geom_segment(data = splice_d,
      aes(x = exon_x, xend = exon_x, y = 0, yend = vaf_percent),
      colour = "grey45", linewidth = .35) +
    geom_point(data = splice_d,
      aes(x = exon_x, y = vaf_percent, fill = tissue),
      shape = 21, colour = "black", size = 1.8, stroke = .25)
  p
}


#%% ------------------------ 3. Four example panels in manuscript order
letters <- c('a', 'c')
genes <- c('DNMT3A', 'EP300')
for (i in seq_along(letters)) {
    fit <- make_scifer_panel(figure_data$scifer[[letters[i]]])
    if (i == 1L) fit <- fit + theme(legend.position = c(.64, .19),
        legend.justification = c(.5, .5), legend.background = element_blank(),
        legend.text = element_text(size = 8)) +
        guides(colour = guide_legend(order = 1), fill = guide_legend(order = 2))
    save_panel(fit, letters[i], 5, 3.5)
    gene_plot <- make_lollipop_panel(genes[i]) +
        theme(legend.position = c(.04, .05), legend.justification = c(0, 0),
            legend.background = element_blank(), legend.text = element_text(size = 8),
            legend.key.size = grid::unit(.32, 'cm')) +
        guides(fill_ggnewscale_1 = guide_legend(ncol = 2, byrow = FALSE))
    save_panel(gene_plot, c('b', 'd', 'f', 'h')[i], 6.8, 4.2)
}

#%% ------------------------ 4. VAF model cohorts, panels e-f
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


# Panel e uses the completed tissue/depth/donor/sample-adjusted SCIFER-only model.
for (letter in c('e', 'f')) save_panel(
    make_vaf_panel(figure_data$panels[[letter]]), letter, 4.2, 3.8)

# Final output permissions
Sys.chmod(list.files(image_dir, pattern = "[.]pdf$", full.names = TRUE), "0755")
