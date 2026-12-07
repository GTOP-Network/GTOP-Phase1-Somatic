#!/usr/bin/env Rscript
# Figure 5: final manuscript plotting data, including the 9168 luciferase assay.
# Historical scripts and analyses are not executed.

#%% ------------------------ 0. Packages, input and output
suppressPackageStartupMessages({
    library(data.table)
    library(ggplot2)
    library(patchwork)
    library(ggrepel)
    library(ComplexHeatmap)
    library(grid)
})
setDTthreads(1L)
script_file <- sub('^--file=', '', grep('^--file=', commandArgs(FALSE), value = TRUE)[1L])
# figure_data packaging: resolve script path, then use the figure directory as output root.
project_dir <- dirname(dirname(normalizePath(script_file, mustWork = TRUE)))
figure_data <- readRDS(file.path(project_dir, 'input', 'Figure5.rds'))
figure_dir <- project_dir
image_dir <- figure_dir
dir.create(image_dir, recursive = TRUE, showWarnings = FALSE)
plot_family <- 'Helvetica'
stopifnot(plot_family %in% names(grDevices::pdfFonts()))
save_panel <- function(plot, letter, width, height) {
    ggsave(file.path(image_dir, paste0('Figure5', letter, '.pdf')), plot,
        width = width, height = height, units = 'in', device = grDevices::pdf,
        family = plot_family, useDingbats = FALSE, limitsize = FALSE)
}
format_tissue_name <- function(x) {
    heart <- c(Heart_Left_Ventricle='Heart - ventricle (left)', Heart_Right_Ventricle='Heart - ventricle (right)',
        Heart_Left_Atrium='Heart - atrium (left)', Heart_Right_Atrium='Heart - atrium (right)',
        Heart_Mitral_Valve='Heart - mitral valve', Heart_Tricuspid_Valve='Heart - tricuspid valve')
    out <- gsub('_', ' ', as.character(x), fixed = TRUE)
    out <- paste0(toupper(substr(out, 1L, 1L)), tolower(substring(out, 2L)))
    hit <- x %in% names(heart)
    out[hit] <- unname(heart[x[hit]])
    out
}

#%% ------------------------ 1. Tissue burden, panel a
bar_data <- as.data.table(figure_data$a$bars)
tissue_summary <- as.data.table(figure_data$a$summary)
tissue_palette <- figure_data$a$tissue_palette
burden_palette <- horizontal_burden_palette <- figure_data$a$burden_palette
pku_red <- horizontal_point_colour <- '#902222'
make_combined_plot <- function(horizontal = FALSE) {
  summary_row <- copy(tissue_summary)
  # coord_flip() places the first x category at the bottom. Arrange the
  # internal plotting order from low to high so the displayed vertical list
  # reads from highest to lowest burden from top to bottom.
  if (horizontal) {
    setorder(summary_row, -mean_variants, subtissue)
  } else {
    setorder(summary_row, mean_variants, subtissue)
  }
  tissue_order <- summary_row$subtissue
  summary_row[, x := seq_len(.N)]
  missing_colours <- tissue_order[
    is.na(tissue_palette[tissue_order]) |
      !grepl("^#[[:xdigit:]]{6}$", tissue_palette[tissue_order])
  ]
  if (length(missing_colours)) {
    stop("Missing GTOP tissue colours: ", paste(missing_colours, collapse = ", "))
  }
  # The wide version uses plain tissue labels; retain bullets in the original.
  tissue_axis_labels <- setNames(summary_row$tissue_label, tissue_order)
  if (!horizontal) {
    tissue_axis_labels <- setNames(
      paste0(
        summary_row$tissue_label,
        " <span style='color:", unname(tissue_palette[tissue_order]),
        "; font-size:16pt;'>&#8226;</span>"
      ),
      tissue_order
    )
  }

  bars <- copy(bar_data[subtissue %chin% tissue_order])
  bars[, x := match(subtissue, tissue_order)]
  bars[summary_row[, .(subtissue, n_total_samples)],
       on = "subtissue", n_total_samples := i.n_total_samples]
  bars[, sample_fraction := N / n_total_samples]

  # A linear transform maps the mean and SEM to the primary axis. Its inverse
  # gives the right axis the original per-sample variant-count units. Place
  # the secondary zero slightly above the x-axis so low error bars clear it.
  variant_axis_max <- max(1, max(summary_row$mean_variants +
                                  summary_row$se_variants, na.rm = TRUE) * 1.1)
  variant_axis_zero <- 0.04
  variant_axis_scale <- (1 - variant_axis_zero) / variant_axis_max
  summary_row[, `:=`(
    point_y = variant_axis_zero + mean_variants * variant_axis_scale,
    error_lower = variant_axis_zero +
      pmax(0, mean_variants - se_variants) * variant_axis_scale,
    error_upper = variant_axis_zero +
      (mean_variants + se_variants) * variant_axis_scale
  )]

  p <- ggplot(bars, aes(x = x, y = sample_fraction, fill = burden_group)) +
    geom_col(width = 0.7, colour = NA) +
    scale_fill_manual(
      name = "Deleterious variants\nper sample",
      values = if (horizontal) horizontal_burden_palette else burden_palette,
      labels = c(
        "0" = "0",
        "1" = "1", "2" = "2", "3" = "3", ">=4" = ">=4"
      ),
      drop = FALSE
    ) +
    geom_errorbar(
      data = summary_row,
      aes(x = x, ymin = error_lower, ymax = error_upper),
      inherit.aes = FALSE,
      colour = if (horizontal) horizontal_point_colour else pku_red,
      width = 0.22, linewidth = 0.5
    ) +
    geom_point(
      data = summary_row,
      aes(x = x, y = point_y),
      inherit.aes = FALSE,
      colour = if (horizontal) horizontal_point_colour else pku_red, size = 2.1
    )

  p <- p +
    scale_x_continuous(
      breaks = summary_row$x,
      labels = unname(tissue_axis_labels[tissue_order]),
      expand = expansion(add = c(0.55, 0.55))
    ) +
    scale_y_continuous(
      name = if (horizontal) "Samples (%)" else "Proportion of samples",
      breaks = seq(0, 1, by = 0.25),
      labels = if (horizontal) function(x) x * 100 else scales::label_percent(accuracy = 1),
      limits = c(0, 1),
      expand = expansion(mult = c(0, 0)),
      sec.axis = sec_axis(
        transform = ~ (. - variant_axis_zero) / variant_axis_scale,
        breaks = function(x) {
          ticks <- pretty(c(0, max(x)))
          ticks[ticks >= 0]
        },
        name = if (horizontal) "Deleterious coding variants\nper sample" else "# Deleterious somatic variants"
      )
    ) +
    labs(x = NULL)
  if (horizontal) {
    return(p + theme_classic(base_size = 11, base_family = plot_family) +
      theme(
        axis.text.x = element_text(
          size = 9, angle = 45, hjust = 1, vjust = 1, colour = "black"
        ),
        legend.position = "right", legend.box = "vertical",
        legend.title = element_text(size = 10),
        plot.margin = margin(5, 8, 5, 8)
      ))
  }
  p + coord_flip() +
    theme_classic(base_size = 13) +
    theme(
      axis.text.y = element_markdown(size = 11, colour = "black"),
      axis.title.x.top = element_text(colour = "black"),
      axis.text.x.top = element_text(colour = "black"),
      axis.ticks.x.top = element_line(colour = "black"),
      axis.line.x.top = element_line(colour = "black"),
      axis.title.y = element_blank(),
      legend.position = "right",
      legend.box = "vertical",
      plot.margin = margin(4, 6, 2, 6)
    )
}

p_a <- make_combined_plot(horizontal = TRUE) +
    scale_fill_manual(name = 'Deleterious variants per sample',
        values = horizontal_burden_palette, drop = FALSE) +
    guides(fill = guide_legend(nrow = 1, byrow = TRUE)) +
    theme(legend.position = 'top',
        axis.title.y.right = element_text(colour = horizontal_point_colour),
        axis.text.y.right = element_text(colour = horizontal_point_colour),
        axis.ticks.y.right = element_line(colour = horizontal_point_colour),
        axis.line.y.right = element_line(colour = horizontal_point_colour))
save_panel(p_a, 'a', 12, 4.2)

#%% ------------------------ 2. Historical priority-score region stacks, panel b
score_colours <- figure_data$b$score_colours
region_count_y_break <- c(50, 50)
region_count_y_step <- 50
make_region_panel <- function(counts, score_counts, manuscript = TRUE) {
    family <- 'Helvetica'
    stopifnot(family %in% names(grDevices::pdfFonts()))
    if (manuscript) {
        # The PNG shows six types. All thirteen remain in the input.
        counts <- counts[rank <= 6L]
        score_counts <- score_counts[assigned_type %chin% counts$assigned_type]
    }
    d <- copy(score_counts)
    score_levels <- sort(unique(d$priority_score))
    y_max <- ceiling(max(counts$n_variants) / region_count_y_step) * region_count_y_step
    y_ticks <- seq(0, y_max, by = region_count_y_step)
    d[, `:=`(region_label = factor(region_label, levels = counts$region_label),
        priority_score = factor(priority_score, levels = score_levels))]
    p <- ggplot(d, aes(region_label, n_variants, fill = priority_score)) +
        geom_col(width = .72, colour = NA, position = position_stack(reverse = TRUE)) +
        scale_fill_manual(values = score_colours, name = 'Updated Soma score', drop = FALSE) +
        guides(fill = guide_legend(nrow = 2L, byrow = TRUE)) +
        scale_y_continuous(limits = c(0, y_max), breaks = y_ticks,
            expand = expansion(mult = c(0, 0))) +
        # A relative height of 1 gives the upper and lower segments equal height.
        ggbreak::scale_y_break(region_count_y_break, scales = 1,
            ticklabels = y_ticks[y_ticks >= region_count_y_break[2L]],
            space = .45, expand = FALSE) +
        labs(x = 'Functional type', y = 'Number of prioritized variants') +
        theme_classic(base_size = 11, base_family = family) +
        theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
            axis.text.y.right = element_blank(), axis.ticks.y.right = element_blank(),
            axis.line.y.right = element_blank(),
            legend.position = 'top', legend.title = element_text(size = 10),
            legend.text = element_text(size = 9), legend.key.width = grid::unit(.38, 'cm'),
            legend.key.height = grid::unit(.35, 'cm'))
    if (manuscript) {
        p <- p + scale_fill_manual(values = score_colours, name = 'Priority score', drop = FALSE) +
            labs(x = NULL, y = '# Prioritized variants')
        # ggbreak drops numeric-position legends during composition. Extract
        # the original scale legend first, then place it in the upper segment.
        legend <- cowplot::get_legend(p + theme(legend.position = 'right'))
        p <- p + theme(legend.position = 'none')
    }
    # Compose on an explicitly sized null device, avoiding blank export pages.
    grDevices::pdf(NULL, width = 5.8, height = 4.2, family = family, useDingbats = FALSE)
    on.exit(grDevices::dev.off(), add = TRUE)
    compose_break_plot <- getS3method('grid.draw', 'ggbreak', envir = asNamespace('grid'))
    composed <- compose_break_plot(p, recording = FALSE)
    if (manuscript) return(cowplot::ggdraw(composed) +
        cowplot::draw_grob(legend, x = .47, y = .56, width = .50, height = .39))
    composed
}

save_panel(make_region_panel(as.data.table(figure_data$b$counts),
    as.data.table(figure_data$b$score_counts)), 'b', 5.8, 4.2)

#%% ------------------------ 3. Historical ASE comparison, panel c
make_ase_panel <- function(summary, test, manuscript = TRUE) {
    config <- list(groups = c('Score >=4 present', 'Other somatic only'))
    family <- 'Helvetica'
    stopifnot(family %in% names(grDevices::pdfFonts()))
    colours <- c('Score >=4 present' = '#6874b4', 'Other somatic only' = '#4bb9b9',
        'Nonsignificant ASE' = 'grey80')
    d <- rbindlist(list(
        summary[, .(priority_group, fill_class = priority_group,
            percentage = 100 * n_significant / n_tested)],
        summary[, .(priority_group, fill_class = 'Nonsignificant ASE',
            percentage = 100 * (n_tested - n_significant) / n_tested)]))
    # ggplot stacks in reverse factor order, putting the coloured ASE segment below grey.
    d[, `:=`(priority_group = factor(priority_group, levels = config$groups),
        fill_class = factor(fill_class, levels = c('Nonsignificant ASE', config$groups)))]
    label <- if (is.finite(test$p_value)) paste0('P = ', format.pval(test$p_value, digits = 3)) else
        'P unavailable'
    p <- ggplot(d, aes(priority_group, percentage, fill = fill_class)) +
        geom_col(width = .57, colour = NA, position = 'stack', na.rm = TRUE) +
        annotate('text', x = 1.5, y = 107, label = label, size = 3.4, family = family) +
        scale_fill_manual(values = colours, name = NULL,
            breaks = c(config$groups, 'Nonsignificant ASE'),
            labels = c('Significant ASE: Top 1%', 'Significant ASE: Other', 'Nonsignificant ASE')) +
        guides(fill = guide_legend(nrow = 2, byrow = TRUE)) +
        scale_x_discrete(labels = c('Top 1%\npresent', 'Other somatic\nonly'), drop = FALSE) +
        scale_y_continuous(limits = c(0, 112), breaks = seq(0, 100, 25),
            expand = expansion(mult = c(0, 0))) +
        labs(x = 'VAF >5%; gene TSS +/-10 kb', y = 'ASE-tested genes (%)') +
        theme_classic(base_size = 11, base_family = family) +
        theme(legend.position = 'top', legend.text = element_text(size = 9))
    if (manuscript) {
        # The PNG uses one significant-ASE colour for both exposure groups.
        colours <- c('Score >=4 present' = '#6BA29F', 'Other somatic only' = '#6BA29F',
            'Nonsignificant ASE' = 'grey80')
        p <- p + scale_fill_manual(values = colours, name = NULL,
            breaks = c('Score >=4 present', 'Nonsignificant ASE'),
            labels = c('Significant', 'Nonsignificant')) +
            scale_x_discrete(labels = c('Prioritized\nvariants', 'Other variants'), drop = FALSE) +
            labs(x = NULL, y = 'ASE-events (%)') +
            guides(fill = guide_legend(ncol = 1)) +
            theme(legend.position = 'right', axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1))
    }
    p
}

save_panel(make_ase_panel(as.data.table(figure_data$c$summary),
    as.data.table(figure_data$c$test)), 'c', 4.2, 4.2)

#%% ------------------------ 4. Predicted RNA locus and ETV7 motif, panel d
variant <- list(chrom = 'chr3', pos = 38039168L, ref = 'G', alt = 'A')
variant_color <- '#902222'
base_colors <- c(A = '#69AE6A', C = '#3A71A4', G = '#E59525', T = '#902222')
signal_bin_bp <- 32L
display_end <- 38050000L
track_theme <- function() {
    theme_classic(base_size = 11, base_family = plot_family) +
        theme(plot.margin = margin(4, 4, 3, 4),
              plot.title = element_text(size = 11, face = "bold"),
              axis.title.y = element_text(size = 9),
              axis.text = element_text(size = 8.5))
}

genome_scale <- function(limits, breaks = waiver(), title = NULL) {
    scale_x_continuous(
        limits = limits, breaks = breaks,
        labels = function(x) format(x, big.mark = ",", scientific = FALSE, trim = TRUE),
        expand = expansion(mult = 0), name = title
    )
}

variant_line <- function() {
    geom_vline(xintercept = variant$pos, color = variant_color,
               linewidth = 0.45, linetype = "dashed")
}

plot_rna_track <- function(data) {
    region <- copy(data$signal)
    region[, `:=`(left = pmax(start - 0.5, data$locus_limits[1L]),
                  right = pmin(end + 0.5, data$locus_limits[2L]))]
    delta_limit <- max(abs(region$delta))
    if (delta_limit == 0) delta_limit <- 0.001
    ggplot(region) +
        geom_hline(yintercept = 0, color = "grey65", linewidth = 0.25) +
        geom_rect(aes(xmin = left, xmax = right, ymin = pmin(0, delta),
                      ymax = pmax(0, delta)), fill = data$skin_color, color = NA) +
        scale_y_continuous(limits = c(-1, 1) * delta_limit * 1.08,
                           breaks = c(-1, 0, 1) * delta_limit,
                           labels = function(x) format(signif(x, 2), trim = TRUE,
                                                       scientific = FALSE),
                           expand = expansion(mult = 0)) +
        variant_line() + genome_scale(data$locus_limits) +
        labs(y = "RNA-seq\nALT - REF") + track_theme() +
        theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
              axis.line.x = element_blank())
}

plot_genes <- function(data, limits, show_axis = TRUE) {
    genes <- copy(data$genes[end >= limits[1L] & start <= limits[2L]])
    genes[, `:=`(left = pmax(start, limits[1L]), right = pmin(end, limits[2L]))]
    genes[, label_x := (left + right) / 2]
    genes[, label_hjust := fifelse(label_x < limits[1L] + 0.12 * diff(limits), 0,
                                   fifelse(label_x > limits[2L] - 0.12 * diff(limits), 1, 0.5))]
    # Arrows follow the MANE Select transcript strand; the model is clipped to this view.
    if (nrow(genes) == 1L) genes[, lane := 1L]
    exons <- merge(data$exons[, .(gene_id, start, end)], genes[, .(gene_id, lane)], by = "gene_id")
    exons <- exons[end >= limits[1L] & start <= limits[2L]]
    exons[, `:=`(left = pmax(start - 0.5, limits[1L]), right = pmin(end + 0.5, limits[2L]))]
    arrow_rows <- genes[, {
        n_arrows <- max(1L, floor((right - left) / (diff(limits) / 12)))
        xpos <- seq(left, right, length.out = n_arrows + 2L)[seq_len(n_arrows) + 1L]
        arrow_span <- min(diff(limits) / 150, (right - left) / 4)
        .(x = xpos, xend = xpos + ifelse(strand == "+", 1, -1) * arrow_span)
    }, by = .(gene_id, lane)]
    p <- ggplot() +
        geom_segment(data = genes, aes(x = left, xend = right, y = lane, yend = lane),
                     color = "grey35", linewidth = 0.35) +
        geom_segment(data = arrow_rows, aes(x = x, xend = xend, y = lane, yend = lane),
                     arrow = grid::arrow(length = grid::unit(0.045, "in")),
                     color = "grey35", linewidth = 0.3) +
        geom_rect(data = exons, aes(xmin = left, xmax = right, ymin = lane - 0.14,
                                    ymax = lane + 0.14), fill = "grey25", color = NA) +
        geom_text(data = genes, aes(x = label_x, y = lane + 0.33, label = gene_name,
                                   hjust = label_hjust),
                  family = plot_family, fontface = "italic", size = 3) +
        variant_line() + genome_scale(
            limits,
            breaks = seq(ceiling(limits[1L] / 10000) * 10000,
                         floor(limits[2L] / 10000) * 10000, by = 10000),
            title = "chr3 position\n(GRCh38, bp)"
        ) +
        scale_y_continuous(limits = c(0.6, max(genes$lane) + 0.72)) +
        labs(y = NULL) + track_theme() +
        theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
              axis.line.y = element_blank(),
              axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1))
    if (!show_axis) p <- p + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())
    p
}

etv7_logo_glyphs <- function(etv7) {
    # Extract vector glyphs through the public seqLogo drawing interface.
    logo_grob <- grid::grid.grabExpr(seqLogo::seqLogo(
        etv7$ppm, ic.scale = TRUE, xaxis = FALSE, yaxis = FALSE, fill = base_colors
    ))
    polygons <- Filter(function(x) inherits(x, "polygon"), logo_grob$children)
    stopifnot(length(polygons) == 1L)
    glyphs <- polygons[[1L]]
    data.table(
        x = as.numeric(glyphs$x) + 0.5, y = as.numeric(glyphs$y),
        polygon_id = glyphs$id, fill = glyphs$gp$fill[glyphs$id]
    )
}

plot_motif_logo <- function(data) {
    glyphs <- etv7_logo_glyphs(data$etv7)
    ggplot(glyphs) +
        annotate("rect", xmin = data$etv7$variant_position - 0.5,
                 xmax = data$etv7$variant_position + 0.5, ymin = 0, ymax = 2.08,
                 fill = "grey93", color = variant_color, linewidth = 0.3,
                 linetype = "dashed") +
        geom_polygon(aes(x, y, group = polygon_id, fill = fill), color = NA) +
        scale_fill_identity() +
        annotate("text", x = data$etv7$variant_position, y = 2.35, label = "G>A",
                 color = variant_color, family = plot_family, size = 3) +
        scale_x_continuous(limits = c(0.4, 11.6), breaks = seq_len(11),
                           labels = data$etv7$sequence$ref,
                           expand = expansion(mult = 0)) +
        scale_y_continuous(limits = c(0, 2.6), breaks = c(0, 1, 2),
                           expand = expansion(mult = 0)) +
        labs(x = "Motif sequence\n(chr3:38,039,164-38,039,174)",
             y = "Information (bits)", title = expression(italic(ETV7)~"(MA1708.1)")) +
        track_theme() + theme(axis.title.x = element_text(size = 7),
                              plot.title = element_text(size = 9))
}

make_locus_figure <- function(data) {
    genes <- plot_genes(data, data$locus_limits)
    motif_row <- plot_motif_logo(data)
    footer <- paste(
        sprintf("AlphaGenome RNA-seq ALT - REF (normalized read signal); 1 Mb context; %d bp source-bin means.",
                signal_bin_bp),
        sprintf("GENCODE v47 MANE Select: %s; transcript model cropped at chr3:%s.",
                data$genes$transcript_id,
                format(display_end, big.mark = ",", scientific = FALSE, trim = TRUE)),
        sep = " "
    )
    footer <- paste(strwrap(footer, width = 34), collapse = "\n")
    wrap_plots(plot_rna_track(data), genes, motif_row, ncol = 1,
               heights = c(2.0, 0.85, 1.6)) +
        plot_annotation(
            title = "Skin not sun exposed\nsuprapubic: ALT - REF",
            caption = footer,
            theme = theme(
                plot.title = element_text(family = plot_family, size = 9, face = "bold"),
                plot.caption = element_text(family = plot_family, size = 8, hjust = 0),
                plot.margin = margin(7, 8, 7, 8)
            )
        )
}

make_manuscript_locus <- function(data) {
    for (name in c('genes', 'exons', 'motifs', 'sequence', 'signal'))
        data[[name]] <- as.data.table(data[[name]])
    data$etv7$sequence <- as.data.table(data$etv7$sequence)
    logo <- plot_motif_logo(data)
    # Keep the complete vector glyph polygons and highlighted variant column.
    logo$layers <- Filter(function(layer) !inherits(layer$geom, 'GeomText'), logo$layers)
    logo <- logo + labs(x = NULL, y = NULL) + theme_void(base_family = plot_family) +
        theme(plot.title = element_text(size = 11, hjust = .5), plot.margin = margin(0, 8, 0, 8))
    rna <- plot_rna_track(data) +
        annotate('text', x = variant$pos + diff(data$locus_limits) * .03,
            y = max(abs(data$signal$delta)) * 1.03, label = 'chr3:38,039,168:G>A',
            hjust = 0, colour = variant_color, size = 3.1, family = plot_family) +
        labs(y = 'AlphaGenome prediction\nfor RNA-seq (ALT - REF)') +
        theme(axis.title.y = element_text(size = 10))
    genes <- plot_genes(data, data$locus_limits) +
        genome_scale(data$locus_limits, breaks = c(38040000, 38045000), title = 'chr3') +
        theme(axis.text.x = element_text(angle = 0), axis.title.x = element_text(size = 11))
    # The author montage places the motif above the linked genomic tracks.
    (logo / rna / genes) + plot_layout(heights = c(.8, 1.8, .8))
}
save_panel(make_manuscript_locus(figure_data$d), 'd', 5, 4.8)

#%% ------------------------ 5. Normalized dual-luciferase activity, panel e
# REF=(1,1,1); ALT is the workbook H8/H15/H23 snapshot.
# The stored two-sided paired t-test uses three independent experiments.
make_luciferase_panel <- function(data) {
    experiments <- as.data.table(data$experiments)
    summary <- as.data.table(data$summary)
    groups <- data$groups
    group_colours <- setNames(c('grey80', '#6BA29F'), data$groups)
    p_value <- data$test$p_value

    points <- copy(experiments)
    bars <- copy(summary)
    points[, x := match(group, groups)]
    bars[, x := match(group, groups)]
    ymax <- max(bars$mean + bars$sd, points$activity)
    bracket_y <- ymax * 1.12
    p_label <- sprintf('P = %#.3g', p_value)
    p <- ggplot() +
        geom_col(data = bars, aes(x, mean, fill = group), width = .6, colour = NA) +
        geom_errorbar(data = bars, aes(x, ymin = pmax(0, mean - sd), ymax = mean + sd),
            width = .15, linewidth = .45) +
        geom_point(data = points, aes(x, activity), shape = 16,
            position = position_jitter(width = .10, height = 0, seed = 9168),
            size = 2.1, colour = 'black') +
        annotate('segment', x = 1, xend = 2, y = bracket_y, yend = bracket_y,
            linewidth = .4) +
        annotate('segment', x = c(1, 2), xend = c(1, 2), y = bracket_y,
            yend = bracket_y - ymax * .025, linewidth = .4) +
        annotate('text', x = 1.5, y = bracket_y + ymax * .09, label = p_label,
            size = 3.3, family = plot_family, lineheight = 1.1) +
        scale_fill_manual(values = group_colours, guide = 'none') +
        scale_shape_manual(values = c(16, 17, 15), guide = 'none') +
        scale_x_continuous(breaks = 1:2, labels = c('Wild-type','Mutant'), limits = c(.5, 2.5)) +
        scale_y_continuous(limits = c(0, ymax * 1.33),
            labels = function(x) format(x, scientific = FALSE, trim = TRUE),
            expand = expansion(mult = c(0, 0))) +
        labs(x = NULL, y = 'Relative luciferase activity') +
        theme_classic(base_size = 11, base_family = plot_family)
    p
}
save_panel(make_luciferase_panel(figure_data$e), 'e', 3.8, 3.5)


#%% ------------------------ 6. Tissue-by-gene mutation-type heatmap, panel f
draw_tissue_heatmap <- function(version = 'type', manuscript = TRUE) {
    count_mat <- figure_data$f$count_matrix
    type_mat <- figure_data$f$type_matrix
    tissue_order <- rownames(count_mat)
    tissue_row_labels <- format_tissue_name(tissue_order)
    if (!manuscript) tissue_row_labels <- paste0(tissue_row_labels, '    ')
    tissue_colours <- figure_data$a$tissue_palette
    colours <- c(Missense = '#B23648', Nonsense = '#3A71A4',
        Splicing = '#E59525', Synonymous = '#CCD1D1', 'multiple hits' = '#69AE6A')
    colours <- colours[names(colours) %in% unique(as.vector(type_mat))]
    max_count <- max(count_mat)
    point_diameter <- function(n) 3.6 * sqrt(n / max_count)
    out <- file.path(image_dir, 'Figure5f.pdf')
    pdf(out, width = (5 * ncol(count_mat) + 105) / 25.4,
        height = max(5 * nrow(count_mat) + 40, 100) / 25.4,
        family = plot_family, useDingbats = FALSE)
    on.exit(dev.off(), add = TRUE)
    ht <- Heatmap(count_mat, name = "Mutations",
      col = circlize::colorRamp2(c(0, max_count), c("white", "black")),
      rect_gp = gpar(type = "none"), show_heatmap_legend = FALSE,
      cell_fun = function(j, i, x, y, width, height, fill) {
        n <- count_mat[i, j]
        colour <- if (n == 0L) "white" else unname(colours[type_mat[i, j]])
        grid.rect(x, y, width, height,
          gp = gpar(fill = if (version == "dots") "white" else colour,
            col = "#D9D9D9", lwd = 0.4))
        if (version == "dots" && n > 0L) {
          grid.circle(x, y, r = unit(point_diameter(n) / 2, "mm"),
            gp = gpar(fill = colour, col = NA))
        }
        if (version == "numbers" && n > 1L) {
          luminance <- sum(col2rgb(colour) / 255 * c(0.2126, 0.7152, 0.0722))
          grid.text(n, x, y, gp = gpar(fontfamily = plot_family, fontsize = 8,
            col = if (luminance < 0.55) "white" else "black"))
        }
      },
      cluster_rows = FALSE, cluster_columns = FALSE,
      row_labels = tissue_row_labels,
      row_names_side = "left", row_names_gp = gpar(fontfamily = plot_family, fontsize = 8),
      row_names_max_width = unit(65, "mm"),
      column_names_gp = gpar(fontfamily = plot_family, fontsize = 10, fontface = "italic"), column_names_rot = 90,
      column_names_max_height = unit(35, "mm"),
      width = unit(5 * ncol(count_mat), "mm"), height = unit(5 * nrow(count_mat), "mm"))
    legend_labels <- names(colours)
    if (manuscript) legend_labels[legend_labels == 'multiple hits'] <- 'Multiple hits'
    type_legend <- Legend(title = if (manuscript) NULL else 'Mutation type', labels = legend_labels,
      direction = if (manuscript) 'horizontal' else 'vertical', nrow = if (manuscript) 1L else NULL,
      type = if (version == "dots") "points" else "grid", pch = 16,
      legend_gp = gpar(fill = colours, col = colours),
      title_gp = gpar(fontfamily = plot_family, fontsize = 9), labels_gp = gpar(fontfamily = plot_family, fontsize = 8))
    legends <- list(type_legend)
    if (version == "dots") {
      breaks <- sort(unique(c(1L, as.integer(round(max_count / 2)), max_count)))
      legends <- c(legends, list(Legend(title = "Mutation count", labels = breaks,
        type = "points", pch = 16, size = unit(point_diameter(breaks), "mm"),
        legend_gp = gpar(col = "black"), title_gp = gpar(fontfamily = plot_family, fontsize = 9),
        labels_gp = gpar(fontfamily = plot_family, fontsize = 8))))
    }
    draw(ht, heatmap_legend_list = legends, heatmap_legend_side = if (manuscript) "top" else "right",
      padding = unit(c(4, 4, 4, 4), "mm"))

    if (!manuscript) decorate_row_names('Mutations', {
        grid.circle(x = unit(1, 'npc') - unit(1, 'mm'),
            y = unit((rev(seq_along(tissue_order)) - .5) / length(tissue_order), 'npc'),
            r = unit(.65, 'mm'), gp = gpar(fill = unname(tissue_colours[tissue_order]), col = NA))
    })
    invisible(out)
}
draw_tissue_heatmap()

#%% ------------------------ 7. Saved SCIFER probabilities and shared gene labels, panel g
probability_data <- as.data.table(figure_data$g$data)
probability_data[, tissue := factor(tissue, levels = figure_data$g$tissue_order)]
probability_gene_labels <- as.data.table(figure_data$g$labels)
probability_label_segments <- as.data.table(figure_data$g$segments)
probability_axis <- as.data.table(figure_data$g$axis)
probability_axis[, tissue_display := format_tissue_name(tissue)]
probability_boundaries <- figure_data$g$boundaries
tissue_colours <- figure_data$g$tissue_palette
# The manuscript defines selection at posterior probability 0.75.
probability_cutoff <- 0.75
p_probability <- ggplot(probability_data,aes(sample_x,selection_probability,colour=tissue))+
 geom_vline(xintercept=probability_boundaries,linetype='dashed',colour='grey75',linewidth=.3)+
 geom_hline(yintercept=probability_cutoff,linetype='dashed',colour='grey50',linewidth=.3)+
 # Explicit layers: grey placeholders/background first, tissue-coloured points last.
 geom_point(data=probability_data[probability_available==FALSE],aes(y=0),shape=4,size=1.1,colour='grey40')+
 geom_point(data=probability_data[probability_available==TRUE & !has_deleterious_cancer_mutation],
  aes(colour='No deleterious variant in cancer gene',alpha=cancer_mutation_status),shape=16,size=0.8)+
 geom_point(data=probability_data[probability_available==TRUE & has_deleterious_cancer_mutation],
  aes(colour=tissue,alpha=cancer_mutation_status),shape=16,size=0.8)+
 geom_segment(data=probability_label_segments,
 aes(x=sample_x,y=selection_probability,xend=label_x,yend=label_y+.025),
 inherit.aes=FALSE,colour='grey60',linewidth=.25)+
 geom_text(data=probability_gene_labels,aes(x=label_x,y=label_y,label=gene_label),
 inherit.aes=FALSE,fontface='italic',size=2.8,family=plot_family)+
 coord_cartesian(clip='off')+
 scale_colour_manual(values=c(tissue_colours,'No deleterious variant in cancer gene'='grey80'),guide='none')+
 scale_alpha_manual(values=c('Deleterious variant in cancer gene'=1,
 'No deleterious variant in cancer gene'=1),drop=FALSE,name=NULL,
 labels=c('Deleterious variant in cancer gene'='Deleterious variant\nin cancer gene',
 'No deleterious variant in cancer gene'='No deleterious variant\nin cancer gene'))+
 guides(alpha=guide_legend(ncol=1,override.aes=list(colour=c('grey30','grey80'),shape=16,size=2)))+
 scale_x_continuous(breaks=probability_axis$tissue_center,labels=probability_axis$tissue_display,
 expand=expansion(add=1.5))+
 scale_y_continuous(limits=c(0,1.06),breaks=c(0,.25,.5,.75,1),
 labels=function(x)round(x*100),expand=expansion(mult=c(.04,.03)))+
 labs(x=NULL,y='Selection\nprobability (%)')+
 theme_classic(base_size=11,base_family=plot_family)+
 theme(axis.text.x=element_text(size=7,angle=45,hjust=1,vjust=1,margin=margin(t=2)),
 axis.ticks.x=element_blank(),plot.margin=margin(8,8,5,8),
 legend.position='right',legend.justification='left',legend.text=element_text(size=8),
 legend.margin=margin(0,0,0,0),legend.box.spacing=grid::unit(1,'pt'))
for (i in seq_along(p_probability$layers)) {
    if (inherits(p_probability$layers[[i]]$geom, 'GeomPoint'))
        p_probability$layers[[i]]$aes_params$size <- 1.4
}
p_probability <- p_probability + guides(alpha = guide_legend(nrow = 1,
    override.aes = list(colour = c('grey30', 'grey80'), shape = 16, size = 2))) +
    theme(legend.position = 'top', legend.justification = 'center',
        axis.text.x = element_text(size = 9, angle = 45, hjust = 1, vjust = 1))
save_panel(p_probability, 'g', 11.8, 4.1)

#%% ------------------------ 8. Tissue-adjusted selection proportions, panel h
groups <- c('Coding driver present', 'Regulatory driver linked', 'Neither driver')
counts <- as.data.table(figure_data$h$counts)
counts[, joint_driver_group := factor(joint_driver_group, levels = groups)]
d <- melt(counts, id.vars = c('joint_driver_group', 'n_samples'),
    measure.vars = c('n_expanded', 'n_not_expanded'), variable.name = 'status', value.name = 'N')
d[, `:=`(percentage = 100 * N / n_samples,
    status = factor(ifelse(status == 'n_expanded', 'Selected', 'Not selected'), levels = c('Selected', 'Not selected')))]
ann <- as.data.table(figure_data$h$tests)
ann[, `:=`(x = match(target_group, groups), xend = 3,
    y = ifelse(target_group == groups[1L], 119, 109),
    label = sprintf('P = %#.3g', p_value))]
p_e <- ggplot(d, aes(joint_driver_group, percentage, fill = status)) +
    geom_col(width = .65, colour = NA, position = position_stack(reverse = TRUE)) +
    geom_segment(data = ann, aes(x = x, xend = xend, y = y, yend = y), inherit.aes = FALSE, linewidth = .4) +
    geom_segment(data = ann, aes(x = x, xend = x, y = y, yend = y - 2), inherit.aes = FALSE, linewidth = .4) +
    geom_segment(data = ann, aes(x = xend, xend = xend, y = y, yend = y - 2), inherit.aes = FALSE, linewidth = .4) +
    geom_text(data = ann, aes(x = (x + xend) / 2, y = y, label = label),
        inherit.aes = FALSE, vjust = -.5, size = 3.1, family = plot_family) +
    scale_fill_manual(values = c(Selected = '#6BA29F', 'Not selected' = 'grey80'),
        labels = c('Show evidence of selection', 'No evidence of selection')) +
    scale_x_discrete(labels = setNames(c('Deleterious', 'Regulatory', 'Neither'), groups), drop = FALSE) +
    scale_y_continuous(limits = c(0, 128), breaks = seq(0, 100, 25), expand = expansion(mult = c(0, 0))) +
    labs(x = NULL, y = 'Samples (%)', fill = NULL) +
    theme_classic(base_size = 11, base_family = plot_family) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
        legend.position = 'bottom', legend.text = element_text(size = 9)) +
    guides(fill = guide_legend(ncol = 1))
save_panel(p_e, 'h', 3.36, 3.9)

#%% ------------------------ 9. Cancer-tissue VAF groups, panel i
groups <- c('Unmatched cancer gene', 'Non-cancer gene', 'Matched cancer gene')
group_colours <- c('Unmatched cancer gene' = '#e7c798', 'Non-cancer gene' = 'gray',
    'Matched cancer gene' = '#bd5a45')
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

# Refreshed from completed script04 scifer_only outputs; no model refitting here.
stopifnot(identical(figure_data$i$provenance$selection_mode, 'scifer_only'),
    all(figure_data$i$tests$adjustment == 'tissue_log_depth_donor_sample_adjusted'))
save_panel(make_vaf_panel(figure_data$i), 'i', 4.2, 3.8)


# Final output permissions
Sys.chmod(list.files(image_dir, pattern = "[.]pdf$", full.names = TRUE), "0755")
