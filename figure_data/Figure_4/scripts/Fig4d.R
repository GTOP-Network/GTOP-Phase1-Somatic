# Self-contained plotting entry point; input data are bundled beside code.
args0<-commandArgs(trailingOnly=FALSE)
code_file<-normalizePath(sub('^--file=','',grep('^--file=',args0,value=TRUE)[1]))
PACKAGE<-dirname(dirname(normalizePath(code_file)));KEY<-'Fig4d'
input_dir<-file.path(PACKAGE,'input',KEY);out_dir<-PACKAGE;result_dir<-file.path(PACKAGE,'input',KEY)
dir.create(out_dir,recursive=TRUE,showWarnings=FALSE);dir.create(result_dir,recursive=TRUE,showWarnings=FALSE)
source(file.path(PACKAGE,'input/shared/common.R'))
figure_paths<-function(...)list(input=input_dir,output=out_dir,results=result_dir)
.paths<-figure_paths()
suppressPackageStartupMessages({library(data.table); library(ggplot2); library(patchwork)})

root<-input_dir;out<-out_dir
stats <- fread(file.path(root, "matched_control_statistics.csv"))[tissue == "Pooled"]
draws <- fread(file.path(root, "random_deletion_losses.csv"))[tissue == "Pooled"]
support <- fread(file.path(root, "matching_support_summary.csv"))
count_ci <- fread(file.path(root, "count_panel_performance_with_ci.csv"))
pooled_delta <- fread(file.path(root, "count_panel_pooled_differences.csv"))
stopifnot(nrow(stats) == 6L, nrow(draws) == 1200L,
          all(draws[, .N, by = .(group, metric)]$N == 200L),
          nrow(count_ci) == 3L * 9L * 2L)

stats[, q_display := q_BH_6_pooled]

colors <- c(DSA = "#FC7753", Early = "#2A9D8F", Infiltration = "#E1BC29")
labels <- c(DSA = "DSA-unique", Early = "Early development", Infiltration = "Infiltration")
labels_t <- c(Adrenal_Gland = "Adrenal gland", Gallbladder = "Gallbladder", Heart = "Heart",
              Liver = "Liver", Lung = "Lung", Muscle = "Muscle", Pancreas = "Pancreas",
              Skin = "Skin", Whole_Blood = "Whole blood")

one_histogram <- function(group_name, metric_name) {
  s <- stats[group == group_name & metric == metric_name]
  d <- draws[group == group_name & metric == metric_name]
  stopifnot(nrow(s) == 1L, nrow(d) == 200L)
  lim <- range(c(d$loss, s$target_degradation, 0), finite = TRUE)
  pad <- max(diff(lim) * .08, .001)
  ggplot(d, aes(loss)) +
    geom_histogram(bins = 25, fill = "#C8CFD6", colour = "white", linewidth = .2) +
    geom_vline(xintercept = 0, linetype = 2, colour = "#777777", linewidth = .4) +
    geom_vline(xintercept = s$target_degradation, colour = colors[[group_name]], linewidth = .9) +
    coord_cartesian(xlim = lim + c(-pad, pad)) +
    labs(title = if (metric_name == "pearson_r") unname(labels[group_name]) else NULL,
         subtitle = sprintf("BH q = %.3f", s$q_display),
         x = if (metric_name == "pearson_r") "Pearson's r decrease" else "MAE increase (years)",
         y = "Frequency") +
    theme_classic(base_size = 10) +
    theme(plot.title = element_text(face = "plain", colour = "black", size = 11),
          plot.subtitle = element_text(face = "plain", colour = "black", size = 8.5),
          axis.title = element_text(face = "plain", colour = "black", size = 9.5),
          axis.text = element_text(face = "plain", colour = "black", size = 9),
          plot.margin = margin(6, 7, 5, 7))
}

count_comparison <- function(group_name) {
  d <- copy(count_ci)[group == group_name & tissue != "Pooled"]
  delta <- copy(pooled_delta)[group == group_name]
  stopifnot(nrow(d) == 18L, nrow(delta) == 2L)
  wide <- dcast(d, tissue ~ scenario, value.var = "pearson_r")
  order_t <- wide[order(Count_target - Full, tissue), tissue]
  d[, tissue := factor(tissue, levels = order_t)]
  d[, scenario := factor(scenario, levels = c("Full", "Count_target"))]
  cols <- c(Full = "#212F6B", Count_target = colors[[group_name]])
  make_panel <- function(metric, lo, hi, y_label) {
    metric_name <- metric
    z <- copy(d)[, `:=`(value = get(metric), lower = get(lo), upper = get(hi))]
    a <- delta[metric == metric_name]
    span <- diff(range(c(z$lower, z$upper), finite = TRUE))
    low <- min(z$lower, na.rm = TRUE); high <- max(z$upper, na.rm = TRUE)
    ylim <- if (metric == "pearson_r") c(low - .18 * span, high + .05 * span) else c(0, high * 1.08)
    ytext <- if (metric == "pearson_r") low - .06 * span else .14 * high
    annotation <- sprintf("Overall Delta %s = %+.3f", if (metric == "pearson_r") "r" else "MAE", a$delta)
    ggplot(z, aes(tissue, value, colour = scenario, group = scenario)) +
      geom_ribbon(aes(ymin = lower, ymax = upper, fill = scenario), colour = NA, alpha = .14, show.legend = FALSE) +
      geom_line(linewidth = .65) + geom_point(size = 1.8) +
      scale_colour_manual(values = cols, labels = c("Full", "VAF-matched target deletion"), drop = FALSE) +
      scale_fill_manual(values = cols, drop = FALSE) +
      scale_x_discrete(labels = labels_t, drop = FALSE) +
      scale_y_continuous(limits = ylim, expand = expansion(mult = 0)) +
      annotate("text", x = length(order_t), y = ytext, label = annotation, hjust = 1, size = 2.8, colour = "black") +
      labs(x = NULL, y = y_label, colour = NULL) +
      theme_classic(base_size = 9.5) +
      theme(axis.title = element_text(face = "plain", colour = "black", size = 9.5),
            axis.text = element_text(face = "plain", colour = "black", size = 8.5),
            axis.text.x = element_text(face = "plain", colour = "black", size = 8.5, angle = 35, hjust = 1),
            axis.ticks.x = element_line(colour = "black"),
            legend.position = "bottom", legend.text = element_text(face = "plain", colour = "black", size = 8),
            legend.key.width = grid::unit(11, "pt"), legend.margin = margin(0, 0, 0, 0),
            plot.margin = margin(5, 6, 3, 6))
  }
  pr <- make_panel("pearson_r", "pearson_ci_low", "pearson_ci_high", "Pearson's r") +
    labs(title = unname(labels[group_name])) +
    theme(plot.title = element_text(face = "plain", colour = "black", size = 11))
  pm <- make_panel("mae", "mae_ci_low", "mae_ci_high", "MAE (years)") + theme(legend.position="none")
  wrap_plots(pr, pm, ncol = 1, heights = c(1,1))
}


labels['DSA']<-''
left <- count_comparison('DSA')
metrics <- c('pearson_r', 'mae')
plots <- list()
for (index in 2L) {
  metric <- metrics[index]
  annotation_x <- mean(range(c(draws$loss[draws$group=='DSA' & draws$metric==metric],stats$target_degradation[stats$group=='DSA' & stats$metric==metric],0)))
  p_value <- stats$empirical_p[stats$group == 'DSA' & stats$metric == metric]
  p_label <- if (p_value < 0.005) 'italic(P)~"< 0.005"' else sprintf('italic(P)~"= %#.2g"', p_value)
  right <- one_histogram('DSA', metric) + labs(title = NULL, subtitle = NULL) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.20))) +
    annotate('text', x = annotation_x, y = Inf, label = p_label, parse = TRUE, hjust = 0.5, vjust = 1.3, size = 3) +
    theme(plot.margin = margin(6, 16, 5, 7))
  left_panel <- left[[index]]
  if (index == 1L) {
    left_panel <- left_panel + theme(legend.position = 'top') +
      scale_colour_manual(values = c(Full = '#212F6B', Count_target = colors[['DSA']]),
                          labels = c('Full', 'DSA-uniq variants deletion'), drop = FALSE)
  }
  plots <- c(plots, list(left_panel, free(right, side = 'b', type = 'space')))
  standalone_left <- left_panel
  if (index == 2L) {
    standalone_left <- standalone_left + theme(legend.position = 'top') +
      scale_colour_manual(values = c(Full = '#212F6B', Count_target = colors[['DSA']]),
                          labels = c('Full', 'DSA-uniq variants deletion'), drop = FALSE)
  }
  comparison <- dcast(count_ci[group == 'DSA' & tissue != 'Pooled'],
                      tissue ~ scenario, value.var = metric)
  comparison[, degradation := if (metric == 'pearson_r') Full - Count_target else Count_target - Full]
  setorder(comparison, -degradation, tissue)
  standalone_left <- standalone_left +
    scale_x_discrete(limits = comparison$tissue, labels = labels_t, drop = FALSE)
  pdf(file.path(out, 'Fig4d.pdf'), width = 5.8, height = 2.4, bg = 'white')
  print(wrap_plots(standalone_left, free(right, side = 'b', type = 'space'),
                   ncol = 2, widths = c(1.1, .9)))
  dev.off()
}
