#!/usr/bin/env Rscript

#==============================================#
# Representative SCIFER model fits
# Supplementary Figure 24
#==============================================#

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(ggrepel)
})

script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
figure_dir <- dirname(dirname(normalizePath(script_file)))
figure_data <- readRDS(file.path(figure_dir, "input", "Figure5_related_Supp_Figure_2.rds"))

fit_plot <- function(sample_fit) {
    prediction <- as.data.table(sample_fit$prediction)
    driver <- as.data.table(sample_fit$driver)
    p <- ggplot(prediction, aes(x = 1/VAF, y = mean.data, ymin = mean.data - sd.data, ymax = mean.data + 
        sd.data))
    if (!is.null(sample_fit$clone_interval) && nrow(sample_fit$clone_interval)) {
        p <- p + annotate("rect", xmin = sample_fit$clone_interval$xmin, xmax = sample_fit$clone_interval$xmax, 
            ymin = sample_fit$clone_interval$ymin, ymax = sample_fit$clone_interval$ymax, fill = "grey30", 
            alpha = 0.28, color = "grey30", linewidth = 0)
    }
    p <- p + geom_ribbon(aes(ymin = min.model, ymax = max.model, fill = "Model"), alpha = 0.62, colour = NA) + 
        geom_pointrange(aes(color = "Data"), linewidth = 0.25, shape = 16, size = 0.2)
    if (nrow(driver)) {
        p <- p + geom_segment(data = driver, aes(x = inverse_CI_lower_plot, xend = inverse_CI_upper_plot, 
            y = annotation_y, yend = annotation_y, color = tissue_distribution), linewidth = 1, inherit.aes = FALSE, 
            show.legend = FALSE) + geom_point(data = driver, aes(x = inverse_VAF, y = annotation_y, color = tissue_distribution), 
            shape = 16, size = 2.8, inherit.aes = FALSE, show.legend = TRUE) + ggrepel::geom_text_repel(data = driver[label_gene == 
            TRUE], aes(x = gene_label_x, y = annotation_y, label = mutation_label), color = "black", 
            angle = 0, hjust = 0, vjust = 0.5, size = 3.5, direction = "y", box.padding = 0.25, point.padding = 0.15, 
            min.segment.length = 0, max.overlaps = Inf, seed = 20260724, inherit.aes = FALSE, show.legend = FALSE)
    }
    p + scale_fill_manual(values = c(Model = "mediumpurple1"), name = NULL) + scale_color_manual(values = c(Data = "#4D4D4D", 
        `Single tissue` = "#D7301F", `Tissue share` = "#2166AC"), breaks = c("Data", "Single tissue", 
        "Tissue share"), limits = c("Data", "Single tissue", "Tissue share"), drop = FALSE, name = "Tissue distribution") + 
        scale_y_continuous(name = "Cumulative number of somatic variants") + scale_x_continuous(name = "VAF", 
        breaks = sample_fit$x_breaks, labels = sample_fit$x_labels) + coord_cartesian(xlim = sample_fit$x_limits, 
        ylim = sample_fit$y_limits) + theme_classic() + labs(title = sample_fit$title, subtitle = sample_fit$subtitle) + 
        theme(plot.title = element_text(face = "bold", size = 13), plot.subtitle = element_text(size = 11))
}

# Supplementary Figure 24a-d ---------------------------------------------
panel_letters <- letters[seq_along(figure_data$fits)]
for (i in seq_along(figure_data$fits)) {
  output_file <- file.path(figure_dir, paste0("Supp_Figure_24", panel_letters[i], ".pdf"))
  grDevices::pdf(output_file, width = 5, height = 3.5, onefile = TRUE)
  grid::grid.newpage()
  print(fit_plot(figure_data$fits[[i]]), vp = grid::viewport(x=0.5,y=0.5,width=0.98,height=0.98), newpage=FALSE)
  grDevices::dev.off()
}
