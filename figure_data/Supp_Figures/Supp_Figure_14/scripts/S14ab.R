script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
package <- dirname(dirname(normalizePath(script)))
source(file.path(package, "shared/sul23_raw_count_pearson.R"))
nuclear <- plot_sul23_pearson(package, "S14a", "nuclear_burden_cohort.tsv",
                             "total_count", "nuclear SNV count", "Nuclear SNV", 300L, 65L,
                             pearson_label = "Pearson r")
mito <- plot_sul23_pearson(package, "S14b", "mitochondrial_burden_cohort.tsv",
                          "Mutation_count", "mtDNA SNV count", "Mito SNV", 294L, 62L,
                          pearson_label = "Pearson r")
combined <- patchwork::wrap_plots(nuclear, mito, nrow = 1L, guides = "collect") &
  ggplot2::guides(colour = ggplot2::guide_legend(nrow = 1L)) &
  ggplot2::theme(
    legend.position = "bottom",
    panel.border = ggplot2::element_blank(),
    strip.background = ggplot2::element_blank(),
    strip.text = ggplot2::element_text(size = 12, face = "plain"),
    axis.line = ggplot2::element_line(colour = "black", linewidth = .35)
  )
out <- file.path(package, "reproduced")
dir.create(out, showWarnings = FALSE)
grDevices::pdf(file.path(out, "S14ab.pdf"), width = 10, height = 3.8, useDingbats = FALSE)
print(combined)
dev.off()
