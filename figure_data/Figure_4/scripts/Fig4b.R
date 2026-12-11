# Self-contained plotting entry point; input data are bundled beside code.
args0<-commandArgs(trailingOnly=FALSE)
code_file<-normalizePath(sub('^--file=','',grep('^--file=',args0,value=TRUE)[1]))
PACKAGE<-dirname(dirname(normalizePath(code_file)));KEY<-'Fig4b'
input_dir<-file.path(PACKAGE,'input',KEY);out_dir<-PACKAGE;result_dir<-file.path(PACKAGE,'input',KEY)
dir.create(out_dir,recursive=TRUE,showWarnings=FALSE);dir.create(result_dir,recursive=TRUE,showWarnings=FALSE)
source(file.path(PACKAGE,'input/shared/common.R'))
figure_paths<-function(...)list(input=input_dir,output=out_dir,results=result_dir)
.paths<-figure_paths()
source(file.path(PACKAGE,'input/shared/tissue_abbreviations.R'))
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})
args<-character();model_dir<-input_dir
scenario_name <- if (length(args)) basename(dirname(model_dir)) else 'keep_tissue_shared'
perf <- fread(file.path(model_dir, 'donor_level_model_summary.csv'))
dat <- fread(file.path(model_dir, 'donor_level_predictions.csv'))
pvals <- fread(file.path(model_dir, 'pearson_r_p_values.csv'))
# Descending donor-level Pearson r; counts are samples/donors.
counts <- dat[, .(n_sample = sum(n_samples), n_donor = uniqueN(donor)), by = tissue]
observed <- dat[, .(r_check = cor(true_age, predicted_age)), by = tissue]
check <- merge(perf, observed, by = 'tissue')
stopifnot(all(abs(check$pearson_r - check$r_check) < 1e-10))
order_t <- perf[order(-pearson_r), as.character(tissue)]
label_t <- setNames(gsub('_', ' ', counts$tissue), counts$tissue)
stopifnot(sum(counts$n_sample) == nrow(fread(file.path(model_dir, 'oof_predictions.csv'))))
fwrite(merge(check[, .(tissue, pearson_r)], counts, by = 'tissue')[order(-pearson_r)],
       file.path(result_dir, 'panel_order_sample_donor_counts.csv'))
perf[, tissue := factor(tissue, levels = order_t)]
dat[, tissue := factor(tissue, levels = order_t)]
stats <- if ('pearson_p' %in% names(perf)) perf else merge(
  perf, pvals[, .(tissue, pearson_p)], by = 'tissue')
stats[, tissue := factor(tissue, levels = order_t)]
stats[, `:=`(
  r_label = sprintf("r = %.2f", pearson_r),
  p_label = sprintf('italic(P)~"= %s"',
                    ifelse(pearson_p < .001, sprintf('%.2g', pearson_p), sprintf('%.3f', pearson_p))),
  mae_label = sprintf('MAE = %.2f y', mae),
  x = 18, y = 75
)]
base_theme <- theme_bw(base_size = 9) + theme(
  panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
  axis.text = element_text(color = 'black', face = 'plain'),
  axis.title = element_text(color = 'black', face = 'plain'),
  plot.title = element_text(face = 'plain'),
  strip.text = element_text(face = 'plain'),
  strip.background = element_rect(fill = 'white'),
  plot.caption = element_text(face = 'plain', size = 7, hjust = 0))
save_pdf <- function(plot, filename, width, height) {
  grDevices::pdf(file.path(out_dir, filename), width = width, height = height)
  print(plot)
  dev.off()
}
note <- '* Muscle refit excluding D141-0087'
palette <- fread(file.path(PACKAGE, "input", "S14b", "tissues.tsv"))
stopifnot(!anyDuplicated(palette$tissue_group), setequal(order_t, palette$tissue_group))
cols <- setNames(palette$colour, palette$tissue_group)
p <- ggplot(dat, aes(true_age, predicted_age)) +
  geom_abline(slope = 1, intercept = 0, linetype = 'dashed', color = 'grey50') +
  geom_smooth(method = 'lm', se = TRUE, color = 'grey25', fill = 'grey70',
              linewidth = 0.5, alpha = 0.35) +
  geom_point(aes(color = tissue), size = 1.4, show.legend = FALSE) +
  geom_text(data = stats, aes(x = x, y = y, label = r_label),
            hjust = 0, size = 2.4, inherit.aes = FALSE) +
  geom_text(data = stats, aes(x = x, y = y - 7.5, label = p_label),
            parse = TRUE, hjust = 0, size = 2.4, inherit.aes = FALSE) +
  geom_text(data = stats, aes(x = x, y = y - 15, label = mae_label),
            hjust = 0, size = 2.4, inherit.aes = FALSE) +
  scale_colour_manual(values = cols, drop = TRUE) +
  facet_wrap(~tissue, ncol = 3, nrow = 3, scales = 'fixed',
             labeller = labeller(tissue = label_t)) +
  coord_cartesian(xlim = c(15, 75), ylim = c(15, 80)) +
  labs(x = 'Chronological age (years)', y = 'Predicted age (years)') +
  theme_bw(base_size = 9) +
  theme(panel.background = element_rect(fill = 'white'),
        panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
        strip.background = element_rect(fill = 'white'), strip.text = element_text(size = 8),
        plot.title = element_text(size = 10, face = 'plain'),
        axis.text = element_text(color = 'black'), axis.title = element_text(color = 'black'))
save_pdf(p, 'Fig4b.pdf', 5.2, 4.7)
cat('Updated donor-level prediction PDF\n')
