#!/usr/bin/env Rscript
# Export completed CNA plotting results; no model fitting or variant calling.
suppressPackageStartupMessages(library(data.table))
script_file <- sub('^--file=', '', grep('^--file=', commandArgs(FALSE), value = TRUE)[1L])
project_dir <- dirname(dirname(normalizePath(script_file)))
source_dir <- Sys.getenv("EXT1_SOURCE_DIR")
if (!nzchar(source_dir)) stop("Set EXT1_SOURCE_DIR to the upstream 2026-10-17-mCAs_WGS directory")
input_dir <- file.path(project_dir, 'input')
validation_dir <- file.path(project_dir, 'validation')
manifest <- list()
read_final <- function(path, ...) {
    path <- normalizePath(path, mustWork = TRUE)
    manifest[[length(manifest) + 1L]] <<- data.table(path = path,
        bytes = file.info(path)$size, modified = as.character(file.info(path)$mtime))
    fread(path, ...)
}

.script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
figure_dir <- dirname(dirname(normalizePath(.script_file)))

#%% ------------------------ 1. Final circos event geometry
circos_dir <- file.path(source_dir, 'output/14_mca_chromosome_tissue_circos')
events <- read_final(file.path(circos_dir, 'circos_event_intervals.tsv'))
tracks <- read_final(file.path(circos_dir, 'circos_tissue_tracks.tsv'))
counts <- read_final(file.path(circos_dir, 'tissue_event_state_counts.tsv'))
bands <- read_final(file.path(source_dir, 'input/mCAs_WGS_artifacts/hg38.cytoBand.txt.gz'),
    header = FALSE, col.names = c('chr','start','end','band','stain'))
bands[, chr := sub('^chr', '', chr)]
bands <- bands[chr %chin% as.character(1:22)]
chromosomes <- bands[, .(length = max(end)), by = chr]
chromosomes[, index := as.integer(chr)]
setorder(chromosomes, index)
centromeres <- bands[stain == 'acen', .(start = min(start), end = max(end)), by = chr]
stopifnot(identical(chromosomes$index, 1:22),
    sum(tracks$n_events) == nrow(events),
    sum(counts$n_events) == nrow(events))
a <- list(events = events, bands = bands, chromosomes = chromosomes,
    centromeres = centromeres, tracks = tracks, event_counts = counts)

#%% ------------------------ 2. Saved age-model points, predictions and tests
age_dir <- file.path(source_dir, 'output/11_mca_age_tissue_plots')
points <- read_final(file.path(age_dir, 'age_plot_data.tsv'))
predictions <- read_final(file.path(age_dir, 'age_predictions.tsv'))
tests <- read_final(file.path(age_dir, 'age_associations.tsv'))
endpoints <- c(b = 'autosomal_median_cf', c = 'LOY_cf')
age_panels <- lapply(endpoints, function(name) {
    data <- points[endpoint == name, .(age_years, tissue, value)]
    prediction <- predictions[endpoint == name, .(age_years, fit, lower, upper)]
    result <- tests[endpoint == name,
        .(p_age, n_samples, n_donors, n_tissues, status, singular)]
    stopifnot(nrow(result) == 1L, result$status == 'fitted',
        result$n_samples == nrow(data), nrow(prediction) > 0L,
        all(is.finite(data$value)), all(is.finite(prediction$fit)))
    list(data = data, prediction = prediction, result = result)
})
figure_data <- c(list(a = a), age_panels)

#%% ------------------------ 3. Export minimal final input and source manifest
# Points retain age and tissue only; no donor/sample identifiers or ID mapping.
dir.create(input_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(validation_dir, recursive = TRUE, showWarnings = FALSE)
input_file <- file.path(input_dir, 'Extended_Figure1.rds')
# Preserve the independently prepared author-supplied mtDNA panels a-c.
if (file.exists(input_file)) {
    previous <- readRDS(input_file)
    if (!is.null(previous$mito)) figure_data$mito <- previous$mito
}
saveRDS(figure_data, input_file)
fwrite(rbindlist(manifest), file.path(validation_dir, 'Extended_Figure1_sources.tsv'), sep = '\t')
Sys.chmod(c(input_dir, validation_dir, input_file,
    file.path(validation_dir, 'Extended_Figure1_sources.tsv')), '0755')
