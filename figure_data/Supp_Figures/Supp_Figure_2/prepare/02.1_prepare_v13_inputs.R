#!/usr/bin/env Rscript
# Consolidate saved plotting inputs and compare the supplied workbook with v13.
suppressPackageStartupMessages({
    library(data.table)
    library(readxl)
})

.script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
figure_dir <- dirname(dirname(normalizePath(.script_file)))
setDTthreads(4L)
script_file <- sub('^--file=', '', grep('^--file=', commandArgs(FALSE), value = TRUE)[1L])
project_dir <- dirname(dirname(normalizePath(script_file)))
analysis_dir <- '/media/dubai/home/zhangyun/2024-2-19-Asian-GTEx/2026-03-30-Somatic'
previous_dir <- commandArgs(TRUE)[1L]
if (is.na(previous_dir)) stop('Supply the archived pre-v13 code directory.')
comparison_dir <- '/media/dubai/home/zhangyun/2024-2-19-Asian-GTEx/2026-10-30-T2T/2026-12-04-compare'
input_dir <- file.path(project_dir, 'input')
validation_dir <- file.path(project_dir, 'validation')
write_input <- function(data, name) {
    path <- file.path(input_dir, paste0(name, '.rds'))
    saveRDS(data, path)
    Sys.chmod(path, '0755')
}

#%% ------------------------ 1. Consolidate sequencing and assembly panels
old_input <- file.path(previous_dir, 'input')
qc <- list(sequencing = readRDS(file.path(old_input, 'Supp_Figure_2.rds')),
    assembly = readRDS(file.path(old_input, 'Extended_Figure1.rds')),
    near_t2t = readRDS(file.path(old_input, 'Supp_Figure_3.rds')))
write_input(qc, 'Supp_Figure_2')

#%% ------------------------ 2. Final validation tables, without donor keys
hifi <- fread(file.path(comparison_dir, 'output/05_plot_blood_hifi_support/support_threshold_summary.tsv'))
pie <- fread(file.path(comparison_dir, 'output/04_plot_DSA_only_validation_pie/pie_counts_without_single_copy.tsv'))
stopifnot(hifi$total_mutations == 6186L, sum(pie$n) == 152L)
write_input(list(hifi = hifi), 'Supp_Figure_3')
write_input(list(pie = pie), 'Supp_Figure_4')
write_input(readRDS(file.path(old_input, 'Supp_Figure_6.rds')), 'Extended_Figure1')

#%% ------------------------ 3. Workbook audit; do not replace a validated universe
workbook <- file.path(analysis_dir, 'Supplementary Data.xlsx')
variants <- as.data.table(suppressWarnings(read_excel(workbook,
    sheet = 'Supplementary Data 2', skip = 2, guess_max = 110000)))
allele_keys <- c('Contig', 'Position', 'Ref', 'Alt')
donor_keys <- c('Donor', allele_keys)
audit <- rbindlist(lapply(c(FALSE, TRUE), function(mito) {
    data <- variants[(Contig == 'chrM') == mito]
    data.table(compartment = if (mito) 'Mitochondrial' else 'Nuclear',
        tissue_observations = nrow(data),
        unique_alleles = nrow(unique(data, by = allele_keys)),
        donor_variants = nrow(unique(data, by = donor_keys)),
        median_observed_vaf = median(data$VAF, na.rm = TRUE))
}))
fwrite(audit, file.path(validation_dir, 'v13_workbook_variant_audit.tsv'), sep = '\t')
paths <- c(file.path(analysis_dir, c('Somatic-mutation-ms_v13.docx',
    'Supplementary Data.xlsx', 'Supplementary Info_v2.docx')),
    file.path(comparison_dir, c('src/05_plot_blood_hifi_support.R',
        'src/04_plot_DSA_only_validation_pie.R',
        'output/05_plot_blood_hifi_support/support_threshold_summary.tsv',
        'output/04_plot_DSA_only_validation_pie/pie_counts_without_single_copy.tsv')))
info <- file.info(paths)
fwrite(data.table(path = paths, bytes = info$size, modified = as.character(info$mtime)),
    file.path(validation_dir, 'v13_sources.tsv'), sep = '\t')
Sys.chmod(list.files(validation_dir, pattern = '^v13_', full.names = TRUE), '0755')
