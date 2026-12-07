#!/usr/bin/env Rscript
# Convert SCIFER posterior parameters to clone sizes and selection probabilities.
suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)

# ---- 0. Inputs and the thresholds used by the current analysis ----
args <- commandArgs(TRUE)
if (length(args) != 4L) stop('Usage: Rscript 04.3_summarize_SCIFER_probability.R posterior_dir metadata.tsv samples.txt output_dir')
posterior_dir <- args[1L]
metadata <- fread(args[2L])
samples <- trimws(readLines(args[3L], warn = FALSE))
samples <- samples[nzchar(samples)]
output_dir <- args[4L]
min_prior_size <- 0.001
clone_size_cutoff <- 0.04
selection_probability_cutoff <- 0.75
stopifnot(length(samples) > 0L, !anyDuplicated(samples),
    all(c('sample', 'age_years') %in% names(metadata)), !anyDuplicated(metadata$sample))

# ---- 1. Convert each joint posterior particle to absolute time and selection ----
summarize_sample <- function(sample_id) {
    age <- metadata[sample == sample_id, age_years]
    if (length(age) != 1L || !is.finite(age) || age <= 0) {
        stop('Expected one finite positive age for ', sample_id)
    }
    age_days <- age * 365
    fits <- fread(file.path(posterior_dir, paste0(sample_id, '.posterior.csv')))
    required <- paste0('par_', c('mu', 'offset', 'N', 'delta_exp', 'lambda_ss', 't_s', 's'))
    if (!all(required %in% names(fits))) stop('Missing posterior parameters for ', sample_id)
    n_input <- nrow(fits)
    fits <- fits[complete.cases(fits[, ..required])]
    if (!nrow(fits)) stop('No valid posterior particles for ', sample_id)
    population_size <- 10^fits$par_N
    division_rate <- 10^fits$par_lambda_ss
    max_t_s <- age_days - log(min_prior_size * population_size) / division_rate
    fits[, par_t_s_absolute := par_t_s * max_t_s]
    remaining_time <- age_days - fits$par_t_s_absolute
    min_s <- (division_rate * remaining_time - log(population_size)) /
        (division_rate * remaining_time)
    min_s[!is.finite(min_s) | min_s < 0] <- 0
    max_s <- (division_rate * remaining_time - log(min_prior_size * population_size)) /
        (division_rate * remaining_time)
    fits[, par_s_absolute := min_s + par_s * (max_s - min_s)]
    fits[, size_of_clone := exp(division_rate * (1 - par_s_absolute) * remaining_time) /
        population_size]
    fits[size_of_clone > 1, size_of_clone := 1]
    fits[size_of_clone < 0 | !is.finite(size_of_clone), size_of_clone := NA_real_]

    # ---- 2. Existing convention: unweighted fraction, not sum of pyABC weights ----
    # Preserve the weight column in the original posterior; it is not used here.
    sizes <- fits$size_of_clone[is.finite(fits$size_of_clone)]
    if (!length(sizes)) stop('No finite clone sizes for ', sample_id)
    n_selected <- sum(sizes >= clone_size_cutoff)
    probability <- mean(sizes >= clone_size_cutoff)
    data.table(sample = sample_id, n_input_particles = n_input,
        n_particles = nrow(fits), n_valid_clone_particles = length(sizes),
        n_selection_particles = n_selected,
        selection_probability = probability, selection_percent = 100 * probability,
        classification = if (probability >= selection_probability_cutoff) 'Selection' else 'Neutral',
        clone_size_cutoff = clone_size_cutoff,
        selection_probability_cutoff = selection_probability_cutoff,
        probability_method = 'unweighted_posterior_particle_fraction')
}

# ---- 3. Export probabilities and the corresponding dN/dS sample groups ----
summary <- rbindlist(lapply(samples, summarize_sample))
stopifnot(all(is.finite(summary$selection_probability)),
    all(summary$selection_probability >= 0 & summary$selection_probability <= 1))
groups <- summary[, .(sample,
    selection_group = fifelse(classification == 'Selection', 'Selection', 'Other'))]
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
summary_file <- file.path(output_dir, 'SCIFER_selection_summary.tsv')
groups_file <- file.path(output_dir, 'sample_selection.tsv')
fwrite(summary, summary_file, sep = '\t')
fwrite(groups, groups_file, sep = '\t')
Sys.chmod(c(output_dir, summary_file, groups_file), '0755')
