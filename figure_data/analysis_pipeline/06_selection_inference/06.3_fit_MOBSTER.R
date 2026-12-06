#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(data.table); library(mobster)})
args <- commandArgs(TRUE)
out <- args[1]; sample_id <- args[2]
d <- fread(file.path(out, 'selection_variants.tsv'))
d <- d[sample == sample_id & VAF >= 0.01, .(mutation_key, VAF)]
# Apply the peaks cutoff and correct Beta b initialization in this R process.
# Installed package files and the other native initializer behavior are preserved.

configure_mobster_peak_threshold <- function(min_vaf = 0.02) {
    if (length(min_vaf) != 1L || !is.finite(min_vaf) || min_vaf < 0 || min_vaf >= 1) {
        stop("Peak initialization cutoff must be in [0, 1).")
    }
    original <- get(".initializer", envir = asNamespace("mobster"))
    replacement <- original
    n_replaced <- 0L
    n_beta_b <- 0L
    replace_cutoff <- function(expr) {
        if (identical(expr, quote(x.peaks > 0.1))) {
            n_replaced <<- n_replaced + 1L
            return(substitute(x.peaks > cutoff, list(cutoff = min_vaf)))
        }
        if (is.call(expr) && identical(expr[[1L]], quote(tibble::tribble))) {
            for (i in seq_along(expr)) {
                if (!identical(expr[[i]], "b") || i + 2L > length(expr)) next
                value <- expr[[i + 2L]]
                if (identical(value, quote(unlist(beta["a", i]) %>% as.vector))) {
                    expr[[i + 2L]] <- quote(unlist(beta["b", i]) %>% as.vector)
                    n_beta_b <<- n_beta_b + 1L
                } else if (identical(value, quote(unlist(beta["b", i]) %>% as.vector))) {
                    n_beta_b <<- n_beta_b + 1L
                }
            }
        }
        if (is.call(expr) || is.expression(expr)) {
            for (i in seq_along(expr)) expr[i] <- list(replace_cutoff(expr[[i]]))
        }
        expr
    }
    body(replacement) <- replace_cutoff(body(original))
    if (n_replaced != 2L) {
        stop("Unsupported MOBSTER initializer: expected two x.peaks > 0.1 filters.")
    }
    if (n_beta_b != 1L) {
        stop("Unsupported MOBSTER initializer: expected one Beta b parameter entry.")
    }
    assignInNamespace(".initializer", replacement, ns = "mobster")
    function() assignInNamespace(".initializer", original, ns = "mobster")
}

fit_pareto_K0 <- function(vaf, scale_offset = 1e-9) {
    scale <- min(vaf) - scale_offset
    if (!is.finite(scale) || scale <= 0) stop("VAF values are too small for the MOBSTER scale rule.")
    # Match MOBSTER's scale=min(VAF)-1e-9 and Pareto Type-I likelihood.
    # The scale is data-estimated; count both scale and shape in the BIC.
    shape <- length(vaf) / sum(log(vaf / scale))
    if (!is.finite(shape) || shape <= 0) stop("Invalid Pareto shape estimate.")
    structure(list(
        Kbeta = 0L, fit.tail = TRUE, pi = c(Tail = 1), a = numeric(), b = numeric(),
        scale = scale, shape = shape, status = TRUE
    ), class = "mobster_K0_background")
}


model_density <- function(model, vaf) {
    k <- as.integer(model$Kbeta)
    weights <- model$pi
    if (length(k) != 1L || is.na(k) || k < 0L || is.null(names(weights)) ||
        anyDuplicated(names(weights)) || any(!is.finite(weights) | weights < 0) ||
        abs(sum(weights) - 1) > 1e-7) stop("Invalid model dimensions or mixing weights.")
    beta_names <- if (k) intersect(names(model$a), names(weights)) else character()
    if (length(beta_names) != k || (k == 0L && !isTRUE(model$fit.tail))) {
        stop("Model components do not match K.")
    }
    log_components <- matrix(-Inf, nrow = length(vaf), ncol = length(weights),
                             dimnames = list(NULL, names(weights)))
    if (isTRUE(model$fit.tail) && "Tail" %in% names(weights) && weights[["Tail"]] > 0) {
        if (!is.finite(model$shape) || model$shape <= 0 || !is.finite(model$scale) ||
            model$scale <= 0 || any(vaf < model$scale)) stop("Invalid Pareto parameters/support.")
        log_components[, "Tail"] <- log(weights[["Tail"]]) + log(model$shape) +
            model$shape * log(model$scale) - (model$shape + 1) * log(vaf)
    }
    for (component in beta_names) {
        a <- model$a[[component]]
        b <- model$b[[component]]
        if (!is.finite(a) || !is.finite(b) || a <= 0 || b <= 0) stop("Invalid Beta parameters.")
        if (weights[[component]] > 0) {
            log_components[, component] <- log(weights[[component]]) + dbeta(vaf, a, b, log = TRUE)
        }
    }
    # A mixture density is a SUM of weighted densities; use log-sum-exp.
    row_max <- apply(log_components, 1L, max)
    log_density <- row_max + log(rowSums(exp(sweep(log_components, 1L, row_max, "-"))))
    if (any(!is.finite(log_density))) stop("Non-finite mixture likelihood.")
    list(
        NLL = -sum(log_density),
        probabilities = exp(sweep(log_components, 1L, log_density, "-"))
    )
}

reduced_entropy <- function(probabilities, k) {
    # K=0 extends MOBSTER's criterion to the empty Beta set with entropy zero.
    # K=1 has no uncertainty among Beta components, even with a Pareto tail.
    if (k <= 1L) return(0)
    hard_cluster <- colnames(probabilities)[max.col(probabilities, ties.method = "first")]
    beta_probability <- probabilities[
        hard_cluster != "Tail", colnames(probabilities) != "Tail", drop = FALSE
    ]
    if (!nrow(beta_probability)) return(0)
    beta_mass <- rowSums(beta_probability)
    if (any(!is.finite(beta_mass) | beta_mass <= 0)) {
        stop("Invalid Beta probabilities for reduced entropy.")
    }
    beta_probability <- beta_probability / beta_mass
    positive <- beta_probability[beta_probability > 0]
    -sum(positive * log(positive))
}

score_candidate <- function(model, data, model_id, source, verify_saved = FALSE) {
    k <- as.integer(model$Kbeta)
    tail <- isTRUE(model$fit.tail)
    # 2 per Beta, 2 per Pareto, and (number of components - 1) free weights.
    n_parameters <- 2L * k + 2L * as.integer(tail) + k + as.integer(tail) - 1L
    density <- model_density(model, data$VAF)
    if (verify_saved) {
        validate_saved_data(model$data, data)
        if (length(model$NLL) != 1L || !is.finite(model$NLL) ||
            abs(density$NLL - model$NLL) > 1e-7 * max(1, abs(model$NLL))) {
            stop("Saved NLL does not match the reconstructed mixture likelihood.")
        }
    }
    bic <- 2 * density$NLL + n_parameters * log(nrow(data))
    entropy <- reduced_entropy(density$probabilities, k)
    data.table(
        model_id = model_id, source = source, K = k, tail = tail,
        n_parameters = n_parameters, NLL = density$NLL,
        BIC = bic, reduced.entropy = entropy, reICL = bic + entropy,
        AIC = 2 * density$NLL + 2 * n_parameters,
        converged = isTRUE(model$status), valid = TRUE,
        eligible = isTRUE(model$status), selected = FALSE, error_message = ""
    )
}


summary <- data.table(sample = sample_id, status = 'insufficient_data', selected_K = NA_integer_)
if (nrow(d) >= 20L && uniqueN(d$VAF) >= 2L) {
    configure_mobster_peak_threshold(0.02)
    RNGkind('Mersenne-Twister', 'Inversion', 'Rejection')
    fit <- tryCatch(mobster::mobster_fit(
        x = d, description = 'Sample VAF mixture',
        K = 1:3, samples = 5, init = 'peaks', tail = c(TRUE, FALSE),
        epsilon = 1e-10, maxIter = 250, fit.type = 'MM', seed = 12345,
        model.selection = 'reICL', trace = FALSE, parallel = FALSE,
        pi_cutoff = 0.02, N_cutoff = 10
    ), error = function(e) NULL)
    scores <- score_candidate(fit_pareto_K0(d$VAF), d, 'K0', 'Pareto_MLE')
    if (!is.null(fit)) {
        for (i in seq_along(fit$runs)) {
            model <- tryCatch(score_candidate(fit$runs[[i]], d,
                paste0('Beta_', i), 'MOBSTER'), error = function(e) NULL)
            if (!is.null(model)) scores <- rbind(scores, model)
        }
        saveRDS(fit, file.path(out, paste0(sample_id, '.mobster.rds')))
    }
    beta <- scores[eligible & K > 0L]
    if (nrow(beta)) {
        winner <- scores[eligible == TRUE][which.min(reICL)]
        summary[, `:=`(status = 'complete', selected_K = winner$K)]
    } else {
        # A failed/unavailable Beta fit does not establish K=0 support.
        summary[, status := 'alternatives_unavailable']
    }
    fwrite(scores, file.path(out, paste0(sample_id, '.mobster_models.tsv')), sep = '\t')
}
fwrite(summary, file.path(out, paste0(sample_id, '.mobster.tsv')), sep = '\t')

