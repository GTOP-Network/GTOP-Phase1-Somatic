# Supplementary Methods 5.1.1–5.1.3: solid-tissue pair probabilities.
# Cohort sharing, donor blood-sample metadata and variant-level origins are
# upstream/downstream of this model; none is inferred from a missing blood VAF.

.origin_clip <- function(x, lower, upper) pmin(pmax(x, lower), upper)

.origin_key <- function(donor, var_id) {
  if (!length(donor)) return(character())
  donor <- enc2utf8(as.character(donor))
  paste0(nchar(donor, type = "bytes"), ":", donor, enc2utf8(as.character(var_id)))
}

.origin_beta <- function(r, w = NULL) {
  if (is.null(w)) {
    m <- mean(r)
    v <- stats::var(r)
  } else {
    if (sum(w) <= 0) return(NULL)
    w <- w / sum(w)
    m <- sum(w * r)
    v <- sum(w * (r - m)^2)
  }
  mv <- m * (1 - m)
  v <- .origin_clip(v, mv / 31, 0.99 * mv)
  precision <- mv / v - 1
  c(shape1 = m * precision, shape2 = (1 - m) * precision)
}

.origin_common_precision <- function(inf, som) {
  if (is.null(inf) || is.null(som)) return(NULL)
  h <- unname(inf[1] / sum(inf))
  o <- unname(som[1] / sum(som))
  if (h >= o - 0.1) return(NULL)
  precision <- .origin_clip(min(sum(inf), sum(som)), 2, 30)
  list(
    inf = c(shape1 = h, shape2 = 1 - h) * precision,
    som = c(shape1 = o, shape2 = 1 - o) * precision
  )
}

.origin_initialize <- function(r, r_clipped) {
  is_h <- r < 0.60
  is_o <- r > 0.85
  h_default <- c(2, 6)
  o_default <- c(8, 2)
  h <- if (sum(is_h) < 10L) h_default else .origin_beta(r_clipped[is_h])
  o <- if (sum(is_o) < 10L) o_default else .origin_beta(r_clipped[is_o])
  beta <- .origin_common_precision(h, o)
  # The anchor thresholds guarantee separation when both subsets are fitted.
  # A sparse-anchor seed can violate it: restore both seeds and harmonize again.
  if (is.null(beta)) beta <- .origin_common_precision(h_default, o_default)
  c(beta, list(coef = c(stats::qlogis(.origin_clip(mean(is_h), 0.05, 0.90)), 0, 0)))
}

.origin_posterior <- function(y, b, r_clipped, score, model) {
  # Eq. (3) and (6), T = 1. Compute log posterior odds using log densities.
  p <- numeric(length(y))
  eligible <- y <= b
  eta <- model$coef[1] + model$coef[2] * b[eligible] +
    model$coef[3] * score[eligible]
  prior <- .origin_clip(stats::plogis(eta), 0.001, 0.999)
  r <- r_clipped[eligible]
  log_h <- stats::dbeta(r, model$inf[1], model$inf[2], log = TRUE)
  log_o <- stats::dbeta(r, model$som[1], model$som[2], log = TRUE)
  p[eligible] <- .origin_clip(stats::plogis(stats::qlogis(prior) + (log_h - log_o)),
                              1e-6, 1 - 1e-6)
  # y > b retains probability 0; its clipped ratio is eligible for the Beta update.
  p
}

.origin_tissue_profiles <- function(y, tissue, variant) {
  pairs <- stats::aggregate(y, list(tissue = tissue, variant = variant), stats::median)
  tissues <- sort(unique(tissue))
  profiles <- matrix(NA_real_, length(tissues), max(variant),
                     dimnames = list(tissues, NULL))
  profiles[cbind(match(pairs$tissue, tissues), pairs$variant)] <- pairs$x
  profiles
}

.origin_cophenetic <- function(profiles, weights) {
  keep <- weights > 0.1
  if (!any(keep)) return(NULL)
  profiles <- profiles[, keep, drop = FALSE]
  profiles <- profiles[rowSums(!is.na(profiles)) > 0L, , drop = FALSE]
  if (nrow(profiles) < 2L) return(NULL)
  # Eq. (4): fill absent entries only after identifying represented tissues.
  profiles[is.na(profiles)] <- 0
  profiles <- sweep(profiles, 2L, weights[keep], "*")
  d <- matrix(0, nrow(profiles), nrow(profiles),
              dimnames = list(rownames(profiles), rownames(profiles)))
  for (i in seq_len(nrow(profiles) - 1L)) {
    for (j in seq.int(i + 1L, nrow(profiles))) {
      denom <- sum(pmax(profiles[i, ], profiles[j, ]))
      d[i, j] <- d[j, i] <- if (denom > 0) {
        1 - sum(pmin(profiles[i, ], profiles[j, ])) / denom
      } else 1  # No positive VAF in either tissue profile.
    }
  }
  cop <- as.matrix(stats::cophenetic(
    stats::hclust(stats::as.dist(d), method = "average")
  ))
  if (max(cop) <= 1e-8) return(NULL)
  cop / max(cop)
}

.origin_cross_tissue <- function(p, tissue, groups, cop) {
  score <- numeric(length(p))
  if (is.null(cop)) return(score)

  # Eq. (5): self and other rows in the same tissue have distance zero.
  for (idx in groups) {
    idx <- idx[tissue[idx] %in% rownames(cop)]
    if (length(idx) < 2L) next
    distances <- cop[tissue[idx], tissue[idx], drop = FALSE]
    denom <- rowSums(distances)
    usable <- denom > 1e-8
    score[idx[usable]] <- (distances %*% (1 - p[idx]))[usable] / denom[usable]
  }
  score - mean(score)
}

.origin_update <- function(model, r_clipped, p, y, b, score) {
  if (length(p) < 20L) return(model)
  beta <- .origin_common_precision(.origin_beta(r_clipped, p),
                                   .origin_beta(r_clipped, 1 - p))
  if (!is.null(beta)) {
    model$inf <- beta$inf
    model$som <- beta$som
  }

  # The prior regression uses only pairs on or below the VAF diagonal.
  keep <- y <= b
  if (sum(keep) < 20L) return(model)
  design <- cbind(intercept = 1, blood = b[keep], cross_tissue = score[keep])
  varying <- c(TRUE, diff(range(design[, 2L])) > 0, diff(range(design[, 3L])) > 0)
  fit <- suppressWarnings(stats::glm.fit(
    design[, varying, drop = FALSE], p[keep],
    family = stats::quasibinomial(link = "logit")
  ))
  if (fit$converged) {
    target <- numeric(3L)
    target[varying] <- fit$coefficients
    # A predictor may be aliased when the tissue score and blood VAF coincide.
    target[is.na(target)] <- 0
    if (all(is.finite(target))) {
      target[2] <- .origin_clip(target[2], 0, 10)
      target[3] <- .origin_clip(target[3], -2, 0)
      model$coef <- model$coef + 0.25 * (target - model$coef)
    }
  }
  model
}

.origin_pair_call <- function(p) {
  ifelse(is.na(p), "unresolved", ifelse(p >= 0.5, "blood-derived", "below threshold"))
}

run_phylo_em_blood_origin <- function(variant_df, blood_vaf_df) {
  keys <- c("donor", "var_id")
  variant_cols <- c(keys, "tissue", "VAF")
  blood_cols <- c(keys, "vaf_blood")
  check_columns <- function(df, cols, label) {
    if (!is.data.frame(df) || anyDuplicated(names(df)) || !all(cols %in% names(df))) {
      stop(label, " must be a data frame with columns: ", paste(cols, collapse = ", "))
    }
  }
  check_ids <- function(df, cols) {
    for (col in cols) {
      x <- as.character(df[[col]])
      if (anyNA(x) || any(!nzchar(x))) stop(col, " cannot contain missing or empty identifiers")
    }
  }
  check_vaf <- function(x, label, allow_na = FALSE) {
    if (!is.numeric(x) || any(is.nan(x)) || (!allow_na && anyNA(x)) ||
        any(!is.finite(x[!is.na(x)])) || any(x < 0 | x > 1, na.rm = TRUE)) {
      stop(label, " must contain fractions in [0, 1]",
           if (allow_na) " or NA")
    }
  }

  check_columns(variant_df, variant_cols, "variant_df")
  check_columns(blood_vaf_df, blood_cols, "blood_vaf_df")
  if (any(c("vaf_blood", "p_blood_derived", "origin_call") %in% names(variant_df))) {
    stop("variant_df contains reserved output columns")
  }
  check_ids(variant_df, "tissue")
  rows <- as.data.frame(variant_df[variant_df$tissue != "Whole_Blood", , drop = FALSE])
  check_ids(rows, keys)
  check_ids(blood_vaf_df, keys)
  check_vaf(rows$VAF, "VAF")
  check_vaf(blood_vaf_df$vaf_blood, "vaf_blood", allow_na = TRUE)

  blood_key <- .origin_key(blood_vaf_df$donor, blood_vaf_df$var_id)
  if (anyDuplicated(blood_key)) stop("blood_vaf_df must have at most one row per donor and var_id")
  row_key <- .origin_key(rows$donor, rows$var_id)
  rows$vaf_blood <- blood_vaf_df$vaf_blood[match(row_key, blood_key)]

  # No matched positive blood call: the ratio is undefined and the pair is
  # unresolved. Missing blood VAF corresponds to zero only in the logistic
  # expression (Eq. 3), which has no usable posterior for these pairs.
  matched <- !is.na(rows$vaf_blood) & rows$vaf_blood > 0
  rows$p_blood_derived <- rep(NA_real_, nrow(rows))
  diagnostics <- data.frame(iter = integer(), delta = numeric())
  if (!any(matched)) {
    rows$origin_call <- rep("unresolved", nrow(rows))
    return(list(variant_df = rows, mix_params = NULL, diagnostics = diagnostics))
  }

  y <- rows$VAF[matched]
  b <- rows$vaf_blood[matched]
  tissue <- as.character(rows$tissue[matched])
  id <- match(row_key[matched], unique(row_key[matched]))
  groups <- unname(split(seq_along(id), id))
  # Profiles can be cached: only the variant weights change between iterations.
  profiles <- .origin_tissue_profiles(y, tissue, id)
  r <- y / b
  r_clipped <- .origin_clip(r, 1e-4, 1 - 1e-4)
  model <- .origin_initialize(r, r_clipped)
  p <- .origin_posterior(y, b, r_clipped, numeric(length(y)), model)
  delta <- numeric(50L)
  for (i in seq_along(delta)) {
    weights <- vapply(groups, function(idx) 1 - max(p[idx]), numeric(1))
    cop <- .origin_cophenetic(profiles, weights)
    score <- .origin_cross_tissue(p, tissue, groups, cop)
    model <- .origin_update(model, r_clipped, p, y, b, score)
    updated <- .origin_posterior(y, b, r_clipped, score, model)
    delta[i] <- max(abs(updated - p))
    p <- updated
    if (delta[i] < 0.005) break
  }

  rows$p_blood_derived[matched] <- p
  rows$origin_call <- .origin_pair_call(rows$p_blood_derived)
  diagnostics <- data.frame(iter = seq_len(i), delta = delta[seq_len(i)])
  mix_params <- list(inf = model$inf, som = model$som,
                     b0 = model$coef[1], b1 = model$coef[2], b2 = model$coef[3])
  list(variant_df = rows, mix_params = mix_params, diagnostics = diagnostics)
}
