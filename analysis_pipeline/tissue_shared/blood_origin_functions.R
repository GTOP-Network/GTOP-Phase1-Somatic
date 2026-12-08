suppressPackageStartupMessages({
  library(VGAM)
  library(dplyr)
  library(tidyr)
  library(data.table)
})

if (!requireNamespace("ape", quietly = TRUE)) {
  stop("Package 'ape' is required")
}

BLOOD_LABEL <- "Whole_Blood"

.make_variant_key <- function(donor, var_id) {
  paste(as.character(donor), as.character(var_id), sep = "||")
}

.fit_beta_mom <- function(x, max_precision = 30) {
  x   <- x[x > 0 & x < 1 & is.finite(x)]
  if (length(x) < 5) return(c(shape1 = 1, shape2 = 10))
  m   <- mean(x);  v <- var(x)
  v   <- pmin(pmax(v, m * (1 - m) / (max_precision + 1)),
              m * (1 - m) * 0.99)
  fac <- pmin(m * (1 - m) / v - 1, max_precision)
  c(shape1 = m * fac, shape2 = (1 - m) * fac)
}

.harmonize_beta_pair <- function(inf_params, som_params,
                                 min_mean_gap = 0.1,
                                 max_precision = 30) {
  inf_mean <- unname(inf_params["shape1"] / sum(inf_params))
  som_mean <- unname(som_params["shape1"] / sum(som_params))
  if (!is.finite(inf_mean) || !is.finite(som_mean) ||
      inf_mean >= som_mean - min_mean_gap) return(NULL)

  shared_precision <- max(
    min(sum(inf_params), sum(som_params), max_precision),
    2
  )
  list(
    inf = c(shape1 = inf_mean * shared_precision,
            shape2 = (1 - inf_mean) * shared_precision),
    som = c(shape1 = som_mean * shared_precision,
            shape2 = (1 - som_mean) * shared_precision)
  )
}

.estimate_mixture_params <- function(df) {
  nb_counts <- df %>%
    filter(tissue != BLOOD_LABEL, !is.na(VAF)) %>%
    group_by(donor, var_id) %>%
    summarise(n_nb = n_distinct(subtissue), .groups = "drop")

  df2 <- df %>%
    filter(tissue != BLOOD_LABEL, !is.na(vaf_blood), vaf_blood > 0.05,
           VAF >= 0, DP > 20) %>%
    left_join(nb_counts, by = c("donor", "var_id")) %>%
    mutate(
      r          = VAF / vaf_blood,
      r_clamped  = pmin(pmax(r, 1e-4), 1 - 1e-4),
      is_inf_anc = (r < 0.60),
      is_som_anc = (r > 0.85)
    )

  inf_r <- df2$r_clamped[df2$is_inf_anc]
  som_r <- df2$r_clamped[df2$is_som_anc]

  if (length(inf_r) < 10) {
    inf_params <- c(shape1 = 2, shape2 = 6)
  } else {
    inf_params <- .fit_beta_mom(inf_r)
    if (inf_params["shape1"] / sum(inf_params) > 0.5) {
      inf_params <- c(shape1 = 2, shape2 = 6)
    }
  }

  if (length(som_r) < 10) {
    som_params <- c(shape1 = 8, shape2 = 2)
  } else {
    som_params <- .fit_beta_mom(pmin(som_r, 0.99))
    if (som_params["shape1"] / sum(som_params) < 0.6) {
      som_params <- c(shape1 = 8, shape2 = 2)
    }
  }

  beta_pair <- .harmonize_beta_pair(inf_params, som_params)
  if (is.null(beta_pair)) {
    inf_params <- c(shape1 = 2, shape2 = 6)
    som_params <- c(shape1 = 8, shape2 = 2)
  } else {
    inf_params <- beta_pair$inf
    som_params <- beta_pair$som
  }

  pi_inf0 <- mean(df2$is_inf_anc, na.rm = TRUE)
  pi_inf0 <- pmin(pmax(pi_inf0, 0.05), 0.90)
  b0      <- qlogis(pi_inf0)
  b1      <- 0

  list(inf = inf_params, som = som_params, pi_inf = pi_inf0, b0 = b0, b1 = b1)
}

.compute_phylo_score <- function(df, em_tree) {
  if (is.null(em_tree)) return(rep(0, nrow(df)))

  cop <- tryCatch(
    as.matrix(stats::cophenetic(em_tree)),
    error = function(e) NULL
  )
  if (is.null(cop)) return(rep(0, nrow(df)))

  dmax <- max(cop, na.rm = TRUE)
  if (dmax < 1e-8) return(rep(0, nrow(df)))
  cop_norm <- cop / dmax

  score <- rep(0, nrow(df))
  idx <- which(df$tissue != BLOOD_LABEL & !is.na(df$p_blood_derived))

  for (i in idx) {
    t_i     <- df$subtissue[i]
    v_i     <- df$var_id[i]
    donor_i <- df$donor[i]

    peers <- df[
      df$var_id  == v_i       &
        df$donor   == donor_i   &
        df$tissue  != BLOOD_LABEL &
        seq_len(nrow(df)) != i  &
        !is.na(df$p_blood_derived),
    ]
    if (nrow(peers) == 0) next

    t_peers <- peers$subtissue[peers$subtissue %in% rownames(cop_norm)]
    t_self  <- if (t_i %in% rownames(cop_norm)) t_i else NA_character_
    if (is.na(t_self) || length(t_peers) == 0) next

    p_som_peers <- 1 - peers$p_blood_derived[peers$subtissue %in% t_peers]
    dist_peers  <- cop_norm[t_self, t_peers]

    w <- dist_peers * p_som_peers
    score[i] <- if (sum(dist_peers) > 1e-8) sum(w) / sum(dist_peers) else 0
  }

  score
}

.center_phylo_score <- function(df, phylo_score) {
  out <- rep(0, nrow(df))
  idx <- !is.na(df$tissue) & df$tissue != BLOOD_LABEL &
    !is.na(df$vaf_blood) & df$vaf_blood > 1e-6 &
    !is.na(df$VAF) & df$VAF <= df$vaf_blood & is.finite(phylo_score)
  if (any(idx)) out[idx] <- phylo_score[idx] - mean(phylo_score[idx])
  out
}

.estep_ratio <- function(df, inf_params, som_params, b0, b1,
                         b2 = 0, phylo_score = NULL,
                         likelihood_temperature = 1) {

  if (is.null(phylo_score)) phylo_score <- rep(0, nrow(df))

  phylo_score_centered <- .center_phylo_score(df, phylo_score)

  df <- df %>%
    mutate(
      .ps      = phylo_score_centered,
      r         = ifelse(!is.na(vaf_blood) & vaf_blood > 1e-6,
                         VAF / vaf_blood, NA_real_),
      r_clamped = pmin(pmax(r, 1e-4), 1 - 1e-4),
      pi_i      = pmin(pmax(
        plogis(b0
               + b1 * ifelse(is.na(vaf_blood), 0, vaf_blood)
               + b2 * .ps),
        1e-3), 1 - 1e-3),
      ll_inf    = ifelse(
        is.na(r_clamped), -Inf,
        dbeta(r_clamped,
              shape1 = inf_params["shape1"],
              shape2 = inf_params["shape2"], log = TRUE)
      ),
      ll_som    = ifelse(
        is.na(r_clamped), 0,
        dbeta(r_clamped,
              shape1 = som_params["shape1"],
              shape2 = som_params["shape2"], log = TRUE)
      ),
      lp_inf = log(pi_i)     + ll_inf / likelihood_temperature,
      lp_som = log(1 - pi_i) + ll_som / likelihood_temperature,
      lse    = pmax(lp_inf, lp_som) +
        log(exp(lp_inf - pmax(lp_inf, lp_som)) +
              exp(lp_som - pmax(lp_inf, lp_som))),
      p_blood_derived = exp(lp_inf - lse),
      p_blood_derived = case_when(
        tissue == BLOOD_LABEL ~ 0,
        is.na(vaf_blood)      ~ 0,
        VAF    > vaf_blood    ~ 0,
        TRUE ~ pmin(pmax(p_blood_derived, 1e-6), 1 - 1e-6)
      )
    ) %>%
    dplyr::select(-ll_inf, -ll_som, -lp_inf, -lp_som, -lse, -pi_i, -.ps)
  df
}

.mstep_mixture <- function(df, inf_params_prev, som_params_prev,
                           b0_prev, b1_prev, b2_prev = 0,
                           phylo_score = NULL, b0_anchor = b0_prev,
                           prior_update_rate = 0.25) {

  if (is.null(phylo_score)) phylo_score <- rep(0, nrow(df))

  phylo_score_centered <- .center_phylo_score(df, phylo_score)

  ratio_df <- df %>%
    mutate(.row_id = row_number()) %>%
    filter(tissue != BLOOD_LABEL, !is.na(vaf_blood),
           vaf_blood > 0.05, VAF >= 0, DP > 20,
           !is.na(p_blood_derived), !is.na(r_clamped)) %>%
    mutate(.ps = phylo_score_centered[.row_id])

  if (nrow(ratio_df) < 20)
    return(list(inf = inf_params_prev, som = som_params_prev,
                b0 = b0_prev, b1 = b1_prev, b2 = b2_prev))

  wmom <- function(x, w) {
    keep <- is.finite(x) & is.finite(w) & w > 0
    x <- x[keep]; w <- pmax(w[keep], 0)
    if (length(x) == 0 || sum(w) <= 1e-8)
      return(list(mean = NA_real_, var = NA_real_))
    w <- w / sum(w)
    m <- sum(w * x)
    v <- sum(w * (x - m)^2)
    list(mean = m, var = v)
  }
  mi <- wmom(ratio_df$r_clamped, ratio_df$p_blood_derived)
  ms <- wmom(ratio_df$r_clamped, 1 - ratio_df$p_blood_derived)

  fit_beta_from_mv <- function(m, v, max_precision = 30) {
    if (!is.finite(m) || !is.finite(v) || m <= 0 || m >= 1)
      stop("Invalid weighted moments")
    v   <- pmin(pmax(v, m * (1 - m) / (max_precision + 1)),
                m * (1 - m) * 0.99)
    if (v < 1e-8) v <- 1e-4
    fac <- pmin(m * (1 - m) / v - 1, max_precision)
    c(shape1 = pmax(m * fac, 1e-3),
      shape2 = pmax((1 - m) * fac, 1e-3))
  }
  inf_new <- tryCatch(fit_beta_from_mv(mi$mean, mi$var),
                      error = function(e) inf_params_prev)
  som_new <- tryCatch(fit_beta_from_mv(ms$mean, ms$var),
                      error = function(e) som_params_prev)

  beta_pair <- .harmonize_beta_pair(inf_new, som_new)
  if (is.null(beta_pair)) {
    inf_new <- inf_params_prev; som_new <- som_params_prev
  } else {
    inf_new <- beta_pair$inf
    som_new <- beta_pair$som
  }

  prior_df <- ratio_df %>% filter(VAF <= vaf_blood)
  b0_new <- b0_prev; b1_new <- b1_prev; b2_new <- b2_prev

  has_vaf_var   <- nrow(prior_df) >= 20 &&
    diff(range(prior_df$vaf_blood)) > 1e-3
  has_score_var <- var(prior_df$.ps, na.rm = TRUE) > 1e-6

  if (has_vaf_var) {
    formula_str <- if (has_score_var) {"p_blood_derived ~ vaf_blood + .ps"} else {"p_blood_derived ~ vaf_blood"}

    glm_fit <- tryCatch(
      suppressWarnings(
        stats::glm(as.formula(formula_str),
                   family = quasibinomial(), data = prior_df)),
      error = function(e) NULL)

    if (!is.null(glm_fit) && all(is.finite(stats::coef(glm_fit)))) {
      cf     <- stats::coef(glm_fit)
      b0_new <- unname(cf["(Intercept)"])
      b1_new <- unname(cf["vaf_blood"])

      if (is.na(b1_new) || b1_new < 0) {
        b1_new <- 0
        mp     <- pmin(pmax(mean(prior_df$p_blood_derived, na.rm = TRUE),
                            1e-3), 1 - 1e-3)
        b0_new <- qlogis(mp)
      }

      if (has_score_var) {
        b2_new <- unname(cf[".ps"])
        if (is.na(b2_new) || b2_new > 0) b2_new <- 0
      }
    }
  }

  b0_target <- pmin(pmax(b0_new, b0_anchor - 1), b0_anchor + 1)
  b1_target <- pmin(pmax(b1_new, 0), 10)
  b2_target <- pmin(pmax(b2_new, -2), 0)

  b0_new <- b0_prev + prior_update_rate * (b0_target - b0_prev)
  b1_new <- b1_prev + prior_update_rate * (b1_target - b1_prev)
  b2_new <- b2_prev + prior_update_rate * (b2_target - b2_prev)

  list(inf = inf_new, som = som_new,
       b0 = b0_new, b1 = b1_new, b2 = b2_new)
}

.build_em_tree <- function(dt_long, weights) {
  dt_long <- data.table::as.data.table(dt_long)
  required_cols <- c("unique_var_id", "target_tissue", "median_VAF")
  missing_cols <- setdiff(required_cols, names(dt_long))
  if (length(missing_cols)) {
    stop("dt_long is missing required column(s): ",
         paste(missing_cols, collapse = ", "))
  }
  if (is.null(names(weights))) {
    stop("weights must be a named vector keyed by unique_var_id")
  }

  ids <- names(weights)[is.finite(weights) & weights > 0.1]
  if (length(ids) < 10) return(NULL)

  sub_dt <- dt_long[
    unique_var_id %chin% ids &
      !is.na(target_tissue) &
      is.finite(median_VAF)
  ]
  if (!nrow(sub_dt)) return(NULL)

  vaf_wide <- data.table::dcast(
    sub_dt,
    target_tissue ~ unique_var_id,
    value.var = "median_VAF",
    fun.aggregate = function(x) stats::median(x, na.rm = TRUE),
    fill = 0
  )
  vaf_wide <- data.table::as.data.table(vaf_wide)
  value_cols <- setdiff(names(vaf_wide), "target_tissue")
  if (!length(value_cols)) return(NULL)

  mat <- as.matrix(vaf_wide[, value_cols, with = FALSE])
  rownames(mat) <- vaf_wide$target_tissue
  if (nrow(mat) < 3 || ncol(mat) < 1) return(NULL)
  w_vec  <- weights[colnames(mat)]; w_vec[is.na(w_vec)] <- 0
  mat_w  <- sweep(mat, 2, w_vec, "*")
  n_tis  <- nrow(mat_w)
  dm     <- matrix(0, n_tis, n_tis,
                   dimnames = list(rownames(mat_w), rownames(mat_w)))
  for (i in seq_len(n_tis)) for (j in seq_len(n_tis)) {
    if (i == j) next
    mx <- pmax(mat_w[i, ], mat_w[j, ]); s <- sum(mx)
    dm[i, j] <- if (s < 1e-10) 1 else
      1 - sum(pmin(mat_w[i, ], mat_w[j, ])) / s
  }
  tryCatch(ape::as.phylo(hclust(as.dist(dm), method = "average")),
           error = function(e) NULL)
}

run_phylo_em_blood_origin <- function(
    variant_df,
    blood_vaf_df,
    dt_long               = NULL,
    max_iter              = 50,
    tol                   = 0.005,
    p_inf_high            = 0.5,
    likelihood_temperature = 1,
    verbose               = TRUE
) {
  log_ <- function(...) if (verbose) message(...)

  stopifnot(
    "`p_inf_high` must be in (0,1)" = p_inf_high > 0 & p_inf_high < 1,
    "`max_iter` must be a positive integer" =
      length(max_iter) == 1 && is.finite(max_iter) && max_iter >= 1,
    "`likelihood_temperature` must be finite and >= 1" =
      length(likelihood_temperature) == 1 &&
      is.finite(likelihood_temperature) && likelihood_temperature >= 1
  )

  df <- variant_df %>%
    left_join(blood_vaf_df, by = c("donor", "var_id"))

  mix        <- .estimate_mixture_params(df)
  inf_params <- mix$inf
  som_params <- mix$som
  b0         <- mix$b0
  b1         <- mix$b1

  if (is.null(dt_long)) {
    dt_long <- df %>%
      filter(
        !is.na(donor),
        !is.na(var_id),
        !is.na(subtissue),
        is.finite(VAF)
      ) %>%
      mutate(
        unique_var_id = .make_variant_key(donor, var_id),
        target_tissue = as.character(subtissue)
      ) %>%
      group_by(unique_var_id, target_tissue) %>%
      summarise(
        median_VAF = stats::median(VAF, na.rm = TRUE),
        .groups = "drop"
      ) %>%
      data.table::as.data.table()
  } else {
    dt_long <- data.table::copy(data.table::as.data.table(dt_long))

    if (!"unique_var_id" %in% names(dt_long)) {
      if (all(c("donor", "var_id") %in% names(dt_long))) {
        dt_long <- dt_long[!is.na(donor) & !is.na(var_id)]
        dt_long[, unique_var_id := .make_variant_key(donor, var_id)]
      } else {
        stop("Supplied dt_long must contain either unique_var_id or both donor and var_id")
      }
    }

    required_cols <- c("unique_var_id", "target_tissue", "median_VAF")
    missing_cols <- setdiff(required_cols, names(dt_long))
    if (length(missing_cols)) {
      stop("Supplied dt_long is missing required column(s): ",
           paste(missing_cols, collapse = ", "))
    }
    if (!is.numeric(dt_long$median_VAF)) {
      stop("Supplied dt_long$median_VAF must be numeric")
    }

    dt_long[, unique_var_id := as.character(unique_var_id)]
    dt_long[, target_tissue := as.character(target_tissue)]
    dt_long <- dt_long[
      !is.na(unique_var_id) &
        !is.na(target_tissue) &
        is.finite(median_VAF),
      .(median_VAF = stats::median(median_VAF, na.rm = TRUE)),
      by = .(unique_var_id, target_tissue)
    ]
  }

  if (!nrow(dt_long)) {
    stop("No finite donor-variant-tissue VAF records are available in dt_long")
  }

  b2 <- 0

  df <- .estep_ratio(
    df, inf_params, som_params, b0, b1, b2 = 0,
    likelihood_temperature = likelihood_temperature
  )

  em_tree_history <- list()
  diag_rows       <- list()
  prev_p          <- df$p_blood_derived

  for (iter in seq_len(max_iter)) {

    var_w  <- df %>%
      filter(
        tissue != BLOOD_LABEL,
        !is.na(donor),
        !is.na(var_id),
        is.finite(p_blood_derived)
      ) %>%
      group_by(donor, var_id) %>%
      summarise(
        w = 1 - max(p_blood_derived, na.rm = TRUE),
        .groups = "drop"
      ) %>%
      mutate(
        w = pmin(pmax(w, 0), 1),
        unique_var_id = .make_variant_key(donor, var_id)
      ) %>%
      filter(is.finite(w))
    w_vec <- setNames(var_w$w, var_w$unique_var_id)
    em_tree <- .build_em_tree(dt_long[target_tissue != BLOOD_LABEL], w_vec)
    if (!is.null(em_tree)) em_tree_history[[iter]] <- em_tree

    phylo_score <- .compute_phylo_score(df, em_tree)

    new_mix    <- .mstep_mixture(df, inf_params, som_params,
                                 b0, b1, b2,
                                 phylo_score = phylo_score,
                                 b0_anchor = mix$b0)
    inf_params <- new_mix$inf
    som_params <- new_mix$som
    b0         <- new_mix$b0
    b1         <- new_mix$b1
    b2         <- new_mix$b2

    df <- .estep_ratio(df, inf_params, som_params, b0, b1,
                       b2 = b2, phylo_score = phylo_score,
                       likelihood_temperature = likelihood_temperature)

    n_inf <- sum(df$p_blood_derived > p_inf_high & df$tissue != BLOOD_LABEL,
                 na.rm = TRUE)
    n_other <- sum(df$p_blood_derived <= p_inf_high & df$tissue != BLOOD_LABEL,
                   na.rm = TRUE)

    delta <- max(abs(df$p_blood_derived - prev_p), na.rm = TRUE)
    diag_rows[[iter]] <- data.frame(
      iter               = iter,
      delta              = delta,
      n_blood_derived_obs  = n_inf,
      n_other_obs        = n_other
    )

    if (delta < tol) { break }
    prev_p <- df$p_blood_derived
  }

  df <- df %>%
    mutate(
      origin_call = case_when(
        tissue        == BLOOD_LABEL  ~ "blood",
        is.na(vaf_blood)              ~ "other",
        VAF           >  vaf_blood    ~ "other",
        p_blood_derived >  p_inf_high   ~ "blood-derived",
        TRUE                          ~ "other"
      ),
      blood_derived = (origin_call == "blood-derived")
    )

  list(
    variant_df        = df,
    variant_classification = classify_variant_origins(
      df, blood_label = BLOOD_LABEL, cutoff = p_inf_high
    ),
    mix_params        = list(inf = inf_params, som = som_params,
                             pi_inf = plogis(b0), b0 = b0, b1 = b1, b2 = b2),
    em_tree_history   = em_tree_history,
    diagnostics       = bind_rows(diag_rows)
  )
}

classify_variant_origins <- function(rows, blood_label, cutoff) {
  rows %>%
    mutate(
      pp_below = tissue != blood_label & is.finite(p_blood_derived) & p_blood_derived < cutoff,
      pp_above = tissue != blood_label & is.finite(p_blood_derived) & p_blood_derived > cutoff
    ) %>%
    group_by(donor, var_id) %>%
    summarise(
      tissue_shared = any(!is.na(vaf_blood)),
      no_blood_sample = all(is.na(vaf_blood)),
      has_pp_above = any(pp_above, na.rm = TRUE),
      discordant_tissue_pp = has_pp_above && any(pp_below, na.rm = TRUE) &&
        n_distinct(tissue[which(pp_above | pp_below)]) > 1L,
      .groups = "drop"
    ) %>%
    transmute(
      donor, var_id, tissue_shared,
      unresolved_reason = case_when(
        tissue_shared & no_blood_sample ~ "no_blood_sample",
        tissue_shared & discordant_tissue_pp ~ "discordant_tissue_pp",
        TRUE ~ NA_character_
      ),
      origin_status = case_when(
        !tissue_shared ~ "not_shared",
        !is.na(unresolved_reason) ~ "unresolved",
        has_pp_above ~ "blood-derived",
        TRUE ~ "early development"
      )
    )
}
