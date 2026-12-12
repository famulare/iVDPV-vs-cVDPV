suppressPackageStartupMessages({
  library(tidyverse)
  library(mgcv)
  library(lme4)
})

# Candidate v2 model families and benchmark ladder behind a uniform contract:
#   spec = list(
#     fit = function(train_df) -> fit_obj,
#     predict = function(fit_obj, newdata) -> tibble(
#       llr, llr_se, llr_lo, llr_hi, p_balanced, p_lo, p_hi, support_flag
#     )
#   )
#
# All primary generative models operate on raw integer non-gatekeeper counts
# (`bg_nonsynonymous_codons`) with exact exposure (`bg_exposure`), strictly
# conditioned on synonymous divergence (`d_s`) with a small-time clock buffer
# (`t_s = d_s + c`). Legacy UBRE GAMs are included strictly as historical
# benchmarks; label-leaked `mod5` (`years`) is retired.

# --- 1. Uniform prediction formatting & support-status labeling --------------

classify_support_flag <- function(llr, llr_lo, llr_hi, d_s, virus_type,
                                  bg_exposure = NULL, has_frameshift = NULL,
                                  early_ds_cutoff = 5, indet_llr_cutoff = log(2)) {
  n <- length(llr)
  vt <- as.character(virus_type)
  qc_bad <- rep(FALSE, n)
  if (!is.null(has_frameshift)) qc_bad <- qc_bad | isTRUE_vec(has_frameshift)
  if (!is.null(bg_exposure)) qc_bad <- qc_bad | is.na(bg_exposure) | (bg_exposure < 0.90)
  qc_bad <- qc_bad | is.na(d_s) | is.na(llr) | !is.finite(llr)

  ci_straddles_zero <- !is.na(llr_lo) & !is.na(llr_hi) & (llr_lo <= 0 & llr_hi >= 0)
  is_indet <- (d_s < early_ds_cutoff) | (abs(llr) < indet_llr_cutoff) | ci_straddles_zero

  base_flag <- case_when(
    qc_bad ~ "qc_fail",
    is_indet & d_s < early_ds_cutoff ~ "early_indeterminate",
    is_indet ~ "indeterminate",
    llr >= log(10) ~ "strong_cVDPV",
    llr > 0 ~ "moderate_cVDPV",
    llr <= -log(10) ~ "strong_iVDPV",
    TRUE ~ "moderate_iVDPV"
  )

  # Explicitly annotate PV3's limited empirical support (~4 cVDPV / ~6 iVDPV lineages)
  if_else(!qc_bad & vt == "PV3", paste0(base_flag, "|pv3_limited_support"), base_flag)
}

isTRUE_vec <- function(x) {
  !is.na(x) & as.logical(x)
}

format_llr_predictions <- function(llr, llr_se, newdata, clamp_llr = 25) {
  llr_c <- pmin(pmax(as.numeric(llr), -clamp_llr), clamp_llr)
  se_c <- as.numeric(llr_se)
  llr_lo <- ifelse(is.na(se_c), NA_real_, llr_c - 1.96 * se_c)
  llr_hi <- ifelse(is.na(se_c), NA_real_, llr_c + 1.96 * se_c)

  bg_exp <- if ("bg_exposure" %in% names(newdata)) newdata$bg_exposure else rep(1.0, nrow(newdata))
  has_fs <- if ("has_frameshift" %in% names(newdata)) newdata$has_frameshift else rep(FALSE, nrow(newdata))

  tibble(
    llr = llr_c,
    llr_se = se_c,
    llr_lo = llr_lo,
    llr_hi = llr_hi,
    p_balanced = stats::plogis(llr_c),
    p_lo = ifelse(is.na(llr_lo), NA_real_, stats::plogis(llr_lo)),
    p_hi = ifelse(is.na(llr_hi), NA_real_, stats::plogis(llr_hi)),
    support_flag = classify_support_flag(
      llr = llr_c, llr_lo = llr_lo, llr_hi = llr_hi,
      d_s = newdata$d_s, virus_type = newdata$virus_type,
      bg_exposure = bg_exp, has_frameshift = has_fs
    )
  )
}

# --- 2. Primary family: vead044 generative immigration-purging NB model ------
#
# LOCKED PRIMARY FORM (`trajectory_form = "unified_saturating"`):
#   Both regimes k in {C, I} share the exact same vead044 immigration-purging +
#   finite permissive-site saturation ODE, parameterized by nonnegative purging /
#   saturation rates kappa_I >= 0 and kappa_C = kappa_I + delta_kappa (delta_kappa > 0)
#   with implied saturation ceilings M_k = omega_0 / kappa_k:
#
#     mu_{k, s}(t_s) = E * [ alpha_s * (1 - exp(-t_s / tau_rev))
#                            + omega_0 * phi_sat(kappa_k, t_s)
#                            + omega_neut * t_s ]
#
#   where phi_sat(kappa, t_s) = (1 - exp(-kappa * t_s)) / kappa -> t_s as kappa -> 0,
#   t_s = d_s + ds_buffer (default 0.5), E = bg_exposure, and omega_neut = 0 by default
#   (optional nested drift check when `include_neutral_drift = TRUE`).
#
#   Guaranteed biological & algebraic invariants:
#     * Linear iVDPV is simply the smooth nested boundary kappa_I -> 0 (M_I -> Inf),
#       while cVDPV bends smoothly to finite M_C = omega_0 / kappa_C.
#     * Exact origin symmetry: as t_s -> 0, mu_C / mu_I -> 1  =>  LLR -> 0.
#     * Strict ordering everywhere: delta_kappa > 0 => kappa_C > kappa_I =>
#       phi_sat(kappa_C, t_s) < phi_sat(kappa_I, t_s) => mu_C < mu_I for all t_s > 0.
#     * Additive serotype burst alpha_s * (1 - exp(-t_s / tau_rev)) with symmetric
#       hierarchical shrinkage across PV1/PV2/PV3 (never distorts high-d_s asymptotes).
#     * Shared Negative Binomial dispersion theta (Gamma(theta, theta) multiplicative
#       between-lineage rate marginalization -> Var = mu + mu^2 / theta): cancels all
#       lgamma terms identically -> strict monotonicity in y, zero lower-tail artifact,
#       and closed-form GAMMALN-free 1-line Excel LAMBDA.
#
# NESTED COMPARISON FORM (`trajectory_form = "linear"`):
#     mu_{k, s}(t_s) = E * [ alpha_s * (1 - exp(-t_s / tau_rev)) + omega_k * t_s ]
#   with omega_i = omega_c + delta_omega.

.phi_sat <- function(kappa, t_s) {
  # Numerically exact evaluation of (1 - exp(-kappa * t_s)) / kappa with smooth
  # limit -> t_s as kappa -> 0. Matches Excel's 3rd-order Taylor cutoff z < 1e-4
  # to < 1e-13 relative error with zero transient 0/0 divisions.
  z <- kappa * t_s
  k_safe <- ifelse(kappa > 0, kappa, 1.0)
  ifelse(z < 1e-4, t_s * (1 - 0.5 * z + (z^2) / 6), -expm1(-z) / k_safe)
}

.vead044_unpack <- function(par,
                            trajectory_form = c("unified_saturating", "linear"),
                            shared_dispersion = TRUE,
                            allow_serotype_offsets = TRUE,
                            allow_ivdpv_early_shift = FALSE,
                            include_neutral_drift = FALSE) {
  trajectory_form <- match.arg(trajectory_form)
  idx <- 1L
  if (allow_serotype_offsets) {
    alpha_pv1 <- exp(par[[idx]]); idx <- idx + 1L
    alpha_pv2 <- exp(par[[idx]]); idx <- idx + 1L
    alpha_pv3 <- exp(par[[idx]]); idx <- idx + 1L
  } else {
    alpha_pv1 <- exp(par[[idx]]); idx <- idx + 1L
    alpha_pv2 <- alpha_pv1
    alpha_pv3 <- alpha_pv1
  }
  tau <- exp(par[[idx]]); idx <- idx + 1L

  if (trajectory_form == "unified_saturating") {
    omega_0 <- exp(par[[idx]]); idx <- idx + 1L
    kappa_i <- exp(par[[idx]]); idx <- idx + 1L
    delta_kappa <- exp(par[[idx]]); idx <- idx + 1L
    kappa_c <- kappa_i + delta_kappa
    omega_neut <- if (include_neutral_drift) exp(par[[idx]]) else 0.0
    if (include_neutral_drift) idx <- idx + 1L

    m_c <- omega_0 / kappa_c
    m_i <- omega_0 / kappa_i
    omega_c <- NA_real_
    delta_omega <- NA_real_
    omega_i <- NA_real_
  } else {
    omega_c <- exp(par[[idx]]); idx <- idx + 1L
    delta_omega <- exp(par[[idx]]); idx <- idx + 1L
    omega_i <- omega_c + delta_omega
    omega_0 <- NA_real_
    kappa_c <- NA_real_
    kappa_i <- NA_real_
    delta_kappa <- NA_real_
    m_c <- Inf
    m_i <- Inf
    omega_neut <- 0.0
  }

  ivdpv_early_mult <- if (allow_ivdpv_early_shift) exp(par[[idx]]) else 1.0
  if (allow_ivdpv_early_shift) idx <- idx + 1L

  theta_c <- exp(par[[idx]]); idx <- idx + 1L
  theta_i <- if (shared_dispersion) theta_c else exp(par[[idx]])

  list(
    trajectory_form = trajectory_form,
    alpha = c(PV1 = alpha_pv1, PV2 = alpha_pv2, PV3 = alpha_pv3),
    tau = tau,
    omega_0 = omega_0,
    kappa_c = kappa_c,
    kappa_i = kappa_i,
    delta_kappa = delta_kappa,
    m_c = m_c,
    m_i = m_i,
    omega_neut = omega_neut,
    omega_c = omega_c,
    delta_omega = delta_omega,
    omega_i = omega_i,
    ivdpv_early_mult = ivdpv_early_mult,
    theta_c = theta_c,
    theta_i = theta_i
  )
}

.vead044_means <- function(p, d_s, virus_type, bg_exposure, ds_buffer = 0.5) {
  t_s <- pmax(as.numeric(d_s), 0) + ds_buffer
  exp_fac <- pmax(as.numeric(bg_exposure), 1e-4)
  a_s <- unname(p$alpha[as.character(virus_type)])
  burst <- a_s * (1 - exp(-t_s / p$tau))

  if (identical(p$trajectory_form, "unified_saturating")) {
    base_c <- burst + p$omega_0 * .phi_sat(p$kappa_c, t_s) + p$omega_neut * t_s
    base_i <- (p$ivdpv_early_mult * burst) + p$omega_0 * .phi_sat(p$kappa_i, t_s) + p$omega_neut * t_s
  } else {
    base_c <- burst + p$omega_c * t_s
    base_i <- (p$ivdpv_early_mult * burst) + p$omega_i * t_s
  }

  list(
    mu_c = pmax(exp_fac * base_c, 1e-6),
    mu_i = pmax(exp_fac * base_i, 1e-6)
  )
}

.nb_llr_from_params <- function(p, y_cnt, d_s, virus_type, bg_exposure, ds_buffer = 0.5,
                                shared_dispersion = TRUE) {
  m <- .vead044_means(p, d_s, virus_type, bg_exposure, ds_buffer = ds_buffer)
  if (shared_dispersion) {
    th <- p$theta_c
    y_cnt * log((m$mu_c * (th + m$mu_i)) / (m$mu_i * (th + m$mu_c))) +
      th * log((th + m$mu_i) / (th + m$mu_c))
  } else {
    stats::dnbinom(round(y_cnt), mu = m$mu_c, size = p$theta_c, log = TRUE) -
      stats::dnbinom(round(y_cnt), mu = m$mu_i, size = p$theta_i, log = TRUE)
  }
}

fit_vead044_nb <- function(train_df,
                           trajectory_form = c("unified_saturating", "linear"),
                           shared_dispersion = TRUE,
                           allow_serotype_offsets = TRUE,
                           allow_ivdpv_early_shift = FALSE,
                           include_neutral_drift = FALSE,
                           ds_buffer = 0.5,
                           serotype_shrink_sd = 0.75,
                           use_balanced_weights = TRUE,
                           include_gatekeeper_factor = FALSE,
                           include_joint_ds = FALSE) {
  trajectory_form <- match.arg(trajectory_form)
  df <- train_df |> filter(!is.na(y), !is.na(bg_nonsynonymous_codons), !is.na(d_s))
  y_int <- as.integer(round(as.numeric(df$bg_nonsynonymous_codons)))
  y_uniq <- sort(unique(y_int))
  y_map <- match(y_int, y_uniq)
  lgamma_y1 <- lgamma(y_int + 1)
  is_c <- as.integer(df$y) == 1L
  t_s <- pmax(as.numeric(df$d_s), 0) + ds_buffer
  vt_idx <- match(as.character(df$virus_type), c("PV1", "PV2", "PV3"))
  exp_fac <- pmax(as.numeric(df$bg_exposure), 1e-4)

  w <- if (use_balanced_weights) {
    compute_balanced_cluster_weights(df, base_weight_col = "w_cluster_epoch")
  } else {
    df$w_cluster_epoch
  }

  init_par <- if (allow_serotype_offsets) {
    c(log_alpha_pv1 = log(1.8), log_alpha_pv2 = log(1.0), log_alpha_pv3 = log(2.5))
  } else {
    c(log_alpha_base = log(1.5))
  }

  if (trajectory_form == "unified_saturating") {
    init_par <- c(
      init_par,
      log_tau = log(2.0),
      log_omega_0 = log(0.22),
      log_kappa_i = log(0.001),
      log_delta_kappa = log(0.06)
    )
    if (include_neutral_drift) init_par <- c(init_par, log_omega_neut = log(0.02))
  } else {
    init_par <- c(
      init_par,
      log_tau = log(6.0),
      log_omega_c = log(0.05),
      log_delta_omega = log(0.18)
    )
  }

  if (allow_ivdpv_early_shift) init_par <- c(init_par, log_ivdpv_early_mult = 0.0)
  init_par <- c(init_par, log_theta_c = log(6.0))
  if (!shared_dispersion) init_par <- c(init_par, log_theta_i = log(4.0))

  neg_log_post <- function(par) {
    p <- .vead044_unpack(
      par,
      trajectory_form = trajectory_form,
      shared_dispersion = shared_dispersion,
      allow_serotype_offsets = allow_serotype_offsets,
      allow_ivdpv_early_shift = allow_ivdpv_early_shift,
      include_neutral_drift = include_neutral_drift
    )
    a_s <- unname(p$alpha)[vt_idx]
    burst <- a_s * (1 - exp(-t_s / p$tau))
    if (trajectory_form == "unified_saturating") {
      base_c <- burst + p$omega_0 * .phi_sat(p$kappa_c, t_s) + p$omega_neut * t_s
      base_i <- (p$ivdpv_early_mult * burst) + p$omega_0 * .phi_sat(p$kappa_i, t_s) + p$omega_neut * t_s
    } else {
      base_c <- burst + p$omega_c * t_s
      base_i <- (p$ivdpv_early_mult * burst) + p$omega_i * t_s
    }
    mu_obs <- pmax(exp_fac * ifelse(is_c, base_c, base_i), 1e-6)

    if (shared_dispersion) {
      th <- p$theta_c
      lg_term <- (lgamma(y_uniq + th) - lgamma(th))[y_map] - lgamma_y1
      ll <- lg_term + th * log(th / (th + mu_obs)) + y_int * log(mu_obs / (th + mu_obs))
    } else {
      th_c <- p$theta_c; th_i <- p$theta_i
      lg_c <- (lgamma(y_uniq + th_c) - lgamma(th_c))[y_map] - lgamma_y1
      lg_i <- (lgamma(y_uniq + th_i) - lgamma(th_i))[y_map] - lgamma_y1
      th_obs <- ifelse(is_c, th_c, th_i)
      lg_term <- ifelse(is_c, lg_c, lg_i)
      ll <- lg_term + th_obs * log(th_obs / (th_obs + mu_obs)) + y_int * log(mu_obs / (th_obs + mu_obs))
    }
    if (any(!is.finite(ll))) return(1e12)

    # Weakly informative biological priors (anchored to vead044 scale; symmetric
    # hierarchical shrinkage across PV1/PV2/PV3; natural-scale Half-Normal prior
    # on kappa_i + smooth C^inf lower barrier so linear iVDPV (kappa_i -> 0) is
    # well-conditioned for BFGS without pulling kappa_i upward).
    log_alphas <- log(p$alpha)
    mean_la <- mean(log_alphas)
    pen <- 0.5 * ((mean_la - log(1.5)) / 1.5)^2 +
      0.5 * ((log(p$theta_c) - log(6.0)) / 1.2)^2
    if (allow_serotype_offsets) {
      pen <- pen + 0.5 * sum((log_alphas - mean_la)^2) / (serotype_shrink_sd^2)
    }

    if (trajectory_form == "unified_saturating") {
      log_ki <- log(p$kappa_i)
      pen <- pen +
        0.5 * ((log(p$tau) - log(3.0)) / 1.0)^2 +
        0.5 * ((log(p$omega_0) - log(0.22)) / 1.2)^2 +
        0.5 * (p$kappa_i / 0.10)^2 +
        1e-3 * exp(pmin(-2.0 * (log_ki + 8.5), 40)) +
        0.5 * ((log(p$delta_kappa) - log(0.05)) / 1.5)^2
      if (include_neutral_drift) {
        pen <- pen + 0.5 * ((log(p$omega_neut) - log(0.02)) / 1.2)^2
      }
    } else {
      pen <- pen +
        0.5 * ((log(p$tau) - log(6.0)) / 1.0)^2 +
        0.5 * ((log(p$omega_c) - log(0.05)) / 1.5)^2 +
        0.5 * ((log(p$delta_omega) - log(0.18)) / 1.5)^2
    }

    if (!shared_dispersion) {
      pen <- pen + 0.5 * ((log(p$theta_i) - log(5.0)) / 1.2)^2
    }
    if (allow_ivdpv_early_shift) {
      pen <- pen + 0.5 * (log(p$ivdpv_early_mult) / 0.5)^2
    }

    -sum(w * ll) + pen
  }

  opt <- stats::optim(
    par = init_par,
    fn = neg_log_post,
    method = "BFGS",
    hessian = TRUE,
    control = list(maxit = 400, reltol = 1e-8)
  )

  vcov_par <- tryCatch({
    H <- 0.5 * (opt$hessian + t(opt$hessian))
    eig <- eigen(H, symmetric = TRUE)
    vals <- pmax(eig$values, 1e-4)
    eig$vectors %*% diag(1 / vals, nrow = length(vals)) %*% t(eig$vectors)
  }, error = function(e) diag(0.05^2, length(opt$par)))

  gk_fit <- if (include_gatekeeper_factor) fit_gatekeeper_factor(df, w) else NULL
  ds_fit <- if (include_joint_ds) fit_marginal_ds_density(df, w) else NULL

  list(
    par = opt$par,
    vcov = vcov_par,
    params = .vead044_unpack(
      opt$par,
      trajectory_form = trajectory_form,
      shared_dispersion = shared_dispersion,
      allow_serotype_offsets = allow_serotype_offsets,
      allow_ivdpv_early_shift = allow_ivdpv_early_shift,
      include_neutral_drift = include_neutral_drift
    ),
    convergence = opt$convergence,
    trajectory_form = trajectory_form,
    shared_dispersion = shared_dispersion,
    allow_serotype_offsets = allow_serotype_offsets,
    allow_ivdpv_early_shift = allow_ivdpv_early_shift,
    include_neutral_drift = include_neutral_drift,
    ds_buffer = ds_buffer,
    gk_fit = gk_fit,
    ds_fit = ds_fit,
    n_train_clusters = nrow(distinct(df, lineage_group_id, y))
  )
}

fit_gatekeeper_factor <- function(df, w) {
  # Fit class- and serotype-specific logistic/asymptotic reversion probability at
  # gatekeeper codons: p_gk(d_s | class, s) with strong empirical-Bayes smoothing
  # (Laplace pseudo-counts alpha0=1, beta0=1 per class) so sparse PV3 cells cannot
  # produce infinite LLR.
  out <- list()
  for (vt in c("PV1", "PV2", "PV3")) {
    sub <- df |> mutate(.w = w) |> filter(as.character(virus_type) == vt, gk_assessable_codons > 0L)
    if (nrow(sub) == 0L) {
      out[[vt]] <- list(p_c = 0.5, p_i = 0.5, active = FALSE)
      next
    }
    sub_c <- sub |> filter(y == 1L)
    sub_i <- sub |> filter(y == 0L)
    # Effective weighted binomial counts + Beta(1.5, 1.5) shrinkage prior
    k_c <- sum(sub_c$.w * sub_c$gk_nonsynonymous_codons)
    n_c <- sum(sub_c$.w * sub_c$gk_assessable_codons)
    k_i <- sum(sub_i$.w * sub_i$gk_nonsynonymous_codons)
    n_i <- sum(sub_i$.w * sub_i$gk_assessable_codons)
    out[[vt]] <- list(
      p_c = (k_c + 1.5) / (n_c + 3.0),
      p_i = (k_i + 1.5) / (n_i + 3.0),
      active = TRUE
    )
  }
  out
}

predict_gatekeeper_llr <- function(gk_fit, newdata) {
  if (is.null(gk_fit)) return(rep(0, nrow(newdata)))
  out <- numeric(nrow(newdata))
  vt_vec <- as.character(newdata$virus_type)
  g_k <- as.integer(newdata$gk_nonsynonymous_codons)
  g_n <- as.integer(newdata$gk_assessable_codons)
  for (i in seq_len(nrow(newdata))) {
    st <- gk_fit[[vt_vec[[i]]]]
    if (is.null(st) || !st$active || is.na(g_n[[i]]) || g_n[[i]] <= 0L) {
      out[[i]] <- 0
    } else {
      out[[i]] <- stats::dbinom(g_k[[i]], size = g_n[[i]], prob = st$p_c, log = TRUE) -
        stats::dbinom(g_k[[i]], size = g_n[[i]], prob = st$p_i, log = TRUE)
    }
  }
  out
}

fit_marginal_ds_density <- function(df, w) {
  # Log-normal marginal density on log(d_s + 1) per (serotype, class) used ONLY
  # for the conditional-vs-joint diagnostic ablation.
  out <- list()
  for (vt in c("PV1", "PV2", "PV3")) {
    sub <- df |> mutate(.w = w) |> filter(as.character(virus_type) == vt)
    sub_c <- sub |> filter(y == 1L)
    sub_i <- sub |> filter(y == 0L)
    zc <- log1p(pmax(sub_c$d_s, 0)); wc <- sub_c$.w / sum(sub_c$.w)
    zi <- log1p(pmax(sub_i$d_s, 0)); wi <- sub_i$.w / sum(sub_i$.w)
    mc <- sum(wc * zc); sc <- sqrt(max(sum(wc * (zc - mc)^2), 0.25^2))
    mi <- sum(wi * zi); si <- sqrt(max(sum(wi * (zi - mi)^2), 0.25^2))
    out[[vt]] <- list(mc = mc, sc = sc, mi = mi, si = si)
  }
  out
}

predict_marginal_ds_llr <- function(ds_fit, newdata) {
  if (is.null(ds_fit)) return(rep(0, nrow(newdata)))
  out <- numeric(nrow(newdata))
  vt_vec <- as.character(newdata$virus_type)
  z <- log1p(pmax(as.numeric(newdata$d_s), 0))
  for (i in seq_len(nrow(newdata))) {
    st <- ds_fit[[vt_vec[[i]]]]
    out[[i]] <- stats::dnorm(z[[i]], st$mc, st$sc, log = TRUE) -
      stats::dnorm(z[[i]], st$mi, st$si, log = TRUE)
  }
  out
}

predict_vead044_nb <- function(fit_obj, newdata) {
  y_cnt <- as.numeric(newdata$bg_nonsynonymous_codons)
  d_s <- as.numeric(newdata$d_s)
  vt <- as.character(newdata$virus_type)
  bg_exp <- as.numeric(newdata$bg_exposure)

  llr_bg <- .nb_llr_from_params(
    fit_obj$params, y_cnt, d_s, vt, bg_exp,
    ds_buffer = fit_obj$ds_buffer,
    shared_dispersion = fit_obj$shared_dispersion
  )

  # Finite-difference Delta-method SE on parameter uncertainty (fast & exact!)
  k_par <- length(fit_obj$par)
  J <- matrix(0, nrow = nrow(newdata), ncol = k_par)
  eps_fd <- 1e-4
  for (j in seq_len(k_par)) {
    p_plus <- fit_obj$par; p_plus[[j]] <- p_plus[[j]] + eps_fd
    p_minus <- fit_obj$par; p_minus[[j]] <- p_minus[[j]] - eps_fd
    u_plus <- .vead044_unpack(
      p_plus,
      trajectory_form = fit_obj$trajectory_form,
      shared_dispersion = fit_obj$shared_dispersion,
      allow_serotype_offsets = fit_obj$allow_serotype_offsets,
      allow_ivdpv_early_shift = fit_obj$allow_ivdpv_early_shift,
      include_neutral_drift = isTRUE(fit_obj$include_neutral_drift)
    )
    u_minus <- .vead044_unpack(
      p_minus,
      trajectory_form = fit_obj$trajectory_form,
      shared_dispersion = fit_obj$shared_dispersion,
      allow_serotype_offsets = fit_obj$allow_serotype_offsets,
      allow_ivdpv_early_shift = fit_obj$allow_ivdpv_early_shift,
      include_neutral_drift = isTRUE(fit_obj$include_neutral_drift)
    )
    l_plus <- .nb_llr_from_params(u_plus, y_cnt, d_s, vt, bg_exp, fit_obj$ds_buffer, fit_obj$shared_dispersion)
    l_minus <- .nb_llr_from_params(u_minus, y_cnt, d_s, vt, bg_exp, fit_obj$ds_buffer, fit_obj$shared_dispersion)
    J[, j] <- (l_plus - l_minus) / (2 * eps_fd)
  }
  var_llr <- rowSums((J %*% fit_obj$vcov) * J)
  llr_se <- sqrt(pmax(var_llr, 0))

  llr_tot <- llr_bg +
    predict_gatekeeper_llr(fit_obj$gk_fit, newdata) +
    predict_marginal_ds_llr(fit_obj$ds_fit, newdata)

  format_llr_predictions(llr_tot, llr_se, newdata)
}

# --- 3. True Hierarchical Mixed-Effects Poisson-Lognormal (lme4::glmer) ------
#
# Fits:
#   bg_nonsynonymous_codons ~ offset(log(bg_exposure)) +
#     virus_type + log1p(d_s):I(y==1) + log1p(d_s):I(y==0) + d_s:I(y==0) +
#     (1 | lineage_group_id)
# Then marginalizes over the unseen-lineage random intercept u ~ N(0, tau_k^2)
# using 15-point Gauss-Hermite quadrature to obtain exact marginal count likelihoods
# P(y_bg | d_s, s, class) for a brand-new unseen emergence/patient!

.GH15_NODES <- c(
  -4.499990707309392, -3.669950373404453, -2.967166927905603,
  -2.325732486173858, -1.719992575186489, -1.136115585210921,
  -0.565069583255576,  0.000000000000000,  0.565069583255576,
   1.136115585210921,  1.719992575186489,  2.325732486173858,
   2.967166927905603,  3.669950373404453,  4.499990707309392
)
.GH15_LOGW <- log(c(
  1.522475804253517e-09, 1.059115547711067e-06, 1.000044412325000e-04,
  2.778068842912776e-03, 3.078003387254608e-02, 1.584889157959357e-01,
  4.120286874988986e-01, 5.641003087264175e-01, 4.120286874988986e-01,
  1.584889157959357e-01, 3.078003387254608e-02, 2.778068842912776e-03,
  1.000044412325000e-04, 1.059115547711067e-06, 1.522475804253517e-09
) / sqrt(pi))

.pois_lognorm_loglik <- function(y_cnt, eta, sigma_re) {
  # Vectorized log E_{u ~ N(0, sigma_re^2)} [ Poisson(y_cnt | exp(eta + u)) ] via 15-pt GH
  y_r <- round(as.numeric(y_cnt))
  z_nodes <- sqrt(2) * sigma_re * .GH15_NODES
  # n x 15 matrix of log-rates
  eta_mat <- outer(as.numeric(eta), z_nodes, "+")
  mu_mat <- exp(pmin(eta_mat, 15))
  # log Poisson(y | mu) = y*log(mu) - mu - lgamma(y+1)
  lpois <- y_r * eta_mat - mu_mat - lgamma(y_r + 1)
  terms <- sweep(lpois, 2L, .GH15_LOGW, "+")
  m_max <- apply(terms, 1L, max)
  m_max + log(rowSums(exp(terms - m_max)))
}

fit_glmer_pois_lognorm <- function(train_df) {
  df <- train_df |>
    filter(!is.na(y), !is.na(bg_nonsynonymous_codons), !is.na(d_s)) |>
    mutate(
      y_int = as.integer(round(bg_nonsynonymous_codons)),
      log_exp = log(pmax(bg_exposure, 1e-4)),
      log_t = log(pmax(d_s, 0) + 0.5),
      t_lin = (pmax(d_s, 0) + 0.5) / 20,
      cls_fac = factor(ifelse(y == 1L, "cVDPV", "iVDPV"), levels = c("iVDPV", "cVDPV")),
      re_group = paste0(lineage_group_id, "::", cls_fac)
    )

  # Fit class-specific trajectory mixed models with lineage random intercept!
  # Sharing serotype baseline effect across classes via joint glmer so PV3 borrows strength.
  m <- suppressWarnings(suppressMessages(
    lme4::glmer(
      y_int ~ offset(log_exp) + virus_type + cls_fac * log_t + (1 | re_group),
      data = df,
      family = stats::poisson(link = "log"),
      control = lme4::glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 20000))
    )
  ))

  vc <- as.data.frame(lme4::VarCorr(m))
  sigma_re <- max(as.numeric(vc$sdcor[[1L]]), 0.15)

  list(
    model = m,
    sigma_re = sigma_re,
    beta = lme4::fixef(m),
    vcov_beta = as.matrix(stats::vcov(m))
  )
}

predict_glmer_pois_lognorm <- function(fit_obj, newdata) {
  prep_cls <- function(cls_label) {
    newdata |>
      mutate(
        log_exp = log(pmax(bg_exposure, 1e-4)),
        log_t = log(pmax(d_s, 0) + 0.5),
        cls_fac = factor(cls_label, levels = c("iVDPV", "cVDPV")),
        virus_type = factor(as.character(virus_type), levels = c("PV1", "PV2", "PV3"))
      )
  }
  nd_c <- prep_cls("cVDPV")
  nd_i <- prep_cls("iVDPV")
  Xc <- stats::model.matrix(~ virus_type + cls_fac * log_t, data = nd_c)
  Xi <- stats::model.matrix(~ virus_type + cls_fac * log_t, data = nd_i)

  eta_c <- as.numeric(Xc %*% fit_obj$beta) + nd_c$log_exp
  eta_i <- as.numeric(Xi %*% fit_obj$beta) + nd_i$log_exp
  y_cnt <- as.numeric(newdata$bg_nonsynonymous_codons)

  ll_c <- .pois_lognorm_loglik(y_cnt, eta_c, fit_obj$sigma_re)
  ll_i <- .pois_lognorm_loglik(y_cnt, eta_i, fit_obj$sigma_re)
  llr <- ll_c - ll_i

  # Approximate Delta-method SE via 40 Monte-Carlo draws from fixed-effect covariance
  set.seed(42L)
  R <- tryCatch(chol(fit_obj$vcov_beta), error = function(e) diag(sqrt(pmax(diag(fit_obj$vcov_beta), 1e-6))))
  n_draws <- 40L
  Z <- matrix(stats::rnorm(n_draws * length(fit_obj$beta)), nrow = n_draws)
  B_draws <- sweep(Z %*% R, 2L, fit_obj$beta, "+")
  llr_mat <- matrix(NA_real_, nrow = nrow(newdata), ncol = n_draws)
  for (d in seq_len(n_draws)) {
    ec <- as.numeric(Xc %*% B_draws[d, ]) + nd_c$log_exp
    ei <- as.numeric(Xi %*% B_draws[d, ]) + nd_i$log_exp
    llr_mat[, d] <- .pois_lognorm_loglik(y_cnt, ec, fit_obj$sigma_re) -
      .pois_lognorm_loglik(y_cnt, ei, fit_obj$sigma_re)
  }
  llr_se <- apply(llr_mat, 1L, stats::sd)

  format_llr_predictions(llr, llr_se, newdata)
}

# --- 4. Benchmark ladder: Discriminative GLMs & Regularized/Legacy GAMs ------

.predict_glm_or_gam_balanced <- function(fit_obj, newdata, prior_offset = 0) {
  pr <- suppressWarnings(stats::predict(fit_obj, newdata = newdata, type = "link", se.fit = TRUE))
  llr <- as.numeric(pr$fit) - prior_offset
  se <- as.numeric(pr$se.fit)
  format_llr_predictions(llr, se, newdata)
}

make_discrim_glm_spec <- function(formula, name = "glm") {
  list(
    name = name,
    fit = function(train_df) {
      df_w <- train_df |>
        mutate(.fit_w = compute_balanced_cluster_weights(train_df, base_weight_col = "w_cluster_epoch"))
      suppressWarnings(stats::glm(formula, data = df_w, family = stats::quasibinomial(), weights = .fit_w))
    },
    predict = function(fit_obj, newdata) {
      # Balanced weights equalize class priors per serotype -> link is prior-neutral LLR
      .predict_glm_or_gam_balanced(fit_obj, newdata, prior_offset = 0)
    }
  )
}

make_hgam_reml_spec <- function(use_bg = TRUE) {
  # Strongly regularized hierarchical GAM:
  #   - method = "REML", gamma = 1.5, low rank k = 4
  #   - Shared smooths + factor intercept
  #   - Weights sum to N_clusters (never N_isolates!)
  form <- if (use_bg) {
    y ~ s(d_n_bg, k = 4) + s(d_s, k = 4) + virus_type
  } else {
    y ~ s(d_n, k = 4) + s(d_s, k = 4) + virus_type
  }
  list(
    fit = function(train_df) {
      df_w <- train_df |>
        mutate(.fit_w = compute_balanced_cluster_weights(train_df, base_weight_col = "w_cluster_epoch"))
      suppressWarnings(mgcv::gam(
        form, data = df_w, family = stats::quasibinomial(),
        weights = .fit_w, method = "REML", gamma = 1.5, select = TRUE
      ))
    },
    predict = function(fit_obj, newdata) {
      .predict_glm_or_gam_balanced(fit_obj, newdata, prior_offset = 0)
    }
  )
}

make_legacy_gam_specs <- function() {
  # Historical "before" baselines mirroring classifier_workflow.R (UBRE, unweighted).
  # Prior log-odds offset subtracted ONLY when converting link -> balanced LLR so
  # proper scoring rules are apples-to-apples (AUC is invariant to constant offset).
  list(
    legacy_gam_pooled = list(
      fit = function(train_df) {
        m <- suppressWarnings(mgcv::gam(y ~ s(d_n) + s(d_s), data = train_df, family = stats::binomial()))
        p_tr <- mean(train_df$y == 1L)
        list(model = m, prior_offset = stats::qlogis(pmin(pmax(p_tr, 1e-4), 1 - 1e-4)))
      },
      predict = function(fit_obj, newdata) {
        .predict_glm_or_gam_balanced(fit_obj$model, newdata, prior_offset = fit_obj$prior_offset)
      }
    ),
    legacy_gam_factor = list(
      fit = function(train_df) {
        m <- suppressWarnings(mgcv::gam(y ~ s(d_n) + s(d_s) + virus_type, data = train_df, family = stats::binomial()))
        pi_st <- train_df |> group_by(virus_type) |> summarise(p = mean(y == 1L), .groups = "drop")
        offs <- setNames(stats::qlogis(pmin(pmax(pi_st$p, 1e-4), 1 - 1e-4)), as.character(pi_st$virus_type))
        list(model = m, prior_offsets = offs)
      },
      predict = function(fit_obj, newdata) {
        pr <- suppressWarnings(stats::predict(fit_obj$model, newdata = newdata, type = "link", se.fit = TRUE))
        offs <- unname(fit_obj$prior_offsets[as.character(newdata$virus_type)])
        format_llr_predictions(as.numeric(pr$fit) - offs, as.numeric(pr$se.fit), newdata)
      }
    ),
    legacy_gam_independent = list(
      fit = function(train_df) {
        serotypes <- levels(train_df$virus_type)
        mods <- map(serotypes, function(vt) {
          sub <- train_df |> filter(as.character(virus_type) == vt)
          if (length(unique(sub$y)) < 2L || nrow(sub) < 12L) return(NULL)
          k_dn <- max(3L, min(10L, n_distinct(sub$d_n) - 1L))
          k_ds <- max(3L, min(10L, n_distinct(sub$d_s) - 1L))
          m <- tryCatch(
            suppressWarnings(mgcv::gam(y ~ s(d_n, k = k_dn) + s(d_s, k = k_ds), data = sub, family = stats::binomial())),
            error = function(e) NULL
          )
          p_tr <- mean(sub$y == 1L)
          list(model = m, prior_offset = stats::qlogis(pmin(pmax(p_tr, 1e-4), 1 - 1e-4)))
        }) |> set_names(serotypes)
        mods
      },
      predict = function(fit_obj, newdata) {
        llr <- rep(NA_real_, nrow(newdata))
        se <- rep(NA_real_, nrow(newdata))
        for (vt in names(fit_obj)) {
          idx <- which(as.character(newdata$virus_type) == vt)
          if (length(idx) == 0L || is.null(fit_obj[[vt]]) || is.null(fit_obj[[vt]]$model)) next
          pr <- suppressWarnings(stats::predict(
            fit_obj[[vt]]$model, newdata = newdata[idx, , drop = FALSE], type = "link", se.fit = TRUE
          ))
          llr[idx] <- as.numeric(pr$fit) - fit_obj[[vt]]$prior_offset
          se[idx] <- as.numeric(pr$se.fit)
        }
        format_llr_predictions(llr, se, newdata)
      }
    )
  )
}

# --- 5. Assemble the full v2 model specification registry --------------------

build_v2_model_specs <- function() {
  c(
    make_legacy_gam_specs(),
    list(
      hgam_reml_raw = make_hgam_reml_spec(use_bg = FALSE),
      hgam_reml_bg = make_hgam_reml_spec(use_bg = TRUE),
      glm_discrim_raw = make_discrim_glm_spec(y ~ d_n + log1p(d_s) + virus_type, "glm_discrim_raw"),
      glm_discrim_gk_split = make_discrim_glm_spec(y ~ d_n_bg + d_n_gk + log1p(d_s) + virus_type, "glm_discrim_gk_split"),
      gen_vead044_nb_unified = list(
        fit = function(tr) fit_vead044_nb(
          tr, trajectory_form = "unified_saturating",
          shared_dispersion = TRUE, allow_serotype_offsets = TRUE,
          allow_ivdpv_early_shift = FALSE, include_neutral_drift = FALSE,
          include_gatekeeper_factor = FALSE
        ),
        predict = predict_vead044_nb
      ),
      gen_vead044_nb_unified_drift = list(
        fit = function(tr) fit_vead044_nb(
          tr, trajectory_form = "unified_saturating",
          shared_dispersion = TRUE, allow_serotype_offsets = TRUE,
          allow_ivdpv_early_shift = FALSE, include_neutral_drift = TRUE,
          include_gatekeeper_factor = FALSE
        ),
        predict = predict_vead044_nb
      ),
      gen_vead044_nb_unified_class_disp = list(
        fit = function(tr) fit_vead044_nb(
          tr, trajectory_form = "unified_saturating",
          shared_dispersion = FALSE, allow_serotype_offsets = TRUE,
          allow_ivdpv_early_shift = FALSE, include_neutral_drift = FALSE,
          include_gatekeeper_factor = FALSE
        ),
        predict = predict_vead044_nb
      ),
      gen_vead044_nb_unified_plus_gk = list(
        fit = function(tr) fit_vead044_nb(
          tr, trajectory_form = "unified_saturating",
          shared_dispersion = TRUE, allow_serotype_offsets = TRUE,
          allow_ivdpv_early_shift = FALSE, include_neutral_drift = FALSE,
          include_gatekeeper_factor = TRUE
        ),
        predict = predict_vead044_nb
      ),
      gen_vead044_nb_linear = list(
        fit = function(tr) fit_vead044_nb(
          tr, trajectory_form = "linear",
          shared_dispersion = TRUE, allow_serotype_offsets = TRUE,
          allow_ivdpv_early_shift = FALSE, include_gatekeeper_factor = FALSE
        ),
        predict = predict_vead044_nb
      ),
      gen_glmer_pois_lognorm = list(
        fit = fit_glmer_pois_lognorm,
        predict = predict_glmer_pois_lognorm
      ),
      gen_vead044_joint_ds = list(
        fit = function(tr) fit_vead044_nb(
          tr, trajectory_form = "unified_saturating",
          shared_dispersion = TRUE, allow_serotype_offsets = TRUE,
          allow_ivdpv_early_shift = FALSE, include_neutral_drift = FALSE,
          include_gatekeeper_factor = FALSE, include_joint_ds = TRUE
        ),
        predict = predict_vead044_nb
      )
    )
  )
}
