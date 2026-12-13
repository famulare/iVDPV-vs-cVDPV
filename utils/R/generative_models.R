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

saturating_clock_integral <- function(kappa, t_s) {
  # Numerically exact evaluation of (1 - exp(-kappa * t_s)) / kappa with smooth
  # limit -> t_s as kappa -> 0. Matches Excel's 3rd-order Taylor cutoff z < 1e-4
  # to < 1e-13 relative error with zero transient 0/0 divisions.
  z <- kappa * t_s
  k_safe <- ifelse(kappa > 0, kappa, 1.0)
  ifelse(z < 1e-4, t_s * (1 - 0.5 * z + (z^2) / 6), -expm1(-z) / k_safe)
}

unpack_single_channel_params <- function(par,
                            trajectory_form = c("unified_saturating", "linear"),
                            shared_dispersion = TRUE,
                            allow_serotype_offsets = TRUE,
                            allow_ivdpv_early_shift = FALSE,
                            include_neutral_drift = FALSE,
                            serotype_kappa_i = FALSE,
                            l_max = c(PV1 = 298, PV2 = 300, PV3 = 298)) {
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
    if (serotype_kappa_i) {
      u_ki <- c(PV1 = par[[idx]], PV2 = par[[idx + 1L]], PV3 = par[[idx + 2L]])
      idx <- idx + 3L
      delta_kappa <- exp(par[[idx]]); idx <- idx + 1L
      # Physical VP1 codon bound: M_{I,s} = L_s * plogis(-u_{I,s}) in (0, L_s),
      # so kappa_{I,s} = omega_0 / M_{I,s} >= omega_0 / L_s smoothly everywhere.
      p_perm_i <- stats::plogis(-u_ki)
      m_i <- l_max[c("PV1", "PV2", "PV3")] * p_perm_i
      kappa_i <- omega_0 / m_i
      kappa_c <- kappa_i + delta_kappa
      m_c <- omega_0 / kappa_c
    } else {
      u_ki <- NULL
      p_perm_i <- NULL
      kappa_i <- exp(par[[idx]]); idx <- idx + 1L
      delta_kappa <- exp(par[[idx]]); idx <- idx + 1L
      kappa_c <- kappa_i + delta_kappa
      m_c <- omega_0 / kappa_c
      m_i <- omega_0 / kappa_i
    }
    omega_neut <- if (include_neutral_drift) exp(par[[idx]]) else 0.0
    if (include_neutral_drift) idx <- idx + 1L

    omega_c <- NA_real_
    delta_omega <- NA_real_
    omega_i <- NA_real_
  } else {
    omega_c <- exp(par[[idx]]); idx <- idx + 1L
    delta_omega <- exp(par[[idx]]); idx <- idx + 1L
    omega_i <- omega_c + delta_omega
    omega_0 <- NA_real_
    u_ki <- NULL
    p_perm_i <- NULL
    kappa_c <- NA_real_
    kappa_i <- NA_real_
    delta_kappa <- NA_real_
    m_c <- Inf
    m_i <- Inf
    omega_neut <- 0.0
  }

  ivdpv_early_mult <- if (allow_ivdpv_early_shift) exp(par[[idx]]) else 1.0
  if (allow_ivdpv_early_shift) idx <- idx + 1L

  theta_c <- exp(pmin(pmax(par[[idx]], -8), 10)); idx <- idx + 1L
  theta_i <- if (shared_dispersion) theta_c else exp(pmin(pmax(par[[idx]], -8), 10))

  list(
    trajectory_form = trajectory_form,
    serotype_kappa_i = serotype_kappa_i,
    l_max = l_max,
    alpha = c(PV1 = alpha_pv1, PV2 = alpha_pv2, PV3 = alpha_pv3),
    tau = tau,
    omega_0 = omega_0,
    u_ki = u_ki,
    p_perm_i = p_perm_i,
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

compute_single_channel_expected_counts <- function(p, d_s, virus_type, bg_exposure, ds_buffer = 0.5) {
  t_s <- pmax(as.numeric(d_s), 0) + ds_buffer
  exp_fac <- pmax(as.numeric(bg_exposure), 1e-4)
  vt_chr <- as.character(virus_type)
  a_s <- unname(p$alpha[vt_chr])
  burst <- a_s * (1 - exp(-t_s / p$tau))

  if (identical(p$trajectory_form, "unified_saturating")) {
    kc <- if (length(p$kappa_c) == 1L) p$kappa_c else unname(p$kappa_c[vt_chr])
    ki <- if (length(p$kappa_i) == 1L) p$kappa_i else unname(p$kappa_i[vt_chr])
    base_c <- burst + p$omega_0 * saturating_clock_integral(kc, t_s) + p$omega_neut * t_s
    base_i <- (p$ivdpv_early_mult * burst) + p$omega_0 * saturating_clock_integral(ki, t_s) + p$omega_neut * t_s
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
  m <- compute_single_channel_expected_counts(p, d_s, virus_type, bg_exposure, ds_buffer = ds_buffer)
  if (shared_dispersion) {
    th <- p$theta_c
    y_cnt * log((m$mu_c * (th + m$mu_i)) / (m$mu_i * (th + m$mu_c))) +
      th * log((th + m$mu_i) / (th + m$mu_c))
  } else {
    stats::dnbinom(round(y_cnt), mu = m$mu_c, size = p$theta_c, log = TRUE) -
      stats::dnbinom(round(y_cnt), mu = m$mu_i, size = p$theta_i, log = TRUE)
  }
}

.infer_compartment_lmax <- function(df, outcome_compartment = c("bg", "core", "nag")) {
  outcome_compartment <- match.arg(outcome_compartment)
  defaults <- switch(
    outcome_compartment,
    bg = c(PV1 = 298, PV2 = 300, PV3 = 298),
    core = c(PV1 = 270, PV2 = 270, PV3 = 267),
    nag = c(PV1 = 28, PV2 = 30, PV3 = 31)
  )
  tot_col <- paste0(outcome_compartment, "_total_codons")
  if (!tot_col %in% names(df)) return(defaults)
  out <- defaults
  for (vt in c("PV1", "PV2", "PV3")) {
    vals <- df[[tot_col]][as.character(df$virus_type) == vt]
    vals <- vals[!is.na(vals) & vals > 0]
    if (length(vals) > 0L) out[[vt]] <- as.numeric(stats::median(vals))
  }
  out
}

fit_single_channel_nb_model <- function(train_df,
                           trajectory_form = c("unified_saturating", "linear"),
                           shared_dispersion = TRUE,
                           allow_serotype_offsets = TRUE,
                           allow_ivdpv_early_shift = FALSE,
                           include_neutral_drift = FALSE,
                           serotype_kappa_i = FALSE,
                           use_vdpv_truncation = FALSE,
                           outcome_compartment = c("bg", "core", "nag"),
                           ds_buffer = 0.5,
                           serotype_shrink_sd = 0.75,
                           kappa_shrink_sd = 1.25,
                           use_balanced_weights = TRUE,
                           include_gatekeeper_factor = FALSE,
                           include_joint_ds = FALSE) {
  trajectory_form <- match.arg(trajectory_form)
  outcome_compartment <- match.arg(outcome_compartment)
  if (serotype_kappa_i && trajectory_form != "unified_saturating") {
    stop("serotype_kappa_i = TRUE requires trajectory_form = 'unified_saturating'")
  }

  y_col <- paste0(outcome_compartment, "_nonsynonymous_codons")
  exp_col <- paste0(outcome_compartment, "_exposure")
  ymin_col <- if (outcome_compartment == "core") "y_min_core" else if (outcome_compartment == "bg") "y_min_bg" else NULL

  df <- train_df |> filter(!is.na(y), !is.na(.data[[y_col]]), !is.na(d_s))
  y_int <- as.integer(round(as.numeric(df[[y_col]])))
  y_uniq <- sort(unique(y_int))
  y_map <- match(y_int, y_uniq)
  lgamma_y1 <- lgamma(y_int + 1)
  is_c <- as.integer(df$y) == 1L
  t_s <- pmax(as.numeric(df$d_s), 0) + ds_buffer
  vt_idx <- match(as.character(df$virus_type), c("PV1", "PV2", "PV3"))
  exp_fac <- pmax(as.numeric(df[[exp_col]]), 1e-4)
  l_max <- .infer_compartment_lmax(df, outcome_compartment)

  # Observation-model GPEI VDPV left-truncation (training ONLY; epi-linked rows
  # below GPEI nt cutoff have y_min == 0 and enter uncensored).
  if (use_vdpv_truncation && !is.null(ymin_col) && ymin_col %in% names(df)) {
    y_min_vec <- as.integer(pmax(df[[ymin_col]], 0L))
    # Safety: ensure y_min never exceeds observed count (holds identically under exact nt partition)
    y_min_vec <- pmin(y_min_vec, y_int)
    trunc_idx <- which(y_min_vec > 0L)
    y_min_pos <- y_min_vec[trunc_idx]
  } else {
    trunc_idx <- integer(0L)
    y_min_pos <- integer(0L)
  }

  w <- if (use_balanced_weights) {
    compute_balanced_cluster_weights(df, base_weight_col = "w_cluster_epoch")
  } else {
    df$w_cluster_epoch
  }

  init_par <- if (allow_serotype_offsets) {
    c(log_alpha_pv1 = log(1.5), log_alpha_pv2 = log(0.9), log_alpha_pv3 = log(2.0))
  } else {
    c(log_alpha_base = log(1.3))
  }

  if (trajectory_form == "unified_saturating") {
    if (serotype_kappa_i) {
      init_par <- c(
        init_par,
        log_tau = log(1.5),
        log_omega_0 = log(0.22),
        u_ki_pv1 = 1.5,
        u_ki_pv2 = 0.0,
        u_ki_pv3 = 0.5,
        log_delta_kappa = log(0.06)
      )
    } else {
      init_par <- c(
        init_par,
        log_tau = log(2.0),
        log_omega_0 = log(0.22),
        log_kappa_i = log(0.001),
        log_delta_kappa = log(0.06)
      )
    }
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
    p <- unpack_single_channel_params(
      par,
      trajectory_form = trajectory_form,
      shared_dispersion = shared_dispersion,
      allow_serotype_offsets = allow_serotype_offsets,
      allow_ivdpv_early_shift = allow_ivdpv_early_shift,
      include_neutral_drift = include_neutral_drift,
      serotype_kappa_i = serotype_kappa_i,
      l_max = l_max
    )
    a_s <- unname(p$alpha)[vt_idx]
    burst <- a_s * (1 - exp(-t_s / p$tau))
    if (trajectory_form == "unified_saturating") {
      kc <- if (serotype_kappa_i) unname(p$kappa_c)[vt_idx] else p$kappa_c
      ki <- if (serotype_kappa_i) unname(p$kappa_i)[vt_idx] else p$kappa_i
      base_c <- burst + p$omega_0 * saturating_clock_integral(kc, t_s) + p$omega_neut * t_s
      base_i <- (p$ivdpv_early_mult * burst) + p$omega_0 * saturating_clock_integral(ki, t_s) + p$omega_neut * t_s
    } else {
      base_c <- burst + p$omega_c * t_s
      base_i <- (p$ivdpv_early_mult * burst) + p$omega_i * t_s
    }
    mu_obs <- pmax(exp_fac * ifelse(is_c, base_c, base_i), 1e-6)

    if (shared_dispersion) {
      th <- p$theta_c
      lg_term <- (lgamma(y_uniq + th) - lgamma(th))[y_map] - lgamma_y1
      ll <- lg_term + th * log(th / (th + mu_obs)) + y_int * log(mu_obs / (th + mu_obs))
      if (length(trunc_idx) > 0L) {
        log_p_ge <- stats::pnbinom(y_min_pos - 1L, mu = mu_obs[trunc_idx], size = th,
                                   lower.tail = FALSE, log.p = TRUE)
        ll[trunc_idx] <- ll[trunc_idx] - log_p_ge
      }
    } else {
      th_c <- p$theta_c; th_i <- p$theta_i
      lg_c <- (lgamma(y_uniq + th_c) - lgamma(th_c))[y_map] - lgamma_y1
      lg_i <- (lgamma(y_uniq + th_i) - lgamma(th_i))[y_map] - lgamma_y1
      th_obs <- ifelse(is_c, th_c, th_i)
      lg_term <- ifelse(is_c, lg_c, lg_i)
      ll <- lg_term + th_obs * log(th_obs / (th_obs + mu_obs)) + y_int * log(mu_obs / (th_obs + mu_obs))
      if (length(trunc_idx) > 0L) {
        log_p_ge <- stats::pnbinom(y_min_pos - 1L, mu = mu_obs[trunc_idx], size = th_obs[trunc_idx],
                                   lower.tail = FALSE, log.p = TRUE)
        ll[trunc_idx] <- ll[trunc_idx] - log_p_ge
      }
    }
    if (any(!is.finite(ll))) return(1e12)

    # Weakly informative biological priors (anchored to vead044 scale; symmetric
    # hierarchical shrinkage across PV1/PV2/PV3).
    log_alphas <- log(p$alpha)
    mean_la <- mean(log_alphas)
    pen <- 0.5 * ((mean_la - log(1.5)) / 1.5)^2 +
      0.5 * ((log(p$theta_c) - log(6.0)) / 1.2)^2
    if (allow_serotype_offsets) {
      pen <- pen + 0.5 * sum((log_alphas - mean_la)^2) / (serotype_shrink_sd^2)
    }

    if (trajectory_form == "unified_saturating") {
      pen <- pen +
        0.5 * ((log(p$tau) - log(3.0)) / 1.0)^2 +
        0.5 * ((log(p$omega_0) - log(0.22)) / 1.2)^2 +
        0.5 * ((log(p$delta_kappa) - log(0.05)) / 1.5)^2
      if (serotype_kappa_i) {
        # Hierarchical partial pooling on log(kappa_{I,s}) so PV3 borrows the
        # cross-serotype mean while PV1 and PV2 separate only as far as data earn.
        # Tiny quadratic stabilizer on u_ki prevents flat gradients at p_perm -> 1.
        log_ki_vec <- log(p$kappa_i)
        mean_lki <- mean(log_ki_vec)
        pen <- pen +
          0.5 * sum((log_ki_vec - mean_lki)^2) / (kappa_shrink_sd^2) +
          0.5 * (mean(p$kappa_i) / 0.10)^2 +
          1e-3 * sum(p$u_ki^2)
      } else {
        log_ki <- log(p$kappa_i)
        pen <- pen +
          0.5 * (p$kappa_i / 0.10)^2 +
          1e-3 * exp(pmin(-2.0 * (log_ki + 8.5), 40))
      }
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
    control = list(maxit = 500, reltol = 1e-8)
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
    params = unpack_single_channel_params(
      opt$par,
      trajectory_form = trajectory_form,
      shared_dispersion = shared_dispersion,
      allow_serotype_offsets = allow_serotype_offsets,
      allow_ivdpv_early_shift = allow_ivdpv_early_shift,
      include_neutral_drift = include_neutral_drift,
      serotype_kappa_i = serotype_kappa_i,
      l_max = l_max
    ),
    convergence = opt$convergence,
    objective = opt$value,
    trajectory_form = trajectory_form,
    shared_dispersion = shared_dispersion,
    allow_serotype_offsets = allow_serotype_offsets,
    allow_ivdpv_early_shift = allow_ivdpv_early_shift,
    include_neutral_drift = include_neutral_drift,
    serotype_kappa_i = serotype_kappa_i,
    use_vdpv_truncation = use_vdpv_truncation,
    outcome_compartment = outcome_compartment,
    l_max = l_max,
    ds_buffer = ds_buffer,
    gk_fit = gk_fit,
    ds_fit = ds_fit,
    n_train_clusters = nrow(distinct(df, lineage_group_id, y)),
    n_truncated_rows = length(trunc_idx)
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

predict_single_channel_nb_model <- function(fit_obj, newdata) {
  comp <- fit_obj$outcome_compartment %||% "bg"
  y_col <- paste0(comp, "_nonsynonymous_codons")
  exp_col <- paste0(comp, "_exposure")
  y_cnt <- as.numeric(newdata[[y_col]])
  d_s <- as.numeric(newdata$d_s)
  vt <- as.character(newdata$virus_type)
  exp_use <- if (exp_col %in% names(newdata)) as.numeric(newdata[[exp_col]]) else as.numeric(newdata$bg_exposure)

  # Prediction ALWAYS uses the untruncated generative LLR so scoring is smooth
  # and continuous below, at, and above the GPEI VDPV threshold.
  llr_bg <- .nb_llr_from_params(
    fit_obj$params, y_cnt, d_s, vt, exp_use,
    ds_buffer = fit_obj$ds_buffer,
    shared_dispersion = fit_obj$shared_dispersion
  )

  # Finite-difference Delta-method SE on parameter uncertainty (fast & exact!)
  k_par <- length(fit_obj$par)
  J <- matrix(0, nrow = nrow(newdata), ncol = k_par)
  eps_fd <- 1e-4
  serotype_ki <- isTRUE(fit_obj$serotype_kappa_i)
  l_max <- fit_obj$l_max %||% c(PV1 = 298, PV2 = 300, PV3 = 298)
  for (j in seq_len(k_par)) {
    p_plus <- fit_obj$par; p_plus[[j]] <- p_plus[[j]] + eps_fd
    p_minus <- fit_obj$par; p_minus[[j]] <- p_minus[[j]] - eps_fd
    u_plus <- unpack_single_channel_params(
      p_plus,
      trajectory_form = fit_obj$trajectory_form,
      shared_dispersion = fit_obj$shared_dispersion,
      allow_serotype_offsets = fit_obj$allow_serotype_offsets,
      allow_ivdpv_early_shift = fit_obj$allow_ivdpv_early_shift,
      include_neutral_drift = isTRUE(fit_obj$include_neutral_drift),
      serotype_kappa_i = serotype_ki,
      l_max = l_max
    )
    u_minus <- unpack_single_channel_params(
      p_minus,
      trajectory_form = fit_obj$trajectory_form,
      shared_dispersion = fit_obj$shared_dispersion,
      allow_serotype_offsets = fit_obj$allow_serotype_offsets,
      allow_ivdpv_early_shift = fit_obj$allow_ivdpv_early_shift,
      include_neutral_drift = isTRUE(fit_obj$include_neutral_drift),
      serotype_kappa_i = serotype_ki,
      l_max = l_max
    )
    l_plus <- .nb_llr_from_params(u_plus, y_cnt, d_s, vt, exp_use, fit_obj$ds_buffer, fit_obj$shared_dispersion)
    l_minus <- .nb_llr_from_params(u_minus, y_cnt, d_s, vt, exp_use, fit_obj$ds_buffer, fit_obj$shared_dispersion)
    J[, j] <- (l_plus - l_minus) / (2 * eps_fd)
  }
  var_llr <- rowSums((J %*% fit_obj$vcov) * J)
  llr_se <- sqrt(pmax(var_llr, 0))

  llr_tot <- llr_bg +
    predict_gatekeeper_llr(fit_obj$gk_fit, newdata) +
    predict_marginal_ds_llr(fit_obj$ds_fit, newdata)

  format_llr_predictions(llr_tot, llr_se, newdata)
}

# --- 2b. Joint Two-Channel Structural Model (Core + N-Ag) --------------------
#
# Partitions non-gatekeeper VP1 codons a priori via POLIO_unified MSA homology
# (Hogle 1985 / Minor 1986 / Page 1988) into:
#   - Core (~267-270 codons): universal vead044 purifying-selection ODE with
#     hierarchically pooled serotype kappa_{I,core,s} bounded by L_core, shared
#     delta_kappa_core > 0 => strict mu_C_core < mu_I_core across all serotypes.
#   - N-Ag (~28-31 codons: N-Ag1/BC, N-Ag2/EF, N-Ag3a/C-term minus gatekeepers):
#     same saturating ODE + strongly shrunk zero-centered serotype early
#     transmission-adaptation offset delta_nag_s, gated smoothly by
#     (1 - exp(-d_s / tau_rev)) so origin symmetry holds identically at d_s = 0.
#
# Training observation likelihood applies exact discrete convolution left-
# truncation on Y_core + Y_nag >= y_min_bg ONLY for GPEI threshold-ascertained
# rows (epi-linked sub-threshold rows enter uncensored). Prediction ALWAYS uses
# the untruncated joint LLR = LLR_core + LLR_nag (smooth below & above T_s).

log_prob_nb_sum_ge <- function(y_min, mu1, th1, mu2, th2) {
  # Exact vectorized log P(Y1 + Y2 >= m) via strictly positive log-sum-exp convolution:
  #   P(Y1 + Y2 >= m) = P(Y1 >= m) + sum_{u=0}^{m-1} P(Y1 = u) * P(Y2 >= m - u)
  # Zero subtraction, zero underflow; vectorized over rows for u = 0..(max_m - 1).
  n <- length(y_min)
  if (n == 0L) return(numeric(0L))
  max_m <- max(y_min)
  if (max_m <= 0L) return(rep(0.0, n))

  lp_mat <- matrix(-Inf, nrow = n, ncol = max_m + 1L)
  pos <- y_min > 0L
  if (any(pos)) {
    lp_mat[pos, 1L] <- stats::pnbinom(
      y_min[pos] - 1L, mu = mu1[pos], size = th1,
      lower.tail = FALSE, log.p = TRUE
    )
    for (u in 0L:(max_m - 1L)) {
      act <- y_min > u
      if (any(act)) {
        lp_mat[act, u + 2L] <-
          stats::dnbinom(u, mu = mu1[act], size = th1, log = TRUE) +
          stats::pnbinom(
            y_min[act] - u - 1L, mu = mu2[act], size = th2,
            lower.tail = FALSE, log.p = TRUE
          )
      }
    }
  }
  out <- numeric(n)
  if (any(pos)) {
    sub <- lp_mat[pos, , drop = FALSE]
    mx <- sub[, 1L]
    for (cc in 2L:ncol(sub)) mx <- pmax(mx, sub[, cc])
    out[pos] <- ifelse(is.finite(mx), mx + log(rowSums(exp(sub - mx))), -Inf)
  }
  out
}

unpack_two_channel_params <- function(par,
                                        l_core = c(PV1 = 270, PV2 = 270, PV3 = 267),
                                        l_nag = c(PV1 = 28, PV2 = 30, PV3 = 31),
                                        serotype_kappa_i = TRUE) {
  # Layout (18 parameters when serotype_kappa_i = TRUE; 16 when FALSE):
  #   Core (10 or 8):
  #     1..3: log_alpha_core (PV1, PV2, PV3)
  #     4:    log_tau_rev (shared early reversion timescale)
  #     5:    log_omega_0_core
  #     6..8 (or 6): u_ki_core (PV1, PV2, PV3) [or single u_ki_core]
  #     9 (or 7): log_delta_kappa_core
  #     10 (or 8): log_theta_core
  #   N-Ag (10):
  #     log_alpha_nag_i (PV1, PV2, PV3)
  #     delta_nag_c (PV1, PV2, PV3)  [class-C early adaptive burst log-multiplier]
  #     log_omega_0_nag
  #     u_ki_nag (shared across serotypes, physically bounded by mean(L_nag))
  #     log_delta_kappa_nag
  #     log_theta_nag
  idx <- 1L
  alpha_core <- c(PV1 = exp(par[[idx]]), PV2 = exp(par[[idx + 1L]]), PV3 = exp(par[[idx + 2L]]))
  idx <- idx + 3L
  tau_rev <- exp(par[[idx]]); idx <- idx + 1L
  omega_0_core <- exp(par[[idx]]); idx <- idx + 1L

  if (serotype_kappa_i) {
    u_ki_core <- c(PV1 = par[[idx]], PV2 = par[[idx + 1L]], PV3 = par[[idx + 2L]])
    idx <- idx + 3L
    p_perm_i_core <- stats::plogis(-u_ki_core)
    m_i_core <- l_core[c("PV1", "PV2", "PV3")] * p_perm_i_core
    kappa_i_core <- omega_0_core / m_i_core
  } else {
    u_ki_core <- par[[idx]]; idx <- idx + 1L
    p_perm_i_core <- stats::plogis(-u_ki_core)
    m_i_core <- l_core[c("PV1", "PV2", "PV3")] * p_perm_i_core
    kappa_i_core <- omega_0_core / m_i_core
  }
  delta_kappa_core <- exp(par[[idx]]); idx <- idx + 1L
  kappa_c_core <- kappa_i_core + delta_kappa_core
  m_c_core <- omega_0_core / kappa_c_core
  theta_core <- exp(pmin(pmax(par[[idx]], -8), 10)); idx <- idx + 1L

  alpha_nag_i <- c(PV1 = exp(par[[idx]]), PV2 = exp(par[[idx + 1L]]), PV3 = exp(par[[idx + 2L]]))
  idx <- idx + 3L
  delta_nag <- c(PV1 = par[[idx]], PV2 = par[[idx + 1L]], PV3 = par[[idx + 2L]])
  idx <- idx + 3L
  alpha_nag_c <- alpha_nag_i * exp(delta_nag)
  omega_0_nag <- exp(par[[idx]]); idx <- idx + 1L
  u_ki_nag <- par[[idx]]; idx <- idx + 1L
  p_perm_i_nag <- stats::plogis(-u_ki_nag)
  l_nag_mean <- mean(l_nag)
  m_i_nag <- l_nag_mean * p_perm_i_nag
  kappa_i_nag <- omega_0_nag / m_i_nag
  delta_kappa_nag <- exp(par[[idx]]); idx <- idx + 1L
  kappa_c_nag <- kappa_i_nag + delta_kappa_nag
  m_c_nag <- omega_0_nag / kappa_c_nag
  theta_nag <- exp(pmin(pmax(par[[idx]], -8), 10))

  list(
    trajectory_form = "unified_saturating_two_channel",
    serotype_kappa_i = serotype_kappa_i,
    l_core = l_core,
    l_nag = l_nag,
    tau = tau_rev,
    # Core parameters
    alpha_core = alpha_core,
    omega_0_core = omega_0_core,
    u_ki_core = u_ki_core,
    p_perm_i_core = p_perm_i_core,
    kappa_i_core = kappa_i_core,
    delta_kappa_core = delta_kappa_core,
    kappa_c_core = kappa_c_core,
    m_i_core = m_i_core,
    m_c_core = m_c_core,
    theta_core = theta_core,
    # N-Ag parameters
    alpha_nag_i = alpha_nag_i,
    delta_nag = delta_nag,
    alpha_nag_c = alpha_nag_c,
    omega_0_nag = omega_0_nag,
    u_ki_nag = u_ki_nag,
    p_perm_i_nag = p_perm_i_nag,
    kappa_i_nag = kappa_i_nag,
    delta_kappa_nag = delta_kappa_nag,
    kappa_c_nag = kappa_c_nag,
    m_i_nag = m_i_nag,
    m_c_nag = m_c_nag,
    theta_nag = theta_nag
  )
}

compute_two_channel_expected_counts <- function(p, d_s, virus_type, core_exposure, nag_exposure, ds_buffer = 0.5) {
  d_s_pos <- pmax(as.numeric(d_s), 0)
  t_s <- d_s_pos + ds_buffer
  vt_chr <- as.character(virus_type)
  ef_core <- pmax(as.numeric(core_exposure), 1e-4)
  ef_nag <- pmax(as.numeric(nag_exposure), 1e-4)

  rev_ramp <- 1 - exp(-t_s / p$tau)
  # Smooth origin-preserving gate for class-differential N-Ag burst: 0 at d_s = 0 -> 1 for d_s >= 3
  adapt_gate <- 1 - exp(-d_s_pos / p$tau)

  # Core channel (strictly ordered: mu_c_core < mu_i_core for all t_s > 0)
  ac <- unname(p$alpha_core[vt_chr]) * rev_ramp
  kc_core <- unname(p$kappa_c_core[vt_chr])
  ki_core <- unname(p$kappa_i_core[vt_chr])
  mu_c_core <- pmax(ef_core * (ac + p$omega_0_core * saturating_clock_integral(kc_core, t_s)), 1e-6)
  mu_i_core <- pmax(ef_core * (ac + p$omega_0_core * saturating_clock_integral(ki_core, t_s)), 1e-6)

  # N-Ag channel (accommodates serotype-specific early transmission adaptation cleanly)
  an_i <- unname(p$alpha_nag_i[vt_chr]) * rev_ramp
  dn_s <- unname(p$delta_nag[vt_chr])
  an_c <- an_i * exp(dn_s * adapt_gate)
  mu_c_nag <- pmax(ef_nag * (an_c + p$omega_0_nag * saturating_clock_integral(p$kappa_c_nag, t_s)), 1e-6)
  mu_i_nag <- pmax(ef_nag * (an_i + p$omega_0_nag * saturating_clock_integral(p$kappa_i_nag, t_s)), 1e-6)

  list(
    mu_c_core = mu_c_core,
    mu_i_core = mu_i_core,
    mu_c_nag = mu_c_nag,
    mu_i_nag = mu_i_nag,
    mu_c_bg = mu_c_core + mu_c_nag,
    mu_i_bg = mu_i_core + mu_i_nag
  )
}

compute_two_channel_nb_llr <- function(p, y_core, y_nag, d_s, virus_type,
                                            core_exposure, nag_exposure,
                                            ds_buffer = 0.5, score_channels = c("both", "core_only")) {
  score_channels <- match.arg(score_channels)
  m <- compute_two_channel_expected_counts(p, d_s, virus_type, core_exposure, nag_exposure, ds_buffer = ds_buffer)
  th_c <- p$theta_core
  llr_core <- y_core * log((m$mu_c_core * (th_c + m$mu_i_core)) / (m$mu_i_core * (th_c + m$mu_c_core))) +
    th_c * log((th_c + m$mu_i_core) / (th_c + m$mu_c_core))

  th_n <- p$theta_nag
  llr_nag <- y_nag * log((m$mu_c_nag * (th_n + m$mu_i_nag)) / (m$mu_i_nag * (th_n + m$mu_c_nag))) +
    th_n * log((th_n + m$mu_i_nag) / (th_n + m$mu_c_nag))

  llr_tot <- if (score_channels == "both") llr_core + llr_nag else llr_core
  list(llr = llr_tot, llr_core = llr_core, llr_nag = llr_nag)
}

fit_two_channel_nb_model <- function(train_df,
                                       serotype_kappa_i = TRUE,
                                       use_vdpv_truncation = TRUE,
                                       score_channels = c("both", "core_only"),
                                       ds_buffer = 0.5,
                                       serotype_shrink_sd = 0.75,
                                       kappa_shrink_sd = 1.25,
                                       delta_nag_shrink_sd = 0.75,
                                       use_balanced_weights = TRUE) {
  score_channels <- match.arg(score_channels)
  df <- train_df |>
    filter(!is.na(y), !is.na(core_nonsynonymous_codons), !is.na(nag_nonsynonymous_codons), !is.na(d_s))
  y_core <- as.integer(round(as.numeric(df$core_nonsynonymous_codons)))
  y_nag <- as.integer(round(as.numeric(df$nag_nonsynonymous_codons)))
  yc_uniq <- sort(unique(y_core)); yc_map <- match(y_core, yc_uniq); lgamma_yc1 <- lgamma(y_core + 1)
  yn_uniq <- sort(unique(y_nag)); yn_map <- match(y_nag, yn_uniq); lgamma_yn1 <- lgamma(y_nag + 1)

  is_c <- as.integer(df$y) == 1L
  d_s_pos <- pmax(as.numeric(df$d_s), 0)
  t_s <- d_s_pos + ds_buffer
  vt_idx <- match(as.character(df$virus_type), c("PV1", "PV2", "PV3"))
  ef_core <- pmax(as.numeric(df$core_exposure), 1e-4)
  ef_nag <- pmax(as.numeric(df$nag_exposure), 1e-4)
  l_core <- .infer_compartment_lmax(df, "core")
  l_nag <- .infer_compartment_lmax(df, "nag")

  if (use_vdpv_truncation && "y_min_bg" %in% names(df)) {
    y_min_vec <- as.integer(pmax(df$y_min_bg, 0L))
    y_min_vec <- pmin(y_min_vec, y_core + y_nag)
    trunc_idx <- which(y_min_vec > 0L)
    y_min_pos <- y_min_vec[trunc_idx]
  } else {
    trunc_idx <- integer(0L)
    y_min_pos <- integer(0L)
  }

  w <- if (use_balanced_weights) {
    compute_balanced_cluster_weights(df, base_weight_col = "w_cluster_epoch")
  } else {
    df$w_cluster_epoch
  }

  init_core <- c(
    log_alpha_core_pv1 = log(1.0),
    log_alpha_core_pv2 = log(0.7),
    log_alpha_core_pv3 = log(1.3),
    log_tau_rev = log(1.5),
    log_omega_0_core = log(0.18)
  )
  init_ki <- if (serotype_kappa_i) {
    c(u_ki_core_pv1 = 1.5, u_ki_core_pv2 = 0.0, u_ki_core_pv3 = 0.5)
  } else {
    c(u_ki_core = 0.5)
  }
  init_par <- c(
    init_core,
    init_ki,
    log_delta_kappa_core = log(0.06),
    log_theta_core = log(12.0),
    log_alpha_nag_pv1 = log(0.6),
    log_alpha_nag_pv2 = log(0.2),
    log_alpha_nag_pv3 = log(0.6),
    delta_nag_pv1 = 0.0,
    delta_nag_pv2 = 0.0,
    delta_nag_pv3 = 0.8,
    log_omega_0_nag = log(0.05),
    u_ki_nag = 0.5,
    log_delta_kappa_nag = log(0.05),
    log_theta_nag = log(6.0)
  )

  neg_log_post <- function(par) {
    p <- unpack_two_channel_params(
      par, l_core = l_core, l_nag = l_nag, serotype_kappa_i = serotype_kappa_i
    )
    rev_ramp <- 1 - exp(-t_s / p$tau)
    adapt_gate <- 1 - exp(-d_s_pos / p$tau)

    # Core channel means
    ac <- unname(p$alpha_core)[vt_idx] * rev_ramp
    kc_c <- unname(p$kappa_c_core)[vt_idx]
    ki_c <- unname(p$kappa_i_core)[vt_idx]
    mu_core_obs <- pmax(
      ef_core * (ac + p$omega_0_core * ifelse(is_c, saturating_clock_integral(kc_c, t_s), saturating_clock_integral(ki_c, t_s))),
      1e-6
    )

    # N-Ag channel means
    an_i <- unname(p$alpha_nag_i)[vt_idx] * rev_ramp
    dn_s <- unname(p$delta_nag)[vt_idx]
    an_obs <- ifelse(is_c, an_i * exp(dn_s * adapt_gate), an_i)
    mu_nag_obs <- pmax(
      ef_nag * (an_obs + p$omega_0_nag * ifelse(is_c, saturating_clock_integral(p$kappa_c_nag, t_s), saturating_clock_integral(p$kappa_i_nag, t_s))),
      1e-6
    )

    th_c <- p$theta_core
    lg_c <- (lgamma(yc_uniq + th_c) - lgamma(th_c))[yc_map] - lgamma_yc1
    ll_c <- lg_c + th_c * log(th_c / (th_c + mu_core_obs)) + y_core * log(mu_core_obs / (th_c + mu_core_obs))

    th_n <- p$theta_nag
    lg_n <- (lgamma(yn_uniq + th_n) - lgamma(th_n))[yn_map] - lgamma_yn1
    ll_n <- lg_n + th_n * log(th_n / (th_n + mu_nag_obs)) + y_nag * log(mu_nag_obs / (th_n + mu_nag_obs))

    ll <- ll_c + ll_n
    if (length(trunc_idx) > 0L) {
      log_p_ge <- log_prob_nb_sum_ge(
        y_min_pos,
        mu_core_obs[trunc_idx], th_c,
        mu_nag_obs[trunc_idx], th_n
      )
      ll[trunc_idx] <- ll[trunc_idx] - log_p_ge
    }
    if (any(!is.finite(ll))) return(1e12)

    # Hierarchical biological priors
    la_c <- log(p$alpha_core); mean_lac <- mean(la_c)
    la_n <- log(p$alpha_nag_i); mean_lan <- mean(la_n)
    pen <-
      0.5 * ((mean_lac - log(1.0)) / 1.5)^2 +
      0.5 * sum((la_c - mean_lac)^2) / (serotype_shrink_sd^2) +
      0.5 * ((log(p$tau) - log(2.5)) / 1.0)^2 +
      0.5 * ((log(p$omega_0_core) - log(0.18)) / 1.2)^2 +
      0.5 * ((log(p$delta_kappa_core) - log(0.05)) / 1.5)^2 +
      0.5 * ((log(p$theta_core) - log(8.0)) / 1.2)^2 +
      0.5 * ((mean_lan - log(0.4)) / 1.5)^2 +
      0.5 * sum((la_n - mean_lan)^2) / (serotype_shrink_sd^2) +
      # Zero-centered shrinkage on N-Ag early transmission-adaptation burst:
      # shrinks PV1/PV2 cleanly to ~0 while accommodating strong PV3 N-Ag3a signal
      0.5 * sum(p$delta_nag^2) / (delta_nag_shrink_sd^2) +
      0.5 * ((log(p$omega_0_nag) - log(0.05)) / 1.2)^2 +
      0.5 * (p$kappa_i_nag / 0.15)^2 +
      1e-3 * (p$u_ki_nag^2) +
      0.5 * ((log(p$delta_kappa_nag) - log(0.05)) / 1.5)^2 +
      0.5 * ((log(p$theta_nag) - log(5.0)) / 1.2)^2

    if (serotype_kappa_i) {
      log_ki_vec <- log(p$kappa_i_core)
      mean_lki <- mean(log_ki_vec)
      pen <- pen +
        0.5 * sum((log_ki_vec - mean_lki)^2) / (kappa_shrink_sd^2) +
        0.5 * (mean(p$kappa_i_core) / 0.10)^2 +
        1e-3 * sum(p$u_ki_core^2)
    } else {
      pen <- pen +
        0.5 * (mean(p$kappa_i_core) / 0.10)^2 +
        1e-3 * (p$u_ki_core^2)
    }

    -sum(w * ll) + pen
  }

  opt <- stats::optim(
    par = init_par,
    fn = neg_log_post,
    method = "BFGS",
    hessian = TRUE,
    control = list(maxit = 600, reltol = 1e-8)
  )

  vcov_par <- tryCatch({
    H <- 0.5 * (opt$hessian + t(opt$hessian))
    eig <- eigen(H, symmetric = TRUE)
    vals <- pmax(eig$values, 1e-4)
    eig$vectors %*% diag(1 / vals, nrow = length(vals)) %*% t(eig$vectors)
  }, error = function(e) diag(0.05^2, length(opt$par)))

  list(
    par = opt$par,
    vcov = vcov_par,
    params = unpack_two_channel_params(
      opt$par, l_core = l_core, l_nag = l_nag, serotype_kappa_i = serotype_kappa_i
    ),
    convergence = opt$convergence,
    objective = opt$value,
    trajectory_form = "unified_saturating_two_channel",
    shared_dispersion = TRUE,
    serotype_kappa_i = serotype_kappa_i,
    use_vdpv_truncation = use_vdpv_truncation,
    score_channels = score_channels,
    l_core = l_core,
    l_nag = l_nag,
    ds_buffer = ds_buffer,
    n_train_clusters = nrow(distinct(df, lineage_group_id, y)),
    n_truncated_rows = length(trunc_idx)
  )
}

predict_two_channel_nb_model <- function(fit_obj, newdata) {
  y_core <- as.numeric(newdata$core_nonsynonymous_codons)
  y_nag <- as.numeric(newdata$nag_nonsynonymous_codons)
  d_s <- as.numeric(newdata$d_s)
  vt <- as.character(newdata$virus_type)
  ef_core <- if ("core_exposure" %in% names(newdata)) as.numeric(newdata$core_exposure) else rep(1.0, nrow(newdata))
  ef_nag <- if ("nag_exposure" %in% names(newdata)) as.numeric(newdata$nag_exposure) else rep(1.0, nrow(newdata))
  sc <- fit_obj$score_channels %||% "both"

  # Prediction ALWAYS uses the untruncated generative LLR (smooth below & above T_s)
  res <- compute_two_channel_nb_llr(
    fit_obj$params, y_core, y_nag, d_s, vt, ef_core, ef_nag,
    ds_buffer = fit_obj$ds_buffer, score_channels = sc
  )

  # Finite-difference joint Delta-method SE
  k_par <- length(fit_obj$par)
  J <- matrix(0, nrow = nrow(newdata), ncol = k_par)
  eps_fd <- 1e-4
  for (j in seq_len(k_par)) {
    p_plus <- fit_obj$par; p_plus[[j]] <- p_plus[[j]] + eps_fd
    p_minus <- fit_obj$par; p_minus[[j]] <- p_minus[[j]] - eps_fd
    u_plus <- unpack_two_channel_params(p_plus, fit_obj$l_core, fit_obj$l_nag, fit_obj$serotype_kappa_i)
    u_minus <- unpack_two_channel_params(p_minus, fit_obj$l_core, fit_obj$l_nag, fit_obj$serotype_kappa_i)
    l_plus <- compute_two_channel_nb_llr(u_plus, y_core, y_nag, d_s, vt, ef_core, ef_nag, fit_obj$ds_buffer, sc)$llr
    l_minus <- compute_two_channel_nb_llr(u_minus, y_core, y_nag, d_s, vt, ef_core, ef_nag, fit_obj$ds_buffer, sc)$llr
    J[, j] <- (l_plus - l_minus) / (2 * eps_fd)
  }
  var_llr <- rowSums((J %*% fit_obj$vcov) * J)
  llr_se <- sqrt(pmax(var_llr, 0))

  format_llr_predictions(res$llr, llr_se, newdata) |>
    mutate(
      llr_core = pmin(pmax(as.numeric(res$llr_core), -25), 25),
      llr_nag = pmin(pmax(as.numeric(res$llr_nag), -25), 25)
    )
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

build_benchmark_model_specs <- function() {
  c(
    make_legacy_gam_specs(),
    list(
      hgam_reml_raw = make_hgam_reml_spec(use_bg = FALSE),
      hgam_reml_background = make_hgam_reml_spec(use_bg = TRUE),
      logistic_raw = make_discrim_glm_spec(y ~ d_n + log1p(d_s) + virus_type, "logistic_raw"),
      logistic_gatekeeper_split = make_discrim_glm_spec(y ~ d_n_bg + d_n_gk + log1p(d_s) + virus_type, "logistic_gatekeeper_split"),
      single_channel_saturating_untruncated = list(
        fit = function(tr) fit_single_channel_nb_model(
          tr, trajectory_form = "unified_saturating",
          shared_dispersion = TRUE, allow_serotype_offsets = TRUE,
          allow_ivdpv_early_shift = FALSE, include_neutral_drift = FALSE,
          serotype_kappa_i = FALSE, use_vdpv_truncation = FALSE,
          outcome_compartment = "bg", include_gatekeeper_factor = FALSE
        ),
        predict = predict_single_channel_nb_model
      ),
      single_channel_saturating_truncated = list(
        fit = function(tr) fit_single_channel_nb_model(
          tr, trajectory_form = "unified_saturating",
          shared_dispersion = TRUE, allow_serotype_offsets = TRUE,
          allow_ivdpv_early_shift = FALSE, include_neutral_drift = FALSE,
          serotype_kappa_i = FALSE, use_vdpv_truncation = TRUE,
          outcome_compartment = "bg", include_gatekeeper_factor = FALSE
        ),
        predict = predict_single_channel_nb_model
      ),
      single_channel_serotype_kappa = list(
        fit = function(tr) fit_single_channel_nb_model(
          tr, trajectory_form = "unified_saturating",
          shared_dispersion = TRUE, allow_serotype_offsets = TRUE,
          allow_ivdpv_early_shift = FALSE, include_neutral_drift = FALSE,
          serotype_kappa_i = TRUE, use_vdpv_truncation = TRUE,
          outcome_compartment = "bg", include_gatekeeper_factor = FALSE
        ),
        predict = predict_single_channel_nb_model
      ),
      two_channel_core_only = list(
        fit = function(tr) fit_single_channel_nb_model(
          tr, trajectory_form = "unified_saturating",
          shared_dispersion = TRUE, allow_serotype_offsets = TRUE,
          allow_ivdpv_early_shift = FALSE, include_neutral_drift = FALSE,
          serotype_kappa_i = TRUE, use_vdpv_truncation = TRUE,
          outcome_compartment = "core", include_gatekeeper_factor = FALSE
        ),
        predict = predict_single_channel_nb_model
      ),
      two_channel_core_nag = list(
        fit = function(tr) fit_two_channel_nb_model(
          tr, serotype_kappa_i = TRUE, use_vdpv_truncation = TRUE,
          score_channels = "both"
        ),
        predict = predict_two_channel_nb_model
      ),
      two_channel_core_nag_score_core_only = list(
        fit = function(tr) fit_two_channel_nb_model(
          tr, serotype_kappa_i = TRUE, use_vdpv_truncation = TRUE,
          score_channels = "core_only"
        ),
        predict = predict_two_channel_nb_model
      ),
      single_channel_neutral_drift = list(
        fit = function(tr) fit_single_channel_nb_model(
          tr, trajectory_form = "unified_saturating",
          shared_dispersion = TRUE, allow_serotype_offsets = TRUE,
          allow_ivdpv_early_shift = FALSE, include_neutral_drift = TRUE,
          include_gatekeeper_factor = FALSE
        ),
        predict = predict_single_channel_nb_model
      ),
      single_channel_class_dispersion = list(
        fit = function(tr) fit_single_channel_nb_model(
          tr, trajectory_form = "unified_saturating",
          shared_dispersion = FALSE, allow_serotype_offsets = TRUE,
          allow_ivdpv_early_shift = FALSE, include_neutral_drift = FALSE,
          include_gatekeeper_factor = FALSE
        ),
        predict = predict_single_channel_nb_model
      ),
      single_channel_plus_gatekeeper = list(
        fit = function(tr) fit_single_channel_nb_model(
          tr, trajectory_form = "unified_saturating",
          shared_dispersion = TRUE, allow_serotype_offsets = TRUE,
          allow_ivdpv_early_shift = FALSE, include_neutral_drift = FALSE,
          include_gatekeeper_factor = TRUE
        ),
        predict = predict_single_channel_nb_model
      ),
      single_channel_linear_slope = list(
        fit = function(tr) fit_single_channel_nb_model(
          tr, trajectory_form = "linear",
          shared_dispersion = TRUE, allow_serotype_offsets = TRUE,
          allow_ivdpv_early_shift = FALSE, include_gatekeeper_factor = FALSE
        ),
        predict = predict_single_channel_nb_model
      ),
      glmer_poisson_lognormal = list(
        fit = fit_glmer_pois_lognorm,
        predict = predict_glmer_pois_lognorm
      ),
      single_channel_joint_ds = list(
        fit = function(tr) fit_single_channel_nb_model(
          tr, trajectory_form = "unified_saturating",
          shared_dispersion = TRUE, allow_serotype_offsets = TRUE,
          allow_ivdpv_early_shift = FALSE, include_neutral_drift = FALSE,
          include_gatekeeper_factor = FALSE, include_joint_ds = TRUE
        ),
        predict = predict_single_channel_nb_model
      )
    )
  )
}
