suppressPackageStartupMessages({
  library(tidyverse)
  library(mgcv)
})

# Production v2.2 model families & 4-model comparator table behind a uniform contract:
#   spec = list(
#     fit = function(train_df) -> fit_obj,
#     predict = function(fit_obj, newdata) -> tibble(
#       llr, llr_se, llr_lo, llr_hi, p_balanced, p_lo, p_hi, support_flag
#     )
#   )
#
# Primary model (`two_channel_core_nag`):
#   Joint two-channel saturating Negative Binomial trajectory model on
#   POLIO_unified MSA-aligned VP1 compartments (primary Sabin attenuation
#   gatekeepers stripped first; background partitioned a priori into Structural
#   Core and Neutralizing Antigenic Loops N-Ag1/2/3a), strictly conditioned on
#   synonymous divergence (`d_s`) with definitional GPEI VDPV-threshold
#   left-truncation during training and smooth untruncated LLR at prediction.
#
# Scoped Supplement comparators (all trained on identical balanced cluster-epoch
# weights summing to N_units = 104):
#   - `single_channel_bg_saturating`: 1-channel unpartitioned Core+N-Ag NB (channel-split check)
#   - `logistic_two_channel`: linear weighted GLM on the same two-channel features
#   - `hgam_reml_two_channel`: comparably regularized REML hierarchical GAM (`mgcv`)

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

# --- 2. Single-channel saturating NB comparator (`single_channel_bg_saturating`) ---
#
# Same vead044 immigration-purging + finite permissive-site saturation ODE as
# the primary model, but applied to the unpartitioned non-gatekeeper background
# (`Core + N-Ag` combined) to isolate the out-of-lineage gain from splitting
# antigenic surface loops (`N-Ag1/2/3a`) out of structural `Core`.

saturating_clock_integral <- function(kappa, t_s) {
  # Numerically exact evaluation of (1 - exp(-kappa * t_s)) / kappa with smooth
  # limit -> t_s as kappa -> 0 (3rd-order Taylor cutoff z < 1e-4, < 1e-13 rel err).
  z <- kappa * t_s
  k_safe <- ifelse(kappa > 0, kappa, 1.0)
  ifelse(z < 1e-4, t_s * (1 - 0.5 * z + (z^2) / 6), -expm1(-z) / k_safe)
}

unpack_single_channel_params <- function(par,
                                         serotype_kappa_i = TRUE,
                                         l_max = c(PV1 = 298, PV2 = 300, PV3 = 298)) {
  idx <- 1L
  alpha <- c(PV1 = exp(par[[idx]]), PV2 = exp(par[[idx + 1L]]), PV3 = exp(par[[idx + 2L]]))
  idx <- idx + 3L
  tau <- exp(par[[idx]]); idx <- idx + 1L
  omega_0 <- exp(par[[idx]]); idx <- idx + 1L

  if (serotype_kappa_i) {
    u_ki <- c(PV1 = par[[idx]], PV2 = par[[idx + 1L]], PV3 = par[[idx + 2L]])
    idx <- idx + 3L
    p_perm_i <- stats::plogis(-u_ki)
    m_i <- l_max[c("PV1", "PV2", "PV3")] * p_perm_i
    kappa_i <- omega_0 / m_i
  } else {
    u_ki <- par[[idx]]; idx <- idx + 1L
    p_perm_i <- stats::plogis(-u_ki)
    m_i <- l_max[c("PV1", "PV2", "PV3")] * p_perm_i
    kappa_i <- omega_0 / m_i
  }
  delta_kappa <- exp(par[[idx]]); idx <- idx + 1L
  kappa_c <- kappa_i + delta_kappa
  m_c <- omega_0 / kappa_c
  theta <- exp(pmin(pmax(par[[idx]], -8), 10))

  list(
    trajectory_form = "unified_saturating",
    serotype_kappa_i = serotype_kappa_i,
    l_max = l_max,
    alpha = alpha,
    tau = tau,
    omega_0 = omega_0,
    u_ki = u_ki,
    p_perm_i = p_perm_i,
    kappa_c = kappa_c,
    kappa_i = kappa_i,
    delta_kappa = delta_kappa,
    m_c = m_c,
    m_i = m_i,
    theta_c = theta,
    theta_i = theta
  )
}

compute_single_channel_expected_counts <- function(p, d_s, virus_type, bg_exposure, ds_buffer = 0.5) {
  t_s <- pmax(as.numeric(d_s), 0) + ds_buffer
  exp_fac <- pmax(as.numeric(bg_exposure), 1e-4)
  vt_chr <- as.character(virus_type)
  a_s <- unname(p$alpha[vt_chr])
  burst <- a_s * (1 - exp(-t_s / p$tau))
  kc <- unname(p$kappa_c[vt_chr])
  ki <- unname(p$kappa_i[vt_chr])
  base_c <- burst + p$omega_0 * saturating_clock_integral(kc, t_s)
  base_i <- burst + p$omega_0 * saturating_clock_integral(ki, t_s)
  list(
    mu_c = pmax(exp_fac * base_c, 1e-6),
    mu_i = pmax(exp_fac * base_i, 1e-6)
  )
}

.nb_llr_from_params <- function(p, y_cnt, d_s, virus_type, bg_exposure, ds_buffer = 0.5) {
  m <- compute_single_channel_expected_counts(p, d_s, virus_type, bg_exposure, ds_buffer = ds_buffer)
  th <- p$theta_c
  y_cnt * log((m$mu_c * (th + m$mu_i)) / (m$mu_i * (th + m$mu_c))) +
    th * log((th + m$mu_i) / (th + m$mu_c))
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
                                        serotype_kappa_i = TRUE,
                                        use_vdpv_truncation = TRUE,
                                        outcome_compartment = c("bg", "core", "nag"),
                                        ds_buffer = 0.5,
                                        serotype_shrink_sd = 0.75,
                                        kappa_shrink_sd = 1.25,
                                        use_balanced_weights = TRUE) {
  outcome_compartment <- match.arg(outcome_compartment)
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

  if (use_vdpv_truncation && !is.null(ymin_col) && ymin_col %in% names(df)) {
    y_min_vec <- pmin(as.integer(pmax(df[[ymin_col]], 0L)), y_int)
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

  init_par <- c(
    log_alpha_pv1 = log(1.5), log_alpha_pv2 = log(0.9), log_alpha_pv3 = log(2.0),
    log_tau = log(1.5),
    log_omega_0 = log(0.22),
    if (serotype_kappa_i) c(u_ki_pv1 = 1.5, u_ki_pv2 = 0.0, u_ki_pv3 = 0.5) else c(u_ki = 1.0),
    log_delta_kappa = log(0.06),
    log_theta = log(6.0)
  )

  neg_log_post <- function(par) {
    p <- unpack_single_channel_params(par, serotype_kappa_i = serotype_kappa_i, l_max = l_max)
    a_s <- unname(p$alpha)[vt_idx]
    burst <- a_s * (1 - exp(-t_s / p$tau))
    kc <- unname(p$kappa_c)[vt_idx]
    ki <- unname(p$kappa_i)[vt_idx]
    base_c <- burst + p$omega_0 * saturating_clock_integral(kc, t_s)
    base_i <- burst + p$omega_0 * saturating_clock_integral(ki, t_s)
    mu_obs <- pmax(exp_fac * ifelse(is_c, base_c, base_i), 1e-6)

    th <- p$theta_c
    lg_term <- (lgamma(y_uniq + th) - lgamma(th))[y_map] - lgamma_y1
    ll <- lg_term + th * log(th / (th + mu_obs)) + y_int * log(mu_obs / (th + mu_obs))
    if (length(trunc_idx) > 0L) {
      log_p_ge <- stats::pnbinom(y_min_pos - 1L, mu = mu_obs[trunc_idx], size = th,
                                 lower.tail = FALSE, log.p = TRUE)
      ll[trunc_idx] <- ll[trunc_idx] - log_p_ge
    }
    if (any(!is.finite(ll))) return(1e12)

    log_alphas <- log(p$alpha)
    mean_la <- mean(log_alphas)
    pen <- 0.5 * ((mean_la - log(1.5)) / 1.5)^2 +
      0.5 * sum((log_alphas - mean_la)^2) / (serotype_shrink_sd^2) +
      0.5 * ((log(p$tau) - log(3.0)) / 1.0)^2 +
      0.5 * ((log(p$omega_0) - log(0.22)) / 1.2)^2 +
      0.5 * ((log(p$delta_kappa) - log(0.05)) / 1.5)^2 +
      0.5 * ((log(th) - log(6.0)) / 1.2)^2

    if (serotype_kappa_i) {
      log_ki_vec <- log(p$kappa_i)
      mean_lki <- mean(log_ki_vec)
      pen <- pen +
        0.5 * sum((log_ki_vec - mean_lki)^2) / (kappa_shrink_sd^2) +
        0.5 * (mean(p$kappa_i) / 0.10)^2 +
        1e-3 * sum(p$u_ki^2)
    } else {
      pen <- pen +
        0.5 * (mean(p$kappa_i) / 0.10)^2 +
        1e-3 * (p$u_ki^2)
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

  list(
    par = opt$par,
    vcov = vcov_par,
    params = unpack_single_channel_params(opt$par, serotype_kappa_i = serotype_kappa_i, l_max = l_max),
    convergence = opt$convergence,
    objective = opt$value,
    trajectory_form = "unified_saturating",
    shared_dispersion = TRUE,
    serotype_kappa_i = serotype_kappa_i,
    use_vdpv_truncation = use_vdpv_truncation,
    outcome_compartment = outcome_compartment,
    l_max = l_max,
    ds_buffer = ds_buffer,
    n_train_clusters = nrow(distinct(df, lineage_group_id, y)),
    n_truncated_rows = length(trunc_idx)
  )
}

predict_single_channel_nb_model <- function(fit_obj, newdata) {
  comp <- fit_obj$outcome_compartment %||% "bg"
  y_col <- paste0(comp, "_nonsynonymous_codons")
  exp_col <- paste0(comp, "_exposure")
  y_cnt <- as.numeric(newdata[[y_col]])
  d_s <- as.numeric(newdata$d_s)
  vt <- as.character(newdata$virus_type)
  exp_use <- if (exp_col %in% names(newdata)) as.numeric(newdata[[exp_col]]) else as.numeric(newdata$bg_exposure)

  llr_bg <- .nb_llr_from_params(fit_obj$params, y_cnt, d_s, vt, exp_use, ds_buffer = fit_obj$ds_buffer)

  k_par <- length(fit_obj$par)
  J <- matrix(0, nrow = nrow(newdata), ncol = k_par)
  eps_fd <- 1e-4
  serotype_ki <- isTRUE(fit_obj$serotype_kappa_i)
  l_max <- fit_obj$l_max %||% c(PV1 = 298, PV2 = 300, PV3 = 298)
  for (j in seq_len(k_par)) {
    p_plus <- fit_obj$par; p_plus[[j]] <- p_plus[[j]] + eps_fd
    p_minus <- fit_obj$par; p_minus[[j]] <- p_minus[[j]] - eps_fd
    u_plus <- unpack_single_channel_params(p_plus, serotype_kappa_i = serotype_ki, l_max = l_max)
    u_minus <- unpack_single_channel_params(p_minus, serotype_kappa_i = serotype_ki, l_max = l_max)
    l_plus <- .nb_llr_from_params(u_plus, y_cnt, d_s, vt, exp_use, fit_obj$ds_buffer)
    l_minus <- .nb_llr_from_params(u_minus, y_cnt, d_s, vt, exp_use, fit_obj$ds_buffer)
    J[, j] <- (l_plus - l_minus) / (2 * eps_fd)
  }
  var_llr <- rowSums((J %*% fit_obj$vcov) * J)
  llr_se <- sqrt(pmax(var_llr, 0))

  format_llr_predictions(llr_bg, llr_se, newdata)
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
  # Layout (20 parameters when serotype_kappa_i = TRUE; 18 when FALSE):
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

# --- 3. Discriminative Comparators (Linear GLM & Regularized REML HGAM) ------
#
# Both comparators consume the exact same two-channel VP1 features
# (`d_n_core`, `d_n_nag`, `log1p(d_s)`, `virus_type`) and the exact same
# cluster-epoch balanced training weights summing to N_units = 104 so
# regularization and effective sample size match `two_channel_core_nag`.

.predict_glm_or_gam_balanced <- function(fit_obj, newdata, prior_offset = 0) {
  nd <- newdata |>
    mutate(
      log_ds = log1p(pmax(as.numeric(d_s), 0)),
      virus_type = factor(as.character(virus_type), levels = c("PV1", "PV2", "PV3"))
    )
  pr <- suppressWarnings(stats::predict(fit_obj, newdata = nd, type = "link", se.fit = TRUE))
  llr <- as.numeric(pr$fit) - prior_offset
  se <- as.numeric(pr$se.fit)
  format_llr_predictions(llr, se, newdata)
}

make_discrim_glm_spec <- function(formula, name = "logistic_two_channel") {
  list(
    name = name,
    fit = function(train_df) {
      df_w <- train_df |>
        mutate(
          log_ds = log1p(pmax(as.numeric(d_s), 0)),
          virus_type = factor(as.character(virus_type), levels = c("PV1", "PV2", "PV3")),
          .fit_w = compute_balanced_cluster_weights(train_df, base_weight_col = "w_cluster_epoch")
        )
      suppressWarnings(stats::glm(formula, data = df_w, family = stats::quasibinomial(), weights = .fit_w))
    },
    predict = function(fit_obj, newdata) {
      # Balanced weights equalize class priors per serotype -> link is prior-neutral LLR
      .predict_glm_or_gam_balanced(fit_obj, newdata, prior_offset = 0)
    }
  )
}

make_hgam_reml_two_channel_spec <- function() {
  # Comparably regularized REML hierarchical GAM (Pedersen et al. 2019):
  #   - Shared low-rank smooths on Core, N-Ag, and log1p(d_s) (`k = 5`)
  #   - Zero-sum constrained factor-smooth serotype departures (`bs = "sz"`, `k = 4`)
  #     shrinking both smooth curvature and linear serotype slope deviations toward
  #     the shared smooths (analogous to hierarchical shrinkage on M_{I,s} & delta_s)
  #   - `method = "REML"`, `gamma = 1.5`, `select = TRUE`, balanced weights summing
  #     to N_units = 104 (never N_isolates).
  form <- y ~ s(d_n_core, k = 5) + s(d_n_nag, k = 5) + s(log_ds, k = 5) +
    virus_type +
    s(d_n_core, virus_type, bs = "sz", k = 4) +
    s(d_n_nag, virus_type, bs = "sz", k = 4)
  list(
    fit = function(train_df) {
      df_w <- train_df |>
        mutate(
          log_ds = log1p(pmax(as.numeric(d_s), 0)),
          virus_type = factor(as.character(virus_type), levels = c("PV1", "PV2", "PV3")),
          .fit_w = compute_balanced_cluster_weights(train_df, base_weight_col = "w_cluster_epoch")
        )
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

# --- 4. Scoped 4-Model Registry (Primary + 3 Scientifically Scoped Comparators) ---

build_benchmark_model_specs <- function() {
  list(
    two_channel_core_nag = list(
      fit = function(tr) fit_two_channel_nb_model(
        tr, serotype_kappa_i = TRUE, use_vdpv_truncation = TRUE,
        score_channels = "both"
      ),
      predict = predict_two_channel_nb_model
    ),
    single_channel_bg_saturating = list(
      fit = function(tr) fit_single_channel_nb_model(
        tr, serotype_kappa_i = TRUE, use_vdpv_truncation = TRUE,
        outcome_compartment = "bg"
      ),
      predict = predict_single_channel_nb_model
    ),
    logistic_two_channel = make_discrim_glm_spec(
      y ~ d_n_core + d_n_nag * virus_type + log_ds + virus_type,
      name = "logistic_two_channel"
    ),
    hgam_reml_two_channel = make_hgam_reml_two_channel_spec()
  )
}
