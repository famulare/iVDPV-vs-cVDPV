suppressPackageStartupMessages({
  library(tidyverse)
  library(patchwork)
})

# Operational triage scoring, explicit prior/cost composition, updated vead044
# relative-fitness mechanistic proxy, GPEI transformed-coordinate plots, and
# closed-form Excel LAMBDA export + R-parity verification.

# --- 1. Explicit Prior & Cost-Ratio Triage Composition -----------------------

compose_triage_score <- function(llr,
                                 llr_lo = NA_real_,
                                 llr_hi = NA_real_,
                                 prior_c = 0.50,
                                 cost_ratio_c_over_i = 1.0) {
  if (any(prior_c <= 0 | prior_c >= 1)) stop("prior_c must lie strictly in (0, 1)")
  if (any(cost_ratio_c_over_i <= 0)) stop("cost_ratio_c_over_i must be > 0")

  prior_logit <- stats::qlogis(prior_c)
  post_logit <- llr + prior_logit
  post_lo <- ifelse(is.na(llr_lo), NA_real_, stats::plogis(llr_lo + prior_logit))
  post_hi <- ifelse(is.na(llr_hi), NA_real_, stats::plogis(llr_hi + prior_logit))

  # Optimal Bayes decision rule under asymmetric loss:
  #   flag cVDPV risk when P(C | x) / P(I | x) > 1 / cost_ratio_c_over_i
  #   <=> LLR + logit(prior_c) > -log(cost_ratio_c_over_i)
  thr_llr <- -log(cost_ratio_c_over_i) - prior_logit
  log10_bf <- llr / log(10)

  tibble(
    llr = as.numeric(llr),
    log10_bf = as.numeric(log10_bf),
    decibans = 10 * as.numeric(log10_bf),
    p_balanced = stats::plogis(llr),
    prior_c = as.numeric(prior_c),
    cost_ratio_c_over_i = as.numeric(cost_ratio_c_over_i),
    posterior_c = stats::plogis(post_logit),
    posterior_lo = post_lo,
    posterior_hi = post_hi,
    decision_threshold_llr = thr_llr,
    triage_call = if_else(llr >= thr_llr, "flag_cVDPV_risk", "iVDPV_consistent")
  )
}

default_gpei_prior_scenarios <- function() {
  # Verified published GPEI cVDPV emergence-group vs. WHO Global iVDPV Registry
  # priors alongside the canonical prior-free (0.50) sequence evidence baseline.
  #
  # Sources (all fetch-verified from open-access PMC XML / tables):
  #   - iVDPV Registry (1962-July 2024; n = 184 patients, 189 serotype isolations):
  #     Estivariz, Krow-Lucal, & Mach (2024), Pathogens 13(12):1128,
  #     DOI: 10.3390/pathogens13121128, PMID: 39770387, PMCID: PMC11677883.
  #     Post-Switch (2016-Jul 2024) serotype totals verified from Fig. 1 & Sec 3.2.1:
  #     PV1 = 21 (15 + 5 + 1), PV2 = 16 (14 + 2 + 0; 6 strictly in 2017-2024; 2 nOPV2 in Egypt 2022),
  #     PV3 = 30 (18 + 7 + 5).
  #   - cVDPV1 & cVDPV3 emergences (2016-Jun 2024):
  #     Bigouette et al. (2023), MMWR 72(14):366-371 (PMC10078846: 12 cVDPV1, 4 cVDPV3 since 2016)
  #     + Namageyo-Funa et al. (2024), MMWR 73(41):909-916 (PMC11486351: 0 new cVDPV1/cVDPV3 Jan 2023-Jun 2024).
  #   - cVDPV2 emergences (1 May 2016 - 1 Aug 2024):
  #     Peak et al. (2024), Vaccines 12(12):1308, Table 1 (PMID: 39771970, PMC11680014):
  #     98 total cVDPV2 emergences (80 mOPV2/tOPV + 18 nOPV2).
  tribble(
    ~scenario,                        ~serotype, ~time_window,       ~n_c_events, ~n_i_events, ~prior_c,    ~prior_odds, ~cost_ratio_c_over_i, ~source_citation, ~notes,
    "neutral_equal_cost",             "All",     "Prior-free",       NA_integer_, NA_integer_, 0.5000,      1.000,        1.0, "Canonical prior-free readout", "Balanced sequence evidence: cVDPVness = plogis(LLR)",
    "neutral_10x_c_cost",             "All",     "Prior-free",       NA_integer_, NA_integer_, 0.5000,      1.000,       10.0, "Canonical prior-free readout", "Neutral prior with 10x cost for missing cVDPV",
    "gpei_2016_2024_pv1",             "PV1",     "2016-mid-2024",            12L,         21L, 12 / 33,     12 / 21,     10.0, "Bigouette MMWR 2023 (PMC10078846) + Namageyo-Funa MMWR 2024 (PMC11486351); Estivariz Pathogens 2024 (PMC11677883)", "Global bOPV-era independent cVDPV1 emergences (12) vs. WHO Registry iVDPV1 detections (21)",
    "gpei_2016_2024_pv2",             "PV2",     "May 2016-Aug 2024",        98L,         16L, 98 / 114,    98 / 16,     10.0, "Peak Vaccines 2024 Table 1 (PMC11680014); Estivariz Pathogens 2024 (PMC11677883)", "Post-Switch global cVDPV2 emergences (80 mOPV2/tOPV + 18 nOPV2) vs. 2016-2024 iVDPV2 detections (16)",
    "gpei_2017_2024_postswitch_pv2",  "PV2",     "2017-Aug 2024",            98L,          6L, 98 / 104,    98 / 6,      10.0, "Peak Vaccines 2024 Table 1 (PMC11680014); Estivariz Pathogens 2024 Abstract (PMC11677883)", "Strict post-Switch iVDPV2 window (6 cases 2017-2024) vs. post-Switch cVDPV2 emergences (98)",
    "gpei_2021_2024_nopv2",           "PV2",     "Mar 2021-Aug 2024",        18L,          2L, 18 / 20,     18 / 2,      10.0, "Peak Vaccines 2024 Table 1 (PMC11680014); Estivariz Pathogens 2024 Sec 3.2.1 (PMC11677883)", "nOPV2-derived cVDPV2 emergences (18) vs. nOPV2-linked iVDPV2 cases (2, Egypt 2022)",
    "gpei_2016_2024_pv3",             "PV3",     "2016-mid-2024",             4L,         30L,  4 / 34,      4 / 30,     10.0, "Bigouette MMWR 2023 (PMC10078846) + Namageyo-Funa MMWR 2024 (PMC11486351); Estivariz Pathogens 2024 (PMC11677883)", "Global bOPV-era cVDPV3 emergences (4 through Jun 2024) vs. WHO Registry iVDPV3 detections (30)",
    "post_cessation_low_opv",         "All",     "Illustrative",     NA_integer_, NA_integer_, 0.2000,      0.250,       10.0, "User-adjustable sensitivity scenario", "Illustrative polio-free / post-OPV-cessation setting where chronic PID shedding dominates"
  )
}

# --- 2. Updated vead044 Relative-Fitness Mechanistic Proxy -------------------
#
# Replaces legacy hardcoded `abs(d_n - 3)` with a serotype-calibrated proxy tied
# directly to Wong, Gauld, & Famulare (2023) (vead044 Supplemental Table 5):
#   s_inf,nonsyn,del = -0.05  ->  relative_infectivity = 0.95^(scale * excess_del)
# where excess deleterious load is measured on NON-GATEKEEPER VP1 sites (`d_n_bg`)
# relative to the fitted cVDPV steady-state equilibrium load n_eq(serotype).
#
# IMPORTANT: Explicitly named `relative_fitness_proxy_vead044` because this is a
# mechanistic sequence proxy, NOT an empirically estimated transmission outcome.

compute_vead044_relative_fitness <- function(df, vead044_fit,
                                             s_inf_del = -0.05,
                                             vp1_to_genome_scale = 2200 / 900) {
  p <- vead044_fit$params
  vt <- as.character(df$virus_type)
  # Measure excess non-gatekeeper deleterious load above the fitted cVDPV
  # expected baseline mu_C(d_s, serotype) at unit exposure. Works seamlessly for
  # both the locked unified saturating form and the nested linear form.
  means <- .vead044_means(p, df$d_s, vt, rep(1.0, nrow(df)), ds_buffer = vead044_fit$ds_buffer)
  mu_c_expected <- means$mu_c
  excess_bg <- pmax(as.numeric(df$d_n_bg) - mu_c_expected, 0)
  base <- 1 + s_inf_del
  raw_proxy <- base^(vp1_to_genome_scale * excess_bg)
  tibble(
    mu_c_bg_expected = mu_c_expected,
    excess_dn_bg = excess_bg,
    relative_fitness_proxy_vead044 = raw_proxy
  )
}

# --- 3. Closed-form Excel LAMBDA Export & R-Parity Evaluator -----------------

export_vead044_parameter_table <- function(fit_obj, gatekeeper_tier = "primary") {
  if (!isTRUE(fit_obj$shared_dispersion)) {
    stop("Closed-form GAMMALN-free Excel export requires shared_dispersion = TRUE.")
  }
  p <- fit_obj$params
  form <- p$trajectory_form %||% "linear"
  if (identical(form, "unified_saturating")) {
    tibble(
      serotype = c("PV1", "PV2", "PV3"),
      gatekeeper_tier = gatekeeper_tier,
      trajectory_form = form,
      alpha_serotype = unname(p$alpha[c("PV1", "PV2", "PV3")]),
      tau_rev = p$tau,
      omega_0 = p$omega_0,
      kappa_c = p$kappa_c,
      kappa_i = p$kappa_i,
      m_c_ceiling = p$m_c,
      m_i_ceiling = p$m_i,
      omega_neut = p$omega_neut,
      ivdpv_early_mult = p$ivdpv_early_mult,
      theta = p$theta_c,
      ds_buffer = fit_obj$ds_buffer
    )
  } else {
    tibble(
      serotype = c("PV1", "PV2", "PV3"),
      gatekeeper_tier = gatekeeper_tier,
      trajectory_form = form,
      alpha_serotype = unname(p$alpha[c("PV1", "PV2", "PV3")]),
      tau = p$tau,
      omega_c = p$omega_c,
      omega_i = p$omega_i,
      ivdpv_early_mult = p$ivdpv_early_mult,
      theta = p$theta_c,
      ds_buffer = fit_obj$ds_buffer
    )
  }
}

score_from_exported_params <- function(param_tbl, serotype, bg_nonsyn, d_s,
                                       bg_exposure = 1.0, prior_c = 0.50) {
  idx <- match(as.character(serotype), param_tbl$serotype)
  if (any(is.na(idx))) stop("Unknown serotype in score_from_exported_params()")

  form <- if ("trajectory_form" %in% names(param_tbl)) param_tbl$trajectory_form[[1L]] else "linear"
  a_s <- param_tbl$alpha_serotype[idx]
  i_mult <- param_tbl$ivdpv_early_mult[idx]
  theta <- param_tbl$theta[idx]
  ds_buf <- param_tbl$ds_buffer[idx]

  t_s <- pmax(as.numeric(d_s), 0) + ds_buf
  ef <- pmax(as.numeric(bg_exposure), 1e-4)

  if (identical(form, "unified_saturating")) {
    tau <- param_tbl$tau_rev[idx]
    w0 <- param_tbl$omega_0[idx]
    kc <- param_tbl$kappa_c[idx]
    ki <- param_tbl$kappa_i[idx]
    wn <- param_tbl$omega_neut[idx]

    burst <- a_s * (1 - exp(-t_s / tau))
    zc <- kc * t_s
    zi <- ki * t_s
    phic <- ifelse(zc < 1e-4, t_s * (1 - 0.5 * zc + (zc^2) / 6), (1 - exp(-zc)) / pmax(kc, 1e-12))
    phii <- ifelse(zi < 1e-4, t_s * (1 - 0.5 * zi + (zi^2) / 6), (1 - exp(-zi)) / pmax(ki, 1e-12))

    mu_c <- pmax(ef * (burst + w0 * phic + wn * t_s), 1e-6)
    mu_i <- pmax(ef * (i_mult * burst + w0 * phii + wn * t_s), 1e-6)
  } else {
    tau <- param_tbl$tau[idx]
    omega_c <- param_tbl$omega_c[idx]
    omega_i <- param_tbl$omega_i[idx]
    burst <- a_s * (1 - exp(-t_s / tau))
    mu_c <- pmax(ef * (burst + omega_c * t_s), 1e-6)
    mu_i <- pmax(ef * (i_mult * burst + omega_i * t_s), 1e-6)
  }

  y <- as.numeric(bg_nonsyn)
  llr <- y * log((mu_c * (theta + mu_i)) / (mu_i * (theta + mu_c))) +
    theta * log((theta + mu_i) / (theta + mu_c))
  llr_clamped <- pmin(pmax(llr, -25), 25)
  prior_logit <- log(prior_c / (1 - prior_c))

  tibble(
    mu_c = mu_c,
    mu_i = mu_i,
    llr = llr_clamped,
    p_balanced = 1 / (1 + exp(-llr_clamped)),
    posterior_c = 1 / (1 + exp(-(llr_clamped + prior_logit)))
  )
}

generate_vead044_excel_lambda <- function(fit_obj, gatekeeper_tier = "primary") {
  pt <- export_vead044_parameter_table(fit_obj, gatekeeper_tier = gatekeeper_tier)
  form <- pt$trajectory_form[[1L]]
  fmt <- function(x) sprintf("%.10g", x)

  # Self-contained Excel LAMBDA (Excel 365 / 2021+, zero VBA/macros):
  #   =CVDPV_PROB(serotype, bg_nonsyn, d_s, [bg_exposure], [prior_c])
  # Returns posterior P(cVDPV | d_n_bg, d_s, prior_c) (default prior_c = 0.5 -> balanced cVDPVness),
  # or explicit "QC_FAIL" if bg_exposure < 0.90.
  if (identical(form, "unified_saturating")) {
    core_let <- paste0(
      "exp_use, IF(ISOMITTED(bg_exposure), 1, bg_exposure), ",
      "a_s, SWITCH(UPPER(serotype), \"PV1\", ", fmt(pt$alpha_serotype[[1L]]),
      ", \"PV2\", ", fmt(pt$alpha_serotype[[2L]]),
      ", \"PV3\", ", fmt(pt$alpha_serotype[[3L]]), ", NA()), ",
      "tau, ", fmt(pt$tau_rev[[1L]]), ", ",
      "w0, ", fmt(pt$omega_0[[1L]]), ", ",
      "kc, ", fmt(pt$kappa_c[[1L]]), ", ",
      "ki, ", fmt(pt$kappa_i[[1L]]), ", ",
      "wn, ", fmt(pt$omega_neut[[1L]]), ", ",
      "im, ", fmt(pt$ivdpv_early_mult[[1L]]), ", ",
      "th, ", fmt(pt$theta[[1L]]), ", ",
      "t_s, MAX(d_s, 0) + ", fmt(pt$ds_buffer[[1L]]), ", ",
      "ef, MAX(exp_use, 0.0001), ",
      "burst, a_s * (1 - EXP(-t_s / tau)), ",
      "zc, kc * t_s, ",
      "zi, ki * t_s, ",
      "phic, IF(zc < 0.0001, t_s * (1 - 0.5 * zc + zc * zc / 6), (1 - EXP(-zc)) / MAX(kc, 0.000000000001)), ",
      "phii, IF(zi < 0.0001, t_s * (1 - 0.5 * zi + zi * zi / 6), (1 - EXP(-zi)) / MAX(ki, 0.000000000001)), ",
      "mu_c, MAX(ef * (burst + w0 * phic + wn * t_s), 0.000001), ",
      "mu_i, MAX(ef * (im * burst + w0 * phii + wn * t_s), 0.000001), ",
      "llr_raw, bg_nonsyn * LN((mu_c * (th + mu_i)) / (mu_i * (th + mu_c))) + th * LN((th + mu_i) / (th + mu_c)), ",
      "llr, MIN(MAX(llr_raw, -25), 25), "
    )
  } else {
    core_let <- paste0(
      "exp_use, IF(ISOMITTED(bg_exposure), 1, bg_exposure), ",
      "a_s, SWITCH(UPPER(serotype), \"PV1\", ", fmt(pt$alpha_serotype[[1L]]),
      ", \"PV2\", ", fmt(pt$alpha_serotype[[2L]]),
      ", \"PV3\", ", fmt(pt$alpha_serotype[[3L]]), ", NA()), ",
      "tau, ", fmt(pt$tau[[1L]]), ", ",
      "w_c, ", fmt(pt$omega_c[[1L]]), ", ",
      "w_i, ", fmt(pt$omega_i[[1L]]), ", ",
      "im, ", fmt(pt$ivdpv_early_mult[[1L]]), ", ",
      "th, ", fmt(pt$theta[[1L]]), ", ",
      "t_s, MAX(d_s, 0) + ", fmt(pt$ds_buffer[[1L]]), ", ",
      "ef, MAX(exp_use, 0.0001), ",
      "burst, a_s * (1 - EXP(-t_s / tau)), ",
      "mu_c, MAX(ef * (burst + w_c * t_s), 0.000001), ",
      "mu_i, MAX(ef * (im * burst + w_i * t_s), 0.000001), ",
      "llr_raw, bg_nonsyn * LN((mu_c * (th + mu_i)) / (mu_i * (th + mu_c))) + th * LN((th + mu_i) / (th + mu_c)), ",
      "llr, MIN(MAX(llr_raw, -25), 25), "
    )
  }

  lambda_p <- paste0(
    "=LAMBDA(serotype, bg_nonsyn, d_s, [bg_exposure], [prior_c], LET(",
    "pr_use, IF(ISOMITTED(prior_c), 0.5, prior_c), ",
    core_let,
    "IF(OR(ISNA(a_s), exp_use < 0.9, d_s < 0, bg_nonsyn < 0), \"QC_FAIL\", ",
    "1 / (1 + EXP(-(llr + LN(pr_use / (1 - pr_use))))))",
    "))"
  )

  lambda_llr <- paste0(
    "=LAMBDA(serotype, bg_nonsyn, d_s, [bg_exposure], LET(",
    core_let,
    "IF(OR(ISNA(a_s), exp_use < 0.9, d_s < 0, bg_nonsyn < 0), \"QC_FAIL\", llr)",
    "))"
  )

  list(
    parameter_table = pt,
    excel_lambda_posterior = lambda_p,
    excel_lambda_llr = lambda_llr
  )
}

# --- 4. GPEI-Facing Diagnostic & Transformed-Coordinate Visualizations -------

plot_vead044_trajectories <- function(training_df, vead044_fit, out_path = NULL) {
  serotypes <- c("PV1", "PV2", "PV3")
  p <- vead044_fit$params
  max_ds <- max(110, ceiling(max(training_df$d_s, na.rm = TRUE) / 10) * 10)

  grid <- expand_grid(
    virus_type = factor(serotypes, levels = serotypes),
    d_s = seq(0, max_ds, by = 1)
  )
  means <- .vead044_means(p, grid$d_s, grid$virus_type, rep(1.0, nrow(grid)), vead044_fit$ds_buffer)

  traj_df <- bind_rows(
    grid |> mutate(
      classifier_class = "cVDPV",
      mu = means$mu_c,
      q10 = stats::qnbinom(0.10, mu = means$mu_c, size = p$theta_c),
      q90 = stats::qnbinom(0.90, mu = means$mu_c, size = p$theta_c)
    ),
    grid |> mutate(
      classifier_class = "iVDPV",
      mu = means$mu_i,
      q10 = stats::qnbinom(0.10, mu = means$mu_i, size = p$theta_i),
      q90 = stats::qnbinom(0.90, mu = means$mu_i, size = p$theta_i)
    )
  )

  cls_cols <- c(iVDPV = "#00a1e4", cVDPV = "#dc0073")

  sub_txt <- if (identical(p$trajectory_form, "unified_saturating")) {
    mi_lbl <- if (p$m_i > 200) ">200 (linear limit)" else sprintf("%.1f", p$m_i)
    sprintf(
      "Unified saturating ODE: omega_0 = %.3f, M_C = %.1f (kappa_C = %.4f), M_I = %s (kappa_I = %.5f), theta = %.1f",
      p$omega_0, p$m_c, p$kappa_c, mi_lbl, p$kappa_i, p$theta_c
    )
  } else {
    sprintf(
      "Linear slope comparison: omega_C = %.3f, omega_I = %.3f, tau = %.2f, theta = %.1f",
      p$omega_c, p$omega_i, p$tau, p$theta_c
    )
  }

  plt <- ggplot() +
    geom_ribbon(
      data = traj_df,
      aes(x = d_s, ymin = q10, ymax = q90, fill = classifier_class),
      alpha = 0.16
    ) +
    geom_line(
      data = traj_df,
      aes(x = d_s, y = mu, color = classifier_class),
      linewidth = 0.9
    ) +
    geom_jitter(
      data = training_df,
      aes(x = d_s, y = d_n_bg, color = classifier_class),
      width = 0.3, height = 0.3, alpha = 0.25, size = 1.3
    ) +
    facet_grid(. ~ virus_type) +
    scale_color_manual(values = cls_cols, name = "class") +
    scale_fill_manual(values = cls_cols, name = "80% pred band") +
    coord_cartesian(xlim = c(0, 110), ylim = c(0, 30)) +
    labs(
      x = "synonymous VP1 codon differences (d_s)",
      y = "non-gatekeeper nonsynonymous (d_n_bg)",
      title = "Generative vead044 trajectories (unified saturating ODE: cVDPV purging vs. iVDPV drift)",
      subtitle = sub_txt
    ) +
    theme_bw()

  if (!is.null(out_path)) {
    ggsave(out_path, plt, width = 12.5, height = 4.3, units = "in")
  }
  plt
}

plot_gpei_dnds_and_dtot_surfaces <- function(training_df, vead044_fit, out_path = NULL) {
  serotypes <- c("PV1", "PV2", "PV3")
  cls_cols <- c(iVDPV = "#00a1e4", cVDPV = "#dc0073")

  # Panel A: (d_s, d_n_bg) surface with smooth balanced-prior contours + constant D_tot diagonals
  grid_a <- expand_grid(
    virus_type = factor(serotypes, levels = serotypes),
    d_s = seq(0, 110, by = 1),
    d_n_bg = seq(0, 28, by = 0.5)
  ) |>
    mutate(
      bg_nonsynonymous_codons = d_n_bg,
      bg_exposure = 1.0,
      gk_assessable_codons = 0L,
      gk_nonsynonymous_codons = 0L
    )
  pred_a <- predict_vead044_nb(vead044_fit, grid_a)
  grid_a <- bind_cols(grid_a, pred_a |> select(llr, p_balanced))

  # Constant total-divergence reference lines: d_n_bg + d_s = C
  diag_df <- map_dfr(c(10, 20, 40, 60, 80), function(cc) {
    tibble(D_tot = cc, d_s = c(0, cc), d_n_bg = c(cc, 0))
  })

  p_a <- ggplot() +
    geom_raster(data = grid_a, aes(x = d_s, y = d_n_bg, fill = p_balanced), interpolate = TRUE) +
    geom_contour(
      data = grid_a,
      aes(x = d_s, y = d_n_bg, z = p_balanced),
      breaks = c(0.10, 0.25, 0.50, 0.75, 0.90),
      color = "#222222", linewidth = 0.45, linetype = "dashed"
    ) +
    geom_contour(
      data = grid_a,
      aes(x = d_s, y = d_n_bg, z = p_balanced),
      breaks = 0.50,
      color = "#111111", linewidth = 0.85
    ) +
    geom_line(
      data = diag_df,
      aes(x = d_s, y = d_n_bg, group = D_tot),
      color = "#555555", linetype = "dotted", linewidth = 0.4, alpha = 0.7
    ) +
    geom_jitter(
      data = training_df,
      aes(x = d_s, y = d_n_bg, color = classifier_class),
      width = 0.3, height = 0.3, alpha = 0.35, size = 1.2
    ) +
    facet_grid(. ~ virus_type) +
    scale_fill_gradient2(
      low = "#00a1e4", mid = "#f7f7f7", high = "#dc0073",
      midpoint = 0.50, limits = c(0, 1), name = "Balanced\ncVDPVness"
    ) +
    scale_color_manual(values = cls_cols, name = "Training class") +
    coord_cartesian(xlim = c(0, 110), ylim = c(0, 28)) +
    labs(
      x = "synonymous VP1 codon differences (d_s)",
      y = "non-gatekeeper nonsynonymous (d_n_bg)",
      title = "A. Conditional (d_s, d_n_bg) surface (solid = 0.50, dashed = 0.10/0.25/0.75/0.90, dotted = constant d_n_bg + d_s)"
    ) +
    theme_bw()

  # Panel B: Transformed GPEI coordinates — total non-gatekeeper divergence D_tot_bg vs. nonsynonymous fraction
  grid_b <- expand_grid(
    virus_type = factor(serotypes, levels = serotypes),
    d_tot_bg = seq(4, 120, by = 1),
    frac_ns = seq(0.0, 0.60, by = 0.01)
  ) |>
    mutate(
      d_n_bg = d_tot_bg * frac_ns,
      d_s = pmax(d_tot_bg - d_n_bg, 0),
      bg_nonsynonymous_codons = d_n_bg,
      bg_exposure = 1.0,
      gk_assessable_codons = 0L,
      gk_nonsynonymous_codons = 0L
    )
  pred_b <- predict_vead044_nb(vead044_fit, grid_b)
  grid_b <- bind_cols(grid_b, pred_b |> select(llr, p_balanced))

  tr_b <- training_df |>
    mutate(
      d_tot_bg = d_n_bg + d_s,
      frac_ns = if_else(d_tot_bg > 0, d_n_bg / d_tot_bg, 0)
    ) |>
    filter(d_tot_bg >= 4)

  p_b <- ggplot() +
    geom_raster(data = grid_b, aes(x = d_tot_bg, y = frac_ns, fill = p_balanced), interpolate = TRUE) +
    geom_contour(
      data = grid_b,
      aes(x = d_tot_bg, y = frac_ns, z = p_balanced),
      breaks = c(0.10, 0.25, 0.50, 0.75, 0.90),
      color = "#222222", linewidth = 0.45, linetype = "dashed"
    ) +
    geom_contour(
      data = grid_b,
      aes(x = d_tot_bg, y = frac_ns, z = p_balanced),
      breaks = 0.50,
      color = "#111111", linewidth = 0.85
    ) +
    geom_point(
      data = tr_b,
      aes(x = d_tot_bg, y = frac_ns, color = classifier_class),
      alpha = 0.35, size = 1.2
    ) +
    facet_grid(. ~ virus_type) +
    scale_fill_gradient2(
      low = "#00a1e4", mid = "#f7f7f7", high = "#dc0073",
      midpoint = 0.50, limits = c(0, 1), guide = "none"
    ) +
    scale_color_manual(values = cls_cols, guide = "none") +
    coord_cartesian(xlim = c(4, 120), ylim = c(0, 0.60)) +
    labs(
      x = "total non-gatekeeper VP1 codon divergence (d_n_bg + d_s)",
      y = "nonsynonymous share: d_n_bg / (d_n_bg + d_s)",
      title = "B. GPEI transformed view: incremental directional signal of nonsynonymous share at fixed total divergence"
    ) +
    theme_bw()

  combined <- p_a / p_b + plot_layout(guides = "collect")
  if (!is.null(out_path)) {
    ggsave(out_path, combined, width = 13.0, height = 7.8, units = "in")
  }
  combined
}

plot_vead044_trajectory_residuals <- function(training_df, vead044_fit, out_path = NULL) {
  p <- vead044_fit$params
  means <- .vead044_means(p, training_df$d_s, training_df$virus_type, training_df$bg_exposure, vead044_fit$ds_buffer)
  res_df <- training_df |>
    mutate(
      mu = if_else(y == 1L, means$mu_c, means$mu_i),
      resid_raw = bg_nonsynonymous_codons - mu
    )

  plt <- ggplot(res_df, aes(x = d_s, y = resid_raw, color = classifier_class)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "#333333") +
    geom_jitter(alpha = 0.25, size = 1.2, width = 0.25, height = 0.2) +
    geom_smooth(aes(weight = w_cluster_epoch), method = "loess", se = TRUE, span = 0.85, linewidth = 0.9) +
    facet_grid(classifier_class ~ virus_type, scales = "free_y") +
    scale_color_manual(values = c(iVDPV = "#00a1e4", cVDPV = "#dc0073")) +
    coord_cartesian(xlim = c(0, 105)) +
    labs(
      x = "synonymous VP1 codon differences (d_s)",
      y = "raw residual (observed d_n_bg - fitted mu)",
      title = "Generative trajectory residuals by serotype and class (cluster-epoch-weighted LOESS)",
      subtitle = "Highlights VDPV-threshold left-truncation at d_s <= 3 and early PV3 NAg3a/VP1-105 divergence"
    ) +
    theme_bw() +
    theme(legend.position = "none")

  if (!is.null(out_path)) {
    ggsave(out_path, plt, width = 12.5, height = 5.8, units = "in")
  }
  plt
}

plot_cvdpvness_by_class <- function(meta_scored, color_map, out_path = NULL) {
  proj_classes <- c("Sabin-like", "nOPV", "nOPV-L", "VDPV", "VDPV-n", "iVDPV", "cVDPV", "cVDPV-n")
  df <- meta_scored |>
    filter(as.character(poliovirus_classification) %in% proj_classes, !is.na(p_balanced)) |>
    mutate(
      poliovirus_classification = factor(as.character(poliovirus_classification), levels = proj_classes),
      is_directional = !grepl("indeterminate|qc_fail", support_flag)
    )

  plt <- ggplot(df, aes(x = poliovirus_classification, y = p_balanced, color = poliovirus_classification)) +
    annotate("rect", xmin = -Inf, xmax = Inf, ymin = 1 / 3, ymax = 2 / 3, fill = "#eeeeee", alpha = 0.7) +
    geom_hline(yintercept = 0.50, linetype = "dashed", color = "#444444") +
    geom_jitter(aes(alpha = is_directional), width = 0.26, height = 0, size = 1.1) +
    geom_boxplot(outlier.shape = NA, fill = NA, color = "#222222", width = 0.45, linewidth = 0.45) +
    facet_grid(. ~ virus_type) +
    scale_color_manual(values = color_map, guide = "none") +
    scale_alpha_manual(values = c(`FALSE` = 0.18, `TRUE` = 0.60), name = "Directional\n(|LLR| >= log 2,\n95% CI off 0)") +
    coord_cartesian(ylim = c(0, 1)) +
    labs(
      x = NULL,
      y = "balanced cVDPVness = plogis(LLR | d_s)",
      title = "Prior-free d_s-conditional cVDPVness across Sabin-derived poliovirus classes",
      subtitle = "Shaded band = weak/indeterminate zone (|LLR| < log 2); Sabin-like & nOPV-L sit neutrally near 0.50; long-term env VDPVs score iVDPV-like"
    ) +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 35, hjust = 1))

  if (!is.null(out_path)) {
    ggsave(out_path, plt, width = 13.0, height = 4.6, units = "in")
  }
  plt
}

plot_vead044_relative_fitness <- function(meta_scored, color_map, out_path = NULL) {
  proj_classes <- c("Sabin-like", "nOPV", "nOPV-L", "VDPV", "VDPV-n", "iVDPV", "cVDPV", "cVDPV-n")
  df <- meta_scored |>
    filter(as.character(poliovirus_classification) %in% proj_classes, !is.na(relative_fitness_proxy_vead044)) |>
    mutate(poliovirus_classification = factor(as.character(poliovirus_classification), levels = proj_classes))

  p1 <- ggplot(df, aes(x = poliovirus_classification, y = relative_fitness_proxy_vead044, color = poliovirus_classification)) +
    geom_jitter(width = 0.26, height = 0, alpha = 0.30, size = 1.1) +
    geom_boxplot(outlier.shape = NA, fill = NA, color = "#222222", width = 0.45, linewidth = 0.45) +
    facet_grid(. ~ virus_type) +
    scale_color_manual(values = color_map, guide = "none") +
    coord_cartesian(ylim = c(0, 1.03)) +
    labs(
      x = NULL,
      y = "relative_fitness_proxy_vead044",
      title = "Mechanistic deleterious-load infectivity proxy (Wong, Gauld, & Famulare 2023)",
      subtitle = "0.95^((2200/900) * max(d_n_bg - mu_C(d_s, serotype), 0)) — sequence-based mechanistic proxy, NOT an empirically fitted transmission rate"
    ) +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 35, hjust = 1))

  if (!is.null(out_path)) {
    ggsave(out_path, p1, width = 13.0, height = 4.4, units = "in")
  }
  p1
}

plot_prior_sensitivity_curves <- function(prior_tbl, out_path = NULL) {
  sel <- prior_tbl |>
    filter(scenario %in% c(
      "neutral_equal_cost", "gpei_2016_2024_pv1", "gpei_2016_2024_pv2",
      "gpei_2016_2024_pv3", "post_cessation_low_opv"
    )) |>
    mutate(label = sprintf("%s (prior = %.2f)", scenario, prior_c))

  llr_grid <- seq(-8, 8, by = 0.1)
  curve_df <- expand_grid(llr = llr_grid, sel) |>
    mutate(posterior_c = stats::plogis(llr + stats::qlogis(prior_c)))

  plt <- ggplot(curve_df, aes(x = llr, y = posterior_c, color = label)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "#555555") +
    geom_hline(yintercept = 0.5, linetype = "dotted", color = "#777777") +
    geom_line(linewidth = 1.0) +
    scale_x_continuous(breaks = seq(-8, 8, by = 2)) +
    coord_cartesian(ylim = c(0, 1)) +
    labs(
      x = "Sequence conditional log-likelihood ratio: LLR(d_n_bg | d_s, serotype)",
      y = "Posterior P(cVDPV | sequence, prior)",
      color = "Epidemiological prior",
      title = "Composing sequence LLR with published GPEI 2016–2024 & post-cessation priors",
      subtitle = "Identical LLR maps cleanly to context-specific posterior probability without refitting the sequence model"
    ) +
    theme_bw()

  if (!is.null(out_path)) {
    ggsave(out_path, plt, width = 10.0, height = 4.6, units = "in")
  }
  plt
}
