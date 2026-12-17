suppressPackageStartupMessages({
  library(tidyverse)
  library(patchwork)
})

# Operational triage scoring, explicit prior/cost composition, Core
# deleterious-load mechanistic proxy, GPEI transformed-coordinate plots, and
# closed-form two-channel parameter export + R-parity verification.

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

# --- 2. Excess VP1 Core AA & Illustrative Extrapolation from Wong et al. -----
#
# Model-referenced excess VP1 Core amino-acid differences above the fitted
# circulating mean at full exposure for the isolate's serotype and d_s:
#   excess_dn_core = max(d_n_core - mu_C_core(d_s, serotype), 0)
# Zero means at or below the fitted circulating reference; it does not establish
# equality of infectivity with a reference strain.
#
# Illustrative extrapolation from Wong, Gauld, & Famulare (2023, Virus Evolution
# 9(2):vead044, Main Eq. 7-8, Supplement Eq. S1 & S6, Supplemental Table 5;
# weswong/cVDPV2-evo-epi PopSim/Assets/config.py & Infection.py):
#   - Wong et al. modeled genome-wide deleterious nonsynonymous mutations with
#     s_inf,nonsyn,del = -0.05 (config.py: -0.04918589; s_dur = 0; neutral
#     nonsynonymous s = 0) and projected total VP1 divergence using 903/7,440
#     (printed Eq. S1: 903/7,400).
#   - Applying the arithmetic inverse gamma_s = 7,440 / L_VP1,s (~8.24) to
#     excess_dn_core is an illustrative assumption of this study—assuming excess
#     VP1 Core differences represent deleterious substitutions distributed
#     uniformly across the 7,440-nt genome:
#       core_deleterious_load_proxy = 0.95^((7,440 / L_VP1,s) * excess_dn_core)

compute_core_deleterious_load_proxy <- function(df, model_fit,
                                                s_inf_del = -0.05,
                                                genome_nt = polio_genome_nt_wong) {
  p <- model_fit$params
  vt <- as.character(df$virus_type)
  base <- 1 + s_inf_del
  vp1_len <- unname(vp1_nt_length[vt])
  scale_genome <- as.numeric(genome_nt) / vp1_len

  if (identical(p$trajectory_form, "unified_saturating_two_channel")) {
    # Measure excess Core differences strictly on the residual Core compartment
    # (d_n_core above mu_C_core(d_s, serotype)) so antigenic-loop substitutions
    # in N-Ag are excluded.
    means <- compute_two_channel_expected_counts(
      p, df$d_s, vt, rep(1.0, nrow(df)), rep(1.0, nrow(df)),
      ds_buffer = model_fit$ds_buffer
    )
    dn_core_use <- if ("d_n_core" %in% names(df)) as.numeric(df$d_n_core) else as.numeric(df$d_n_bg)
    excess_core <- pmax(dn_core_use - means$mu_c_core, 0)
    excess_bg <- pmax(as.numeric(df$d_n_bg) - means$mu_c_bg, 0)
    return(tibble(
      mu_c_core_expected = means$mu_c_core,
      mu_c_nag_expected = means$mu_c_nag,
      mu_c_bg_expected = means$mu_c_bg,
      excess_dn_core = excess_core,
      excess_dn_bg = excess_bg,
      core_deleterious_load_proxy = base^(scale_genome * excess_core)
    ))
  }

  # 1-channel fallback (`single_channel_bg_saturating`)
  means <- compute_single_channel_expected_counts(p, df$d_s, vt, rep(1.0, nrow(df)), ds_buffer = model_fit$ds_buffer)
  mu_c_expected <- means$mu_c
  excess_bg <- pmax(as.numeric(df$d_n_bg) - mu_c_expected, 0)
  tibble(
    mu_c_bg_expected = mu_c_expected,
    excess_dn_bg = excess_bg,
    core_deleterious_load_proxy = base^(scale_genome * excess_bg)
  )
}

# --- 3. Closed-form Parameter Export, R-Parity Evaluator, & Optional Excel ---

export_model_parameter_table <- function(fit_obj, gatekeeper_tier = "primary") {
  if (!isTRUE(fit_obj$shared_dispersion)) {
    stop("Closed-form GAMMALN-free export requires shared_dispersion = TRUE.")
  }
  p <- fit_obj$params
  form <- p$trajectory_form %||% "linear"
  sts <- c("PV1", "PV2", "PV3")
  if (identical(form, "unified_saturating_two_channel")) {
    tibble(
      serotype = sts,
      gatekeeper_tier = gatekeeper_tier,
      trajectory_form = form,
      tau_rev = p$tau,
      ds_buffer = fit_obj$ds_buffer,
      # Core channel
      alpha_core = unname(p$alpha_core[sts]),
      omega_0_core = p$omega_0_core,
      kappa_i_core = unname(p$kappa_i_core[sts]),
      kappa_c_core = unname(p$kappa_c_core[sts]),
      m_i_core_ceiling = unname(p$m_i_core[sts]),
      m_c_core_ceiling = unname(p$m_c_core[sts]),
      p_perm_i_core = unname(p$p_perm_i_core[sts]),
      theta_core = p$theta_core,
      # N-Ag channel
      alpha_nag_i = unname(p$alpha_nag_i[sts]),
      delta_nag = unname(p$delta_nag[sts]),
      alpha_nag_c = unname(p$alpha_nag_c[sts]),
      omega_0_nag = p$omega_0_nag,
      kappa_i_nag = p$kappa_i_nag,
      kappa_c_nag = p$kappa_c_nag,
      m_i_nag_ceiling = p$m_i_nag,
      m_c_nag_ceiling = p$m_c_nag,
      theta_nag = p$theta_nag
    )
  } else if (identical(form, "unified_saturating")) {
    kc_vec <- if (length(p$kappa_c) == 1L) rep(p$kappa_c, 3L) else unname(p$kappa_c[sts])
    ki_vec <- if (length(p$kappa_i) == 1L) rep(p$kappa_i, 3L) else unname(p$kappa_i[sts])
    mc_vec <- if (length(p$m_c) == 1L) rep(p$m_c, 3L) else unname(p$m_c[sts])
    mi_vec <- if (length(p$m_i) == 1L) rep(p$m_i, 3L) else unname(p$m_i[sts])
    tibble(
      serotype = sts,
      gatekeeper_tier = gatekeeper_tier,
      trajectory_form = form,
      alpha_serotype = unname(p$alpha[sts]),
      tau_rev = p$tau,
      omega_0 = p$omega_0,
      kappa_c = kc_vec,
      kappa_i = ki_vec,
      m_c_ceiling = mc_vec,
      m_i_ceiling = mi_vec,
      theta = p$theta_c,
      ds_buffer = fit_obj$ds_buffer
    )
  } else {
    stop("Unsupported trajectory_form for export: ", form)
  }
}

score_from_two_channel_params <- function(param_tbl, serotype, core_nonsyn, nag_nonsyn, d_s,
                                          core_exposure = 1.0, nag_exposure = 1.0,
                                          prior_c = 0.50) {
  idx <- match(as.character(serotype), param_tbl$serotype)
  if (any(is.na(idx))) stop("Unknown serotype in score_from_two_channel_params()")

  d_s_pos <- pmax(as.numeric(d_s), 0)
  tau <- param_tbl$tau_rev[idx]
  t_s <- d_s_pos + param_tbl$ds_buffer[idx]
  ef_c <- pmax(as.numeric(core_exposure), 1e-4)
  ef_n <- pmax(as.numeric(nag_exposure), 1e-4)
  rev_ramp <- 1 - exp(-t_s / tau)
  adapt_gate <- 1 - exp(-d_s_pos / tau)

  phi_fn <- function(k, ts) {
    z <- k * ts
    ifelse(z < 1e-4, ts * (1 - 0.5 * z + (z^2) / 6), (1 - exp(-z)) / pmax(k, 1e-12))
  }

  ac <- param_tbl$alpha_core[idx] * rev_ramp
  mu_c_core <- pmax(ef_c * (ac + param_tbl$omega_0_core[idx] * phi_fn(param_tbl$kappa_c_core[idx], t_s)), 1e-6)
  mu_i_core <- pmax(ef_c * (ac + param_tbl$omega_0_core[idx] * phi_fn(param_tbl$kappa_i_core[idx], t_s)), 1e-6)
  th_c <- param_tbl$theta_core[idx]
  yc <- as.numeric(core_nonsyn)
  llr_core <- yc * log((mu_c_core * (th_c + mu_i_core)) / (mu_i_core * (th_c + mu_c_core))) +
    th_c * log((th_c + mu_i_core) / (th_c + mu_c_core))

  an_i <- param_tbl$alpha_nag_i[idx] * rev_ramp
  an_c <- an_i * exp(param_tbl$delta_nag[idx] * adapt_gate)
  mu_c_nag <- pmax(ef_n * (an_c + param_tbl$omega_0_nag[idx] * phi_fn(param_tbl$kappa_c_nag[idx], t_s)), 1e-6)
  mu_i_nag <- pmax(ef_n * (an_i + param_tbl$omega_0_nag[idx] * phi_fn(param_tbl$kappa_i_nag[idx], t_s)), 1e-6)
  th_n <- param_tbl$theta_nag[idx]
  yn <- as.numeric(nag_nonsyn)
  llr_nag <- yn * log((mu_c_nag * (th_n + mu_i_nag)) / (mu_i_nag * (th_n + mu_c_nag))) +
    th_n * log((th_n + mu_i_nag) / (th_n + mu_c_nag))

  llr_clamped <- pmin(pmax(llr_core + llr_nag, -25), 25)
  prior_logit <- log(prior_c / (1 - prior_c))
  tibble(
    mu_c_core = mu_c_core,
    mu_i_core = mu_i_core,
    mu_c_nag = mu_c_nag,
    mu_i_nag = mu_i_nag,
    llr_core = pmin(pmax(llr_core, -25), 25),
    llr_nag = pmin(pmax(llr_nag, -25), 25),
    llr = llr_clamped,
    p_balanced = 1 / (1 + exp(-llr_clamped)),
    posterior_c = 1 / (1 + exp(-(llr_clamped + prior_logit)))
  )
}

# --- 4. GPEI-Facing Diagnostic & Transformed-Coordinate Visualizations -------

plot_two_channel_trajectories <- function(training_df, model_fit, out_path = NULL) {
  serotypes <- c("PV1", "PV2", "PV3")
  p <- model_fit$params
  max_ds <- max(110, ceiling(max(training_df$d_s, na.rm = TRUE) / 10) * 10)
  cls_cols <- c(iVDPV = "#00a1e4", cVDPV = "#dc0073")

  grid <- expand_grid(
    virus_type = factor(serotypes, levels = serotypes),
    d_s = seq(0, max_ds, by = 1)
  )

  if (identical(p$trajectory_form, "unified_saturating_two_channel")) {
    means <- compute_two_channel_expected_counts(
      p, grid$d_s, grid$virus_type, rep(1.0, nrow(grid)), rep(1.0, nrow(grid)),
      model_fit$ds_buffer
    )
    traj_df <- bind_rows(
      grid |> mutate(
        compartment = "Structural Core\n(~267–270 codons)",
        classifier_class = "cVDPV",
        mu = means$mu_c_core,
        q10 = stats::qnbinom(0.10, mu = means$mu_c_core, size = p$theta_core),
        q90 = stats::qnbinom(0.90, mu = means$mu_c_core, size = p$theta_core)
      ),
      grid |> mutate(
        compartment = "Structural Core\n(~267–270 codons)",
        classifier_class = "iVDPV",
        mu = means$mu_i_core,
        q10 = stats::qnbinom(0.10, mu = means$mu_i_core, size = p$theta_core),
        q90 = stats::qnbinom(0.90, mu = means$mu_i_core, size = p$theta_core)
      ),
      grid |> mutate(
        compartment = "Antigenic Loops N-Ag\n(~28–31 codons)",
        classifier_class = "cVDPV",
        mu = means$mu_c_nag,
        q10 = stats::qnbinom(0.10, mu = means$mu_c_nag, size = p$theta_nag),
        q90 = stats::qnbinom(0.90, mu = means$mu_c_nag, size = p$theta_nag)
      ),
      grid |> mutate(
        compartment = "Antigenic Loops N-Ag\n(~28–31 codons)",
        classifier_class = "iVDPV",
        mu = means$mu_i_nag,
        q10 = stats::qnbinom(0.10, mu = means$mu_i_nag, size = p$theta_nag),
        q90 = stats::qnbinom(0.90, mu = means$mu_i_nag, size = p$theta_nag)
      )
    ) |>
      mutate(compartment = factor(
        compartment,
        levels = c(
          "Structural Core\n(~267–270 codons)",
          "Antigenic Loops N-Ag\n(~28–31 codons)"
        )
      ))

    pts_df <- bind_rows(
      training_df |> mutate(
        compartment = "Structural Core\n(~267–270 codons)",
        y_obs = d_n_core
      ),
      training_df |> mutate(
        compartment = "Antigenic Loops N-Ag\n(~28–31 codons)",
        y_obs = d_n_nag
      )
    ) |>
      mutate(compartment = factor(
        compartment,
        levels = c(
          "Structural Core\n(~267–270 codons)",
          "Antigenic Loops N-Ag\n(~28–31 codons)"
        )
      ))

    sub_txt <- sprintf(
      "Core: M_I = [PV1 %.1f, PV2 %.1f, PV3 %.1f], M_C ~ %.2f, theta = %.1f | N-Ag early C-burst delta = [PV1 %+.2f, PV2 %+.2f, PV3 %+.2f], theta = %.1f",
      p$m_i_core[["PV1"]], p$m_i_core[["PV2"]], p$m_i_core[["PV3"]],
      mean(p$m_c_core), p$theta_core,
      p$delta_nag[["PV1"]], p$delta_nag[["PV2"]], p$delta_nag[["PV3"]], p$theta_nag
    )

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
        data = pts_df,
        aes(x = d_s, y = y_obs, color = classifier_class),
        width = 0.3, height = 0.25, alpha = 0.25, size = 1.2
      ) +
      facet_grid(compartment ~ virus_type, scales = "free_y") +
      scale_color_manual(values = cls_cols, name = "class") +
      scale_fill_manual(values = cls_cols, name = "80% pred band") +
      coord_cartesian(xlim = c(0, 110)) +
      labs(
        x = "synonymous VP1 codon differences (d_s)",
        y = "nonsynonymous VP1 codon differences",
        title = "Two-channel saturating VP1 trajectories on POLIO_unified MSA compartments (GPEI left-truncated observation model)",
        subtitle = sub_txt
      ) +
      theme_bw()

    if (!is.null(out_path)) {
      ggsave(out_path, plt, width = 13.0, height = 6.8, units = "in")
    }
    return(plt)
  }

  means <- compute_single_channel_expected_counts(p, grid$d_s, grid$virus_type, rep(1.0, nrow(grid)), model_fit$ds_buffer)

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

  sub_txt <- if (identical(p$trajectory_form, "unified_saturating")) {
    mi_lbl <- if (length(p$m_i) > 1L) {
      sprintf("[%.1f, %.1f, %.1f]", p$m_i[[1L]], p$m_i[[2L]], p$m_i[[3L]])
    } else if (p$m_i > 200) {
      ">200 (linear limit)"
    } else {
      sprintf("%.1f", p$m_i)
    }
    sprintf(
      "Unified saturating ODE: omega_0 = %.3f, M_C = %.1f, M_I = %s, theta = %.1f",
      p$omega_0, mean(p$m_c), mi_lbl, p$theta_c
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

plot_triage_decision_surfaces <- function(training_df, model_fit, out_path = NULL) {
  serotypes <- c("PV1", "PV2", "PV3")
  cls_cols <- c(iVDPV = "#00a1e4", cVDPV = "#dc0073")
  is_two_ch <- identical(model_fit$trajectory_form, "unified_saturating_two_channel")

  if (is_two_ch) {
    # Plot the universal monotone Structural Core channel surface (d_s, d_n_core)
    # and its GPEI transformed share view d_n_core / (d_n_core + d_s).
    p <- model_fit$params
    grid_a <- expand_grid(
      virus_type = factor(serotypes, levels = serotypes),
      d_s = seq(0, 110, by = 1),
      d_n_core = seq(0, 24, by = 0.5)
    )
    res_a <- compute_two_channel_nb_llr(
      p, grid_a$d_n_core, rep(0, nrow(grid_a)), grid_a$d_s, grid_a$virus_type,
      rep(1.0, nrow(grid_a)), rep(1.0, nrow(grid_a)),
      ds_buffer = model_fit$ds_buffer, score_channels = "core_only"
    )
    grid_a <- grid_a |> mutate(p_balanced = stats::plogis(pmin(pmax(res_a$llr_core, -25), 25)))

    diag_df <- map_dfr(c(10, 20, 40, 60, 80), function(cc) {
      tibble(D_tot = cc, d_s = c(0, cc), d_n_core = c(cc, 0))
    })

    p_a <- ggplot() +
      geom_raster(data = grid_a, aes(x = d_s, y = d_n_core, fill = p_balanced), interpolate = TRUE) +
      geom_contour(
        data = grid_a, aes(x = d_s, y = d_n_core, z = p_balanced),
        breaks = c(0.10, 0.25, 0.50, 0.75, 0.90),
        color = "#222222", linewidth = 0.45, linetype = "dashed"
      ) +
      geom_contour(
        data = grid_a, aes(x = d_s, y = d_n_core, z = p_balanced),
        breaks = 0.50, color = "#111111", linewidth = 0.85
      ) +
      geom_line(
        data = diag_df, aes(x = d_s, y = d_n_core, group = D_tot),
        color = "#555555", linetype = "dotted", linewidth = 0.4, alpha = 0.7
      ) +
      geom_jitter(
        data = training_df, aes(x = d_s, y = d_n_core, color = classifier_class),
        width = 0.3, height = 0.25, alpha = 0.35, size = 1.2
      ) +
      facet_grid(. ~ virus_type) +
      scale_fill_gradient2(
        low = "#00a1e4", mid = "#f7f7f7", high = "#dc0073",
        midpoint = 0.50, limits = c(0, 1), name = "Core-channel\ncVDPVness"
      ) +
      scale_color_manual(values = cls_cols, name = "Training class") +
      coord_cartesian(xlim = c(0, 110), ylim = c(0, 24)) +
      labs(
        x = "synonymous VP1 codon differences (d_s)",
        y = "structural Core nonsynonymous (d_n_core)",
        title = "A. Structural Core conditional (d_s, d_n_core) surface (strictly monotone across PV1/PV2/PV3; N-Ag scored in 2nd channel)"
      ) +
      theme_bw()

    grid_b <- expand_grid(
      virus_type = factor(serotypes, levels = serotypes),
      d_tot_core = seq(4, 120, by = 1),
      frac_ns = seq(0.0, 0.55, by = 0.01)
    ) |>
      mutate(
        d_n_core = d_tot_core * frac_ns,
        d_s = pmax(d_tot_core - d_n_core, 0)
      )
    res_b <- compute_two_channel_nb_llr(
      p, grid_b$d_n_core, rep(0, nrow(grid_b)), grid_b$d_s, grid_b$virus_type,
      rep(1.0, nrow(grid_b)), rep(1.0, nrow(grid_b)),
      ds_buffer = model_fit$ds_buffer, score_channels = "core_only"
    )
    grid_b <- grid_b |> mutate(p_balanced = stats::plogis(pmin(pmax(res_b$llr_core, -25), 25)))

    tr_b <- training_df |>
      mutate(
        d_tot_core = d_n_core + d_s,
        frac_ns = if_else(d_tot_core > 0, d_n_core / d_tot_core, 0)
      ) |>
      filter(d_tot_core >= 4)

    p_b <- ggplot() +
      geom_raster(data = grid_b, aes(x = d_tot_core, y = frac_ns, fill = p_balanced), interpolate = TRUE) +
      geom_contour(
        data = grid_b, aes(x = d_tot_core, y = frac_ns, z = p_balanced),
        breaks = c(0.10, 0.25, 0.50, 0.75, 0.90),
        color = "#222222", linewidth = 0.45, linetype = "dashed"
      ) +
      geom_contour(
        data = grid_b, aes(x = d_tot_core, y = frac_ns, z = p_balanced),
        breaks = 0.50, color = "#111111", linewidth = 0.85
      ) +
      geom_point(
        data = tr_b, aes(x = d_tot_core, y = frac_ns, color = classifier_class),
        alpha = 0.35, size = 1.2
      ) +
      facet_grid(. ~ virus_type) +
      scale_fill_gradient2(
        low = "#00a1e4", mid = "#f7f7f7", high = "#dc0073",
        midpoint = 0.50, limits = c(0, 1), guide = "none"
      ) +
      scale_color_manual(values = cls_cols, guide = "none") +
      coord_cartesian(xlim = c(4, 120), ylim = c(0, 0.55)) +
      labs(
        x = "total Core + synonymous VP1 divergence (d_n_core + d_s)",
        y = "Core nonsyn share:\nd_n_core / (d_n_core + d_s)",
        title = "B. GPEI transformed view: directional signal of structural-Core nonsynonymous share at fixed divergence"
      ) +
      theme_bw()

    combined <- p_a / p_b + plot_layout(guides = "collect")
    if (!is.null(out_path)) {
      ggsave(out_path, combined, width = 13.0, height = 7.8, units = "in")
    }
    return(combined)
  }

  # 1-channel fallback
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
  pred_a <- predict_single_channel_nb_model(model_fit, grid_a)
  grid_a <- bind_cols(grid_a, pred_a |> select(llr, p_balanced))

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
  pred_b <- predict_single_channel_nb_model(model_fit, grid_b)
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

plot_two_channel_residuals <- function(training_df, model_fit, out_path = NULL) {
  p <- model_fit$params
  if (identical(p$trajectory_form, "unified_saturating_two_channel")) {
    means <- compute_two_channel_expected_counts(
      p, training_df$d_s, training_df$virus_type,
      training_df$core_exposure, training_df$nag_exposure,
      model_fit$ds_buffer
    )
    res_df <- bind_rows(
      training_df |> mutate(
        channel = "Core",
        mu = if_else(y == 1L, means$mu_c_core, means$mu_i_core),
        resid_raw = core_nonsynonymous_codons - mu
      ),
      training_df |> mutate(
        channel = "N-Ag",
        mu = if_else(y == 1L, means$mu_c_nag, means$mu_i_nag),
        resid_raw = nag_nonsynonymous_codons - mu
      )
    ) |>
      mutate(panel_row = factor(
        paste0(classifier_class, " (", channel, ")"),
        levels = c("cVDPV (Core)", "iVDPV (Core)", "cVDPV (N-Ag)", "iVDPV (N-Ag)")
      ))

    plt <- ggplot(res_df, aes(x = d_s, y = resid_raw, color = classifier_class)) +
      geom_hline(yintercept = 0, linetype = "dashed", color = "#333333") +
      geom_jitter(alpha = 0.25, size = 1.1, width = 0.25, height = 0.15) +
      geom_smooth(aes(weight = w_cluster_epoch), method = "loess", se = TRUE, span = 0.85, linewidth = 0.85) +
      facet_grid(panel_row ~ virus_type, scales = "free_y") +
      scale_color_manual(values = c(iVDPV = "#00a1e4", cVDPV = "#dc0073")) +
      coord_cartesian(xlim = c(0, 105)) +
      labs(
        x = "synonymous VP1 codon differences (d_s)",
        y = "raw residual (observed - fitted mu)",
        title = "Two-channel trajectory residuals by compartment, class, and serotype (cluster-epoch-weighted LOESS)",
        subtitle = "Observation left-truncation + hierarchical serotype kappa_I + N-Ag split resolve PV1 late-iVDPV and PV3 early-cVDPV biases"
      ) +
      theme_bw() +
      theme(legend.position = "none")

    if (!is.null(out_path)) {
      ggsave(out_path, plt, width = 12.5, height = 8.4, units = "in")
    }
    return(plt)
  }

  means <- compute_single_channel_expected_counts(p, training_df$d_s, training_df$virus_type, training_df$bg_exposure, model_fit$ds_buffer)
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

plot_sabin_like_early_validation <- function(meta_scored, primary_fit, baseline_fit = NULL, out_path = NULL) {
  sl <- meta_scored |>
    filter(as.character(poliovirus_classification) == "Sabin-like", !is.na(d_s), d_s <= 5.5) |>
    mutate(ds_int = as.integer(round(d_s)))

  m_p <- compute_two_channel_expected_counts(
    primary_fit$params, sl$d_s, sl$virus_type, sl$core_exposure, sl$nag_exposure,
    primary_fit$ds_buffer
  )
  sl <- sl |>
    mutate(
      mu_two_channel_bg = m_p$mu_c_bg,
      mu_two_channel_core = m_p$mu_c_core
    )
  if (!is.null(baseline_fit)) {
    sl <- sl |>
      mutate(mu_single_channel_bg = compute_single_channel_expected_counts(baseline_fit$params, sl$d_s, sl$virus_type, sl$bg_exposure, baseline_fit$ds_buffer)$mu_c)
  }

  obs_sum <- sl |>
    group_by(virus_type, ds_int) |>
    summarise(
      n = n(),
      mean_bg = mean(bg_nonsynonymous_codons, na.rm = TRUE),
      se_bg = stats::sd(bg_nonsynonymous_codons, na.rm = TRUE) / sqrt(n()),
      mean_core = mean(core_nonsynonymous_codons, na.rm = TRUE),
      se_core = stats::sd(core_nonsynonymous_codons, na.rm = TRUE) / sqrt(n()),
      mean_p_bal = mean(p_balanced, na.rm = TRUE),
      q25_p = stats::quantile(p_balanced, 0.25, na.rm = TRUE),
      q75_p = stats::quantile(p_balanced, 0.75, na.rm = TRUE),
      .groups = "drop"
    ) |>
    filter(n >= 5L)

  grid <- expand_grid(
    virus_type = factor(c("PV1", "PV2", "PV3"), levels = c("PV1", "PV2", "PV3")),
    d_s = seq(0, 5, by = 0.2)
  )
  gm4 <- compute_two_channel_expected_counts(primary_fit$params, grid$d_s, grid$virus_type,
                                     rep(1, nrow(grid)), rep(1, nrow(grid)), primary_fit$ds_buffer)
  curve_df <- bind_rows(
    grid |> mutate(model = "Two-channel Core+N-Ag (total bg)", mu = gm4$mu_c_bg),
    grid |> mutate(model = "Two-channel (Core only)", mu = gm4$mu_c_core)
  )
  if (!is.null(baseline_fit)) {
    gm0 <- compute_single_channel_expected_counts(baseline_fit$params, grid$d_s, grid$virus_type, rep(1, nrow(grid)), baseline_fit$ds_buffer)
    curve_df <- bind_rows(
      grid |> mutate(model = "Single-channel baseline (total bg)", mu = gm0$mu_c),
      curve_df
    )
  }

  # Right-truncation boundary where Sabin-like loses high-d_n sequences into VDPV
  rt_df <- tibble(
    virus_type = factor(c("PV1", "PV2", "PV3"), levels = c("PV1", "PV2", "PV3")),
    ds_rt = c(3.5, 2.5, 3.5)
  )

  p1 <- ggplot() +
    geom_vline(data = rt_df, aes(xintercept = ds_rt), linetype = "dotted", color = "#777777") +
    geom_line(data = curve_df, aes(x = d_s, y = mu, color = model, linetype = model), linewidth = 0.9) +
    geom_errorbar(
      data = obs_sum,
      aes(x = ds_int, ymin = pmax(mean_bg - 1.96 * se_bg, 0), ymax = mean_bg + 1.96 * se_bg),
      width = 0.14, color = "#1b7837", linewidth = 0.6
    ) +
    geom_point(data = obs_sum, aes(x = ds_int, y = mean_bg), color = "#1b7837", size = 2.4) +
    geom_point(data = obs_sum, aes(x = ds_int, y = mean_core), color = "#008f5a", shape = 17, size = 2.0) +
    facet_grid(. ~ virus_type) +
    scale_color_manual(values = c(
      "Single-channel baseline (total bg)" = "#999999",
      "Two-channel Core+N-Ag (total bg)" = "#dc0073",
      "Two-channel (Core only)" = "#7570b3"
    ), name = "Untruncated generative curve") +
    scale_linetype_manual(values = c(
      "Single-channel baseline (total bg)" = "dashed",
      "Two-channel Core+N-Ag (total bg)" = "solid",
      "Two-channel (Core only)" = "dotdash"
    ), name = "Untruncated generative curve") +
    labs(
      x = "synonymous VP1 codon differences (d_s)",
      y = "mean nonsynonymous codons",
      title = sprintf("A. External Sabin-like validation (n = %s held-out sequences; zero training leakage)", format(nrow(sl), big.mark = ",")),
      subtitle = "Green circles = observed Sabin-like d_n_bg (±95% SE), triangles = d_n_core; dotted line marks where Sabin-like becomes right-truncated by GPEI VDPV cutoff"
    ) +
    theme_bw()

  p2 <- ggplot(obs_sum, aes(x = ds_int, y = mean_p_bal)) +
    annotate("rect", xmin = -Inf, xmax = Inf, ymin = 1 / 3, ymax = 2 / 3, fill = "#eeeeee", alpha = 0.7) +
    geom_hline(yintercept = 0.50, linetype = "dashed", color = "#444444") +
    geom_errorbar(aes(ymin = q25_p, ymax = q75_p), width = 0.14, color = "#04a777", linewidth = 0.7) +
    geom_point(color = "#04a777", size = 2.5) +
    facet_grid(. ~ virus_type) +
    coord_cartesian(ylim = c(0.15, 0.85)) +
    labs(
      x = "synonymous VP1 codon differences (d_s)",
      y = "balanced cVDPVness (IQR)",
      title = "B. Below-threshold scoring smoothness on Sabin-like isolates (untruncated generative LLR; zero jump across GPEI cutoff)"
    ) +
    theme_bw()

  combined <- p1 / p2 + plot_layout(heights = c(1.25, 1.0))
  if (!is.null(out_path)) {
    ggsave(out_path, combined, width = 12.5, height = 6.8, units = "in")
  }
  combined
}

plot_cvdpv_score_by_class <- function(meta_scored, color_map, out_path = NULL) {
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

plot_core_deleterious_load_proxy <- function(meta_scored, color_map, out_path = NULL) {
  # Align strictly with active deduplicated populations (no duplicate labeled rows;
  # labeled lineages kept visibly distinct from unclassified VDPVs and controls).
  is_rep <- if ("is_technical_replicate" %in% names(meta_scored)) {
    tidyr::replace_na(as.logical(meta_scored$is_technical_replicate), FALSE)
  } else {
    rep(FALSE, nrow(meta_scored))
  }
  proj_classes <- c("Sabin-like", "nOPV", "nOPV-L", "VDPV", "VDPV-n", "iVDPV", "cVDPV", "cVDPV-n")
  df <- meta_scored |>
    mutate(.is_rep = is_rep) |>
    filter(
      !.is_rep,
      as.character(poliovirus_classification) %in% proj_classes,
      !is.na(excess_dn_core),
      !is.na(core_deleterious_load_proxy)
    ) |>
    mutate(
      poliovirus_classification = factor(as.character(poliovirus_classification), levels = proj_classes),
      virus_type = factor(as.character(virus_type), levels = c("PV1", "PV2", "PV3"))
    )

  n_labeled <- sum(as.character(df$poliovirus_classification) %in% c("iVDPV", "cVDPV", "cVDPV-n"))
  n_unclass <- sum(as.character(df$poliovirus_classification) %in% c("VDPV", "VDPV-n"))

  # Panel A: Model-referenced excess VP1 Core amino-acid differences above fitted circulating mean
  p1 <- ggplot(df, aes(x = poliovirus_classification, y = excess_dn_core, color = poliovirus_classification)) +
    geom_jitter(width = 0.25, height = 0, alpha = 0.28, size = 1.0) +
    geom_boxplot(outlier.shape = NA, fill = NA, color = "#222222", width = 0.45, linewidth = 0.45) +
    facet_grid(. ~ virus_type) +
    scale_color_manual(values = color_map, guide = "none") +
    labs(
      x = NULL,
      y = "Excess VP1 Core AA differences\nmax(d_n_core - mu_C_core, 0)",
      title = "A. Excess VP1 Core amino-acid differences above the fitted circulating mean",
      subtitle = sprintf(
        "Active deduplicated labeled isolates (n = %s), non-recombinant unclassified VDPV/VDPV-n (n = %s, incl. 14 replicates & 1 unresolved record), and Sabin-like/nOPV controls",
        format(n_labeled, big.mark = ","), format(n_unclass, big.mark = ",")
      )
    ) +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 35, hjust = 1))

  # Panel B: Illustrative extrapolation from Wong, Gauld, & Famulare (2023)
  # Line depicts the Sabin-2 reference scaling (7,440/903 = 8.24; PV1 8.21 and
  # PV3 8.27 differ by <0.4%) with s_inf,nonsyn,del = -0.05. Horizontal positions
  # summarize excess VP1 Core counts; vertical positions follow from the assumed mapping.
  gamma_s2 <- as.numeric(polio_genome_nt_wong) / unname(vp1_nt_length[["PV2"]])
  exc_grid <- seq(0, 18.5, by = 0.25)
  curve_df <- tibble(
    excess = exc_grid,
    rel_inf = 0.95^(gamma_s2 * exc_grid)
  )

  # Empirical active-labeled reference landmarks (strictly from the 1,914 labeled set)
  lab_df <- df |> filter(as.character(poliovirus_classification) %in% c("cVDPV", "cVDPV-n", "iVDPV"))
  lm_c_p90 <- unname(quantile(lab_df$excess_dn_core[lab_df$poliovirus_classification %in% c("cVDPV", "cVDPV-n")], 0.90))
  lm_i1_p90 <- unname(quantile(lab_df$excess_dn_core[lab_df$poliovirus_classification == "iVDPV" & lab_df$virus_type == "PV1"], 0.90))
  lm_i2_p90 <- unname(quantile(lab_df$excess_dn_core[lab_df$poliovirus_classification == "iVDPV" & lab_df$virus_type == "PV2"], 0.90))
  uk_rows <- if ("lineage_group_id" %in% names(lab_df)) {
    lab_df |> filter(lineage_group_id == "PV2-GBR-1995-1")
  } else {
    lab_df |> filter(FALSE)
  }
  lm_uk_max <- if (nrow(uk_rows) > 0L) {
    max(uk_rows$excess_dn_core)
  } else {
    max(lab_df$excess_dn_core[lab_df$poliovirus_classification == "iVDPV" & lab_df$virus_type == "PV2"])
  }
  gamma_pv1 <- as.numeric(polio_genome_nt_wong) / unname(vp1_nt_length[["PV1"]])
  landmarks <- tibble(
    x = c(lm_c_p90, lm_i1_p90, lm_i2_p90, lm_uk_max),
    y = c(
      0.95^(gamma_s2 * lm_c_p90),
      0.95^(gamma_pv1 * lm_i1_p90),
      0.95^(gamma_s2 * lm_i2_p90),
      0.95^(gamma_s2 * lm_uk_max)
    ),
    lbl = c(
      sprintf("cVDPV 90th pct: %.1f AA\n(rel. infectivity %.2f)", lm_c_p90, 0.95^(gamma_s2 * lm_c_p90)),
      sprintf("iVDPV1 90th pct: %.1f AA\n(rel. infectivity %.3f)", lm_i1_p90, 0.95^(gamma_pv1 * lm_i1_p90)),
      sprintf("iVDPV2 90th pct: %.1f AA\n(rel. infectivity %.4f)", lm_i2_p90, 0.95^(gamma_s2 * lm_i2_p90)),
      sprintf("UK patient (Dunn et al.) max: %.1f AA\n(rel. infectivity %.5f)", lm_uk_max, 0.95^(gamma_s2 * lm_uk_max))
    ),
    x_lbl = c(lm_c_p90 + 0.55, lm_i1_p90 + 0.55, lm_i2_p90 + 0.55, lm_uk_max - 0.90),
    y_lbl = c(0.95^(gamma_s2 * lm_c_p90) * 1.45, 0.95^(gamma_pv1 * lm_i1_p90) * 2.2, 0.95^(gamma_s2 * lm_i2_p90) * 2.6, 0.00036),
    hjust_lbl = c(0, 0, 0, 1),
    vjust_lbl = c(0, 0, 0, 0.5)
  )

  p2 <- ggplot(curve_df, aes(x = excess, y = rel_inf)) +
    geom_vline(data = landmarks, aes(xintercept = x), linetype = "dotted", color = "#888888", linewidth = 0.45) +
    geom_line(color = "#b91c1c", linewidth = 1.15) +
    geom_point(data = landmarks, aes(x = x, y = y), color = "#b91c1c", size = 2.6) +
    geom_segment(
      data = landmarks,
      aes(x = x, y = y, xend = x_lbl, yend = y_lbl),
      color = "#666666", linewidth = 0.35
    ) +
    geom_text(
      data = landmarks,
      aes(x = x_lbl, y = y_lbl, label = lbl, hjust = hjust_lbl, vjust = vjust_lbl),
      size = 3.0, color = "#222222", lineheight = 0.95
    ) +
    scale_x_continuous(
      breaks = seq(0, 18, by = 2),
      sec.axis = sec_axis(
        ~ . * gamma_s2,
        name = "Assumed genome-wide excess deleterious mutations (Sabin-2 7,440 / 903 scaling)",
        breaks = seq(0, 150, by = 25)
      )
    ) +
    scale_y_log10(
      breaks = c(1, 0.3, 0.1, 0.03, 0.01, 0.003, 0.001, 0.0003),
      labels = c("1", "0.3", "0.1", "0.03", "0.01", "0.003", "0.001", "0.0003")
    ) +
    coord_cartesian(xlim = c(0, 18.5), ylim = c(0.00018, 2.2)) +
    labs(
      x = "Excess VP1 Core amino-acid differences above fitted circulating mean",
      y = "Illustrative relative infectivity (1 / beta_g ratio)\n0.95^((7,440 / L_VP1) * excess_dn_core)",
      title = "B. Illustrative extrapolation from Wong, Gauld, & Famulare (2023) (Sabin-2 7,440 / 903 curve; s_inf,nonsyn,del = -0.05)",
      subtitle = "Horizontal positions summarize sequence residuals; vertical positions follow from assuming uniform genome-wide deleterious density (PV1/PV3 scaling differs <0.4%)"
    ) +
    theme_bw()

  combined <- p1 / p2 + plot_layout(heights = c(1.1, 1.05))
  if (!is.null(out_path)) {
    ggsave(out_path, combined, width = 13.0, height = 8.4, units = "in")
  }
  combined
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
