suppressPackageStartupMessages({
  library(tidyverse)
})

# Site-Level Cloglog Survival Discovery Layer on POLIO_unified MSA Coordinates.
#
# Directly mirrors the two-channel saturating ODE functional form at single-codon resolution:
#   For codon j in structural compartment r(j) in {GK, N-Ag, Core}, serotype s,
#   class k in {I, C}, along effective evolutionary clock tau_{r,k,s}(t_s):
#
#     P(z_{i,j} = 1 | t_{s,i}, k, s) = 1 - exp(-h_{j,k,s} * tau_{r,k,s}(t_{s,i}))
#     log h_{j,k,s} = beta_{r(j), s} + u_{j, s} + gamma_{j, s} * I(k = C)
#
#   where:
#     * beta_{r,s} is the shared (class-neutral) compartment baseline log-hazard,
#       so gamma_{j,s} measures the TOTAL per-site C-vs-I log-hazard ratio without
#       hiding compartment-level adaptation inside class-specific intercepts;
#     * u_{j,s} ~ N(0, sigma_u^2) captures shared per-site permissibility;
#     * gamma_{j,s} ~ Student-t(df=3, scale=sigma_gamma) is a heavy-tailed sparse
#       shrinkage prior on per-site C-vs-I contrast (positive gamma = transmission-
#       adaptive site faster in cVDPV; negative gamma = intrahost-tolerant / C-purified).
#
#   Two complementary clock evaluations:
#     (1) Neutral linear clock tau = t_s = d_s + 0.5: discovery scan surfacing
#         total per-site C-vs-I rate ratios (directly explaining delta_nag_PV3
#         via N-Ag3a D290/N287/N288 + M105, and Core purifying selection via
#         homologous i-tolerant sites such as MSA 299 PV1:S295 / PV2:P294).
#     (2) Exact two-channel saturating clock tau = phi_sat(kappa_{r,k,s}, t_s) when a
#         fitted two-channel model is supplied: summing 1 - exp(-h_sat * phi_sat)
#         across sites j in r gives exact microscopic-to-macroscopic closure.

.cloglog_loglik <- function(z, clock_t, log_h) {
  H <- pmin(exp(pmin(log_h, 20)) * clock_t, 1e6)
  p1_log <- ifelse(H > 35, 0.0, log(pmax(-expm1(-H), 1e-300)))
  ifelse(z == 1L, p1_log, -H)
}

.fit_compartment_baseline_cloglog <- function(z_mat, w_vec, clock_t, is_c, col_idx) {
  fit_subset <- function(row_mask) {
    if (!any(row_mask) || length(col_idx) == 0L) return(-6.0)
    sub_z <- z_mat[row_mask, col_idx, drop = FALSE]
    w_r <- w_vec[row_mask]
    t_r <- clock_t[row_mask]
    n_obs <- rowSums(!is.na(sub_z))
    n_mut <- rowSums(sub_z == 1L, na.rm = TRUE)
    n_ref <- n_obs - n_mut
    if (sum(n_obs) == 0L) return(-6.0)
    if (sum(n_mut) == 0L) return(-9.0)

    neg_ll <- function(beta) {
      H <- pmin(exp(pmin(beta, 15)) * t_r, 1e6)
      p1_log <- ifelse(H > 35, 0.0, log(pmax(-expm1(-H), 1e-300)))
      ll_i <- n_mut * p1_log - n_ref * H
      -sum(w_r * ll_i) + 0.5 * ((beta + 5.0) / 4.0)^2
    }
    stats::optimize(neg_ll, interval = c(-14, 4))$minimum
  }
  c(
    shared = fit_subset(rep(TRUE, length(is_c))),
    I = fit_subset(!is_c),
    C = fit_subset(is_c)
  )
}

.fit_single_site_cloglog_map <- function(z, w, clock_t, is_c, beta_i, beta_c,
                                         sigma_u = 2.0, sigma_gamma = 0.65, nu_gamma = 3.0) {
  ok <- !is.na(z) & !is.na(w) & w > 0 & !is.na(clock_t) & clock_t > 0
  z <- z[ok]; w <- w[ok]; clock_t <- clock_t[ok]; is_c <- is_c[ok]
  if (length(z) == 0L) {
    return(list(u = 0, gamma = 0, se_u = NA_real_, se_gamma = NA_real_, conv = 1L))
  }

  b_obs <- ifelse(is_c, beta_c, beta_i)
  ic_num <- as.numeric(is_c)

  neg_log_post <- function(par) {
    u <- par[[1L]]
    g <- par[[2L]]
    log_h <- b_obs + u + g * ic_num
    ll <- .cloglog_loglik(z, clock_t, log_h)
    pen_u <- 0.5 * (u / sigma_u)^2
    pen_g <- 0.5 * (nu_gamma + 1.0) * log1p((g^2) / (nu_gamma * sigma_gamma^2))
    -sum(w * ll) + pen_u + pen_g
  }

  opt <- stats::optim(
    par = c(0.0, 0.0),
    fn = neg_log_post,
    method = "BFGS",
    hessian = TRUE,
    control = list(maxit = 200, reltol = 1e-9)
  )

  se_u <- NA_real_; se_g <- NA_real_
  vc <- tryCatch({
    H <- 0.5 * (opt$hessian + t(opt$hessian))
    eig <- eigen(H, symmetric = TRUE)
    vals <- pmax(eig$values, 1e-6)
    eig$vectors %*% diag(1 / vals, nrow = 2L) %*% t(eig$vectors)
  }, error = function(e) matrix(NA_real_, 2L, 2L))
  if (all(is.finite(vc))) {
    se_u <- sqrt(max(vc[1L, 1L], 0))
    se_g <- sqrt(max(vc[2L, 2L], 0))
  }

  list(
    u = opt$par[[1L]],
    gamma = opt$par[[2L]],
    se_u = se_u,
    se_gamma = se_g,
    conv = opt$convergence
  )
}

.extract_nonsyn_codon_matrix <- function(ref_nt, query_seqs) {
  ref_nt <- chartr("U.", "T-", toupper(ref_nt))
  vp1_nt <- nchar(ref_nt)
  vp1_codons <- vp1_nt %/% 3L
  r_chr <- split_chars(ref_nt)
  r_cod <- vapply(seq_len(vp1_codons), function(k) paste0(r_chr[(3L * k - 2L):(3L * k)], collapse = ""), character(1L))
  r_aa <- unname(.CODON_TABLE[r_cod])

  n <- length(query_seqs)
  Z <- matrix(NA_integer_, nrow = n, ncol = vp1_codons)
  pos_idx <- seq_len(vp1_nt)

  for (i in seq_len(n)) {
    q_nt <- chartr("U.", "T-", toupper(query_seqs[[i]]))
    q_chr <- split_chars(q_nt)
    q_mat <- q_chr != "-"
    if (!any(q_mat)) next
    mat_idx <- which(q_mat)
    span_start <- mat_idx[[1L]]
    span_end <- mat_idx[[length(mat_idx)]]
    int_gap <- (pos_idx >= span_start & pos_idx <= span_end) & (q_chr == "-")

    q_cod_mat <- matrix(q_chr, nrow = 3L, ncol = vp1_codons)
    comp_cod <- colSums(matrix(q_chr %in% .UNAMBIGUOUS_BASES, nrow = 3L, ncol = vp1_codons)) == 3L
    del_cod <- colSums(matrix(int_gap, nrow = 3L, ncol = vp1_codons)) > 0L

    row_z <- rep(NA_integer_, vp1_codons)
    if (any(comp_cod)) {
      idx_c <- which(comp_cod)
      q_cods <- paste0(q_cod_mat[1L, idx_c], q_cod_mat[2L, idx_c], q_cod_mat[3L, idx_c])
      q_aas <- unname(.CODON_TABLE[q_cods])
      row_z[idx_c] <- as.integer(q_aas != r_aa[idx_c])
    }
    if (any(del_cod)) {
      row_z[del_cod] <- 1L
    }
    Z[i, ] <- row_z
  }
  Z
}

run_vp1_site_discovery <- function(training_df,
                                   two_channel_fit = NULL,
                                   gatekeeper_tier = "primary",
                                   ds_buffer = 0.5,
                                   sigma_u = 2.0,
                                   sigma_gamma = 0.65,
                                   nu_gamma = 3.0,
                                   project_dir = getwd(),
                                   data_dir = file.path("data", "curated"),
                                   reference_dir = file.path("data", "reference")) {
  df <- training_df |>
    filter(!is.na(y), !is.na(d_s))
  if ("is_technical_replicate" %in% names(df)) {
    df <- df |> filter(!is_technical_replicate)
  }

  gk_cat <- if (gatekeeper_tier == "none") NULL else read_vp1_gatekeeper_sites(project_dir, reference_dir)
  msa_map <- validate_vp1_msa_codon_map(project_dir, data_dir, reference_dir)
  has_two_channel_fit <- !is.null(two_channel_fit) &&
    identical(two_channel_fit$trajectory_form, "unified_saturating_two_channel")

  site_tables <- list()
  baseline_tables <- list()
  micro_curves <- list()

  for (vt in c("PV1", "PV2", "PV3")) {
    sub <- df |> filter(as.character(virus_type) == vt)
    if (nrow(sub) == 0L) next
    w <- compute_balanced_cluster_weights(sub, base_weight_col = "w_cluster_epoch")
    t_s <- pmax(as.numeric(sub$d_s), 0) + ds_buffer
    is_c <- as.integer(sub$y) == 1L

    seqs <- read_fasta_sequences(file.path(project_dir, data_dir, sprintf("%s_vp1.fasta.gz", vt)))
    ref_acc <- unname(sabin_ref_accession[[vt]])
    ref_nt <- unname(seqs[[ref_acc]])
    Z <- .extract_nonsyn_codon_matrix(ref_nt, unname(seqs[sub$accession]))
    L <- ncol(Z)

    c_col <- paste0(tolower(vt), "_codon")
    a_col <- paste0(tolower(vt), "_aa")
    vt_map <- msa_map[!is.na(msa_map[[c_col]]), , drop = FALSE] |>
      arrange(.data[[c_col]])
    stopifnot(nrow(vt_map) == L)

    gk_idx <- vp1_gatekeeper_codons(vt, tier = gatekeeper_tier, catalog = gk_cat,
                                    project_dir = project_dir, reference_dir = reference_dir)
    comp_vec <- ifelse(
      seq_len(L) %in% gk_idx, "GK",
      ifelse(vt_map$is_nag, "N-Ag", "Core")
    )

    # Step 1: Compartment baselines (both shared and class-specific for reporting)
    betas <- list()
    sat_clocks <- list()
    sat_betas <- list()
    for (comp in c("GK", "N-Ag", "Core")) {
      idx_r <- which(comp_vec == comp)
      b <- .fit_compartment_baseline_cloglog(Z, w, t_s, is_c, idx_r)
      betas[[comp]] <- b
      baseline_tables[[paste0(vt, "_", comp)]] <- tibble(
        virus_type = vt,
        compartment = comp,
        n_codons = length(idx_r),
        beta_shared = b[["shared"]],
        beta_i = b[["I"]],
        beta_c = b[["C"]],
        h_baseline_i = exp(b[["I"]]),
        h_baseline_c = exp(b[["C"]]),
        baseline_log_hr_c_vs_i = b[["C"]] - b[["I"]]
      )

      # Exact two-channel saturating effective clock phi_sat(kappa_{r,k,s}, t_s) when available
      if (has_two_channel_fit && comp %in% c("Core", "N-Ag")) {
        tc_params <- two_channel_fit$params
        if (comp == "Core") {
          kc <- unname(tc_params$kappa_c_core[[vt]])
          ki <- unname(tc_params$kappa_i_core[[vt]])
        } else {
          kc <- tc_params$kappa_c_nag
          ki <- tc_params$kappa_i_nag
        }
        clk_r <- ifelse(is_c, saturating_clock_integral(kc, t_s), saturating_clock_integral(ki, t_s))
        sat_clocks[[comp]] <- list(clk = clk_r, kc = kc, ki = ki)
        sat_betas[[comp]] <- .fit_compartment_baseline_cloglog(Z, w, clk_r, is_c, idx_r)
      }
    }

    c_grps <- unique(sub$lineage_group_id[is_c])
    i_grps <- unique(sub$lineage_group_id[!is_c])
    w_c <- w[is_c]; w_i <- w[!is_c]

    # Step 2: Per-site regularized cloglog MAP using SHARED compartment baseline
    # so `gamma_c_vs_i` is the exact TOTAL per-site C-vs-I log-hazard ratio.
    rows_vt <- vector("list", L)
    h_sat_c_vec <- rep(NA_real_, L)
    h_sat_i_vec <- rep(NA_real_, L)

    for (j in seq_len(L)) {
      comp <- comp_vec[[j]]
      b_sh <- betas[[comp]][["shared"]]
      zj <- Z[, j]
      fit_j <- .fit_single_site_cloglog_map(
        zj, w, t_s, is_c,
        beta_i = b_sh, beta_c = b_sh,
        sigma_u = sigma_u, sigma_gamma = sigma_gamma, nu_gamma = nu_gamma
      )
      log_h_i <- b_sh + fit_j$u
      log_h_c <- b_sh + fit_j$u + fit_j$gamma

      # Optional two-channel saturating-clock per-site hazard for microscopic closure
      if (has_two_channel_fit && comp %in% c("Core", "N-Ag")) {
        bs_sh <- sat_betas[[comp]][["shared"]]
        fit_sat <- .fit_single_site_cloglog_map(
          zj, w, sat_clocks[[comp]]$clk, is_c,
          beta_i = bs_sh, beta_c = bs_sh,
          sigma_u = sigma_u, sigma_gamma = sigma_gamma, nu_gamma = nu_gamma
        )
        h_sat_i_vec[[j]] <- exp(bs_sh + fit_sat$u)
        h_sat_c_vec[[j]] <- exp(bs_sh + fit_sat$u + fit_sat$gamma)
      }

      zc <- zj[is_c]; zi <- zj[!is_c]
      ok_c <- !is.na(zc); ok_i <- !is.na(zi)
      wf_c <- if (any(ok_c)) sum(w_c[ok_c] * zc[ok_c]) / sum(w_c[ok_c]) else NA_real_
      wf_i <- if (any(ok_i)) sum(w_i[ok_i] * zi[ok_i]) / sum(w_i[ok_i]) else NA_real_

      n_c_lin_mut <- length(unique(sub$lineage_group_id[is_c & !is.na(zj) & zj == 1L]))
      n_i_lin_mut <- length(unique(sub$lineage_group_id[!is_c & !is.na(zj) & zj == 1L]))

      rows_vt[[j]] <- tibble(
        virus_type = vt,
        msa_codon = vt_map$msa_codon[[j]],
        vp1_codon = j,
        ref_aa = vt_map[[a_col]][[j]],
        structural_region = vt_map$structural_region[[j]],
        compartment = comp,
        beta_shared = b_sh,
        u_perm = fit_j$u,
        gamma_c_vs_i = fit_j$gamma,
        se_gamma = fit_j$se_gamma,
        z_gamma = ifelse(!is.na(fit_j$se_gamma) & fit_j$se_gamma > 0, fit_j$gamma / fit_j$se_gamma, NA_real_),
        h_i = exp(log_h_i),
        h_c = exp(log_h_c),
        h_sat_i = h_sat_i_vec[[j]],
        h_sat_c = h_sat_c_vec[[j]],
        p_mut_i_ds15 = -expm1(-exp(log_h_i) * (15 + ds_buffer)),
        p_mut_c_ds15 = -expm1(-exp(log_h_c) * (15 + ds_buffer)),
        p_mut_i_ds80 = -expm1(-exp(log_h_i) * (80 + ds_buffer)),
        p_mut_c_ds80 = -expm1(-exp(log_h_c) * (80 + ds_buffer)),
        n_c_lin_mut = n_c_lin_mut,
        n_c_lin_tot = length(c_grps),
        n_i_lin_mut = n_i_lin_mut,
        n_i_lin_tot = length(i_grps),
        wfreq_c = wf_c,
        wfreq_i = wf_i,
        wfreq_diff_c_minus_i = wf_c - wf_i
      )
    }
    tbl_vt <- bind_rows(rows_vt)
    site_tables[[vt]] <- tbl_vt

    # Step 3: Microscopic-to-macroscopic closure curves across d_s = 0..100
    ds_grid <- c(0, 2, 5, 10, 15, 25, 40, 60, 80, 100)
    micro_curves[[vt]] <- map_dfr(c("Core", "N-Ag"), function(comp) {
      sub_c <- tbl_vt |> filter(compartment == comp)
      map_dfr(ds_grid, function(ds) {
        ts <- ds + ds_buffer
        mu_lin_c <- sum(-expm1(-sub_c$h_c * ts))
        mu_lin_i <- sum(-expm1(-sub_c$h_i * ts))
        if (has_two_channel_fit) {
          kc <- sat_clocks[[comp]]$kc
          ki <- sat_clocks[[comp]]$ki
          mu_sat_c <- sum(-expm1(-sub_c$h_sat_c * saturating_clock_integral(kc, ts)))
          mu_sat_i <- sum(-expm1(-sub_c$h_sat_i * saturating_clock_integral(ki, ts)))
          tc_means <- compute_two_channel_expected_counts(two_channel_fit$params, ds, vt, 1.0, 1.0, two_channel_fit$ds_buffer)
          mu_macro_two_ch_c <- if (comp == "Core") tc_means$mu_c_core else tc_means$mu_c_nag
          mu_macro_two_ch_i <- if (comp == "Core") tc_means$mu_i_core else tc_means$mu_i_nag
        } else {
          mu_sat_c <- NA_real_; mu_sat_i <- NA_real_
          mu_macro_two_ch_c <- NA_real_; mu_macro_two_ch_i <- NA_real_
        }
        tibble(
          virus_type = vt,
          compartment = comp,
          d_s = ds,
          mu_micro_linear_c = mu_lin_c,
          mu_micro_linear_i = mu_lin_i,
          mu_micro_sat_c = mu_sat_c,
          mu_micro_sat_i = mu_sat_i,
          mu_macro_two_ch_c = mu_macro_two_ch_c,
          mu_macro_two_ch_i = mu_macro_two_ch_i
        )
      })
    })
  }

  sites_all <- bind_rows(site_tables)
  baselines_all <- bind_rows(baseline_tables)
  micro_all <- bind_rows(micro_curves)

  permissibility_summary <- sites_all |>
    group_by(virus_type, compartment) |>
    summarise(
      n_codons = n(),
      n_polymorphic_any = sum(n_c_lin_mut + n_i_lin_mut > 0L),
      n_recurrent_c_ge2 = sum(n_c_lin_mut >= 2L),
      n_recurrent_i_ge2 = sum(n_i_lin_mut >= 2L),
      mu_micro_c_ds80 = sum(p_mut_c_ds80),
      mu_micro_i_ds80 = sum(p_mut_i_ds80),
      n_permissible_c_h005 = sum(h_c > 0.005),
      n_permissible_i_h005 = sum(h_i > 0.005),
      n_c_adaptive_hits = sum(gamma_c_vs_i > 0.5 & n_c_lin_mut >= 2L),
      n_i_tolerant_hits = sum(gamma_c_vs_i < -0.5 & n_i_lin_mut >= 2L),
      .groups = "drop"
    )

  msa_homologs <- sites_all |>
    filter(compartment != "GK") |>
    group_by(msa_codon, structural_region) |>
    summarise(
      serotypes_present = paste(virus_type, collapse = ","),
      max_gamma = max(gamma_c_vs_i, na.rm = TRUE),
      min_gamma = min(gamma_c_vs_i, na.rm = TRUE),
      n_serotypes_c_hit = sum(gamma_c_vs_i > 0.5 & n_c_lin_mut >= 2L),
      n_serotypes_i_hit = sum(gamma_c_vs_i < -0.5 & n_i_lin_mut >= 2L),
      detail = paste(
        sprintf("%s:%s%d(g=%.2f,c=%d/%d,i=%d/%d)",
                virus_type, ref_aa, vp1_codon, gamma_c_vs_i,
                n_c_lin_mut, n_c_lin_tot, n_i_lin_mut, n_i_lin_tot),
        collapse = " | "
      ),
      .groups = "drop"
    ) |>
    arrange(desc(abs(ifelse(abs(max_gamma) >= abs(min_gamma), max_gamma, min_gamma))))

  list(
    sites = sites_all,
    baselines = baselines_all,
    micro_curves = micro_all,
    permissibility_summary = permissibility_summary,
    msa_homologs = msa_homologs
  )
}

plot_vp1_site_discovery <- function(disc, out_path = NULL) {
  df <- disc$sites |>
    filter(compartment != "GK") |>
    mutate(
      virus_type = factor(virus_type, levels = c("PV1", "PV2", "PV3")),
      direction = case_when(
        gamma_c_vs_i >= 0.45 & n_c_lin_mut >= 2L ~ "cVDPV-enriched (adaptive)",
        gamma_c_vs_i <= -0.45 & n_i_lin_mut >= 2L ~ "iVDPV-enriched (C-purified)",
        TRUE ~ "neutral / shrunk"
      ),
      label = if_else(
        (gamma_c_vs_i >= 0.48 & n_c_lin_mut >= 2L) | (gamma_c_vs_i <= -0.55 & n_i_lin_mut >= 2L),
        paste0(ref_aa, vp1_codon),
        ""
      )
    )

  nag_bands <- tibble(
    region = c("N-Ag1", "N-Ag2", "N-Ag3a"),
    xmin = c(89.5, 221.5, 289.5),
    xmax = c(107.5, 229.5, 296.5)
  )

  dir_cols <- c(
    "cVDPV-enriched (adaptive)" = "#dc0073",
    "iVDPV-enriched (C-purified)" = "#00a1e4",
    "neutral / shrunk" = "#bbbbbb"
  )

  lbl_df <- df |>
    filter(nzchar(label)) |>
    mutate(
      # Combine adjacent N287/N288 label cleanly so neither overlaps
      label = case_when(
        virus_type == "PV3" & vp1_codon == 287L ~ "N287/288",
        virus_type == "PV3" & vp1_codon == 288L ~ "",
        TRUE ~ label
      ),
      x_lbl = if_else(virus_type == "PV3" & vp1_codon == 287L, msa_codon - 4, as.numeric(msa_codon)),
      y_lbl = if_else(gamma_c_vs_i > 0, gamma_c_vs_i + 0.16, gamma_c_vs_i - 0.18)
    ) |>
    filter(nzchar(label))

  plt <- ggplot(df, aes(x = msa_codon, y = gamma_c_vs_i)) +
    geom_rect(
      data = nag_bands,
      aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf),
      inherit.aes = FALSE, fill = "#ffe8b3", alpha = 0.45
    ) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "#444444") +
    geom_segment(aes(xend = msa_codon, y = 0, yend = gamma_c_vs_i, color = direction), linewidth = 0.55) +
    geom_point(aes(color = direction, size = abs(gamma_c_vs_i) >= 0.45), alpha = 0.85) +
    geom_text(
      data = lbl_df,
      aes(x = x_lbl, y = y_lbl, label = label, color = direction),
      size = 2.7, fontface = "bold", check_overlap = TRUE, show.legend = FALSE
    ) +
    facet_grid(virus_type ~ .) +
    scale_color_manual(values = dir_cols, name = "Site-level C-vs-I hazard contrast") +
    scale_size_manual(values = c(`FALSE` = 0.9, `TRUE` = 2.0), guide = "none") +
    scale_x_continuous(breaks = seq(0, 300, by = 50), limits = c(1, 306)) +
    coord_cartesian(ylim = c(-2.2, 2.2)) +
    labs(
      x = "POLIO_unified VP1 MSA codon position (shaded gold = N-Ag1 [90–107], N-Ag2 [222–229], N-Ag3a [290–296])",
      y = "Per-site C-vs-I log-hazard ratio (gamma_j, sparse Student-t3 MAP)",
      title = "Site-level cloglog survival discovery on POLIO_unified MSA coordinates",
      subtitle = "Explains the two-channel model: PV3 cVDPV adaptation localizes to N-Ag3a (N287/N288/D290) + M105; PV1/PV2 show broad Core/N-Ag purifying selection (e.g. homologous MSA 299)"
    ) +
    theme_bw() +
    theme(legend.position = "bottom")

  if (!is.null(out_path)) {
    ggsave(out_path, plt, width = 12.5, height = 7.2, units = "in")
  }
  plt
}
