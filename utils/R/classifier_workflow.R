suppressPackageStartupMessages({
  library(tidyverse)
  library(patchwork)
  library(mgcv)
  library(lme4)
})

source(file.path("utils", "R", "common.R"))
source(file.path("utils", "R", "validation.R"))
source(file.path("utils", "R", "generative_models.R"))
source(file.path("utils", "R", "site_discovery.R"))
source(file.path("utils", "R", "scoring_export.R"))

# Production v2.1 iVDPV-vs-cVDPV classifier workflow.
#
# Primary model (`two_channel_core_nag`):
#   Joint two-channel `vead044` unified saturating Negative Binomial trajectory
#   model on `POLIO_unified` MSA-aligned VP1 compartments (Gatekeepers stripped;
#   background partitioned a priori into Structural Core ~267-270 codons and
#   Antigenic Surface Loops N-Ag1/2/3a ~28-31 codons):
#     - Observation model (training ONLY): exact GPEI VDPV-threshold left-
#       truncation (PV1/PV3 >= 10 nt, PV2 >= 6 nt) via positive discrete
#       convolution on Core + N-Ag; epidemiologically linked sub-threshold
#       isolates enter uncensored. Prediction ALWAYS uses the untruncated
#       generative LLR (continuous below, at, and above the GPEI cutoff).
#     - Core channel: strictly ordered mu_C < mu_I across all serotypes with
#       hierarchically pooled serotype kappa_{I,core,s} physically bounded by
#       L_core (pooling PV3 cleanly to the cross-serotype mean) and shared M_C.
#     - N-Ag channel: same saturating ODE + strongly shrunk zero-centered early
#       transmission-adaptation offset delta_nag_s (shrinks to ~0 for PV1/PV2
#       while accommodating PV3's N-Ag3a adaptive burst with origin neutrality).
#
# Companion site-level survival discovery layer:
#   Per-codon cloglog survival discovery on `POLIO_unified` MSA coordinates
#   directly mirroring the two-channel saturating hazard functional form.
#
# Evaluation & governance:
#   - Uses curated emergence/patient lineage groups (`vdpv_lineage_group`) from
#     `enterovirus-genbank-curated` with collision-safe technical replicate dedup.
#   - All model comparison metrics are computed strictly out-of-lineage via exact
#     leave-one-cluster-out cross-validation (LOCO-CV) and forward chronological
#     holdout; external validation against held-out `Sabin-like` sequences and
#     long-term OOD environmental `VDPV`s.
#   - Wild polioviruses (`wild`) are retained in `scored_vp1_reference_metadata` for
#     downstream science but strictly excluded from classifier training/scoring.

classifier_config <- function(project_dir = getwd(),
                              data_dir = file.path("data", "curated"),
                              reference_dir = file.path("data", "reference"),
                              output_dir = file.path("analyses", "genbank-classifier"),
                              gatekeeper_tier = "primary",
                              group_col = NULL,
                              benchmark_models = c(
                                "legacy_gam_pooled",
                                "legacy_gam_independent",
                                "hgam_reml_background",
                                "logistic_gatekeeper_split",
                                "single_channel_saturating_untruncated",
                                "single_channel_saturating_truncated",
                                "single_channel_serotype_kappa",
                                "two_channel_core_only",
                                "two_channel_core_nag",
                                "single_channel_linear_slope"
                              )) {
  list(
    project_dir = project_dir,
    data_dir = data_dir,
    reference_dir = reference_dir,
    output_dir = output_dir,
    gatekeeper_tier = gatekeeper_tier,
    group_col = group_col,
    benchmark_models = benchmark_models,
    min_vp1_coverage = 0.95,
    allow_frameshift = FALSE,
    allow_internal_stop = FALSE,
    retained_classes = c(
      "Sabin-like", "nOPV", "nOPV-L",
      "VDPV", "VDPV-n",
      "iVDPV",
      "cVDPV", "cVDPV-n",
      "wild"
    ),
    cvdpv_classes = c("cVDPV", "cVDPV-n"),
    ivdpv_classes = c("iVDPV"),
    projection_classes = c("Sabin-like", "nOPV", "nOPV-L", "VDPV", "VDPV-n", "iVDPV", "cVDPV", "cVDPV-n"),
    color_map = c(
      "Sabin-like" = "#04e762",
      "nOPV"       = "#008f5a",
      "nOPV-L"     = "#57cc99",
      "VDPV"       = "#ae7766",
      "VDPV-n"     = "#d49a6a",
      "iVDPV"      = "#00a1e4",
      "cVDPV"      = "#dc0073",
      "cVDPV-n"    = "#ff6b6b",
      "wild"       = "#f5b700"
    ),
    classifier_color_map = c(
      iVDPV = "#00a1e4",
      cVDPV = "#dc0073"
    )
  )
}

setup_classifier_graphics <- function() {
  theme_set(theme_bw())
  if (!interactive()) {
    grDevices::pdf(NULL)
    on.exit({
      while (grDevices::dev.cur() > 1L) grDevices::dev.off()
    }, add = TRUE)
  }
  invisible(NULL)
}

read_source_manifest <- function(config) {
  manifest_path <- file.path(config$project_dir, config$data_dir, "source_manifest.json")
  if (!file.exists(manifest_path)) return(list())
  if (requireNamespace("jsonlite", quietly = TRUE)) {
    jsonlite::fromJSON(manifest_path, simplifyVector = TRUE)
  } else {
    list(manifest_path = manifest_path)
  }
}

# Transparent, gitignored local R cache paths (rebuilt automatically whenever
# absent or out-of-sync with data/curated/source_manifest.json).
classifier_cache_paths <- function(config = classifier_config()) {
  cache_dir <- file.path(config$project_dir, config$output_dir, "cache")
  list(
    cache_dir = cache_dir,
    artifacts_rds = file.path(cache_dir, "classifier_model_bundle.rds"),
    metadata_rds = file.path(cache_dir, "scored_vp1_reference_metadata.rds")
  )
}

load_or_build_classifier_cache <- function(config = classifier_config(),
                                           force_rebuild = FALSE,
                                           quiet = FALSE) {
  paths <- classifier_cache_paths(config)
  have_files <- file.exists(paths$artifacts_rds) && file.exists(paths$metadata_rds)

  if (!isTRUE(force_rebuild) && have_files) {
    artifacts <- tryCatch(readRDS(paths$artifacts_rds), error = function(e) NULL)
    cur_manifest <- read_source_manifest(config)
    cur_hashes <- cur_manifest$outputs_sha256
    cached_hashes <- if (is.list(artifacts)) artifacts$source_manifest$outputs_sha256 else NULL
    schema_ok <- is.list(artifacts) &&
      identical(artifacts$schema_version, "v2.1") &&
      identical(artifacts$primary_model_name, "two_channel_core_nag") &&
      !is.null(artifacts$site_discovery) &&
      !is.null(artifacts$baseline_single_channel_model)
    hashes_ok <- is.null(cur_hashes) || identical(cached_hashes, cur_hashes)

    if (schema_ok && hashes_ok) {
      meta <- readRDS(paths$metadata_rds)
      if (!isTRUE(quiet)) {
        cat(sprintf("Loaded v2.1 classifier cache from: %s\n", paths$cache_dir))
      }
      return(list(artifacts = artifacts, meta = meta, cache_paths = paths, rebuilt = FALSE))
    }
    if (!isTRUE(quiet)) {
      cat("Local v2.1 classifier cache is out of date with data/curated/source_manifest.json — rebuilding...\n")
    }
  } else if (!isTRUE(quiet)) {
    cat(sprintf(
      "Local v2.1 classifier cache not found in %s — running classifier workflow from data/curated/ (~2 min)...\n",
      paths$cache_dir
    ))
  }

  res <- run_classifier_workflow(config)
  list(artifacts = res$artifacts, meta = res$meta, cache_paths = paths, rebuilt = TRUE)
}

build_vp1_reference_table <- function(config) {
  raw <- load_curated_vp1_metadata(
    project_dir = config$project_dir,
    data_dir = config$data_dir,
    min_vp1_coverage = config$min_vp1_coverage,
    allow_frameshift = config$allow_frameshift,
    allow_internal_stop = config$allow_internal_stop
  )
  prepare_vp1_feature_table(
    raw,
    gatekeeper_tier = config$gatekeeper_tier,
    project_dir = config$project_dir,
    data_dir = config$data_dir,
    reference_dir = config$reference_dir
  )
}

score_vp1_reference_table <- function(vp1_meta, primary_fit, prior_tbl) {
  pred <- if (identical(primary_fit$trajectory_form, "unified_saturating_two_channel")) {
    predict_two_channel_nb_model(primary_fit, vp1_meta)
  } else {
    predict_single_channel_nb_model(primary_fit, vp1_meta)
  }
  rf <- compute_core_deleterious_load_proxy(vp1_meta, primary_fit)

  # Map each serotype to its published GPEI 2016-mid-2024 global prior for optional reference
  gpei_prior_map <- c(
    PV1 = prior_tbl$prior_c[prior_tbl$scenario == "gpei_2016_2024_pv1"][[1L]],
    PV2 = prior_tbl$prior_c[prior_tbl$scenario == "gpei_2016_2024_pv2"][[1L]],
    PV3 = prior_tbl$prior_c[prior_tbl$scenario == "gpei_2016_2024_pv3"][[1L]]
  )
  prior_serotype <- unname(gpei_prior_map[as.character(vp1_meta$virus_type)])
  triage_gpei <- compose_triage_score(
    llr = pred$llr, llr_lo = pred$llr_lo, llr_hi = pred$llr_hi,
    prior_c = prior_serotype, cost_ratio_c_over_i = 10.0
  )

  is_wild <- as.character(vp1_meta$poliovirus_classification) == "wild"
  is_recomb <- !is_wild & (if ("vp1_is_intertypic_recombinant" %in% names(vp1_meta)) {
    replace_na(as.logical(vp1_meta$vp1_is_intertypic_recombinant), FALSE)
  } else {
    rep(FALSE, nrow(vp1_meta))
  })
  is_oos <- is_wild | is_recomb

  out <- bind_cols(vp1_meta, pred, rf) |>
    mutate(
      # Wild polioviruses (60+ yr saturation/epistasis) and intra-VP1 intertypic
      # capsid recombinants (e.g. S3/S2 3'-VP1 crossovers injecting 6-48 heterotypic
      # nucleotides instantaneously) violate the Sabin-anchored molecular clock and
      # are explicitly gated out of clock-based scoring.
      llr = if_else(is_oos, NA_real_, llr),
      llr_se = if_else(is_oos, NA_real_, llr_se),
      llr_lo = if_else(is_oos, NA_real_, llr_lo),
      llr_hi = if_else(is_oos, NA_real_, llr_hi),
      p_balanced = if_else(is_oos, NA_real_, p_balanced),
      p_lo = if_else(is_oos, NA_real_, p_lo),
      p_hi = if_else(is_oos, NA_real_, p_hi),
      cVDPVness = p_balanced,
      support_flag = case_when(
        is_wild ~ "out_of_scope_wild",
        is_recomb ~ "qc_fail_vp1_capsid_recombinant",
        TRUE ~ support_flag
      ),
      prior_gpei_2016_2024 = if_else(is_oos, NA_real_, prior_serotype),
      p_posterior_gpei_2016_2024 = if_else(is_oos, NA_real_, triage_gpei$posterior_c),
      p_posterior_gpei_lo = if_else(is_oos, NA_real_, triage_gpei$posterior_lo),
      p_posterior_gpei_hi = if_else(is_oos, NA_real_, triage_gpei$posterior_hi),
      core_deleterious_load_proxy = if_else(is_oos, NA_real_, core_deleterious_load_proxy)
    )
  if ("llr_core" %in% names(out)) {
    out <- out |>
      mutate(
        llr_core = if_else(is_oos, NA_real_, llr_core),
        llr_nag = if_else(is_oos, NA_real_, llr_nag)
      )
  }
  out
}

run_classifier_workflow <- function(config = classifier_config()) {
  setup_classifier_graphics()
  out_dir <- file.path(config$project_dir, config$output_dir)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  cat(sprintf("=== iVDPV vs. cVDPV Classifier v2.1 Workflow (tier=%s) ===\n", config$gatekeeper_tier))
  source_manifest <- read_source_manifest(config)
  gk_catalog <- validate_vp1_gatekeeper_catalog(
    project_dir = config$project_dir,
    data_dir = config$data_dir,
    reference_dir = config$reference_dir
  )
  msa_codon_map <- validate_vp1_msa_codon_map(
    project_dir = config$project_dir,
    data_dir = config$data_dir,
    reference_dir = config$reference_dir
  )

  # 1. Build full curated reference table with MSA-aligned GK / N-Ag / Core features
  vp1_meta <- build_vp1_reference_table(config)
  train_df <- vp1_meta |>
    filter(!is.na(y)) |>
    attach_lineage_groups(
      group_col = config$group_col,
      project_dir = config$project_dir,
      data_dir = config$data_dir
    )

  grp_src <- unique(train_df$grouping_source)[[1L]]
  tr_active <- train_df |> filter(!is_technical_replicate)
  cat(sprintf(
    "Curated release: %s | grouping: %s | total training: %d | tech reps dedup: %d | active: %d | groups: %d | epi sub-thresh (uncensored): %d | GPEI left-truncated: %d\n",
    source_manifest$release_version %||% "unknown",
    grp_src,
    nrow(train_df),
    sum(train_df$is_technical_replicate),
    nrow(tr_active),
    n_distinct(tr_active$lineage_group_id),
    sum(tr_active$is_epi_subthreshold),
    sum(tr_active$y_min_bg > 0L)
  ))

  # 2. Fit primary 2-channel structural model (two_channel_core_nag) & benchmark ladder
  all_specs <- build_benchmark_model_specs()
  bench_names <- intersect(config$benchmark_models, names(all_specs))
  for (req_m in c("two_channel_core_nag", "single_channel_saturating_untruncated")) {
    if (!req_m %in% bench_names) bench_names <- c(bench_names, req_m)
  }
  bench_specs <- all_specs[bench_names]

  full_fits <- map(bench_specs, ~ .x$fit(tr_active))
  primary_fit <- full_fits$two_channel_core_nag
  baseline_fit <- full_fits$single_channel_saturating_untruncated

  # 3. Run exact parallelized leave-one-cluster-out CV & chronological holdout
  cat(sprintf("Running exact %d-group LOCO-CV across %d models...\n",
              n_distinct(tr_active$lineage_group_id), length(bench_specs)))
  t0 <- Sys.time()
  loco_preds <- run_loco_cv(train_df, bench_specs, deduplicate_tech_reps = TRUE)
  cat(sprintf("LOCO-CV finished in %.1f sec.\n", as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  eval_loco <- evaluate_cv_predictions(loco_preds)

  chrono_preds <- run_chronological_holdout(train_df, bench_specs, cutoff_year = 2016L)
  chrono_summary <- if (nrow(chrono_preds) > 0L) {
    map_dfr(unique(chrono_preds$model), function(m) {
      sub <- chrono_preds |> filter(model == m)
      ps <- balanced_proper_scores(sub$y, sub$p_balanced, sub$w_cluster_flat)
      tibble(
        model = m,
        cutoff_year = 2016L,
        n_test_iso = nrow(sub),
        n_test_grp_i = n_distinct(sub$lineage_group_id[sub$y == 0L]),
        n_test_grp_c = n_distinct(sub$lineage_group_id[sub$y == 1L]),
        auc_episode = weighted_auc(sub$y, sub$llr, sub$w_cluster_flat),
        auc_isolate = weighted_auc(sub$y, sub$llr, rep(1, nrow(sub))),
        logloss_episode = ps$logloss,
        brier_episode = ps$brier
      )
    })
  } else {
    tibble()
  }

  # 4. External OOD environmental VDPV & structural extrapolation grid audits
  ood_tbl <- audit_ood_environmental_vdpvs(vp1_meta, full_fits, bench_specs, min_ds = 40)
  extrap_tbl <- audit_extrapolation_grid(full_fits, bench_specs, gatekeeper_tier = config$gatekeeper_tier)

  # 5. Score full reference table & attach curated lineage/replicate columns cleanly
  prior_tbl <- default_gpei_prior_scenarios()
  group_fields <- train_df |>
    select(
      accession, lineage_group_id, specimen_group_id, grouping_source,
      is_technical_replicate, w_cluster_flat, w_cluster_epoch
    )
  meta_scored <- vp1_meta |>
    left_join(group_fields, by = "accession") |>
    score_vp1_reference_table(primary_fit = primary_fit, prior_tbl = prior_tbl)

  # Attach held-out LOCO-CV primary predictions onto training_scores for transparent audit
  loco_primary <- loco_preds |>
    filter(model == "two_channel_core_nag") |>
    select(
      accession,
      loco_llr = llr,
      loco_llr_se = llr_se,
      loco_p_balanced = p_balanced,
      loco_support_flag = support_flag,
      any_of(c("loco_llr_core" = "llr_core", "loco_llr_nag" = "llr_nag"))
    )
  training_scores <- meta_scored |>
    filter(!is.na(y)) |>
    left_join(loco_primary, by = "accession")

  cluster_summary <- tr_active |>
    group_by(virus_type, classifier_class) |>
    summarise(
      n_isolates = n(),
      n_groups = n_distinct(lineage_group_id),
      kish_neff = round(n()^2 / sum(table(lineage_group_id)^2), 2),
      dn_med = median(d_n),
      dn_gk_med = median(d_n_gk),
      dn_bg_med = median(d_n_bg),
      dn_core_med = median(d_n_core),
      dn_nag_med = median(d_n_nag),
      ds_med = median(d_s),
      .groups = "drop"
    )

  # 6. External held-out Sabin-like early-trajectory validation (zero training leakage)
  sl_df <- meta_scored |>
    filter(as.character(poliovirus_classification) == "Sabin-like", !is.na(d_s), d_s <= 5.5) |>
    mutate(ds_int = as.integer(round(d_s)))
  single_ch_sl <- compute_single_channel_expected_counts(baseline_fit$params, sl_df$d_s, sl_df$virus_type, sl_df$bg_exposure, baseline_fit$ds_buffer)$mu_c
  two_ch_sl <- compute_two_channel_expected_counts(primary_fit$params, sl_df$d_s, sl_df$virus_type,
                                      sl_df$core_exposure, sl_df$nag_exposure, primary_fit$ds_buffer)
  sabin_like_validation <- sl_df |>
    mutate(
      mu_single_channel_bg = single_ch_sl,
      mu_two_channel_bg = two_ch_sl$mu_c_bg,
      mu_two_channel_core = two_ch_sl$mu_c_core,
      mu_two_channel_nag = two_ch_sl$mu_c_nag
    ) |>
    group_by(virus_type, ds_int) |>
    summarise(
      n = n(),
      obs_bg_mean = mean(bg_nonsynonymous_codons, na.rm = TRUE),
      obs_core_mean = mean(core_nonsynonymous_codons, na.rm = TRUE),
      obs_nag_mean = mean(nag_nonsynonymous_codons, na.rm = TRUE),
      mu_single_channel_bg = mean(mu_single_channel_bg, na.rm = TRUE),
      mu_two_channel_bg = mean(mu_two_channel_bg, na.rm = TRUE),
      mu_two_channel_core = mean(mu_two_channel_core, na.rm = TRUE),
      mu_two_channel_nag = mean(mu_two_channel_nag, na.rm = TRUE),
      mean_p_balanced = mean(p_balanced, na.rm = TRUE),
      .groups = "drop"
    )

  # 7. Run per-codon cloglog survival site discovery on POLIO_unified MSA coordinates
  cat("Running VP1 per-codon survival site discovery on POLIO_unified MSA coordinates...\n")
  t1 <- Sys.time()
  site_discovery <- run_vp1_site_discovery(
    train_df,
    two_channel_fit = primary_fit,
    gatekeeper_tier = config$gatekeeper_tier,
    project_dir = config$project_dir,
    data_dir = config$data_dir,
    reference_dir = config$reference_dir
  )
  cat(sprintf("VP1 site discovery finished in %.1f sec.\n", as.numeric(difftime(Sys.time(), t1, units = "secs"))))

  # 8. Export self-contained two-channel model parameter table
  two_channel_params <- export_model_parameter_table(primary_fit, gatekeeper_tier = config$gatekeeper_tier)

  # 9. Write diagnostic & reference figures
  plot_two_channel_trajectories(
    tr_active, primary_fit,
    out_path = file.path(out_dir, "two_channel_trajectories.png")
  )
  plot_two_channel_residuals(
    tr_active, primary_fit,
    out_path = file.path(out_dir, "two_channel_trajectory_residuals.png")
  )
  plot_triage_decision_surfaces(
    tr_active, primary_fit,
    out_path = file.path(out_dir, "triage_decision_surfaces.png")
  )
  plot_sabin_like_early_validation(
    meta_scored, primary_fit, baseline_fit = baseline_fit,
    out_path = file.path(out_dir, "sabin_like_early_validation.png")
  )
  plot_vp1_site_discovery(
    site_discovery,
    out_path = file.path(out_dir, "vp1_site_discovery_msa.png")
  )
  plot_cvdpv_score_by_class(
    meta_scored, config$color_map,
    out_path = file.path(out_dir, "cvdpv_score_by_class.png")
  )
  plot_core_deleterious_load_proxy(
    meta_scored, config$color_map,
    out_path = file.path(out_dir, "core_deleterious_load_proxy.png")
  )
  plot_prior_sensitivity_curves(
    prior_tbl,
    out_path = file.path(out_dir, "gpei_prior_sensitivity.png")
  )

  # 10. Write tabular artifacts, parameter tables, and gitignored local R caches
  write.csv(cluster_summary, file.path(out_dir, "cluster_summary.csv"), row.names = FALSE)
  write.csv(training_scores, file.path(out_dir, "classifier_training_scores.csv"), row.names = FALSE)
  write.csv(eval_loco$overall, file.path(out_dir, "loco_model_comparison.csv"), row.names = FALSE)
  write.csv(eval_loco$ds_binned, file.path(out_dir, "loco_ds_binned.csv"), row.names = FALSE)
  write.csv(eval_loco$per_episode, file.path(out_dir, "loco_per_episode.csv"), row.names = FALSE)
  write.csv(eval_loco$cvdpv_n_transport, file.path(out_dir, "loco_cvdpv_n_transport.csv"), row.names = FALSE)
  write.csv(eval_loco$amish_spillover, file.path(out_dir, "loco_amish_spillover.csv"), row.names = FALSE)
  write.csv(chrono_summary, file.path(out_dir, "chronological_holdout.csv"), row.names = FALSE)
  write.csv(ood_tbl, file.path(out_dir, "ood_env_vdpv_audit.csv"), row.names = FALSE)
  write.csv(extrap_tbl, file.path(out_dir, "extrapolation_audit.csv"), row.names = FALSE)
  write.csv(prior_tbl, file.path(out_dir, "gpei_prior_scenarios.csv"), row.names = FALSE)
  write.csv(sabin_like_validation, file.path(out_dir, "sabin_like_early_validation.csv"), row.names = FALSE)
  write.csv(site_discovery$sites, file.path(out_dir, "vp1_site_discovery_sites.csv"), row.names = FALSE)
  write.csv(site_discovery$baselines, file.path(out_dir, "vp1_site_discovery_baselines.csv"), row.names = FALSE)
  write.csv(site_discovery$permissibility_summary, file.path(out_dir, "vp1_site_discovery_permissibility.csv"), row.names = FALSE)
  write.csv(site_discovery$micro_curves, file.path(out_dir, "vp1_site_discovery_micro_closure.csv"), row.names = FALSE)
  write.csv(site_discovery$msa_homologs, file.path(out_dir, "vp1_site_discovery_msa_homologs.csv"), row.names = FALSE)
  write.csv(two_channel_params, file.path(out_dir, "two_channel_model_params.csv"), row.names = FALSE)
  readr::write_csv(meta_scored, file.path(out_dir, "scored_vp1_reference_metadata.csv.gz"))

  artifacts <- list(
    schema_version = "v2.1",
    primary_model_name = "two_channel_core_nag",
    primary_model = primary_fit,
    baseline_single_channel_model = baseline_fit,
    gatekeeper_tier = config$gatekeeper_tier,
    gatekeeper_catalog = gk_catalog,
    msa_codon_map = msa_codon_map,
    grouping_source = grp_src,
    cluster_summary = cluster_summary,
    training_scores = training_scores,
    loco_overall = eval_loco$overall,
    loco_ds_binned = eval_loco$ds_binned,
    loco_per_episode = eval_loco$per_episode,
    loco_cvdpv_n = eval_loco$cvdpv_n_transport,
    loco_amish_spillover = eval_loco$amish_spillover,
    chronological_holdout = chrono_summary,
    ood_env_vdpv = ood_tbl,
    extrapolation_audit = extrap_tbl,
    sabin_like_validation = sabin_like_validation,
    site_discovery = site_discovery,
    prior_scenarios = prior_tbl,
    two_channel_params = two_channel_params,
    color_map = config$color_map,
    classifier_color_map = config$classifier_color_map,
    source_manifest = source_manifest
  )

  cache_paths <- classifier_cache_paths(config)
  dir.create(cache_paths$cache_dir, recursive = TRUE, showWarnings = FALSE)
  readr::write_rds(artifacts, cache_paths$artifacts_rds, compress = "gz")
  readr::write_rds(meta_scored, cache_paths$metadata_rds, compress = "gz")

  cat("\nPrimary fitted parameters (two_channel_core_nag, v2.1):\n")
  print(primary_fit$params)
  cat("\nWrote v2.1 production classifier tables/figures to:", out_dir, "\n")
  cat("Wrote gitignored local R cache to:", cache_paths$cache_dir, "\n")

  invisible(list(artifacts = artifacts, meta = meta_scored, cache_paths = cache_paths))
}
