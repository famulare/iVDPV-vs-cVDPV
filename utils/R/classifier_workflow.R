suppressPackageStartupMessages({
  library(tidyverse)
  library(lubridate)
  library(patchwork)
  library(mgcv)
  library(lme4)
})

source(file.path("utils", "R", "common.R"))
source(file.path("utils", "R", "validation.R"))
source(file.path("utils", "R", "generative_models.R"))
source(file.path("utils", "R", "scoring_export.R"))

# Production v2 iVDPV-vs-cVDPV classifier workflow.
#
# Primary model:
#   Locked unified saturating `vead044` Negative Binomial generative trajectory
#   model (`gen_vead044_nb_unified`) conditioned strictly on synonymous divergence
#   `d_s` over non-gatekeeper VP1 nonsynonymous counts (`bg_nonsynonymous_codons`
#   with exact assessable-codon exposure `bg_exposure`), stripping primary
#   literature-anchored Sabin VP1 gatekeeper sites (`data/reference/vp1_gatekeeper_sites.csv`).
#
# Evaluation & governance:
#   - Uses curated emergence/patient lineage groups (`vdpv_lineage_group`) from
#     `enterovirus-genbank-curated` with collision-safe technical replicate dedup.
#   - All model comparison metrics are computed strictly out-of-lineage via exact
#     leave-one-cluster-out cross-validation (LOCO-CV) and forward chronological
#     holdout; legacy UBRE GAMs appear strictly as historical benchmarks; label-leaked
#     `mod5` (`years`) is retired.
#   - Wild polioviruses (`wild`) are retained in `processed_reference_meta` for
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
                                "hgam_reml_bg",
                                "glm_discrim_gk_split",
                                "gen_vead044_nb_unified",
                                "gen_vead044_nb_unified_drift",
                                "gen_vead044_nb_linear",
                                "gen_glmer_pois_lognorm"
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

build_v2_reference_meta <- function(config) {
  raw <- load_v2_curated_metadata(
    project_dir = config$project_dir,
    data_dir = config$data_dir,
    min_vp1_coverage = config$min_vp1_coverage,
    allow_frameshift = config$allow_frameshift,
    allow_internal_stop = config$allow_internal_stop
  )
  prepare_v2_reference_table(
    raw,
    gatekeeper_tier = config$gatekeeper_tier,
    project_dir = config$project_dir,
    data_dir = config$data_dir,
    reference_dir = config$reference_dir
  )
}

score_reference_with_v2 <- function(meta_v2, primary_fit, prior_tbl) {
  pred <- predict_vead044_nb(primary_fit, meta_v2)
  rf <- compute_vead044_relative_fitness(meta_v2, primary_fit)

  # Map each serotype to its published GPEI 2016-mid-2024 global prior for optional reference
  gpei_prior_map <- c(
    PV1 = prior_tbl$prior_c[prior_tbl$scenario == "gpei_2016_2024_pv1"][[1L]],
    PV2 = prior_tbl$prior_c[prior_tbl$scenario == "gpei_2016_2024_pv2"][[1L]],
    PV3 = prior_tbl$prior_c[prior_tbl$scenario == "gpei_2016_2024_pv3"][[1L]]
  )
  prior_serotype <- unname(gpei_prior_map[as.character(meta_v2$virus_type)])
  triage_gpei <- compose_triage_score(
    llr = pred$llr, llr_lo = pred$llr_lo, llr_hi = pred$llr_hi,
    prior_c = prior_serotype, cost_ratio_c_over_i = 10.0
  )

  is_wild <- as.character(meta_v2$poliovirus_classification) == "wild"

  bind_cols(meta_v2, pred, rf) |>
    mutate(
      # Wild polioviruses carry 60+ yr neutral saturation and epistatic drift away
      # from Sabin references; mark explicitly out-of-scope for Sabin-anchored scoring.
      llr = if_else(is_wild, NA_real_, llr),
      llr_se = if_else(is_wild, NA_real_, llr_se),
      llr_lo = if_else(is_wild, NA_real_, llr_lo),
      llr_hi = if_else(is_wild, NA_real_, llr_hi),
      p_balanced = if_else(is_wild, NA_real_, p_balanced),
      p_lo = if_else(is_wild, NA_real_, p_lo),
      p_hi = if_else(is_wild, NA_real_, p_hi),
      cVDPVness = p_balanced,
      support_flag = if_else(is_wild, "out_of_scope_wild", support_flag),
      prior_gpei_2016_2024 = if_else(is_wild, NA_real_, prior_serotype),
      p_posterior_gpei_2016_2024 = if_else(is_wild, NA_real_, triage_gpei$posterior_c),
      p_posterior_gpei_lo = if_else(is_wild, NA_real_, triage_gpei$posterior_lo),
      p_posterior_gpei_hi = if_else(is_wild, NA_real_, triage_gpei$posterior_hi),
      relative_fitness_proxy_vead044 = if_else(is_wild, NA_real_, relative_fitness_proxy_vead044)
    )
}

run_classifier_workflow <- function(config = classifier_config()) {
  setup_classifier_graphics()
  out_dir <- file.path(config$project_dir, config$output_dir)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  cat(sprintf("=== iVDPV vs. cVDPV Classifier v2 Workflow (tier=%s) ===\n", config$gatekeeper_tier))
  source_manifest <- read_source_manifest(config)
  gk_catalog <- validate_vp1_gatekeeper_catalog(
    project_dir = config$project_dir,
    data_dir = config$data_dir,
    reference_dir = config$reference_dir
  )

  # 1. Build full curated reference table with gatekeeper-split features
  meta_v2 <- build_v2_reference_meta(config)
  tr_v2 <- meta_v2 |>
    filter(!is.na(y)) |>
    attach_lineage_groups(
      group_col = config$group_col,
      project_dir = config$project_dir,
      data_dir = config$data_dir
    )

  grp_src <- unique(tr_v2$grouping_source)[[1L]]
  cat(sprintf(
    "Curated release: %s | grouping: %s | total training: %d | tech reps deduplicated: %d | active training: %d | distinct lineage groups: %d\n",
    source_manifest$release_version %||% "unknown",
    grp_src,
    nrow(tr_v2),
    sum(tr_v2$is_technical_replicate),
    sum(!tr_v2$is_technical_replicate),
    n_distinct(tr_v2$lineage_group_id)
  ))

  tr_active <- tr_v2 |> filter(!is_technical_replicate)

  # 2. Fit locked primary model (unified saturating vead044 NB) & comparison full fits
  all_specs <- build_v2_model_specs()
  bench_names <- intersect(config$benchmark_models, names(all_specs))
  if (!"gen_vead044_nb_unified" %in% bench_names) {
    bench_names <- c("gen_vead044_nb_unified", bench_names)
  }
  bench_specs <- all_specs[bench_names]

  full_fits <- map(bench_specs, ~ .x$fit(tr_active))
  primary_fit <- full_fits$gen_vead044_nb_unified

  # 3. Run exact leave-one-cluster-out CV & chronological holdout on curated groups
  cat(sprintf("Running exact %d-group LOCO-CV across %d models...\n",
              n_distinct(tr_active$lineage_group_id), length(bench_specs)))
  t0 <- Sys.time()
  loco_preds <- run_loco_cv(tr_v2, bench_specs, deduplicate_tech_reps = TRUE)
  cat(sprintf("LOCO-CV finished in %.1f sec.\n", as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  eval_loco <- evaluate_cv_predictions(loco_preds)

  chrono_preds <- run_chronological_holdout(tr_v2, bench_specs, cutoff_year = 2016L)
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
  ood_tbl <- audit_ood_environmental_vdpvs(meta_v2, full_fits, bench_specs, min_ds = 40)
  extrap_tbl <- audit_extrapolation_grid(full_fits, bench_specs, gatekeeper_tier = config$gatekeeper_tier)

  # 5. Score full reference table & attach curated lineage/replicate columns cleanly
  prior_tbl <- default_gpei_prior_scenarios()
  group_fields <- tr_v2 |>
    select(
      accession, lineage_group_id, specimen_group_id, grouping_source,
      is_technical_replicate, w_cluster_flat, w_cluster_epoch
    )
  meta_scored <- meta_v2 |>
    left_join(group_fields, by = "accession") |>
    score_reference_with_v2(primary_fit = primary_fit, prior_tbl = prior_tbl)

  # Attach held-out LOCO-CV primary predictions onto training_scores for transparent audit
  loco_primary <- loco_preds |>
    filter(model == "gen_vead044_nb_unified") |>
    select(
      accession,
      loco_llr = llr,
      loco_llr_se = llr_se,
      loco_p_balanced = p_balanced,
      loco_support_flag = support_flag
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
      ds_med = median(d_s),
      .groups = "drop"
    )

  # 6. Export Excel LAMBDA spec
  excel_spec <- generate_vead044_excel_lambda(primary_fit, gatekeeper_tier = config$gatekeeper_tier)

  # 7. Write publication figures
  plot_vead044_trajectories(
    tr_active, primary_fit,
    out_path = file.path(out_dir, "vead044_trajectories.png")
  )
  plot_vead044_trajectory_residuals(
    tr_active, primary_fit,
    out_path = file.path(out_dir, "vead044_trajectory_residuals.png")
  )
  plot_gpei_dnds_and_dtot_surfaces(
    tr_active, primary_fit,
    out_path = file.path(out_dir, "classifier_serotype_dnds.png")
  )
  plot_cvdpvness_by_class(
    meta_scored, config$color_map,
    out_path = file.path(out_dir, "cVDPVness.png")
  )
  plot_vead044_relative_fitness(
    meta_scored, config$color_map,
    out_path = file.path(out_dir, "relative_fitness_model.png")
  )
  plot_prior_sensitivity_curves(
    prior_tbl,
    out_path = file.path(out_dir, "gpei_prior_sensitivity.png")
  )

  # 8. Write tabular artifacts, Excel formulas, and RDS bundles
  color_tbl <- tibble(
    poliovirus_classification = names(config$color_map),
    hex = unname(config$color_map)
  )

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
  write.csv(excel_spec$parameter_table, file.path(out_dir, "vead044_excel_params.csv"), row.names = FALSE)
  write.csv(color_tbl, file.path(out_dir, "classifier_color_map.csv"), row.names = FALSE)
  write.csv(meta_scored, file.path(out_dir, "processed_reference_meta.csv"), row.names = FALSE)

  writeLines(
    c(
      sprintf("# Self-contained Excel 365 LAMBDA formulas (v2 unified saturating vead044 NB; release %s; grouping=%s)",
              source_manifest$release_version %||% "unknown", grp_src),
      "# Paste into Excel Name Manager as CVDPV_PROB and CVDPV_LLR (no VBA/macros required).",
      "# Inputs: serotype (\"PV1\"|\"PV2\"|\"PV3\"), bg_nonsyn (integer non-gatekeeper VP1 nonsyn codons),",
      "#         d_s (synonymous VP1 codons), [bg_exposure] (default 1.0), [prior_c] (default 0.50).",
      "",
      "# 1. Balanced/posterior cVDPV probability: =CVDPV_PROB(serotype, bg_nonsyn, d_s, [bg_exposure], [prior_c])",
      excel_spec$excel_lambda_posterior,
      "",
      "# 2. Conditional log-likelihood ratio: =CVDPV_LLR(serotype, bg_nonsyn, d_s, [bg_exposure])",
      excel_spec$excel_lambda_llr
    ),
    file.path(out_dir, "excel_lambda_formulas.txt")
  )

  artifacts <- list(
    schema_version = "v2.0",
    primary_model_name = "gen_vead044_nb_unified",
    primary_model = primary_fit,
    gatekeeper_tier = config$gatekeeper_tier,
    gatekeeper_catalog = gk_catalog,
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
    prior_scenarios = prior_tbl,
    excel_export = excel_spec,
    color_map = config$color_map,
    classifier_color_map = config$classifier_color_map,
    source_manifest = source_manifest
  )

  readr::write_rds(artifacts, file.path(out_dir, "classifier_artifacts.rds"))
  readr::write_rds(meta_scored, file.path(out_dir, "processed_reference_meta.rds"))

  cat("\nPrimary fitted parameters (gen_vead044_nb_unified):\n")
  print(primary_fit$params)
  cat("\nWrote v2 production classifier artifacts to:", out_dir, "\n")

  invisible(list(artifacts = artifacts, meta = meta_scored))
}
