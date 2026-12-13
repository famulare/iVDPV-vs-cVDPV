#!/usr/bin/env Rscript
# Extended 14-model & 3-tier gatekeeper ablation benchmark runner (LOCO-CV).
#
# Uses canonical curated `vdpv_lineage_group` IDs by default (pass
# `--provisional-only` to compare against sequence-based provisional groups).
#
# Writes ablation tables/figures under analyses/genbank-classifier/ablation/
# without modifying production outputs.

suppressPackageStartupMessages({
  library(tidyverse)
  library(mgcv)
  library(lme4)
  library(patchwork)
})

source(file.path("utils", "R", "common.R"))
source(file.path("utils", "R", "validation.R"))
source(file.path("utils", "R", "generative_models.R"))
source(file.path("utils", "R", "scoring_export.R"))

args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag, default = NULL) {
  idx <- which(args == flag)
  if (length(idx) == 1L && idx < length(args)) args[[idx + 1L]] else default
}

gatekeeper_tier <- get_arg("--tier", "primary")
group_col_arg <- get_arg("--group-col", NULL)
provisional_only <- "--provisional-only" %in% args
provisional_mode <- get_arg("--provisional-mode", "strict")
out_dir <- get_arg("--out-dir", file.path("analyses", "genbank-classifier", "ablation"))
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

if (!interactive()) {
  grDevices::pdf(NULL)
  on.exit({
    while (grDevices::dev.cur() > 1L) grDevices::dev.off()
  }, add = TRUE)
}

cat(sprintf("=== v2 Benchmark (tier=%s, provisional_only=%s) ===\n", gatekeeper_tier, provisional_only))

meta_raw <- load_curated_vp1_metadata() |>
  filter(!is.na(classifier_class) | as.character(poliovirus_classification) == "VDPV")

# 1. Recompute gatekeeper-split features across full reference table
vp1_meta <- prepare_vp1_feature_table(meta_raw, gatekeeper_tier = gatekeeper_tier)
tr_input <- vp1_meta |> filter(!is.na(y))
if (provisional_only) {
  tr_input <- tr_input |> select(-any_of(c("vdpv_lineage_group", "emergence_group_id", "lineage_group_id", "vdpv_lineage_id")))
}
train_df <- tr_input |>
  attach_lineage_groups(group_col = group_col_arg, provisional_mode = provisional_mode)

grp_src <- unique(train_df$grouping_source)[[1L]]
out_prefix <- if (startsWith(grp_src, "curated:")) "curated" else "provisional"

cat("Grouping source:", grp_src, "| output prefix:", out_prefix, "\n")
cat("Training rows (total):", nrow(train_df),
    "| technical replicates flagged:", sum(train_df$is_technical_replicate),
    "| active training rows:", sum(!train_df$is_technical_replicate),
    "| distinct lineage groups:", n_distinct(train_df$lineage_group_id), "\n")
if ("specimen_replicate_group" %in% names(train_df) && sum(train_df$is_technical_replicate) > 0L) {
  rep_summary <- train_df |>
    filter(is_technical_replicate) |>
    mutate(rep_prefix = sub("-.*", "", specimen_replicate_group)) |>
    count(virus_type, rep_prefix, name = "n_flagged")
  cat("Technical replicates deduplicated by type & prefix:\n")
  print(as.data.frame(rep_summary), row.names = FALSE)
}

# Summarize cluster counts
cluster_summary <- train_df |>
  filter(!is_technical_replicate) |>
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
cat("\n--- Cluster & Feature Summary ---\n")
print(as.data.frame(cluster_summary))

# 2. Run exact LOCO-CV across the full benchmark ladder
model_specs <- build_benchmark_model_specs()
cat("\nRunning exact LOCO-CV across", length(model_specs), "models...\n")
t0 <- Sys.time()
loco_preds <- run_loco_cv(train_df, model_specs, deduplicate_tech_reps = TRUE)
cat(sprintf("LOCO-CV finished in %.1f sec.\n", as.numeric(difftime(Sys.time(), t0, units = "secs"))))

eval_loco <- evaluate_cv_predictions(loco_preds)

cat("\n=== LOCO-CV: OVERALL & PER-SEROTYPE SUMMARY ===\n")
eval_loco$overall |>
  mutate(across(where(is.numeric) & !starts_with("n_"), ~round(., 3))) |>
  select(model, scope, auc_episode, logloss_episode, brier_episode, cal_slope_episode,
         auc_earliest, auc_isolate, indet_frac_episode) |>
  as.data.frame() |>
  print(row.names = FALSE)

cat("\n=== LOCO-CV: d_s-BINNED EVALUATION (KEY MODELS) ===\n")
key_models <- c(
  "legacy_gam_pooled", "legacy_gam_independent", "hgam_reml_background",
  "logistic_gatekeeper_split", "single_channel_saturating_untruncated", "single_channel_neutral_drift",
  "single_channel_class_dispersion", "single_channel_plus_gatekeeper",
  "single_channel_linear_slope", "glmer_poisson_lognormal", "single_channel_joint_ds"
)
eval_loco$ds_binned |>
  filter(model %in% key_models) |>
  mutate(across(where(is.numeric) & !starts_with("n_"), ~round(., 3))) |>
  as.data.frame() |>
  print(row.names = FALSE)

cat("\n=== LOCO-CV: PER-EPISODE PV3 SCORECARD (UNIFIED SATURATING vs LINEAR vs LEGACY) ===\n")
eval_loco$per_episode |>
  filter(
    virus_type == "PV3",
    model %in% c("legacy_gam_independent", "single_channel_saturating_untruncated",
                 "single_channel_plus_gatekeeper", "single_channel_linear_slope", "glmer_poisson_lognormal")
  ) |>
  mutate(across(where(is.numeric) & !c(n_isolates, earliest_year), ~round(., 3))) |>
  select(model, classifier_class, n_isolates, countries, ds_med, dn_med, dn_bg_med, dn_gk_med,
         mean_llr, earliest_llr, mean_p_balanced, earliest_p_balanced) |>
  as.data.frame() |>
  print(row.names = FALSE)

cat("\n=== LOCO-CV: cVDPV-n TRANSPORTABILITY CHECK ===\n")
eval_loco$cvdpv_n_transport |>
  filter(model %in% key_models) |>
  mutate(across(where(is.numeric) & !starts_with("n_"), ~round(., 3))) |>
  as.data.frame() |>
  print(row.names = FALSE)

cat("\n=== LOCO-CV: USA 2005 AMISH SPILLOVER AUDIT ===\n")
eval_loco$amish_spillover |>
  filter(model %in% c("legacy_gam_pooled", "single_channel_saturating_untruncated",
                      "single_channel_plus_gatekeeper", "single_channel_linear_slope", "glmer_poisson_lognormal")) |>
  mutate(across(where(is.numeric) & !n, ~round(., 3))) |>
  as.data.frame() |>
  print(row.names = FALSE)

# 3. Forward-in-time chronological holdout (cutoff = 2016: strictly new post-2016 emergences)
cat("\n=== CHRONOLOGICAL HOLDOUT (TRAIN <= 2016, TEST NEW EMERGENCES > 2016) ===\n")
chrono_preds <- run_chronological_holdout(train_df, model_specs[key_models], cutoff_year = 2016L)
if (nrow(chrono_preds) > 0L) {
  chrono_sum <- map_dfr(unique(chrono_preds$model), function(m) {
    sub <- chrono_preds |> filter(model == m)
    ps <- balanced_proper_scores(sub$y, sub$p_balanced, sub$w_cluster_flat)
    tibble(
      model = m,
      n_test_iso = nrow(sub),
      n_test_grp_i = n_distinct(sub$lineage_group_id[sub$y == 0L]),
      n_test_grp_c = n_distinct(sub$lineage_group_id[sub$y == 1L]),
      auc_episode = round(weighted_auc(sub$y, sub$llr, sub$w_cluster_flat), 3),
      auc_isolate = round(weighted_auc(sub$y, sub$llr, rep(1, nrow(sub))), 3),
      logloss_episode = round(ps$logloss, 3),
      brier_episode = round(ps$brier, 3)
    )
  })
  print(as.data.frame(chrono_sum), row.names = FALSE)
}

# 4. Full-data fits for OOD environmental VDPV & extrapolation grid audits + plots + Excel spec
tr_fit <- train_df |> filter(!is_technical_replicate)
full_fits <- map(model_specs[key_models], ~ .x$fit(tr_fit))

cat("\n=== FULL-DATA FITTED PARAMETERS: single_channel_saturating_untruncated (LOCKED PRIMARY) ===\n")
p_main <- full_fits$single_channel_saturating_untruncated$params
print(p_main)

cat("\n=== EXPECTED TRAJECTORY COMPARISON: UNIFIED SATURATING vs LINEAR (PV2) ===\n")
ds_probe <- c(0, 5, 15, 30, 50, 80, 100)
m_uni <- compute_single_channel_expected_counts(full_fits$single_channel_saturating_untruncated$params, ds_probe, rep("PV2", length(ds_probe)), rep(1, length(ds_probe)))
m_lin <- compute_single_channel_expected_counts(full_fits$single_channel_linear_slope$params, ds_probe, rep("PV2", length(ds_probe)), rep(1, length(ds_probe)))
traj_cmp <- tibble(
  d_s = ds_probe,
  mu_c_unified = round(m_uni$mu_c, 2),
  mu_c_linear = round(m_lin$mu_c, 2),
  mu_i_unified = round(m_uni$mu_i, 2),
  mu_i_linear = round(m_lin$mu_i, 2)
)
print(as.data.frame(traj_cmp), row.names = FALSE)

cat("\n=== OOD AUDIT: UNCLASSIFIED ENVIRONMENTAL VDPVs (d_s >= 40) ===\n")
ood_tbl <- audit_ood_environmental_vdpvs(vp1_meta, full_fits, model_specs[key_models], min_ds = 40)
ood_tbl |>
  mutate(across(where(is.numeric) & !n_ood, ~round(., 3))) |>
  as.data.frame() |>
  print(row.names = FALSE)

cat("\n=== EXTRAPOLATION GRID AUDIT (PV2 & PV3 PROBES) ===\n")
extrap_tbl <- audit_extrapolation_grid(full_fits, model_specs[key_models], gatekeeper_tier = gatekeeper_tier)
extrap_tbl |>
  filter(
    virus_type %in% c("PV2", "PV3"),
    model %in% c("legacy_gam_independent", "single_channel_saturating_untruncated", "single_channel_neutral_drift",
                 "single_channel_linear_slope", "glmer_poisson_lognormal")
  ) |>
  mutate(llr = round(llr, 2), p_balanced = round(p_balanced, 4)) |>
  select(model, virus_type, scenario, d_s, d_n_bg, llr, p_balanced, support_flag) |>
  as.data.frame() |>
  print(row.names = FALSE)

# 5. Tier ablation (primary vs expanded vs none) for locked unified model & +gk
cat("\n=== GATEKEEPER TIER ABLATION (primary vs expanded vs none) ===\n")
tier_models <- c("single_channel_saturating_untruncated", "single_channel_plus_gatekeeper")
tier_specs <- build_benchmark_model_specs()[tier_models]
tier_ablation <- map_dfr(c("none", "primary", "expanded"), function(t_name) {
  if (identical(t_name, gatekeeper_tier)) {
    return(eval_loco$overall |> filter(model %in% tier_models) |> mutate(gatekeeper_tier = t_name))
  }
  m_t <- prepare_vp1_feature_table(meta_raw, gatekeeper_tier = t_name)
  # Reuse exact same lineage_group_id from primary run so fold splits are 100% identical!
  tr_t <- m_t |>
    filter(!is.na(y)) |>
    left_join(
      train_df |> select(accession, lineage_group_id, specimen_group_id, grouping_source,
                      is_technical_replicate, w_cluster_flat, w_cluster_epoch),
      by = "accession"
    )
  p_t <- run_loco_cv(tr_t, tier_specs, deduplicate_tech_reps = TRUE)
  evaluate_cv_predictions(p_t)$overall |>
    mutate(gatekeeper_tier = t_name)
})
tier_ablation |>
  mutate(across(where(is.numeric) & !starts_with("n_"), ~round(., 3))) |>
  select(gatekeeper_tier, model, scope, auc_episode, logloss_episode, auc_earliest, auc_isolate) |>
  as.data.frame() |>
  print(row.names = FALSE)

# 6. Write ablation benchmark artifacts & diagnostic plots
param_tbl <- export_model_parameter_table(full_fits$two_channel_core_nag, gatekeeper_tier = gatekeeper_tier)
write.csv(cluster_summary, file.path(out_dir, paste0(out_prefix, "_cluster_summary.csv")), row.names = FALSE)
write.csv(eval_loco$overall, file.path(out_dir, paste0(out_prefix, "_loco_overall.csv")), row.names = FALSE)
write.csv(eval_loco$ds_binned, file.path(out_dir, paste0(out_prefix, "_loco_ds_binned.csv")), row.names = FALSE)
write.csv(eval_loco$per_episode, file.path(out_dir, paste0(out_prefix, "_loco_per_episode.csv")), row.names = FALSE)
write.csv(eval_loco$cvdpv_n_transport, file.path(out_dir, paste0(out_prefix, "_loco_cvdpv_n.csv")), row.names = FALSE)
write.csv(ood_tbl, file.path(out_dir, paste0(out_prefix, "_ood_env_vdpv.csv")), row.names = FALSE)
write.csv(extrap_tbl, file.path(out_dir, paste0(out_prefix, "_extrapolation_audit.csv")), row.names = FALSE)
write.csv(tier_ablation, file.path(out_dir, paste0(out_prefix, "_gatekeeper_tier_ablation.csv")), row.names = FALSE)
write.csv(param_tbl, file.path(out_dir, paste0(out_prefix, "_two_channel_model_params.csv")), row.names = FALSE)

plot_two_channel_trajectories(
  tr_fit, full_fits$two_channel_core_nag,
  out_path = file.path(out_dir, paste0(out_prefix, "_two_channel_trajectories.png"))
)
plot_triage_decision_surfaces(
  tr_fit, full_fits$two_channel_core_nag,
  out_path = file.path(out_dir, paste0(out_prefix, "_triage_decision_surfaces.png"))
)

cat(sprintf("\nWrote %s ablation benchmark outputs to: %s\n", out_prefix, out_dir))
