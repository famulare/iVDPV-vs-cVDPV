# Verification suite for v2 gatekeeper-split features, grouped CV harness,
# generative vead044 trajectory models, physics/extrapolation guardrails,
# and bit-exact R-vs-Excel exported formula parity.
# Run from the repository root: Rscript tests/test_mechanistic_model.R
suppressPackageStartupMessages({
  library(tidyverse)
  library(mgcv)
})

source(file.path("utils", "R", "common.R"))
source(file.path("utils", "R", "validation.R"))
source(file.path("utils", "R", "generative_models.R"))
source(file.path("utils", "R", "scoring_export.R"))

# --- 1. Gatekeeper & POLIO_unified MSA codon map match canonical Sabin refs ---
gk_cat <- validate_vp1_gatekeeper_catalog()
msa_map <- validate_vp1_msa_codon_map()
stopifnot(
  all(c("PV1", "PV2", "PV3") %in% gk_cat$virus_type),
  identical(vp1_gatekeeper_codons("PV2", "primary", gk_cat), 143L),
  identical(vp1_gatekeeper_codons("PV3", "primary", gk_cat), c(6L, 54L)),
  identical(vp1_gatekeeper_codons("PV1", "primary", gk_cat), c(88L, 90L, 99L, 106L)),
  identical(vp1_gatekeeper_codons("PV2", "none", gk_cat), integer(0L)),
  nrow(msa_map) == 306L,
  length(vp1_nag_codons("PV1", msa_map)) == 31L,
  length(vp1_nag_codons("PV2", msa_map)) == 30L,
  length(vp1_nag_codons("PV3", msa_map)) == 31L
)

# --- 2. 3-way disjoint (GK / N-Ag / Core) codon & nt counting invariants ------
ref2 <- read_sabin_vp1("PV2")
gk2 <- vp1_gatekeeper_codons("PV2", "primary", gk_cat)
nag2 <- vp1_nag_codons("PV2", msa_map)

# Mutate gatekeeper VP1-143 (ATT -> ACT, I143T) + 1 Core nonsyn + 1 N-Ag nonsyn + 1 syn + 1 in-frame del
q_test <- ref2$nt
substr(q_test, 3L * 143L - 2L, 3L * 143L) <- "ACT"  # gatekeeper I143T
c1 <- substr(ref2$nt, 1, 3)
syn_c1 <- names(.CODON_TABLE)[.CODON_TABLE == .CODON_TABLE[[c1]] & names(.CODON_TABLE) != c1][[1L]]
substr(q_test, 1, 3) <- syn_c1
c2 <- substr(ref2$nt, 4, 6)
ns_c2 <- names(.CODON_TABLE)[.CODON_TABLE != .CODON_TABLE[[c2]] & .CODON_TABLE != "*"][[1L]]
substr(q_test, 4, 6) <- ns_c2                       # Core nonsyn (codon 2)
c95 <- substr(ref2$nt, 3L * 95L - 2L, 3L * 95L)
ns_c95 <- names(.CODON_TABLE)[.CODON_TABLE != .CODON_TABLE[[c95]] & .CODON_TABLE != "*"][[1L]]
substr(q_test, 3L * 95L - 2L, 3L * 95L) <- ns_c95   # N-Ag1 nonsyn (codon 95)
substr(q_test, 31, 33) <- "---"                     # 1-codon internal in-frame deletion at codon 11 (Core)

st <- codon_divergence_stats(ref2$nt, q_test, label = "gk_nag_core_del",
                             gatekeeper_codons = gk2, nag_codons = nag2)
stopifnot(
  st$gk_total_codons == 1L,
  st$gk_assessable_codons == 1L,
  st$gk_nonsynonymous_codons == 1L,
  st$nag_total_codons == 30L,
  st$nag_assessable_codons == 30L,
  st$nag_nonsynonymous_codons == 1L,
  st$core_total_codons == 270L,
  st$core_assessable_codons == 270L,
  st$core_nonsynonymous_codons == 2L,  # 1 Core sub + 1 Core in-frame deletion
  st$bg_total_codons == st$nag_total_codons + st$core_total_codons,
  st$bg_nonsynonymous_codons == st$nag_nonsynonymous_codons + st$core_nonsynonymous_codons,
  st$nonsynonymous_codons == st$gk_nonsynonymous_codons + st$bg_nonsynonymous_codons,
  st$assessable_codons == st$gk_assessable_codons + st$nag_assessable_codons + st$core_assessable_codons,
  st$syn_nt_diffs + st$gk_nt_diffs + st$bg_nt_diffs == st$nt_substitutions + st$indel_codons,
  st$bg_nt_diffs == st$nag_nt_diffs + st$core_nt_diffs,
  abs(st$bg_exposure - 1.0) < 1e-12,
  abs(st$core_exposure - 1.0) < 1e-12,
  abs(st$nag_exposure - 1.0) < 1e-12,
  st$d_n_gk == 1,
  st$d_n_nag == 1,
  st$d_n_core == 2,
  st$d_n_bg == 3,
  st$d_s == 1,
  st$d_total == 5
)

# Terminal gap + IUPAC ambiguity reduce core_exposure & bg_exposure cleanly without false mutations
q_amb <- q_test
substr(q_amb, 901, 903) <- "---"  # trailing missing coverage (codon 301, Core)
substr(q_amb, 10, 12) <- "NNN"    # ambiguous codon 4 (Core)
st_amb <- codon_divergence_stats(ref2$nt, q_amb, label = "amb_edge",
                                 gatekeeper_codons = gk2, nag_codons = nag2)
stopifnot(
  st_amb$bg_assessable_codons == 298L,
  st_amb$core_assessable_codons == 268L,
  st_amb$nag_assessable_codons == 30L,
  abs(st_amb$bg_exposure - 298 / 300) < 1e-12,
  abs(st_amb$core_exposure - 268 / 270) < 1e-12,
  st_amb$bg_nonsynonymous_codons == 3L,
  st_amb$core_nonsynonymous_codons == 2L,
  st_amb$nag_nonsynonymous_codons == 1L,
  abs(st_amb$d_n_bg - 3 * 300 / 298) < 1e-9,
  st_amb$gk_nonsynonymous_codons == 1L
)

# IUPAC Option 2 + 0.5 d_s resolution invariants:
#   - het_ref_and_syn (TTY vs TTT): Y = 0 integer in assessable_codons; +0.5 in synonymous_codons
#   - strictly_syn_diff (CTY vs CTA): Y = 0 integer; +1.0 syn, +1L syn_nt_diffs
#   - strictly_nonsyn (ACY vs GCT): Y = 1 integer; +1L bg_nt_diffs
#   - het_ref_and_nonsyn (RCT vs GCT) & NNN: dropped from both denominators
#   - 4-fold N (GGN vs GGG): Y = 0 integer in assessable_codons; dropped from syn_assessable_codons
st_iupac <- codon_divergence_stats(
  ref_nt = "TTTCTAGCTGCTTTTGGG",
  query_nt = "TTYCTYACYRCTNNNGGN",
  label = "iupac_opt2"
)
stopifnot(
  st_iupac$comparable_codons == 0L,
  st_iupac$assessable_codons == 4L,
  st_iupac$syn_assessable_codons == 3L,
  abs(st_iupac$synonymous_codons - 1.5) < 1e-12,
  st_iupac$nonsynonymous_codons == 1L,
  st_iupac$syn_nt_diffs == 1L,
  st_iupac$bg_nt_diffs == 1L,
  abs(st_iupac$d_s - 1.5 * 6 / 3) < 1e-12,
  abs(st_iupac$d_n - 1 * 6 / 4) < 1e-12
)

# --- 3. Curated grouping, replicate-safety & balanced-weight invariants -------
meta_raw <- load_curated_vp1_metadata() |>
  filter(!is.na(classifier_class))
vp1_meta <- prepare_vp1_feature_table(meta_raw, gatekeeper_tier = "primary")
train_df <- vp1_meta |> attach_lineage_groups()

# Curated vdpv_lineage_group auto-detected with zero unresolved training rows
stopifnot(
  identical(unique(train_df$grouping_source), "curated:vdpv_lineage_group"),
  all(nzchar(train_df$lineage_group_id)),
  # Madagascar PV1 nt_diff <= 2 records were corrected upstream to Sabin-like
  !any(train_df$accession %in% c("OR778157", "OR778158", "OR778159"))
)

# Identical cross-class VP1 pair EF682343 / EF682352 MUST land in unified PV1-USA-2005-1
g_amish <- train_df |> filter(accession %in% c("EF682343", "EF682352"))
stopifnot(
  nrow(g_amish) == 2L,
  g_amish$aligned_vp1_id[[1L]] == g_amish$aligned_vp1_id[[2L]],
  identical(unique(g_amish$lineage_group_id), "PV1-USA-2005-1")
)

# Technical replicate guardrails:
#  - French Guiana Nanopore replicate (PQ467716/PQ467718) and true ISO-* same-isolate
#    twins (e.g., GU390705/JX275133, AF405607/AF405662) are cleanly deduplicated.
#  - Upstream ISO-* strain_name collisions with >2 nt VP1 divergence (China MZ150564-66,
#    Angola AFP vs ENV OK634101/OK634146) are NOT falsely dropped.
fg_rep <- train_df |> filter(accession %in% c("PQ467716", "PQ467718"))
hti_twin <- train_df |> filter(accession %in% c("AF405607", "AF405662"))
nga_twin <- train_df |> filter(accession %in% c("GU390705", "JX275133"))
chn_col <- train_df |> filter(accession %in% c("MZ150564", "MZ150565", "MZ150566"))
ang_col <- train_df |> filter(accession %in% c("OK634101", "OK634146"))
stopifnot(
  nrow(fg_rep) == 2L, sum(fg_rep$is_technical_replicate) == 1L,
  nrow(hti_twin) == 2L, sum(hti_twin$is_technical_replicate) == 1L,
  nrow(nga_twin) == 2L, sum(nga_twin$is_technical_replicate) == 1L,
  nrow(chn_col) == 3L, sum(chn_col$is_technical_replicate) == 0L,
  nrow(ang_col) == 2L, sum(ang_col$is_technical_replicate) == 0L
)

# Balanced cluster weights equalize class totals within each serotype AND sum to N_units (not N_isolates!)
# Also verify each active (virus_type, classifier_class, lineage_group_id) unit sums to 1.0
tr_dedup <- train_df |> filter(!is_technical_replicate)
unit_sums <- tr_dedup |>
  group_by(virus_type, classifier_class, lineage_group_id) |>
  summarise(wf = sum(w_cluster_flat), we = sum(w_cluster_epoch), .groups = "drop")
stopifnot(
  max(abs(unit_sums$wf - 1.0)) < 1e-9,
  max(abs(unit_sums$we - 1.0)) < 1e-9
)
w_bal <- compute_balanced_cluster_weights(tr_dedup)
n_units <- nrow(distinct(tr_dedup, lineage_group_id, y))
stopifnot(abs(sum(w_bal) - n_units) < 1e-9)
for (vt in c("PV1", "PV2", "PV3")) {
  idx_c <- which(as.character(tr_dedup$virus_type) == vt & tr_dedup$y == 1L)
  idx_i <- which(as.character(tr_dedup$virus_type) == vt & tr_dedup$y == 0L)
  stopifnot(abs(sum(w_bal[idx_c]) - sum(w_bal[idx_i])) < 1e-9)
}

# --- 4. Smooth saturation kernel saturating_clock_integral() limit & continuity invariants -----
stopifnot(
  abs(saturating_clock_integral(0, 25) - 25) < 1e-12,
  abs(saturating_clock_integral(1e-12, 50) - 50 * (1 - 0.5 * 50 * 1e-12)) < 1e-12,
  abs(saturating_clock_integral(1e-12, 50) - 50) < 2e-9,
  # Continuity across Taylor cutoff z = 1e-4 at t_s = 100
  abs(saturating_clock_integral(0.9999e-6, 100) - saturating_clock_integral(1.0001e-6, 100)) < 1e-6,
  # Strict agreement with analytic (1 - exp(-k*t))/k in interior
  abs(saturating_clock_integral(0.05, 40) - (1 - exp(-2)) / 0.05) < 1e-12
)

# --- 5. Single-channel saturating NB comparator & scoped 4-model registry ----
fit_1ch <- fit_single_channel_nb_model(
  tr_dedup, serotype_kappa_i = TRUE, use_vdpv_truncation = TRUE,
  outcome_compartment = "bg"
)
stopifnot(
  fit_1ch$convergence == 0L,
  all(fit_1ch$params$kappa_c > fit_1ch$params$kappa_i),
  all(fit_1ch$params$m_c < fit_1ch$params$m_i)
)

# Physics guardrail 1: strict monotonicity in bg_nonsynonymous_codons for d_s > 0
for (vt in c("PV1", "PV2", "PV3")) {
  mono_df <- tibble(
    virus_type = factor(vt, levels = c("PV1", "PV2", "PV3")),
    d_s = 25,
    bg_nonsynonymous_codons = 0:25,
    bg_exposure = 1.0,
    gk_assessable_codons = 0L,
    gk_nonsynonymous_codons = 0L
  )
  pr_m <- predict_single_channel_nb_model(fit_1ch, mono_df)
  stopifnot(all(diff(pr_m$llr) < 0))
  # Zero lower-tail artifact at y = 0, d_s = 25 (must clearly favor cVDPV!)
  stopifnot(pr_m$p_balanced[[1L]] > 0.70)
}

# Physics guardrail 2: origin neutrality, silent circulation at d_s=85, chronic iVDPV at d_s=80
extrap <- audit_extrapolation_grid(
  list(single_channel_bg_saturating = fit_1ch),
  list(single_channel_bg_saturating = list(predict = predict_single_channel_nb_model)),
  gatekeeper_tier = "primary"
)
orig_p <- extrap |> filter(scenario == "origin_sabin") |> pull(p_balanced)
silent_p <- extrap |> filter(scenario == "silent_circ_ds85_low_bg") |> pull(p_balanced)
chronic_p <- extrap |> filter(scenario == "chronic_ivdpv_ds80") |> pull(p_balanced)
stopifnot(
  all(abs(orig_p - 0.50) < 0.05),
  all(silent_p > 0.85),
  all(chronic_p < 0.10)
)

# Verify closed-form parameter table export on single-channel comparator
pt_1ch <- export_model_parameter_table(fit_1ch, gatekeeper_tier = "primary")
stopifnot(nrow(pt_1ch) == 3L, all(c("PV1", "PV2", "PV3") %in% pt_1ch$serotype))

# Verify scoped 4-model registry contains exactly the 4 planned models and fits cleanly
specs_4 <- build_benchmark_model_specs()
stopifnot(identical(
  names(specs_4),
  c("two_channel_core_nag", "single_channel_bg_saturating", "logistic_two_channel", "hgam_reml_two_channel")
))
for (nm in c("logistic_two_channel", "hgam_reml_two_channel")) {
  fm <- specs_4[[nm]]$fit(tr_dedup)
  pm <- specs_4[[nm]]$predict(fm, head(tr_dedup, 10L))
  stopifnot(nrow(pm) == 10L, all(is.finite(pm$llr)), all(is.finite(pm$llr_se)))
}

# Core deleterious-load mechanistic proxy check (on single-channel baseline fit)
rf_v2 <- compute_core_deleterious_load_proxy(tr_dedup, fit_1ch)
stopifnot(
  all(rf_v2$core_deleterious_load_proxy > 0 & rf_v2$core_deleterious_load_proxy <= 1.0 + 1e-12),
  mean(rf_v2$core_deleterious_load_proxy[tr_dedup$y == 1L]) >
    mean(rf_v2$core_deleterious_load_proxy[tr_dedup$y == 0L])
)

# --- 6. Exact discrete convolution truncation & v2.1 two-channel model -------
# Verify GPEI truncation floor invariants on active training rows (epi-linked uncensored!)
stopifnot(
  sum(tr_dedup$is_epi_subthreshold) > 0L,
  all(tr_dedup$y_min_bg[tr_dedup$is_epi_subthreshold] == 0L),
  all(tr_dedup$bg_nonsynonymous_codons >= tr_dedup$y_min_bg),
  all(tr_dedup$core_nonsynonymous_codons >= tr_dedup$y_min_core)
)

# Verify vectorized log_prob_nb_sum_ge() matches exact brute-force discrete convolution to < 1e-12
ym_test <- c(0L, 1L, 3L, 6L, 9L)
mu1_t <- c(1.5, 0.8, 1.2, 2.1, 0.4)
mu2_t <- c(0.5, 0.3, 0.9, 0.6, 0.2)
lp_vec <- log_prob_nb_sum_ge(ym_test, mu1_t, 12.0, mu2_t, 8.0)
for (i in seq_along(ym_test)) {
  m <- ym_test[[i]]
  if (m == 0L) {
    stopifnot(abs(lp_vec[[i]]) < 1e-12)
  } else {
    # Brute-force sum of P(Y1 + Y2 < m) over all (u, v) with u + v < m
    p_lt <- 0
    for (u in 0L:(m - 1L)) {
      for (v in 0L:(m - 1L - u)) {
        p_lt <- p_lt + stats::dnbinom(u, mu = mu1_t[[i]], size = 12.0) *
          stats::dnbinom(v, mu = mu2_t[[i]], size = 8.0)
      }
    }
    stopifnot(abs(exp(lp_vec[[i]]) - (1 - p_lt)) < 1e-12)
  }
}

# Fit v2.1 primary two-channel Core+N-Ag model (GPEI left-truncated, hierarchical kappa_I)
fit_2ch <- fit_two_channel_nb_model(
  tr_dedup, serotype_kappa_i = TRUE, use_vdpv_truncation = TRUE, score_channels = "both"
)
p2 <- fit_2ch$params
stopifnot(
  fit_2ch$convergence == 0L,
  all(p2$kappa_c_core > p2$kappa_i_core),
  all(p2$m_i_core > 0 & p2$m_i_core < p2$l_core),
  # PV3 pools cleanly between PV1 and PV2
  p2$m_i_core[["PV1"]] < p2$m_i_core[["PV3"]],
  p2$m_i_core[["PV3"]] < p2$m_i_core[["PV2"]],
  # Cross-serotype N-Ag adaptation shrinks PV1/PV2 near/below 0 while accommodating PV3
  p2$delta_nag[["PV1"]] < 0.25,
  p2$delta_nag[["PV2"]] < 0.25,
  p2$delta_nag[["PV3"]] > 0.50
)

# Strict Core-channel monotonicity & exact Sabin origin neutrality across PV1/PV2/PV3
for (vt in c("PV1", "PV2", "PV3")) {
  mono_2ch <- tibble(
    virus_type = factor(vt, levels = c("PV1", "PV2", "PV3")),
    d_s = 25,
    core_nonsynonymous_codons = 0:20,
    nag_nonsynonymous_codons = 1L,
    core_exposure = 1.0,
    nag_exposure = 1.0,
    bg_exposure = 1.0
  )
  pr_m <- predict_two_channel_nb_model(fit_2ch, mono_2ch)
  stopifnot(all(diff(pr_m$llr_core) < 0), all(diff(pr_m$llr) < 0))
}

extrap_2ch <- audit_extrapolation_grid(
  list(two_channel_core_nag = fit_2ch),
  list(two_channel_core_nag = list(predict = predict_two_channel_nb_model)),
  gatekeeper_tier = "primary"
)
stopifnot(
  all(abs(extrap_2ch$p_balanced[extrap_2ch$scenario == "origin_sabin"] - 0.50) < 0.05),
  all(extrap_2ch$p_balanced[extrap_2ch$scenario == "silent_circ_ds85_low_bg"] > 0.90),
  all(extrap_2ch$p_balanced[extrap_2ch$scenario == "chronic_ivdpv_ds80"] < 0.05)
)

# Bit-exact parity between predict_two_channel_nb_model() and score_from_two_channel_params()
pt_2ch <- export_model_parameter_table(fit_2ch, gatekeeper_tier = "primary")
parity_2ch <- tibble(
  virus_type = factor(c("PV1", "PV2", "PV3", "PV1", "PV2", "PV3"), levels = c("PV1", "PV2", "PV3")),
  core_nonsynonymous_codons = c(0L, 1L, 2L, 10L, 15L, 16L),
  nag_nonsynonymous_codons = c(0L, 0L, 3L, 2L, 4L, 3L),
  d_s = c(0, 3, 8, 55, 85, 90),  # includes below-threshold d_s = 0, 3
  core_exposure = c(1.0, 0.96, 0.99, 1.0, 0.95, 0.98),
  nag_exposure = c(1.0, 1.0, 0.97, 1.0, 0.97, 1.0),
  bg_exposure = c(1.0, 0.97, 0.98, 1.0, 0.96, 0.98)
)
r_2ch <- predict_two_channel_nb_model(fit_2ch, parity_2ch)
par_2ch <- score_from_two_channel_params(
  pt_2ch,
  serotype = parity_2ch$virus_type,
  core_nonsyn = parity_2ch$core_nonsynonymous_codons,
  nag_nonsyn = parity_2ch$nag_nonsynonymous_codons,
  d_s = parity_2ch$d_s,
  core_exposure = parity_2ch$core_exposure,
  nag_exposure = parity_2ch$nag_exposure,
  prior_c = 0.35
)
triage_2ch <- compose_triage_score(r_2ch$llr, prior_c = 0.35, cost_ratio_c_over_i = 10)
stopifnot(
  max(abs(r_2ch$llr - par_2ch$llr)) < 1e-10,
  max(abs(r_2ch$llr_core - par_2ch$llr_core)) < 1e-10,
  max(abs(r_2ch$llr_nag - par_2ch$llr_nag)) < 1e-10,
  max(abs(r_2ch$p_balanced - par_2ch$p_balanced)) < 1e-10,
  max(abs(triage_2ch$posterior_c - par_2ch$posterior_c)) < 1e-10
)

cat("All v2.2 IUPAC Option-2, MSA-compartment, GPEI-truncation, two-channel Core+N-Ag, 4-model comparator, and parity tests PASSED.\n")
