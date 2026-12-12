# Verification suite for v2 gatekeeper-split features, grouped CV harness,
# generative vead044 trajectory models, physics/extrapolation guardrails,
# and bit-exact R-vs-Excel exported formula parity.
# Run from the repository root: Rscript tests/test_v2_modeling.R
suppressPackageStartupMessages({
  library(tidyverse)
  library(mgcv)
  library(lme4)
})

source(file.path("utils", "R", "common.R"))
source(file.path("utils", "R", "validation.R"))
source(file.path("utils", "R", "generative_models.R"))
source(file.path("utils", "R", "scoring_export.R"))

# --- 1. Gatekeeper catalog matches canonical Sabin 1/2/3 references exactly ---
gk_cat <- validate_vp1_gatekeeper_catalog()
stopifnot(
  all(c("PV1", "PV2", "PV3") %in% gk_cat$virus_type),
  identical(vp1_gatekeeper_codons("PV2", "primary", gk_cat), 143L),
  identical(vp1_gatekeeper_codons("PV3", "primary", gk_cat), c(6L, 54L)),
  identical(vp1_gatekeeper_codons("PV1", "primary", gk_cat), c(88L, 90L, 99L, 106L)),
  identical(vp1_gatekeeper_codons("PV2", "none", gk_cat), integer(0L))
)

# --- 2. Gatekeeper-split codon counting invariants ----------------------------
ref2 <- read_sabin_vp1("PV2")
gk2 <- vp1_gatekeeper_codons("PV2", "primary", gk_cat)

# Mutate gatekeeper VP1-143 (ATT -> ACT, I143T) + 1 background nonsyn + 1 syn + 1 in-frame del
q_test <- ref2$nt
substr(q_test, 3L * 143L - 2L, 3L * 143L) <- "ACT"  # gatekeeper I143T
c1 <- substr(ref2$nt, 1, 3)
syn_c1 <- names(.CODON_TABLE)[.CODON_TABLE == .CODON_TABLE[[c1]] & names(.CODON_TABLE) != c1][[1L]]
substr(q_test, 1, 3) <- syn_c1
c2 <- substr(ref2$nt, 4, 6)
ns_c2 <- names(.CODON_TABLE)[.CODON_TABLE != .CODON_TABLE[[c2]] & .CODON_TABLE != "*"][[1L]]
substr(q_test, 4, 6) <- ns_c2
substr(q_test, 31, 33) <- "---"  # 1-codon internal in-frame deletion at codon 11 (background)

st <- codon_divergence_stats(ref2$nt, q_test, label = "gk_bg_del", gatekeeper_codons = gk2)
stopifnot(
  st$gk_total_codons == 1L,
  st$gk_assessable_codons == 1L,
  st$gk_nonsynonymous_codons == 1L,
  st$bg_total_codons == 300L,
  st$bg_assessable_codons == 300L,
  st$bg_nonsynonymous_codons == 2L,  # 1 background sub + 1 in-frame deletion
  st$nonsynonymous_codons == st$gk_nonsynonymous_codons + st$bg_nonsynonymous_codons,
  st$assessable_codons == st$gk_assessable_codons + st$bg_assessable_codons,
  abs(st$bg_exposure - 1.0) < 1e-12,
  st$d_n_gk == 1,
  st$d_n_bg == 2,
  st$d_s == 1,
  st$d_total == 4
)

# Terminal gap + IUPAC ambiguity reduce bg_exposure cleanly without false mutations
q_amb <- q_test
substr(q_amb, 901, 903) <- "---"  # trailing missing coverage (codon 301, background)
substr(q_amb, 10, 12) <- "NNN"    # ambiguous codon 4 (background)
st_amb <- codon_divergence_stats(ref2$nt, q_amb, label = "amb_edge", gatekeeper_codons = gk2)
stopifnot(
  st_amb$bg_assessable_codons == 298L,
  abs(st_amb$bg_exposure - 298 / 300) < 1e-12,
  st_amb$bg_nonsynonymous_codons == 2L,
  abs(st_amb$d_n_bg - 2 * 300 / 298) < 1e-9,
  st_amb$gk_nonsynonymous_codons == 1L
)

# --- 3. Curated grouping, replicate-safety & balanced-weight invariants -------
meta_raw <- load_v2_curated_metadata() |>
  filter(!is.na(classifier_class))
meta_v2 <- prepare_v2_reference_table(meta_raw, gatekeeper_tier = "primary")
tr_v2 <- meta_v2 |> attach_lineage_groups()

# Curated vdpv_lineage_group auto-detected with zero unresolved training rows
stopifnot(
  identical(unique(tr_v2$grouping_source), "curated:vdpv_lineage_group"),
  all(nzchar(tr_v2$lineage_group_id)),
  # Madagascar PV1 nt_diff <= 2 records were corrected upstream to Sabin-like
  !any(tr_v2$accession %in% c("OR778157", "OR778158", "OR778159"))
)

# Identical cross-class VP1 pair EF682343 / EF682352 MUST land in unified PV1-USA-2005-1
g_amish <- tr_v2 |> filter(accession %in% c("EF682343", "EF682352"))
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
fg_rep <- tr_v2 |> filter(accession %in% c("PQ467716", "PQ467718"))
hti_twin <- tr_v2 |> filter(accession %in% c("AF405607", "AF405662"))
nga_twin <- tr_v2 |> filter(accession %in% c("GU390705", "JX275133"))
chn_col <- tr_v2 |> filter(accession %in% c("MZ150564", "MZ150565", "MZ150566"))
ang_col <- tr_v2 |> filter(accession %in% c("OK634101", "OK634146"))
stopifnot(
  nrow(fg_rep) == 2L, sum(fg_rep$is_technical_replicate) == 1L,
  nrow(hti_twin) == 2L, sum(hti_twin$is_technical_replicate) == 1L,
  nrow(nga_twin) == 2L, sum(nga_twin$is_technical_replicate) == 1L,
  nrow(chn_col) == 3L, sum(chn_col$is_technical_replicate) == 0L,
  nrow(ang_col) == 2L, sum(ang_col$is_technical_replicate) == 0L
)

# Balanced cluster weights equalize class totals within each serotype AND sum to N_units (not N_isolates!)
# Also verify each active (virus_type, classifier_class, lineage_group_id) unit sums to 1.0
tr_dedup <- tr_v2 |> filter(!is_technical_replicate)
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

# --- 4. Smooth saturation kernel .phi_sat() limit & continuity invariants -----
stopifnot(
  abs(.phi_sat(0, 25) - 25) < 1e-12,
  abs(.phi_sat(1e-12, 50) - 50 * (1 - 0.5 * 50 * 1e-12)) < 1e-12,
  abs(.phi_sat(1e-12, 50) - 50) < 2e-9,
  # Continuity across Taylor cutoff z = 1e-4 at t_s = 100
  abs(.phi_sat(0.9999e-6, 100) - .phi_sat(1.0001e-6, 100)) < 1e-6,
  # Strict agreement with analytic (1 - exp(-k*t))/k in interior
  abs(.phi_sat(0.05, 40) - (1 - exp(-2)) / 0.05) < 1e-12
)

# --- 5. Generative vead044 NB models (locked unified saturating & linear) -----
fit_uni <- fit_vead044_nb(
  tr_dedup, trajectory_form = "unified_saturating",
  shared_dispersion = TRUE, allow_serotype_offsets = TRUE
)
fit_lin <- fit_vead044_nb(
  tr_dedup, trajectory_form = "linear",
  shared_dispersion = TRUE, allow_serotype_offsets = TRUE
)
stopifnot(
  fit_uni$convergence == 0L,
  fit_lin$convergence == 0L,
  fit_uni$params$kappa_c > fit_uni$params$kappa_i,
  fit_uni$params$m_c < fit_uni$params$m_i
)

for (fit_nb in list(fit_uni, fit_lin)) {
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
    pr_m <- predict_vead044_nb(fit_nb, mono_df)
    stopifnot(all(diff(pr_m$llr) < 0))
    # Zero lower-tail artifact at y = 0, d_s = 25 (must clearly favor cVDPV!)
    stopifnot(pr_m$p_balanced[[1L]] > 0.70)
  }

  # Physics guardrail 2: origin neutrality, silent circulation at d_s=85, chronic iVDPV at d_s=80
  extrap <- audit_extrapolation_grid(
    list(gen_vead044_nb = fit_nb),
    list(gen_vead044_nb = list(predict = predict_vead044_nb)),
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

  # R-vs-Excel bit-exact numerical parity across complete, partial, ambiguous & prior cases
  excel_spec <- generate_vead044_excel_lambda(fit_nb, gatekeeper_tier = "primary")
  parity_cases <- tibble(
    virus_type = factor(c("PV1", "PV2", "PV3", "PV1", "PV2", "PV3"), levels = c("PV1", "PV2", "PV3")),
    bg_nonsynonymous_codons = c(0L, 2L, 4L, 12L, 18L, 22L),
    d_s = c(0, 15, 8, 55, 85, 90),
    bg_exposure = c(1.0, 0.96, 0.98, 1.0, 0.95, 0.99),
    gk_assessable_codons = c(4L, 1L, 2L, 4L, 1L, 2L),
    gk_nonsynonymous_codons = c(0L, 1L, 2L, 4L, 1L, 2L)
  )
  r_pred <- predict_vead044_nb(fit_nb, parity_cases)
  xl_pred <- score_from_exported_params(
    excel_spec$parameter_table,
    serotype = parity_cases$virus_type,
    bg_nonsyn = parity_cases$bg_nonsynonymous_codons,
    d_s = parity_cases$d_s,
    bg_exposure = parity_cases$bg_exposure,
    prior_c = 0.25
  )
  triage_r <- compose_triage_score(r_pred$llr, prior_c = 0.25, cost_ratio_c_over_i = 10)
  stopifnot(
    max(abs(r_pred$llr - xl_pred$llr)) < 1e-10,
    max(abs(r_pred$p_balanced - xl_pred$p_balanced)) < 1e-10,
    max(abs(triage_r$posterior_c - xl_pred$posterior_c)) < 1e-10,
    nzchar(excel_spec$excel_lambda_posterior),
    grepl("LAMBDA\\(", excel_spec$excel_lambda_posterior)
  )
}

# Verify exact kappa_i = 0 linear boundary inside score_from_exported_params()
pt_zero_ki <- export_vead044_parameter_table(fit_uni, gatekeeper_tier = "primary") |>
  mutate(kappa_i = 0.0)
xl_zero <- score_from_exported_params(pt_zero_ki, "PV2", bg_nonsyn = 10, d_s = 50)
stopifnot(is.finite(xl_zero$llr), xl_zero$mu_i > xl_zero$mu_c)

# Updated vead044 relative-fitness mechanistic proxy check (on locked unified model)
rf_v2 <- compute_vead044_relative_fitness(tr_dedup, fit_uni)
stopifnot(
  all(rf_v2$relative_fitness_proxy_vead044 > 0 & rf_v2$relative_fitness_proxy_vead044 <= 1.0 + 1e-12),
  mean(rf_v2$relative_fitness_proxy_vead044[tr_dedup$y == 1L]) >
    mean(rf_v2$relative_fitness_proxy_vead044[tr_dedup$y == 0L])
)

cat("All v2 gatekeeper, validation, unified-saturating physics, and Excel-parity tests PASSED.\n")
