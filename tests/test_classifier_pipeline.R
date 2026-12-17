# Verification suite for the curated v2 iVDPV-vs-cVDPV classifier and utilities.
# Run from the repository root: Rscript tests/test_classifier_pipeline.R
suppressPackageStartupMessages({
  library(tidyverse)
  library(mgcv)
})

source(file.path("utils", "R", "classifier_workflow.R"))

# --- 1. Sabin VP1 reference loader -------------------------------------------
for (st in c("PV1", "PV2", "PV3")) {
  ref <- read_sabin_vp1(st)
  stopifnot(
    identical(ref$label, unname(sabin_ref_accession[[st]])),
    identical(nchar(ref$nt), unname(vp1_nt_length[[st]])),
    identical(nchar(ref$aa), unname(vp1_nt_length[[st]]) %/% 3L),
    identical(count_ambiguous_aa(ref$aa), 0L)
  )
}

# --- 2. Codon-level Hamming + in-frame deletion semantics --------------------
ref2 <- read_sabin_vp1("PV2")

s0 <- sequence_stats(ref2$nt, "self", ref2$nt)
stopifnot(
  s0$d_n == 0, s0$d_s == 0, s0$nt_substitutions == 0L,
  s0$indel_codons == 0L, s0$assessable_codons == 301L
)

# 1 synonymous + 1 nonsynonymous codon substitution
q_sub <- ref2$nt
c1 <- substr(ref2$nt, 1, 3)
c2 <- substr(ref2$nt, 4, 6)
syn_c1 <- names(.CODON_TABLE)[.CODON_TABLE == .CODON_TABLE[[c1]] & names(.CODON_TABLE) != c1][[1L]]
nonsyn_c2 <- names(.CODON_TABLE)[.CODON_TABLE != .CODON_TABLE[[c2]] & .CODON_TABLE != "*"][[1L]]
substr(q_sub, 1, 3) <- syn_c1
substr(q_sub, 4, 6) <- nonsyn_c2
s_sub <- sequence_stats(q_sub, "sub", ref2$nt)
stopifnot(s_sub$synonymous_codons == 1L, s_sub$nonsynonymous_sub_codons == 1L, s_sub$d_s == 1, s_sub$d_n == 1)

# 1-codon (3 nt) in-frame internal deletion counts as +1 nonsynonymous difference
q_del3 <- ref2$nt
substr(q_del3, 31, 33) <- "---"
s_del3 <- sequence_stats(q_del3, "del3", ref2$nt)
stopifnot(
  s_del3$indel_codons == 1L, s_del3$indel_events == 1L, !s_del3$has_frameshift,
  s_del3$assessable_codons == 301L, s_del3$d_n == 1, s_del3$d_s == 0,
  s_del3$n_ambiguous_aa == 0L, identical(substr(s_del3$aa_sequence, 11, 11), "-")
)

# 2-codon (6 nt) in-frame internal deletion counts as +2 nonsynonymous differences, 1 event
q_del6 <- ref2$nt
substr(q_del6, 31, 36) <- "------"
s_del6 <- sequence_stats(q_del6, "del6", ref2$nt)
stopifnot(
  s_del6$indel_codons == 2L, s_del6$indel_events == 1L, !s_del6$has_frameshift,
  s_del6$assessable_codons == 301L, s_del6$d_n == 2, s_del6$d_s == 0
)

# Non-multiple-of-3 internal gap flags frameshift
q_fs <- ref2$nt
substr(q_fs, 31, 32) <- "--"
stopifnot(sequence_stats(q_fs, "fs", ref2$nt)$has_frameshift)

# Terminal edge gaps are missing coverage, not deletions, and rescale counts
q_edge <- ref2$nt
substr(q_edge, 1, 9) <- "---------"
c10 <- substr(ref2$nt, 28, 30)
syn_c10 <- names(.CODON_TABLE)[.CODON_TABLE == .CODON_TABLE[[c10]] & names(.CODON_TABLE) != c10][[1L]]
substr(q_edge, 28, 30) <- syn_c10
s_edge <- sequence_stats(q_edge, "edge", ref2$nt)
stopifnot(
  s_edge$indel_codons == 0L, s_edge$comparable_codons == 298L, !s_edge$has_frameshift,
  abs(s_edge$d_s - 301 / 298) < 1e-9, s_edge$d_n == 0
)

# IUPAC ambiguity codes lower denominator rather than creating false mismatches
q_amb <- ref2$nt
substr(q_amb, 10, 12) <- "NNN"
substr(q_amb, 13, 13) <- "R"
s_amb <- sequence_stats(q_amb, "amb", ref2$nt)
stopifnot(
  s_amb$nt_substitutions == 0L, s_amb$d_n == 0, s_amb$d_s == 0,
  s_amb$comparable_codons == 299L
)

# --- 3. v2 Artifact, lineage-grouping, & classification invariants -----------
cache <- load_or_build_classifier_cache()
art <- cache$artifacts
meta <- cache$meta
tr <- art$training_scores

expected_keys <- c(
  "schema_version", "primary_model_name", "primary_model", "baseline_single_channel_model",
  "gatekeeper_tier", "gatekeeper_catalog", "msa_codon_map", "grouping_source",
  "cluster_summary", "training_scores", "loco_overall", "loco_ds_binned",
  "loco_per_episode", "loco_cvdpv_n", "loco_amish_spillover",
  "chronological_holdout", "ood_env_vdpv", "extrapolation_audit",
  "sabin_like_validation", "codon_frequencies", "prior_scenarios",
  "two_channel_params", "color_map", "classifier_color_map",
  "source_manifest"
)
stopifnot(
  all(expected_keys %in% names(art)),
  identical(art$schema_version, "v2.2"),
  identical(art$primary_model_name, "two_channel_core_nag"),
  identical(art$gatekeeper_tier, "primary"),
  identical(art$grouping_source, "curated:vdpv_lineage_group"),
  art$primary_model$convergence == 0L,
  setequal(
    unique(art$loco_overall$model),
    c("two_channel_core_nag", "single_channel_bg_saturating", "logistic_two_channel", "hgam_reml_two_channel")
  ),
  all(c("llr", "llr_se", "llr_core", "llr_nag", "p_balanced", "cVDPVness",
        "support_flag", "loco_llr", "loco_p_balanced",
        "core_deleterious_load_proxy") %in% names(tr)),
  all(c("All", "PV1", "PV2", "PV3") %in% art$loco_overall$scope),
  all(c("gpei_2016_2024_pv1", "gpei_2016_2024_pv2", "gpei_2016_2024_pv3") %in% art$prior_scenarios$scenario)
)

# Verify PV3 is un-inverted out-of-episode under primary model & empirical alignment shows N-Ag3a enrichment
pv3_row <- art$loco_overall |> filter(model == "two_channel_core_nag", scope == "PV3")
pv3_nag3a <- art$codon_frequencies |>
  filter(virus_type == "PV3", vp1_codon %in% c(287L, 288L, 290L))
stopifnot(
  nrow(pv3_row) == 1L,
  pv3_row$auc_episode > 0.60,
  pv3_row$cal_slope_episode > 0.50,
  nrow(pv3_nag3a) == 3L,
  all(pv3_nag3a$structural_region == "N-Ag3a"),
  all(pv3_nag3a$n_c_lin_mut >= 2L),
  all(pv3_nag3a$wfreq_diff_c_minus_i > 0.20)
)

# Canonical Sabin-parent wild strains must remain wild and marked out_of_scope_wild
wild_parents <- meta |>
  filter(accession %in% c("AY082689", "V01149", "AY082690", "AY082680", "AY082684", "V01132", "AY082685"))
stopifnot(
  nrow(wild_parents) == 7L,
  all(as.character(wild_parents$poliovirus_classification) == "wild"),
  all(wild_parents$support_flag == "out_of_scope_wild"),
  all(is.na(wild_parents$cVDPVness))
)

# nOPV-related classes are present and labeled; cVDPV-n is included in training as cVDPV
stopifnot(
  all(c("nOPV", "nOPV-L", "VDPV-n", "cVDPV-n") %in% as.character(meta$poliovirus_classification)),
  any(as.character(tr$poliovirus_classification) == "cVDPV-n"),
  all(as.character(tr$classifier_class[tr$poliovirus_classification == "cVDPV-n"]) == "cVDPV")
)

# In-frame VP1 deletions are retained and contribute to d_n_bg
stopifnot(sum(tr$indel_codons > 0L) >= 8L, all(!tr$has_frameshift))

# Prediction works cleanly on new (d_n_core, d_n_nag, d_s) inputs, obeys polarity,
# scores smoothly below the GPEI VDPV threshold, and matches exported parameter parity
probe <- tibble(
  virus_type = factor(c("PV2", "PV2", "PV2", "PV1", "PV2"), levels = c("PV1", "PV2", "PV3")),
  core_nonsynonymous_codons = c(1L, 16L, 0L, 2L, 0L),
  nag_nonsynonymous_codons = c(0L, 4L, 0L, 0L, 0L),
  bg_nonsynonymous_codons = c(1L, 20L, 0L, 2L, 0L),
  d_s = c(30, 80, 0, 85, 3),
  core_exposure = c(1.0, 1.0, 1.0, 1.0, 1.0),
  nag_exposure = c(1.0, 1.0, 1.0, 1.0, 1.0),
  bg_exposure = c(1.0, 1.0, 1.0, 1.0, 1.0)
)
pr <- predict_two_channel_nb_model(art$primary_model, probe)
pt_pred <- score_from_two_channel_params(
  art$two_channel_params,
  serotype = probe$virus_type,
  core_nonsyn = probe$core_nonsynonymous_codons,
  nag_nonsyn = probe$nag_nonsynonymous_codons,
  d_s = probe$d_s,
  core_exposure = probe$core_exposure,
  nag_exposure = probe$nag_exposure
)
stopifnot(
  pr$p_balanced[[1L]] > 0.70,   # PV2 low d_n_core/nag at d_s=30 -> cVDPV-like
  pr$p_balanced[[2L]] < 0.05,   # PV2 high d_n_core/nag at d_s=80 -> iVDPV-like
  abs(pr$p_balanced[[3L]] - 0.50) < 0.05,  # Sabin origin -> neutral
  pr$p_balanced[[4L]] > 0.90,   # Silent high-d_s PV1 circulation -> cVDPV-like
  is.finite(pr$llr[[5L]]),      # Below GPEI VDPV threshold (d_s = 3, nt_diff = 3) scores smoothly!
  max(abs(pr$llr - pt_pred$llr)) < 1e-10,
  max(abs(pr$p_balanced - pt_pred$p_balanced)) < 1e-10
)

# --- 4. Intra-VP1 intertypic capsid recombinant QC guardrail -----------------
# Confirmed S3/S2 3'-VP1 recombinants and S2/S3 penta-recombinant must be gated
# as qc_fail_vp1_capsid_recombinant (NA clock score); non-recombinant training,
# Sabin-like, Russian orphanage PV3, and Finnish chronic shedder must NOT trigger.
recomb_pos_acc <- c("AF541919", "GU380281", "FJ859183", "MG212478", "AY948201")
recomb_neg_acc <- c("MT645947", "OQ417779", "KC784373", "AF462418")
r_pos <- meta |> filter(accession %in% recomb_pos_acc)
r_neg <- meta |> filter(accession %in% recomb_neg_acc)
stopifnot(
  nrow(r_pos) == length(recomb_pos_acc),
  all(r_pos$vp1_is_intertypic_recombinant),
  all(r_pos$support_flag == "qc_fail_vp1_capsid_recombinant"),
  all(is.na(r_pos$p_balanced)),
  nrow(r_neg) == length(recomb_neg_acc),
  all(!r_neg$vp1_is_intertypic_recombinant),
  all(!is.na(r_neg$p_balanced)),
  # Zero training or Sabin-like false positives
  sum(tr$vp1_is_intertypic_recombinant, na.rm = TRUE) == 0L,
  sum(meta$vp1_is_intertypic_recombinant[as.character(meta$poliovirus_classification) == "Sabin-like"], na.rm = TRUE) == 0L
)

# --- 5. Unclassified VDPV / VDPV-n lineage classification outputs ------------
vdpv_lin_path <- file.path("analyses", "vdpv-classification", "vdpv_lineage_classifications.csv")
stopifnot(file.exists(vdpv_lin_path))
vlin <- readr::read_csv(vdpv_lin_path, show_col_types = FALSE)
canon_vlin <- vlin |> filter(!is_unresolved_anomaly)
chronic_strong_5 <- c("PV2-EST-2008-1", "PV2-SVK-2003-1", "PV3-FIN-2009-1",
                      "PV2-ISR-1998-1", "PV2-FIN-2008-1")
stopifnot(
  nrow(canon_vlin) == 213L,
  sum(vlin$is_unresolved_anomaly) == 1L,
  sum(canon_vlin$is_vp1_capsid_recombinant) == 24L,
  sum(canon_vlin$is_vp1_capsid_recombinant & canon_vlin$virus_type == "PV3") == 23L,
  all(canon_vlin$attribution_tier[canon_vlin$lineage_group_id %in% chronic_strong_5] == "Strong iVDPV-like (≥10:1)"),
  canon_vlin$median_p_balanced[canon_vlin$lineage_group_id == "PV3-EST-2002-1"] < 0.15,
  canon_vlin$median_p_balanced[canon_vlin$lineage_group_id == "PV2-PER-1983-1"] > 0.90,
  canon_vlin$median_p_balanced[canon_vlin$lineage_group_id == "PV3-RUS-2014-1"] > 0.70
)

cat("All v2.2 classifier pipeline, curated-artifact, codon-divergence, codon-frequency, recombinant-QC, VDPV-lineage, and parity tests PASSED.\n")
