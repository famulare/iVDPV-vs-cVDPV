# Verification suite for the curated v2 iVDPV-vs-cVDPV classifier and utilities.
# Run from the repository root: Rscript tests/test_classifier.R
suppressPackageStartupMessages({
  library(tidyverse)
  library(mgcv)
})

source(file.path("utils", "R", "common.R"))
source(file.path("utils", "R", "validation.R"))
source(file.path("utils", "R", "generative_models.R"))
source(file.path("utils", "R", "scoring_export.R"))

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
stopifnot(identical(read_sabin1_vp1(), read_sabin_vp1("PV1")))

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
art <- readRDS(file.path("analyses", "genbank-classifier", "classifier_artifacts.rds"))
meta <- readRDS(file.path("analyses", "genbank-classifier", "processed_reference_meta.rds"))
tr <- art$training_scores

expected_keys <- c(
  "schema_version", "primary_model_name", "primary_model", "gatekeeper_tier",
  "gatekeeper_catalog", "grouping_source", "cluster_summary", "training_scores",
  "loco_overall", "loco_ds_binned", "loco_per_episode", "loco_cvdpv_n",
  "loco_amish_spillover", "chronological_holdout", "ood_env_vdpv",
  "extrapolation_audit", "prior_scenarios", "excel_export",
  "color_map", "classifier_color_map", "source_manifest"
)
stopifnot(
  all(expected_keys %in% names(art)),
  identical(art$schema_version, "v2.0"),
  identical(art$primary_model_name, "gen_vead044_nb_unified"),
  identical(art$gatekeeper_tier, "primary"),
  identical(art$grouping_source, "curated:vdpv_lineage_group"),
  art$primary_model$convergence == 0L,
  all(c("llr", "llr_se", "p_balanced", "cVDPVness", "support_flag",
        "loco_llr", "loco_p_balanced", "relative_fitness_proxy_vead044") %in% names(tr)),
  all(c("All", "PV1", "PV2", "PV3") %in% art$loco_overall$scope),
  all(c("gpei_2016_2024_pv1", "gpei_2016_2024_pv2", "gpei_2016_2024_pv3") %in% art$prior_scenarios$scenario)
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

# Prediction works cleanly on new (d_n_bg, d_s) inputs, obeys polarity, and matches Excel export bit-exactly
probe <- tibble(
  virus_type = factor(c("PV2", "PV2", "PV2", "PV1"), levels = c("PV1", "PV2", "PV3")),
  bg_nonsynonymous_codons = c(1L, 20L, 0L, 2L),
  d_s = c(30, 80, 0, 85),
  bg_exposure = c(1.0, 1.0, 1.0, 1.0),
  gk_assessable_codons = c(1L, 1L, 1L, 4L),
  gk_nonsynonymous_codons = c(1L, 1L, 0L, 4L)
)
pr <- predict_vead044_nb(art$primary_model, probe)
xl <- score_from_exported_params(
  art$excel_export$parameter_table,
  serotype = probe$virus_type,
  bg_nonsyn = probe$bg_nonsynonymous_codons,
  d_s = probe$d_s,
  bg_exposure = probe$bg_exposure
)
stopifnot(
  pr$p_balanced[[1L]] > 0.70,   # PV2 low d_n_bg at d_s=30 -> cVDPV-like
  pr$p_balanced[[2L]] < 0.05,   # PV2 high d_n_bg at d_s=80 -> iVDPV-like
  abs(pr$p_balanced[[3L]] - 0.50) < 0.05,  # Sabin origin -> neutral
  pr$p_balanced[[4L]] > 0.90,   # Silent high-d_s PV1 circulation -> cVDPV-like (no d_s=85 bend-back!)
  max(abs(pr$llr - xl$llr)) < 1e-10,
  max(abs(pr$p_balanced - xl$p_balanced)) < 1e-10
)

cat("All v2 classifier, curated-artifact, codon-divergence, and Excel-parity tests PASSED.\n")
