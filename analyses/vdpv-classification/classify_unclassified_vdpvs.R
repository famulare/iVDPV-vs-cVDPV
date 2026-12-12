#!/usr/bin/env Rscript
# Standalone runner: Lineage-level classification & QC audit of historically
# unclassified VDPV and VDPV-n detections in enterovirus-genbank-curated.
#
# Reads locked v2.1 production artifacts from analyses/genbank-classifier/ and
# canonical curated lineage metadata from data/curated/vdpv_lineage_groups.tsv.gz.

suppressPackageStartupMessages({
  library(tidyverse)
  library(patchwork)
  library(scales)
})

source(file.path("utils", "R", "common.R"))
source(file.path("utils", "R", "validation.R"))
source(file.path("utils", "R", "generative_models.R"))
source(file.path("utils", "R", "scoring_export.R"))
source(file.path("utils", "R", "vdpv_classification.R"))

if (!interactive()) {
  grDevices::pdf(NULL)
  on.exit({
    while (grDevices::dev.cur() > 1L) grDevices::dev.off()
  }, add = TRUE)
}

out_dir <- file.path("analyses", "vdpv-classification")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

art <- readRDS(file.path("analyses", "genbank-classifier", "classifier_artifacts.rds"))
meta <- readRDS(file.path("analyses", "genbank-classifier", "processed_reference_meta.rds"))
lin_cat <- read_curated_lineage_catalog()

iso_tbl <- classify_unclassified_vdpv_isolates(
  meta_scored = meta,
  primary_fit = art$primary_model,
  prior_tbl = art$prior_scenarios
)

lineage_tbl <- summarize_unclassified_vdpv_lineages(
  iso_tbl = iso_tbl,
  lineage_catalog = lin_cat
)

# Export clean isolate-level and lineage-level CSVs
iso_out <- iso_tbl |>
  select(
    accession, virus_type, poliovirus_classification,
    lineage_group_id, is_unresolved_anomaly, is_technical_replicate,
    specimen_replicate_group, country, collection_date, collection_year_num,
    surveillance_stream, specimen_type, stream_inferred, isolate_name,
    d_s, approx_age_yr, d_n, d_n_gk, d_n_core, d_n_nag, nt_diff,
    vp1_is_intertypic_recombinant, vp1_recomb_partner,
    vp1_recomb_msa_start_codon, vp1_recomb_msa_end_codon,
    vp1_recomb_nt_gain, vp1_recomb_residual_nt,
    llr_core, llr_nag, llr, llr_se, llr_lo, llr_hi,
    p_balanced, p_lo, p_hi, p_posterior_gpei_2016_2024,
    relative_fitness_proxy_vead044, support_flag,
    unscreened_llr, unscreened_p_balanced,
    attribution_tier
  )

write.csv(iso_out, file.path(out_dir, "vdpv_isolate_classifications.csv"), row.names = FALSE)
write.csv(lineage_tbl, file.path(out_dir, "vdpv_lineage_classifications.csv"), row.names = FALSE)

# Generate plain-language summary figure & Markdown report
plot_vdpv_lineage_classification(
  lineage_tbl = lineage_tbl,
  primary_fit = art$primary_model,
  out_path = file.path(out_dir, "vdpv_lineage_classification.png")
)

write_vdpv_classification_report(
  iso_tbl = iso_tbl,
  lineage_tbl = lineage_tbl,
  out_md_path = file.path(out_dir, "vdpv_classification_summary.md"),
  source_manifest = art$source_manifest
)

cat("=== Unclassified VDPV / VDPV-n Lineage Classification Complete ===\n")
cat(sprintf(
  "Isolates: %d total (%d active grouped, %d technical reps dedup, %d unresolved anomaly)\n",
  nrow(iso_tbl),
  sum(!iso_tbl$is_technical_replicate & !iso_tbl$is_unresolved_anomaly),
  sum(iso_tbl$is_technical_replicate),
  sum(iso_tbl$is_unresolved_anomaly)
))
print(lineage_tbl |> filter(!is_unresolved_anomaly) |> count(virus_type, attribution_tier), n = 30)
cat("Outputs written to:", out_dir, "\n")
