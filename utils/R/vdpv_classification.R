suppressPackageStartupMessages({
  library(tidyverse)
  library(patchwork)
  library(scales)
})

# Lineage-level classification and operational QC audit for historically
# unclassified VDPV and VDPV-n detections in enterovirus-genbank-curated.
#
# Uses canonical curated `vdpv_lineage_group` assignments (Release 5.5.0+),
# collision-safe technical replicate deduplication, the sequence-level
# intra-VP1 intertypic capsid recombinant QC screen, and the promoted v2.2
# two-channel Core + N-Ag vead044 classifier.

VDPV_TIER_LEVELS <- c(
  "Strong cVDPV-like (≥10:1)",
  "Moderate cVDPV-like (2:1–10:1)",
  "Uncertain / Too early (<2:1)",
  "Moderate iVDPV-like (2:1–10:1)",
  "Strong iVDPV-like (≥10:1)",
  "Excluded: VP1 capsid recombinant (QC)",
  "Excluded: upstream unresolved anomaly"
)

.assign_vdpv_tier <- function(p_bal, is_recomb, is_unresolved = FALSE) {
  case_when(
    is_unresolved ~ "Excluded: upstream unresolved anomaly",
    is_recomb ~ "Excluded: VP1 capsid recombinant (QC)",
    is.na(p_bal) ~ "Uncertain / Too early (<2:1)",
    p_bal >= 10 / 11 ~ "Strong cVDPV-like (≥10:1)",
    p_bal >= 2 / 3 ~ "Moderate cVDPV-like (2:1–10:1)",
    p_bal <= 1 / 11 ~ "Strong iVDPV-like (≥10:1)",
    p_bal <= 1 / 3 ~ "Moderate iVDPV-like (2:1–10:1)",
    TRUE ~ "Uncertain / Too early (<2:1)"
  )
}

.infer_isolate_stream <- function(surveillance_stream, specimen_type, isolate_name, strain_name) {
  ss <- tolower(trimws(replace_na(as.character(surveillance_stream), "")))
  sp <- tolower(trimws(replace_na(as.character(specimen_type), "")))
  txt <- paste(
    replace_na(as.character(isolate_name), ""),
    replace_na(as.character(strain_name), "")
  )
  case_when(
    ss == "environmental" | sp == "environmental" ~ "Environmental / sewage",
    ss == "afp/clinical" ~ "AFP / clinical",
    ss == "healthy/community" ~ "Healthy / community",
    grepl("\\b(env|sewage|swg|wastewater|effluent)\\b|^env[0-9_-]|^swg", txt, ignore.case = TRUE) ~ "Environmental / sewage",
    grepl("\\b(afp|paralyt|case)\\b", txt, ignore.case = TRUE) ~ "AFP / clinical",
    TRUE ~ "Unspecified"
  )
}

.infer_lineage_stream <- function(iso_streams, display_label, notes) {
  known <- unique(iso_streams[iso_streams != "Unspecified"])
  if (length(known) == 1L) return(known[[1L]])
  if (length(known) > 1L) {
    if ("Environmental / sewage" %in% known && any(known != "Environmental / sewage")) {
      return("Mixed (clinical + sewage)")
    }
    return("AFP / clinical + contacts")
  }
  txt <- paste(replace_na(as.character(display_label), ""), replace_na(as.character(notes), ""))
  if (grepl("\\b(sewage|environmental|wastewater|seaport|effluent)\\b", txt, ignore.case = TRUE)) {
    return("Environmental / sewage")
  }
  if (grepl("\\b(orphanage|contact|healthy|vaccinee)\\b", txt, ignore.case = TRUE)) {
    return("Healthy / community")
  }
  if (grepl("\\b(afp|paralyt|flaccid|patient|infant)\\b", txt, ignore.case = TRUE)) {
    return("AFP / clinical")
  }
  "Unspecified"
}

read_curated_lineage_catalog <- function(project_dir = getwd(),
                                         data_dir = file.path("data", "curated")) {
  path <- file.path(project_dir, data_dir, "vdpv_lineage_groups.tsv.gz")
  if (!file.exists(path)) stop("Curated lineage catalog not found: ", path)
  readr::read_tsv(
    path,
    col_types = readr::cols(.default = readr::col_character()),
    na = character(),
    show_col_types = FALSE
  ) |>
    mutate(
      carved_record_count = suppressWarnings(as.integer(carved_record_count)),
      event_first_year = suppressWarnings(as.integer(event_first_year)),
      event_last_year = suppressWarnings(as.integer(event_last_year))
    )
}

classify_unclassified_vdpv_isolates <- function(meta_scored,
                                                primary_fit,
                                                prior_tbl = default_gpei_prior_scenarios(),
                                                project_dir = getwd(),
                                                data_dir = file.path("data", "curated")) {
  vdpv <- meta_scored |>
    filter(as.character(poliovirus_classification) %in% c("VDPV", "VDPV-n")) |>
    mutate(
      vdpv_lineage_group = trimws(replace_na(as.character(vdpv_lineage_group), "")),
      is_unresolved_anomaly = !nzchar(vdpv_lineage_group),
      lineage_group_id = if_else(is_unresolved_anomaly, paste0("UNRESOLVED::", accession), vdpv_lineage_group),
      vp1_is_intertypic_recombinant = replace_na(as.logical(vp1_is_intertypic_recombinant), FALSE)
    )

  if (nrow(vdpv) == 0L) stop("No VDPV / VDPV-n rows found in meta_scored.")

  # Apply identical collision-safe technical replicate deduplication used in training
  is_rep <- flag_curated_technical_replicates(
    vdpv,
    project_dir = project_dir,
    data_dir = data_dir
  )
  # Never drop unresolved anomaly rows via replicate logic
  is_rep[vdpv$is_unresolved_anomaly] <- FALSE

  # Compute unscreened counterfactual v2.2 clock score for transparent QC auditing
  raw_pred <- predict_two_channel_nb_model(primary_fit, vdpv)

  vdpv |>
    mutate(
      is_technical_replicate = is_rep,
      unscreened_llr_core = raw_pred$llr_core,
      unscreened_llr_nag = raw_pred$llr_nag,
      unscreened_llr = raw_pred$llr,
      unscreened_p_balanced = raw_pred$p_balanced,
      approx_age_yr = d_s / 8.0,
      stream_inferred = .infer_isolate_stream(surveillance_stream, specimen_type, isolate_name, strain_name),
      attribution_tier = factor(
        .assign_vdpv_tier(p_balanced, vp1_is_intertypic_recombinant, is_unresolved_anomaly),
        levels = VDPV_TIER_LEVELS
      )
    )
}

summarize_unclassified_vdpv_lineages <- function(iso_tbl, lineage_catalog) {
  # Order isolates chronologically (earliest collection_sort_date, then lowest d_s, then accession)
  ordered_all <- iso_tbl |>
    arrange(lineage_group_id, is_technical_replicate, collection_sort_date, d_s, accession)

  active <- ordered_all |> filter(!is_technical_replicate)

  # Raw counts per lineage (before technical replicate dedup)
  raw_counts <- ordered_all |>
    group_by(lineage_group_id) |>
    summarise(
      n_isolates_raw = n(),
      n_tech_reps_removed = sum(is_technical_replicate),
      .groups = "drop"
    )

  lin_summary <- active |>
    group_by(lineage_group_id) |>
    summarise(
      virus_type = as.character(dplyr::first(virus_type)),
      poliovirus_classification = paste(sort(unique(as.character(poliovirus_classification))), collapse = "/"),
      is_unresolved_anomaly = any(is_unresolved_anomaly),
      n_isolates_active = n(),
      is_vp1_capsid_recombinant = any(vp1_is_intertypic_recombinant),
      n_recomb_isolates = sum(vp1_is_intertypic_recombinant),
      recomb_partner = dplyr::first(na.omit(vp1_recomb_partner)),
      recomb_msa_start_codon = if (any(vp1_is_intertypic_recombinant)) min(vp1_recomb_msa_start_codon[vp1_is_intertypic_recombinant], na.rm = TRUE) else NA_integer_,
      recomb_msa_end_codon = if (any(vp1_is_intertypic_recombinant)) max(vp1_recomb_msa_end_codon[vp1_is_intertypic_recombinant], na.rm = TRUE) else NA_integer_,
      recomb_nt_gain_max = max(vp1_recomb_nt_gain, na.rm = TRUE),
      recomb_residual_nt_med = if (any(vp1_is_intertypic_recombinant)) median(vp1_recomb_residual_nt[vp1_is_intertypic_recombinant], na.rm = TRUE) else NA_real_,
      countries_obs = paste(sort(unique(country[nzchar(country)])), collapse = "; "),
      first_year_obs = if (all(is.na(collection_year_num))) NA_integer_ else as.integer(min(collection_year_num, na.rm = TRUE)),
      last_year_obs = if (all(is.na(collection_year_num))) NA_integer_ else as.integer(max(collection_year_num, na.rm = TRUE)),
      iso_streams = list(stream_inferred),
      # Evolutionary coordinates (active isolates)
      d_s_min = min(d_s, na.rm = TRUE),
      d_s_median = median(d_s, na.rm = TRUE),
      d_s_max = max(d_s, na.rm = TRUE),
      approx_age_yr_median = median(d_s, na.rm = TRUE) / 8.0,
      d_n_gk_median = median(d_n_gk, na.rm = TRUE),
      d_n_core_median = median(d_n_core, na.rm = TRUE),
      d_n_nag_median = median(d_n_nag, na.rm = TRUE),
      # Earliest, Median, and Latest scores (active isolates; NA for QC-excluded / unresolved)
      earliest_accession = dplyr::first(accession),
      earliest_d_s = dplyr::first(d_s),
      earliest_p_balanced = dplyr::first(p_balanced),
      latest_accession = dplyr::last(accession),
      latest_d_s = dplyr::last(d_s),
      latest_p_balanced = dplyr::last(p_balanced),
      median_llr_core = if (all(is.na(llr_core))) NA_real_ else median(llr_core, na.rm = TRUE),
      median_llr_nag = if (all(is.na(llr_nag))) NA_real_ else median(llr_nag, na.rm = TRUE),
      median_llr = if (all(is.na(llr))) NA_real_ else median(llr, na.rm = TRUE),
      median_llr_lo = if (all(is.na(llr_lo))) NA_real_ else median(llr_lo, na.rm = TRUE),
      median_llr_hi = if (all(is.na(llr_hi))) NA_real_ else median(llr_hi, na.rm = TRUE),
      median_p_balanced = if (all(is.na(p_balanced))) NA_real_ else median(p_balanced, na.rm = TRUE),
      median_p_lo = if (all(is.na(p_lo))) NA_real_ else median(p_lo, na.rm = TRUE),
      median_p_hi = if (all(is.na(p_hi))) NA_real_ else median(p_hi, na.rm = TRUE),
      median_p_posterior_gpei_2016_2024 = if (all(is.na(p_posterior_gpei_2016_2024))) NA_real_ else median(p_posterior_gpei_2016_2024, na.rm = TRUE),
      median_core_deleterious_load_proxy = if (all(is.na(core_deleterious_load_proxy))) NA_real_ else median(core_deleterious_load_proxy, na.rm = TRUE),
      # Counterfactual unscreened score (for QC recombinant impact table)
      unscreened_median_p_balanced = median(unscreened_p_balanced, na.rm = TRUE),
      unscreened_median_llr = median(unscreened_llr, na.rm = TRUE),
      support_flags = paste(sort(unique(support_flag)), collapse = "; "),
      .groups = "drop"
    ) |>
    left_join(raw_counts, by = "lineage_group_id") |>
    left_join(
      lineage_catalog |>
        select(
          lineage_group_id, display_label, event_type, primary_country,
          countries_spanned, event_first_year, event_last_year,
          key_evidence_references, notes
        ),
      by = "lineage_group_id"
    ) |>
    mutate(
      surveillance_stream = pmap_chr(list(iso_streams, display_label, notes), .infer_lineage_stream),
      primary_country = if_else(!is.na(primary_country) & nzchar(primary_country), primary_country, countries_obs),
      display_label = case_when(
        !is.na(display_label) & nzchar(display_label) ~ display_label,
        is_unresolved_anomaly ~ paste0("Unresolved upstream anomaly (", earliest_accession, ")"),
        TRUE ~ lineage_group_id
      ),
      recomb_summary = if_else(
        is_vp1_capsid_recombinant,
        sprintf("%s/%s c%d–%d (+%d nt; resid %.0f nt)",
                virus_type, recomb_partner, recomb_msa_start_codon, recomb_msa_end_codon,
                recomb_nt_gain_max, recomb_residual_nt_med),
        ""
      ),
      attribution_tier = factor(
        .assign_vdpv_tier(median_p_balanced, is_vp1_capsid_recombinant, is_unresolved_anomaly),
        levels = VDPV_TIER_LEVELS
      ),
      earliest_tier = factor(
        .assign_vdpv_tier(earliest_p_balanced, is_vp1_capsid_recombinant, is_unresolved_anomaly),
        levels = VDPV_TIER_LEVELS
      ),
      is_clear_call = attribution_tier %in% c(
        "Strong cVDPV-like (≥10:1)", "Moderate cVDPV-like (2:1–10:1)",
        "Moderate iVDPV-like (2:1–10:1)", "Strong iVDPV-like (≥10:1)"
      ),
      virus_type = factor(virus_type, levels = c("PV1", "PV2", "PV3"))
    ) |>
    select(-iso_streams) |>
    arrange(is_unresolved_anomaly, is_vp1_capsid_recombinant, virus_type, desc(median_p_balanced), desc(d_s_median))

  lin_summary
}

# The attribution tiers summarize point estimates, independently of isolate support.
lineage_evidence_note <- function(scored) {
  directional <- scored |> filter(is_clear_call)
  spans_half <- with(directional, median_p_lo <= 0.5 & median_p_hi >= 0.5)
  sprintf(paste(
    "Of %d scored lineages, %d reached 2:1 in either direction on the median balanced score.",
    "Tiers summarize point estimates and do not apply the isolate support rule in Table 2 of the paper.",
    "For %d of those %d lineages, the median lower and upper endpoints of the isolate 95%% intervals span 50%%.",
    "These endpoints do not form a lineage confidence interval."
  ), nrow(scored), nrow(directional), sum(spans_half), nrow(directional))
}

plot_vdpv_lineage_classification <- function(lineage_tbl, primary_fit, out_path) {
  SYN_PER_YEAR <- 8.0
  vt_labels <- c(PV1 = "Type 1 (PV1)", PV2 = "Type 2 (PV2)", PV3 = "Type 3 (PV3)")

  canon <- lineage_tbl |> filter(!is_unresolved_anomaly)
  n_canon <- nrow(canon)
  n_recomb <- sum(canon$is_vp1_capsid_recombinant)
  n_scored <- sum(!canon$is_vp1_capsid_recombinant)

  tier_cols <- c(
    "Strong cVDPV-like (≥10:1)"             = "#AD1457",
    "Moderate cVDPV-like (2:1–10:1)"        = "#EC407A",
    "Uncertain / Too early (<2:1)"          = "#CFD8DC",
    "Moderate iVDPV-like (2:1–10:1)"        = "#4FC3F7",
    "Strong iVDPV-like (≥10:1)"             = "#01579B",
    "Excluded: VP1 capsid recombinant (QC)" = "#8D6E63"
  )

  # Panel A: Lineage evidence by serotype
  bar_df <- canon |>
    mutate(
      vt_lbl = factor(vt_labels[as.character(virus_type)], levels = rev(vt_labels)),
      tier_chr = factor(as.character(attribution_tier), levels = rev(names(tier_cols)))
    ) |>
    count(vt_lbl, tier_chr, name = "n_lin") |>
    group_by(vt_lbl) |>
    mutate(pct = 100 * n_lin / sum(n_lin), tot = sum(n_lin)) |>
    ungroup()

  bar_notes <- canon |>
    mutate(vt_lbl = factor(vt_labels[as.character(virus_type)], levels = rev(vt_labels))) |>
    group_by(vt_lbl) |>
    summarise(
      tot = n(),
      n_c = sum(attribution_tier %in% c("Strong cVDPV-like (≥10:1)", "Moderate cVDPV-like (2:1–10:1)")),
      n_i = sum(attribution_tier %in% c("Strong iVDPV-like (≥10:1)", "Moderate iVDPV-like (2:1–10:1)")),
      n_u = sum(attribution_tier == "Uncertain / Too early (<2:1)"),
      n_r = sum(attribution_tier == "Excluded: VP1 capsid recombinant (QC)"),
      lbl = sprintf("%d total   •   %d cVDPV-like   •   %d uncertain   •   %d iVDPV-like%s",
                    tot, n_c, n_u, n_i,
                    if_else(n_r > 0L, sprintf("   •   %d QC", n_r), "")),
      .groups = "drop"
    )

  theme_v <- theme_bw(base_size = 10.5) +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(color = "#ECEFF1", linewidth = 0.4),
      strip.background = element_rect(fill = "#F5F7FA", color = "#CFD8DC"),
      strip.text = element_text(face = "bold", color = "#1F2933", size = 10.5),
      plot.title = element_text(face = "bold", color = "#111827", size = 12, margin = margin(b = 3)),
      plot.subtitle = element_text(color = "#4B5563", size = 9.8, margin = margin(b = 8)),
      axis.title = element_text(face = "bold", color = "#1F2933", size = 10.2),
      legend.title = element_text(face = "bold", size = 9.5),
      legend.background = element_blank()
    )

  p_a <- ggplot(bar_df, aes(x = pct, y = vt_lbl, fill = tier_chr)) +
    geom_col(width = 0.60, color = "#FFFFFF", linewidth = 0.45) +
    geom_text(
      data = bar_notes,
      aes(x = 102, y = vt_lbl, label = lbl),
      inherit.aes = FALSE, hjust = 0, size = 2.95, color = "#1F2933", fontface = "bold"
    ) +
    scale_fill_manual(
      values = tier_cols,
      breaks = names(tier_cols),
      name = NULL
    ) +
    scale_x_continuous(
      breaks = seq(0, 100, by = 25),
      labels = function(x) paste0(x, "%"),
      limits = c(0, 182),
      expand = c(0.01, 0)
    ) +
    labs(
      x = "Share of canonical unclassified VDPV / VDPV-n lineages",
      y = NULL,
      title = sprintf("A. Sequence evidence in %d historically unclassified VDPV lineages", n_canon),
      subtitle = sprintf("QC excluded %d capsid recombinant lineages. The other %d are grouped by median balanced score, regardless of isolate support flags.", n_recomb, n_scored)
    ) +
    theme_v +
    theme(
      legend.position = "bottom",
      panel.grid.major.y = element_blank()
    ) +
    guides(fill = guide_legend(nrow = 2, byrow = TRUE))

  # Panel B: Core-only background with two-channel scores for the observed lineages
  p <- primary_fit$params
  grid_t <- expand_grid(
    virus_type = factor(c("PV1", "PV2", "PV3"), levels = c("PV1", "PV2", "PV3")),
    d_s = seq(0, 114, by = 0.5),
    d_n_core = seq(0, 19, by = 0.25)
  )
  res_t <- compute_two_channel_nb_llr(
    p, grid_t$d_n_core, rep(0, nrow(grid_t)), grid_t$d_s, grid_t$virus_type,
    rep(1, nrow(grid_t)), rep(1, nrow(grid_t)), primary_fit$ds_buffer, score_channels = "core_only"
  )
  grid_t <- grid_t |>
    mutate(
      vt_lbl = factor(vt_labels[as.character(virus_type)], levels = vt_labels),
      p_core = plogis(pmin(pmax(res_t$llr_core, -25), 25)),
      zone = factor(case_when(
        p_core >= 2 / 3 ~ "cVDPV-favored (≥2:1)",
        p_core <= 1 / 3 ~ "iVDPV-favored (≥2:1)",
        TRUE ~ "Uncertain (<2:1)"
      ), levels = c("cVDPV-favored (≥2:1)", "Uncertain (<2:1)", "iVDPV-favored (≥2:1)"))
    )

  pts <- canon |>
    filter(!is_vp1_capsid_recombinant) |>
    mutate(
      vt_lbl = factor(vt_labels[as.character(virus_type)], levels = vt_labels),
      stream_grp = case_when(
        grepl("Environmental|Mixed", surveillance_stream) ~ "Environmental / sewage",
        grepl("AFP|clinical", surveillance_stream) ~ "AFP / clinical",
        TRUE ~ "Healthy / unspecified"
      ),
      stream_grp = factor(stream_grp, levels = c("Environmental / sewage", "AFP / clinical", "Healthy / unspecified")),
      tier_pt = factor(as.character(attribution_tier), levels = names(tier_cols)[1:5])
    )

  # Landmark callouts across serotypes (non-overlapping curated coordinates; dynamic scores)
  lm_specs <- tribble(
    ~lineage_group_id, ~place,           ~x_lbl, ~y_lbl,
    "PV1-GRC-1997-1",  "Greece 1997",        48,    1.9,
    "PV2-PER-1983-1",  "Peru 1983",          48,    1.2,
    "PV2-ISR-2006-1",  "Israel Group 2",     80,    2.0,
    "PV2-BRA-2014-1",  "Brazil 2014",        86,    5.1,
    "PV2-SVK-2003-1",  "Slovakia 2003",      56,   11.6,
    "PV2-ISR-1998-1",  "Israel 1998",        55,   15.0,
    "PV2-EST-2008-1",  "Estonia 2008",       64,   17.8,
    "PV3-RUS-2014-1",  "Russia 2014",        64,    1.9,
    "PV3-FIN-2009-1",  "Finland 2009",       58,   14.2,
    "PV3-EST-2002-1",  "Estonia 2002",       62,    9.2
  )

  lm_df <- pts |>
    inner_join(lm_specs, by = "lineage_group_id") |>
    mutate(lbl = sprintf("%s\n%s  (n = %d)", place,
                         if_else(median_p_balanced < 0.005, "<1%", sprintf("%.0f%%", 100 * median_p_balanced)),
                         n_isolates_active))

  # Also show QC-excluded recombinants as brown X marks + clean PV3 callout
  rec_pts <- canon |>
    filter(is_vp1_capsid_recombinant) |>
    mutate(vt_lbl = factor(vt_labels[as.character(virus_type)], levels = vt_labels))

  recomb_callout <- tibble(
    vt_lbl = factor("Type 3 (PV3)", levels = vt_labels),
    x = 30, y = 6.9,
    lbl = sprintf("%d capsid\nrecombinants (QC)", sum(rec_pts$virus_type == "PV3"))
  )

  p_b <- ggplot() +
    geom_raster(data = grid_t, aes(x = d_s, y = d_n_core, fill = zone), alpha = 0.72) +
    geom_contour(data = grid_t, aes(x = d_s, y = d_n_core, z = p_core),
                 breaks = 0.50, color = "#475569", linewidth = 0.5, linetype = "dashed") +
    geom_point(
      data = rec_pts,
      aes(x = d_s_median, y = d_n_core_median),
      shape = 4, color = "#6D4C41", size = 2.0, stroke = 0.85, alpha = 0.85
    ) +
    geom_point(
      data = pts,
      aes(x = d_s_median, y = d_n_core_median, color = tier_pt, shape = stream_grp,
          size = pmin(n_isolates_active, 20)),
      stroke = 0.85, alpha = 0.90
    ) +
    geom_text(
      data = recomb_callout,
      aes(x = x, y = y, label = lbl),
      size = 2.45, fontface = "bold", color = "#6D4C41", lineheight = 0.92
    ) +
    geom_segment(
      data = lm_df,
      aes(x = d_s_median, y = d_n_core_median, xend = x_lbl, yend = y_lbl),
      color = "#374151", linewidth = 0.4
    ) +
    geom_label(
      data = lm_df,
      aes(x = x_lbl, y = y_lbl, label = lbl),
      size = 2.45, fontface = "bold", color = "#111827", fill = alpha("#FFFFFF", 0.88),
      linewidth = 0.2, label.padding = unit(0.14, "lines"), lineheight = 0.90
    ) +
    facet_grid(. ~ vt_lbl) +
    scale_fill_manual(
      values = c(
        "cVDPV-favored (≥2:1)" = "#FCE4EC",
        "Uncertain (<2:1)"     = "#F8FAFC",
        "iVDPV-favored (≥2:1)" = "#E1F5FE"
      ),
      name = "Core map zone"
    ) +
    scale_color_manual(values = tier_cols[1:5], name = "Median score tier") +
    scale_shape_manual(
      values = c("Environmental / sewage" = 15, "AFP / clinical" = 16, "Healthy / unspecified" = 17),
      name = "Surveillance stream"
    ) +
    scale_size_continuous(range = c(1.9, 4.6), guide = "none") +
    scale_x_continuous(
      breaks = seq(0, 100, by = 25),
      sec.axis = sec_axis(~ . / SYN_PER_YEAR, name = "Approximate time since OPV (years)", breaks = c(0, 3, 6, 9, 12))
    ) +
    coord_cartesian(xlim = c(0, 114), ylim = c(0, 19)) +
    labs(
      x = "Lineage median synonymous VP1 codon changes",
      y = "Lineage median Core AA changes",
      title = "B. Lineage medians on the Core map",
      subtitle = "Background shading uses the Core alone. Point colors and percentages show the two-channel balanced cVDPV score (50% = even odds).\nEach point represents one lineage. Size increases with isolate count up to 20. Brown crosses mark QC exclusions. Type 3 has limited reference data."
    ) +
    theme_v +
    theme(
      legend.position = "bottom",
      legend.box = "vertical",
      legend.spacing.y = unit(0.15, "cm"),
      legend.text = element_text(size = 8.8)
    ) +
    guides(
      fill = guide_legend(order = 1, nrow = 1),
      shape = guide_legend(order = 2, nrow = 1),
      color = guide_legend(order = 3, nrow = 1)
    )

  fig <- p_a / p_b + plot_layout(heights = c(0.85, 1.55))
  ggsave(out_path, fig, width = 13.0, height = 9.4, dpi = 300)
  invisible(fig)
}

lineage_tier_counts <- function(canon) {
  canon |>
    count(virus_type, attribution_tier, name = "n_lin") |>
    pivot_wider(names_from = virus_type, values_from = n_lin, values_fill = 0L) |>
    arrange(match(as.character(attribution_tier), VDPV_TIER_LEVELS)) |>
    mutate(Total = PV1 + PV2 + PV3, Share = sprintf("%.1f%%", 100 * Total / sum(Total))) |>
    dplyr::rename(`Median score tier or QC exclusion` = attribution_tier)
}

write_vdpv_classification_report <- function(iso_tbl, lineage_tbl, out_md_path, source_manifest = list()) {
  df_to_md <- function(df) {
    if (nrow(df) == 0L) return("*None.*")
    hdr <- paste0("| ", paste(names(df), collapse = " | "), " |")
    sep <- paste0("| ", paste(rep("---", ncol(df)), collapse = " | "), " |")
    rows <- apply(df, 1L, function(r) paste0("| ", paste(as.character(r), collapse = " | "), " |"))
    c(hdr, sep, rows)
  }

  canon <- lineage_tbl |> filter(!is_unresolved_anomaly)
  scored <- canon |> filter(!is_vp1_capsid_recombinant)
  recomb <- canon |> filter(is_vp1_capsid_recombinant)
  unres <- lineage_tbl |> filter(is_unresolved_anomaly)

  t_tier <- lineage_tier_counts(canon)

  # Table 2: Non-recombinant lineages by Surveillance Stream x Attribution Tier
  t_stream <- scored |>
    mutate(
      stream_grp = case_when(
        grepl("Environmental|Mixed", surveillance_stream) ~ "Environmental / sewage",
        grepl("AFP|clinical", surveillance_stream) ~ "AFP / clinical",
        grepl("Healthy", surveillance_stream) ~ "Healthy / community",
        TRUE ~ "Unspecified"
      ),
      call_grp = case_when(
        attribution_tier %in% c("Strong cVDPV-like (≥10:1)", "Moderate cVDPV-like (2:1–10:1)") ~ "cVDPV-like (≥2:1)",
        attribution_tier %in% c("Strong iVDPV-like (≥10:1)", "Moderate iVDPV-like (2:1–10:1)") ~ "iVDPV-like (≥2:1)",
        TRUE ~ "Uncertain (<2:1)"
      )
    ) |>
    count(stream_grp, call_grp, name = "n") |>
    pivot_wider(names_from = call_grp, values_from = n, values_fill = 0L) |>
    mutate(Total = rowSums(across(-stream_grp))) |>
    arrange(desc(Total)) |>
    dplyr::rename(`Surveillance Stream` = stream_grp)

  pct <- function(p) {
    case_when(p < 0.001 ~ "<0.1%", p > 0.999 ~ ">99.9%", TRUE ~ sprintf("%.1f%%", 100 * p))
  }

  # Both directions use the same descriptive summaries.
  directional <- scored |>
    filter(is_clear_call) |>
    arrange(median_p_balanced) |>
    transmute(
      balanced = median_p_balanced,
      Lineage = lineage_group_id,
      Type = as.character(virus_type),
      Country = primary_country,
      Years = if_else(is.na(first_year_obs), "—",
                      if_else(first_year_obs == last_year_obs, as.character(first_year_obs),
                              paste0(first_year_obs, "–", last_year_obs))),
      Stream = surveillance_stream,
      `n (active)` = n_isolates_active,
      `d_s (approx yr)` = sprintf("%.1f (~%.1f yr)", d_s_median, approx_age_yr_median),
      `Core / N-Ag AA` = sprintf("%.1f / %.1f", d_n_core_median, d_n_nag_median),
      `Median LLR (Core / N-Ag)` = sprintf("%+.2f (%+.2f / %+.2f)", median_llr, median_llr_core, median_llr_nag),
      `Balanced score (median endpoints)` = sprintf("%s (%s to %s)", pct(median_p_balanced), pct(median_p_lo), pct(median_p_hi)),
      `GPEI scenario` = pct(median_p_posterior_gpei_2016_2024),
      Tier = as.character(attribution_tier),
      Label = display_label
    )
  t_ivdpv <- directional |> filter(balanced <= 1/3) |> select(-balanced)
  t_cvdpv <- directional |> filter(balanced >= 2/3) |> arrange(desc(balanced)) |> select(-balanced)

  # Table 5: All QC-excluded intra-VP1 intertypic capsid recombinants
  t_recomb <- recomb |>
    arrange(virus_type, desc(recomb_nt_gain_max)) |>
    transmute(
      Lineage = lineage_group_id,
      Type = as.character(virus_type),
      Country = primary_country,
      `n (active)` = n_isolates_active,
      `Recombination Tract` = recomb_summary,
      `Apparent d_s / Core / N-Ag` = sprintf("%.0f / %.0f / %.0f", d_s_median, d_n_core_median, d_n_nag_median),
      `Unscreened balanced score` = pct(unscreened_median_p_balanced),
      Label = display_label
    )

  # Table 6: Multi-isolate longitudinal consistency (non-recombinant lineages with n_isolates_active >= 2)
  t_long <- scored |>
    filter(n_isolates_active >= 2L) |>
    arrange(desc(n_isolates_active), desc(d_s_max - d_s_min)) |>
    transmute(
      Lineage = lineage_group_id,
      Type = as.character(virus_type),
      Country = primary_country,
      `n (active)` = n_isolates_active,
      `d_s range` = sprintf("%.1f–%.1f", d_s_min, d_s_max),
      `First score` = pct(earliest_p_balanced),
      `Median score` = pct(median_p_balanced),
      `Last score` = pct(latest_p_balanced),
      `Median tier` = as.character(attribution_tier)
    )

  lines <- c(
    "# Sequence evidence in historically unclassified VDPV and VDPV-n lineages",
    "",
    sprintf("The v2.2 two-channel model summarizes `enterovirus-genbank-curated` Release %s. The balanced score gives cVDPV and iVDPV equal prior weight. Higher scores favor cVDPV and 50%% indicates even odds. All attributions remain provisional.", source_manifest$release_version %||% "5.5.0"),
    "",
    "## 1. Records and exclusions",
    "",
    sprintf("Of %d complete-VP1 records (%d VDPV and %d VDPV-n), %d were technical duplicates and %d remained unresolved upstream (%s). This leaves %d active isolates in %d curated lineages.",
            nrow(iso_tbl), sum(iso_tbl$poliovirus_classification == "VDPV"),
            sum(iso_tbl$poliovirus_classification == "VDPV-n"), sum(iso_tbl$is_technical_replicate),
            nrow(unres), paste(unres$earliest_accession, collapse = ", "),
            sum(canon$n_isolates_active), nrow(canon)),
    "",
    sprintf("The VP1 recombinant screen excluded %d lineages (%d isolates), including %d of %d PV3 lineages and %d PV2 lineage. The remaining %d lineages (%d isolates) received scores.",
            nrow(recomb), sum(recomb$n_isolates_active),
            sum(recomb$virus_type == "PV3"), sum(canon$virus_type == "PV3"),
            sum(recomb$virus_type == "PV2"), nrow(scored), sum(scored$n_isolates_active)),
    "",
    "## 2. Median score by serotype and surveillance stream",
    "",
    df_to_md(t_tier),
    "",
    lineage_evidence_note(scored),
    "",
    sprintf("The %d lineages below 2:1 had a median of %.1f synonymous changes. A score near even odds can also occur at greater divergence.",
            sum(!scored$is_clear_call), median(scored$d_s_median[!scored$is_clear_call])),
    "",
    "### Scored lineages by inferred surveillance stream",
    "",
    df_to_md(t_stream),
    "",
    "## 3. QC exclusions",
    "",
    sprintf("With screening disabled, %d of %d excluded lineages would have reached 2:1 in the cVDPV direction. The scores below describe that counterfactual. The true classes are unknown, so this comparison cannot estimate a false-positive rate.",
            sum(recomb$unscreened_median_p_balanced >= 2/3), nrow(recomb)),
    "",
    df_to_md(t_recomb),
    "",
    "## 4. Lineages with iVDPV-like median scores",
    "",
    "Sections 4 and 5 report median scores, log likelihood ratios (LLRs) and divergence counts over active isolates. Years come from available collection dates and may differ from historical labels. Core and N-Ag medians need not sum to the median total LLR. The GPEI scenario applies 2016–2024 serotype priors to each isolate before taking the median. Age estimates assume eight synonymous changes per year.",
    "",
    df_to_md(t_ivdpv),
    "",
    "## 5. Lineages with cVDPV-like median scores",
    "",
    "The Russian orphanage cluster (`PV3-RUS-2014-1`) has independent epidemiological context (Korotkova et al. 2020). Agreement in that case cannot establish a mechanism or validate performance across PV3. For Peru 1983 (`PV2-PER-1983-1`), a high score alone cannot establish sustained transmission.",
    "",
    df_to_md(t_cvdpv),
    "",
    "## 6. Scored lineages with multiple active isolates",
    "",
    "First and last follow collection date, with missing dates sorted last. Ties use synonymous divergence and then accession. For undated groups such as Slovakia, this order has no chronological interpretation. The divergence range reports the minimum and maximum, irrespective of date. Differences among isolates do not resolve the source of a lineage.",
    "",
    df_to_md(t_long),
    ""
  )

  writeLines(lines, out_md_path)
  invisible(lines)
}
