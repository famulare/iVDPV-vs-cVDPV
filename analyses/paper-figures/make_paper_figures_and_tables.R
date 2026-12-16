#!/usr/bin/env Rscript
# Main manuscript figures (1–5) and tables (1–4) for polio epidemiologists,
# surveillance officers and virologists.
# Reads strictly from promoted v2.1 artifacts in analyses/genbank-classifier/.

suppressPackageStartupMessages({
  library(tidyverse)
  library(patchwork)
  library(scales)
})

source(file.path("utils", "R", "classifier_workflow.R"))
source(file.path("utils", "R", "vdpv_classification.R"))

if (!interactive()) {
  grDevices::pdf(NULL)
  on.exit({
    while (grDevices::dev.cur() > 1L) grDevices::dev.off()
  }, add = TRUE)
}

out_dir <- file.path("analyses", "paper-figures")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

cache <- load_or_build_classifier_cache()
art <- cache$artifacts
meta <- cache$meta
tr <- art$training_scores |> filter(!is_technical_replicate)
n_tr_iso <- nrow(tr)
n_tr_dedup <- sum(art$training_scores$is_technical_replicate, na.rm = TRUE)
n_tr_lin <- n_distinct(tr$lineage_group_id)
n_tr_pairs <- n_distinct(tr$lineage_group_id, tr$classifier_class)
n_pv3_c_lin <- n_distinct(tr$lineage_group_id[tr$virus_type == "PV3" & tr$y == 1L])
n_pv3_i_lin <- n_distinct(tr$lineage_group_id[tr$virus_type == "PV3" & tr$y == 0L])
msa_map <- art$msa_codon_map
gk_cat <- art$gatekeeper_catalog |> filter(tier == "primary")
primary_fit <- art$primary_model
p <- primary_fit$params

# Use the same active records for the lineage report and the paper.
vdpv_dir <- file.path("analyses", "vdpv-classification")
vdpv_iso_path <- file.path(vdpv_dir, "vdpv_isolate_classifications.csv")
vdpv_lin_path <- file.path(vdpv_dir, "vdpv_lineage_classifications.csv")
if (file.exists(vdpv_iso_path) && file.exists(vdpv_lin_path)) {
  vdpv_iso <- readr::read_csv(vdpv_iso_path, show_col_types = FALSE)
  vdpv_lin <- readr::read_csv(vdpv_lin_path, show_col_types = FALSE) |>
    mutate(
      virus_type = factor(virus_type, levels = c("PV1", "PV2", "PV3")),
      attribution_tier = factor(attribution_tier, levels = VDPV_TIER_LEVELS)
    )
} else {
  lin_cat <- read_curated_lineage_catalog()
  vdpv_iso <- classify_unclassified_vdpv_isolates(meta, primary_fit, art$prior_scenarios)
  vdpv_lin <- summarize_unclassified_vdpv_lineages(vdpv_iso, lin_cat)
}

canon_vdpv <- vdpv_lin |> filter(!is_unresolved_anomaly)
active_vdpv <- vdpv_iso |> filter(!is_unresolved_anomaly, !is_technical_replicate)
scored_vdpv <- canon_vdpv |> filter(!is_vp1_capsid_recombinant)
sl_ext <- meta |> filter(poliovirus_classification == "Sabin-like", !is.na(p_balanced))

# Shared publication visual theme & colorblind-friendly palette
COL_C <- "#C2185B"       # Deep magenta-rose: cVDPV / outbreak circulation
COL_I <- "#0277BD"       # Deep ocean blue:   iVDPV / chronic immunodeficient shedding
COL_UNC <- "#D8DDE3"     # Soft neutral gray: too early / ambiguous
COL_OK <- "#1B7A6E"      # Deep teal:         called & correct
COL_ERR <- "#D95F02"     # Warm rust-orange:  called & incorrect
COL_NAG <- "#F6C86E"     # Soft gold:         surface antigenic loops N-Ag1/2/3a
COL_GK <- "#2E2E2E"      # Charcoal:          gatekeeper attenuation sites
COL_CORE <- "#5C768D"    # Slate blue-gray:   structural core

# Standard VP1 synonymous clock approximation (~8 synonymous codons/yr ~ 1% nt/yr;
# Kew et al. 2005; Jorba et al. 2008). Used strictly for intuitive secondary axes.
SYN_PER_YEAR <- 8.0

theme_paper <- function(base_size = 11) {
  theme_bw(base_size = base_size) +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(color = "#ECEFF1", linewidth = 0.4),
      strip.background = element_rect(fill = "#F5F7FA", color = "#CFD8DC"),
      strip.text = element_text(face = "bold", color = "#1F2933", size = base_size),
      plot.title = element_text(face = "bold", color = "#111827", size = base_size + 2, margin = margin(b = 3)),
      plot.subtitle = element_text(color = "#4B5563", size = base_size - 0.5, margin = margin(b = 8)),
      plot.caption = element_text(color = "#6B7280", size = base_size - 1.5, hjust = 0),
      axis.title = element_text(face = "bold", color = "#1F2933", size = base_size - 0.2),
      axis.text = element_text(color = "#374151"),
      legend.title = element_text(face = "bold", size = base_size - 0.5),
      legend.background = element_blank()
    )
}

vt_labels <- c(PV1 = "Type 1 (PV1)", PV2 = "Type 2 (PV2)", PV3 = "Type 3 (PV3)")

# ==============================================================================
# FIGURE 1: VP1 Capsid Functional Partition + Amino-Acid Trajectories Over Time
# ==============================================================================

# Panel A: Clean schematic of the 3 VP1 regions across aligned serotypes
gk_pins <- gk_cat |>
  mutate(
    msa_codon = pmap_int(list(virus_type, vp1_codon), function(vt, cod) {
      col <- paste0(tolower(vt), "_codon")
      msa_map$msa_codon[which(msa_map[[col]] == cod)][[1L]]
    }),
    y_row = factor(vt_labels[virus_type], levels = rev(vt_labels)),
    pin_lbl = paste0(sabin_aa, vp1_codon)
  )

bar_df <- tibble(
  y_row = factor(vt_labels, levels = rev(vt_labels)),
  xmin = 1,
  xmax = 306
)

nag_boxes <- expand_grid(
  y_row = factor(vt_labels, levels = rev(vt_labels)),
  tribble(
    ~region, ~xmin, ~xmax,
    "N-Ag1 (BC loop)",   90, 107,
    "N-Ag2 (EF loop)",  222, 229,
    "N-Ag3a (C-term)",  290, 296
  )
)

nag_top_labels <- tribble(
  ~x,   ~lbl,
  98.5,  "N-Ag1\n(BC loop)",
  225.5, "N-Ag2\n(EF loop)",
  293.0, "N-Ag3a\n(C-term)"
)

p1_a <- ggplot() +
  # Structural Core backbone
  geom_rect(
    data = bar_df,
    aes(xmin = xmin, xmax = xmax, ymin = as.numeric(y_row) - 0.22, ymax = as.numeric(y_row) + 0.22),
    fill = "#D9E4EC", color = COL_CORE, linewidth = 0.5
  ) +
  # Surface Antigenic Loops (N-Ag)
  geom_rect(
    data = nag_boxes,
    aes(xmin = xmin, xmax = xmax, ymin = as.numeric(y_row) - 0.24, ymax = as.numeric(y_row) + 0.24),
    fill = COL_NAG, color = "#B7791F", linewidth = 0.45
  ) +
  # Gatekeeper attenuation pins (staggered cleanly above/below bar with zero overlap)
  geom_segment(
    data = gk_pins,
    aes(x = msa_codon, xend = msa_codon,
        y = as.numeric(y_row) - 0.24, yend = as.numeric(y_row) + 0.34),
    color = COL_GK, linewidth = 0.7
  ) +
  geom_point(
    data = gk_pins,
    aes(x = msa_codon, y = as.numeric(y_row) + 0.34),
    color = COL_GK, fill = "#FFFFFF", shape = 21, size = 2.3, stroke = 0.95
  ) +
  geom_text(
    data = gk_pins |> mutate(
      x_nudge = case_when(
        virus_type == "PV1" & vp1_codon == 88L ~ -9,
        virus_type == "PV1" & vp1_codon == 90L ~ 0,
        virus_type == "PV1" & vp1_codon == 99L ~ 0,
        virus_type == "PV1" & vp1_codon == 106L ~ 10,
        TRUE ~ 0
      ),
      y_nudge = case_when(
        virus_type == "PV1" & vp1_codon == 90L ~ -0.40,  # place I90 cleanly below PV1 bar
        virus_type == "PV1" & vp1_codon == 88L ~ 0.44,
        virus_type == "PV1" & vp1_codon == 106L ~ 0.44,
        TRUE ~ 0.52
      )
    ),
    aes(x = msa_codon + x_nudge, y = as.numeric(y_row) + y_nudge, label = pin_lbl),
    size = 2.65, fontface = "bold", color = COL_GK
  ) +
  # Top region labels well clear of pin labels
  geom_text(
    data = nag_top_labels,
    aes(x = x, y = 4.18, label = lbl),
    size = 3.0, fontface = "bold", color = "#975A16", lineheight = 0.92
  ) +
  annotate("text", x = 165, y = 4.18, label = "Structural Core (~270 codons)",
           size = 3.1, fontface = "bold", color = "#334E68") +
  annotate("text", x = 36, y = 4.18, label = "Pins = Sabin attenuation sites\n(revert fast in both classes)",
           size = 2.7, color = "#374151", lineheight = 0.95) +
  scale_y_continuous(
    breaks = 1:3,
    labels = rev(vt_labels),
    limits = c(0.45, 4.58)
  ) +
  scale_x_continuous(breaks = seq(0, 300, by = 50), limits = c(0, 312), expand = c(0.01, 0)) +
  labs(
    x = "Aligned VP1 amino-acid position (300–302 codons per serotype)",
    y = NULL,
    title = "A. Partitioning VP1 by known poliovirus capsid structure before scoring",
    subtitle = "Attenuation sites (pins) revert quickly in all VDPVs and are excluded; remaining changes split into Structural Core (blue-gray) vs. Surface Antigenic Loops N-Ag1/2/3a (gold)"
  ) +
  theme_paper(base_size = 10.5) +
  theme(panel.grid.major.y = element_blank())

# Panel B: Clean evolutionary trajectories (Core top, N-Ag bottom) with years axis
grid_b <- expand_grid(
  virus_type = factor(c("PV1", "PV2", "PV3"), levels = c("PV1", "PV2", "PV3")),
  d_s = seq(0, 110, by = 1)
)
m_b <- compute_two_channel_expected_counts(
  p, grid_b$d_s, grid_b$virus_type, rep(1, nrow(grid_b)), rep(1, nrow(grid_b)),
  primary_fit$ds_buffer
)

comp_levels <- c(
  "Structural Core\n(~270 codons)",
  "Surface Antigenic Loops\n(N-Ag1/2/3a; ~30 codons)"
)

traj_b <- bind_rows(
  grid_b |> mutate(comp = comp_levels[[1L]], cls = "Outbreak (cVDPV)", mu = m_b$mu_c_core,
                   lo = qnbinom(0.10, mu = m_b$mu_c_core, size = p$theta_core),
                   hi = qnbinom(0.90, mu = m_b$mu_c_core, size = p$theta_core)),
  grid_b |> mutate(comp = comp_levels[[1L]], cls = "Chronic shedder (iVDPV)", mu = m_b$mu_i_core,
                   lo = qnbinom(0.10, mu = m_b$mu_i_core, size = p$theta_core),
                   hi = qnbinom(0.90, mu = m_b$mu_i_core, size = p$theta_core)),
  grid_b |> mutate(comp = comp_levels[[2L]], cls = "Outbreak (cVDPV)", mu = m_b$mu_c_nag,
                   lo = qnbinom(0.10, mu = m_b$mu_c_nag, size = p$theta_nag),
                   hi = qnbinom(0.90, mu = m_b$mu_c_nag, size = p$theta_nag)),
  grid_b |> mutate(comp = comp_levels[[2L]], cls = "Chronic shedder (iVDPV)", mu = m_b$mu_i_nag,
                   lo = qnbinom(0.10, mu = m_b$mu_i_nag, size = p$theta_nag),
                   hi = qnbinom(0.90, mu = m_b$mu_i_nag, size = p$theta_nag))
) |>
  mutate(
    comp = factor(comp, levels = comp_levels),
    vt_lbl = factor(vt_labels[as.character(virus_type)], levels = vt_labels)
  )

# Plot episode-level medians as bold rings + individual isolates softly in background
# so large outbreaks (e.g., 369 Nigeria isolates) don't visually overwhelm independent lineages
pts_iso <- bind_rows(
  tr |> mutate(comp = comp_levels[[1L]], y_val = d_n_core),
  tr |> mutate(comp = comp_levels[[2L]], y_val = d_n_nag)
) |>
  mutate(
    comp = factor(comp, levels = comp_levels),
    vt_lbl = factor(vt_labels[as.character(virus_type)], levels = vt_labels),
    cls = if_else(classifier_class == "cVDPV", "Outbreak (cVDPV)", "Chronic shedder (iVDPV)")
  )

pts_ep <- pts_iso |>
  group_by(vt_lbl, comp, cls, lineage_group_id) |>
  summarise(d_s = median(d_s), y_val = median(y_val), .groups = "drop")

ann_b <- tribble(
  ~vt_lbl,         ~comp,               ~x,   ~y,   ~lbl,                                      ~col,
  "Type 1 (PV1)",  comp_levels[[1L]],   68,   17.2, "Chronic shedders keep\naccumulating changes", COL_I,
  "Type 1 (PV1)",  comp_levels[[1L]],   64,    0.8, "Outbreaks cap at ~2–3 Core changes",       COL_C,
  "Type 3 (PV3)",  comp_levels[[2L]],   45,    4.4, "PV3 outbreaks mutate\nN-Ag3a early!",      COL_C
) |>
  mutate(
    vt_lbl = factor(vt_lbl, levels = vt_labels),
    comp = factor(comp, levels = comp_levels)
  )

p1_b <- ggplot() +
  geom_ribbon(data = traj_b, aes(x = d_s, ymin = lo, ymax = hi, fill = cls), alpha = 0.14) +
  geom_point(data = pts_iso, aes(x = d_s, y = y_val, color = cls), alpha = 0.12, size = 0.9,
             position = position_jitter(width = 0.35, height = 0.18, seed = 7)) +
  geom_point(data = pts_ep, aes(x = d_s, y = y_val, fill = cls), color = "#FFFFFF",
             shape = 21, size = 2.0, stroke = 0.45, alpha = 0.90) +
  geom_line(data = traj_b, aes(x = d_s, y = mu, color = cls), linewidth = 1.05) +
  geom_text(data = ann_b, aes(x = x, y = y, label = lbl), color = ann_b$col,
            size = 2.8, fontface = "bold", lineheight = 0.95) +
  facet_grid(comp ~ vt_lbl, scales = "free_y") +
  scale_color_manual(values = c("Outbreak (cVDPV)" = COL_C, "Chronic shedder (iVDPV)" = COL_I), name = NULL) +
  scale_fill_manual(values = c("Outbreak (cVDPV)" = COL_C, "Chronic shedder (iVDPV)" = COL_I), name = NULL) +
  scale_x_continuous(
    breaks = seq(0, 100, by = 20),
    limits = c(0, 110),
    sec.axis = sec_axis(~ . / SYN_PER_YEAR, name = "Approximate time since OPV exposure (years; ~8 synonymous codons/yr)",
                        breaks = c(0, 3, 6, 9, 12))
  ) +
  labs(
    x = "Synonymous VP1 codon changes (molecular clock)",
    y = "Amino-acid changes from Sabin",
    title = "B. Outbreaks purge Core amino-acid changes across all three serotypes; PV3 outbreaks mutate N-Ag loops early",
    subtitle = sprintf("Circles show %d lineage–class medians across %d lineages. Faint dots show isolates. Curves and bands show model means and 80%% predictive intervals.", n_tr_pairs, n_tr_lin)
  ) +
  theme_paper(base_size = 10.5) +
  theme(legend.position = "bottom")

fig1 <- p1_a / p1_b + plot_layout(heights = c(0.88, 1.85))
ggsave(file.path(out_dir, "Fig1_vp1_biology_and_trajectories.png"), fig1, width = 12.2, height = 9.4, dpi = 300)

# ==============================================================================
# FIGURE 2: Which Individual VP1 Residues Drive Outbreak vs. Chronic Shedding?
# ==============================================================================

sites_df <- art$site_discovery$sites |>
  filter(compartment != "GK") |>
  mutate(
    vt_lbl = factor(vt_labels[virus_type], levels = vt_labels),
    # Convert log-hazard ratio (natural log) to intuitive log2 fold-rate difference
    log2_fc = gamma_c_vs_i / log(2),
    direction = case_when(
      gamma_c_vs_i >= 0.45 & n_c_lin_mut >= 2L ~ "Faster in outbreaks (cVDPV)",
      gamma_c_vs_i <= -0.45 & n_i_lin_mut >= 2L ~ "Faster in chronic shedders (iVDPV)",
      TRUE ~ "No strong difference"
    ),
    raw_lbl = case_when(
      virus_type == "PV3" & vp1_codon == 290L ~ sprintf("D290\n(%d/%d cVDPV3)", n_c_lin_mut, n_c_lin_tot),
      virus_type == "PV3" & vp1_codon == 287L ~ sprintf("N287/288\n(%d/%d vs %d/%d)", n_c_lin_mut, n_c_lin_tot, n_i_lin_mut, n_i_lin_tot),
      virus_type == "PV3" & vp1_codon == 105L ~ sprintf("M105\n(%d/%d cVDPV3)", n_c_lin_mut, n_c_lin_tot),
      virus_type == "PV2" & vp1_codon == 21L  ~ "P21",
      virus_type == "PV1" & vp1_codon == 8L   ~ "S8",
      gamma_c_vs_i <= -0.55 & n_i_lin_mut >= 2L ~ paste0(ref_aa, vp1_codon),
      TRUE ~ ""
    )
  )

nag_bands_f2 <- tibble(
  xmin = c(89.5, 221.5, 289.5),
  xmax = c(107.5, 229.5, 296.5),
  mid = c(98.5, 225.5, 293.0),
  lbl = c("N-Ag1", "N-Ag2", "N-Ag3a")
)

lbl_f2 <- sites_df |>
  filter(nzchar(raw_lbl)) |>
  mutate(
    x_pos = case_when(
      virus_type == "PV3" & vp1_codon == 287L ~ msa_codon - 16,
      virus_type == "PV3" & vp1_codon == 290L ~ msa_codon + 2,
      TRUE ~ as.numeric(msa_codon)
    ),
    y_pos = case_when(
      virus_type == "PV3" & vp1_codon == 290L ~ log2_fc + 0.50,
      virus_type == "PV3" & vp1_codon == 287L ~ log2_fc + 0.45,
      virus_type == "PV3" & vp1_codon == 105L ~ log2_fc + 0.45,
      log2_fc > 0 ~ log2_fc + 0.30,
      TRUE ~ log2_fc - 0.32
    )
  )

ann_f2_top <- nag_bands_f2 |>
  mutate(vt_lbl = factor("Type 1 (PV1)", levels = vt_labels))

fig2 <- ggplot(sites_df, aes(x = msa_codon, y = log2_fc)) +
  geom_rect(
    data = nag_bands_f2,
    aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf),
    inherit.aes = FALSE, fill = COL_NAG, alpha = 0.28
  ) +
  geom_text(
    data = ann_f2_top,
    aes(x = mid, y = 2.45, label = lbl),
    inherit.aes = FALSE, size = 3.0, fontface = "bold", color = "#975A16"
  ) +
  geom_hline(yintercept = 0, color = "#4B5563", linewidth = 0.5) +
  geom_hline(yintercept = c(-1, 1), linetype = "dotted", color = "#9CA3AF", linewidth = 0.45) +
  geom_segment(aes(xend = msa_codon, y = 0, yend = log2_fc, color = direction), linewidth = 0.6) +
  geom_point(aes(color = direction, size = direction != "No strong difference"), alpha = 0.9) +
  geom_text(
    data = lbl_f2,
    aes(x = x_pos, y = y_pos, label = raw_lbl, color = direction),
    size = 2.8, fontface = "bold", lineheight = 0.9, show.legend = FALSE
  ) +
  facet_grid(vt_lbl ~ .) +
  scale_color_manual(
    values = c(
      "Faster in outbreaks (cVDPV)" = COL_C,
      "Faster in chronic shedders (iVDPV)" = COL_I,
      "No strong difference" = "#C5CBD3"
    ),
    name = NULL
  ) +
  scale_size_manual(values = c(`FALSE` = 0.8, `TRUE` = 2.2), guide = "none") +
  scale_x_continuous(breaks = seq(0, 300, by = 50), limits = c(1, 312), expand = c(0.01, 0)) +
  scale_y_continuous(
    breaks = c(-2, -1, 0, 1, 2),
    labels = c("4× faster\nin iVDPV", "2× faster\nin iVDPV", "Equal", "2× faster\nin cVDPV", "4× faster\nin cVDPV"),
    limits = c(-2.55, 2.75)
  ) +
  labs(
    x = "Aligned VP1 amino-acid position (shaded gold = surface antigenic loops N-Ag1, N-Ag2, N-Ag3a)",
    y = "Relative amino-acid mutation rate\n(outbreaks vs. chronic shedders)",
    title = "Individual VP1 residues separating circulating outbreaks from chronic shedders",
    subtitle = "PV1 and PV2 show broad purifying selection against intrahost changes (blue, below zero);\nPV3 shows rapid outbreak adaptation concentrated in N-Ag3a (N287/N288/D290) and M105 (magenta, above zero)"
  ) +
  theme_paper(base_size = 10.5) +
  theme(legend.position = "bottom")

ggsave(file.path(out_dir, "Fig2_vp1_site_hotspots.png"), fig2, width = 11.8, height = 7.4, dpi = 300)

# ==============================================================================
# FIGURE 3: Held-out support and descriptive score distributions
# ==============================================================================

# Panel A and Table 2 use the same held-out flags, including the PV3 qualifier.
bin_labels <- c("0–5", ">5 to 10", ">10 to 20", ">20 to 40", ">40")
call_cols <- c("Supported, correct" = COL_OK, "Supported, incorrect" = COL_ERR,
               "≥2:1, indeterminate" = COL_NAG, "<2:1" = COL_UNC, "QC failure" = COL_GK)
tr_stage <- tr |>
  mutate(
    qc = startsWith(loco_support_flag, "qc_fail"),
    directional = abs(loco_llr) >= log(2),
    supported = grepl("^(moderate|strong)_", loco_support_flag),
    correct = (loco_llr > 0) == (y == 1L),
    outcome = case_when(
      qc ~ "QC failure",
      !directional ~ "<2:1",
      !supported ~ "≥2:1, indeterminate",
      correct ~ "Supported, correct",
      TRUE ~ "Supported, incorrect"
    ),
    outcome = factor(outcome, levels = names(call_cols))
  )

summarise_calls <- function(df) {
  df |> summarise(
    isolates = n(), lineages = n_distinct(lineage_group_id),
    n_qc = sum(qc), below = sum(!qc & !directional),
    n_dir = sum(directional), dir_lin = n_distinct(lineage_group_id[directional]),
    indet = sum(!qc & directional & !supported),
    calls = sum(supported), call_lin = n_distinct(lineage_group_id[supported]),
    right = sum(supported & correct), .groups = "drop"
  )
}

by_bin <- tr_stage |> group_by(ds_bin) |> summarise_calls() |>
  mutate(stage = factor(bin_labels, levels = rev(bin_labels)))
by_type <- tr_stage |> group_by(scope = as.character(virus_type)) |> summarise_calls() |>
  bind_rows(summarise_calls(tr_stage) |> mutate(scope = "All"))

bar_stage <- tr_stage |>
  count(ds_bin, outcome) |>
  left_join(by_bin, by = "ds_bin") |>
  mutate(pct = 100 * n / isolates)

stage_notes <- by_bin |>
  mutate(lbl = sprintf("%d/%d supported (%d %s)\n%d/%d correct",
                       calls, isolates, call_lin, if_else(call_lin == 1, "lineage", "lineages"),
                       right, calls))

p3_a <- ggplot(bar_stage, aes(x = pct, y = stage, fill = outcome)) +
  geom_col(width = 0.66, position = position_stack(reverse = TRUE)) +
  geom_text(
    data = stage_notes, aes(x = 102, y = stage, label = lbl),
    inherit.aes = FALSE, hjust = 0, size = 3.1, color = "#1F2933", lineheight = 0.96
  ) +
  scale_fill_manual(values = call_cols, name = NULL) +
  scale_x_continuous(breaks = seq(0, 100, by = 25), labels = function(x) paste0(x, "%"),
                     limits = c(0, 151), expand = c(0.01, 0)) +
  labs(
    x = "Share of held-out isolates in each divergence bin", y = "Synonymous changes",
    title = "A. How often did the model support a call for an isolate from a held-out lineage?",
    subtitle = sprintf("Each of %d lineages was held out in turn. A supported call requires at least 2:1 odds, at least 5 synonymous changes,\na 95%% interval excluding even odds and a QC pass. Type 3 calls retain the limited-support warning.", n_tr_lin)
  ) +
  theme_paper(base_size = 10.5) +
  theme(legend.position = "bottom", panel.grid.major.y = element_blank())

# Panel B: keep each labeled isolate in one row and show both units for unclassified VDPVs.
env_ext <- active_vdpv |>
  semi_join(scored_vdpv, by = "lineage_group_id") |>
  filter(d_s > 40)
env_lin <- env_ext |>
  group_by(lineage_group_id) |>
  summarise(p_balanced = median(p_balanced), n_iso = n(), .groups = "drop")
n_svk <- sum(env_ext$lineage_group_id == "PV2-SVK-2003-1")

ext_groups <- bind_rows(
  tr |> mutate(
    group = case_when(
      lineage_group_id == "PV1-USA-2005-1" ~ "USA 2005 Amish spillover",
      poliovirus_classification == "cVDPV-n" ~ "cVDPV-n",
      y == 1L ~ "Other cVDPV",
      TRUE ~ "Other iVDPV"
    ),
    score = 100 * loco_p_balanced
  ) |> select(group, score),
  sl_ext |> transmute(group = "Sabin-like", score = 100 * p_balanced),
  env_ext |> transmute(group = "Unclassified, >40", score = 100 * p_balanced),
  env_lin |> transmute(group = "Same subset, lineage medians", score = 100 * p_balanced)
)
cat_cols <- c("Other cVDPV" = COL_C, "cVDPV-n" = "#E91E63",
              "USA 2005 Amish spillover" = "#7E57C2", "Other iVDPV" = COL_I,
              "Sabin-like" = "#2E7D32", "Unclassified, >40" = COL_CORE,
              "Same subset, lineage medians" = COL_CORE)
ext_groups <- ext_groups |> mutate(group = factor(group, levels = rev(names(cat_cols))))

# Only the dot layer is subsampled.
set.seed(42)
ext_dots <- ext_groups |>
  group_by(group) |>
  group_modify(~ if (nrow(.x) > 250L) dplyr::slice_sample(.x, n = 250L) else .x) |>
  ungroup()

ext_meds <- ext_groups |>
  group_by(group) |>
  summarise(
    med = median(score, na.rm = TRUE),
    q25 = quantile(score, 0.25, na.rm = TRUE),
    q75 = quantile(score, 0.75, na.rm = TRUE),
    lbl = sprintf("%s   (n = %s)", if_else(med < 0.5, "<1%", sprintf("%.0f%%", med)), format(n(), big.mark = ",")),
    .groups = "drop"
  )

p3_b <- ggplot() +
  annotate("rect", xmin = 100/3, xmax = 200/3, ymin = -Inf, ymax = Inf, fill = "#F1F5F9", alpha = 0.85) +
  geom_vline(xintercept = 50, linetype = "dashed", color = "#64748B", linewidth = 0.5) +
  geom_jitter(
    data = ext_dots, aes(x = score, y = group, color = group),
    height = 0.18, width = 0, alpha = 0.26, size = 1.1
  ) +
  geom_errorbar(
    data = ext_meds, aes(y = group, xmin = q25, xmax = q75),
    orientation = "y", width = 0.22, color = "#111827", linewidth = 0.85
  ) +
  geom_point(
    data = ext_meds, aes(x = med, y = group, fill = group),
    shape = 21, size = 3.2, color = "#111827", stroke = 0.8
  ) +
  geom_text(
    data = ext_meds, aes(x = 103, y = group, label = lbl),
    hjust = 0, size = 2.95, fontface = "bold", color = "#1F2933"
  ) +
  annotate("text", x = 16, y = 7.58, label = "← iVDPV-like", size = 3, fontface = "bold", color = COL_I) +
  annotate("label", x = 50, y = 7.58, label = "Odds below 2:1", size = 3, color = "#64748B", fill = "#F1F5F9", linewidth = 0) +
  annotate("text", x = 84, y = 7.58, label = "cVDPV-like →", size = 3, fontface = "bold", color = COL_C) +
  annotate("text", x = 103, y = 7.58, label = "Median (n)", size = 3, hjust = 0, color = "#64748B") +
  scale_color_manual(values = cat_cols, guide = "none") +
  scale_fill_manual(values = cat_cols, guide = "none") +
  scale_x_continuous(breaks = seq(0, 100, by = 25), labels = function(x) paste0(x, "%"),
                     limits = c(-2, 126), expand = c(0.01, 0)) +
  coord_cartesian(ylim = c(0.5, 7.72)) +
  labs(
    x = "Balanced cVDPV score (50% = even odds)", y = NULL,
    title = "B. Score distributions in held-out lineages and external samples",
    subtitle = sprintf("The first four rows use held-out scores. The last three use the full fit. Bars show the middle 50%% of each group, with up to 250 dots per row.\nAmong unclassified isolates with >40 synonymous changes, %d of %d came from one Slovakian lineage. The last row gives each lineage equal weight.", n_svk, nrow(env_ext))
  ) +
  theme_paper(base_size = 10.5) +
  theme(panel.grid.major.y = element_blank())

fig3 <- p3_a / p3_b + plot_layout(heights = c(1.0, 1.18))
ggsave(file.path(out_dir, "Fig3_heldout_accuracy_and_external_checks.png"), fig3, width = 11.8, height = 9.7, dpi = 300)

# ==============================================================================
# FIGURE 4: Field Surveillance Triage Guide (3-Zone Map + Prior Lookup Curve)
# ==============================================================================

# Panel A: Clean 3-zone Core Triage Map for PV2 (the dominant global surveillance serotype)
# alongside PV1 & PV3 side by side, with crisp discrete zones & famous landmark viruses!
grid_t <- expand_grid(
  virus_type = factor(c("PV1", "PV2", "PV3"), levels = c("PV1", "PV2", "PV3")),
  d_s = seq(0, 104, by = 0.5),
  d_n_core = seq(0, 22, by = 0.25)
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
      p_core >= 0.75 ~ "Likely cVDPV (>75%)",
      p_core <= 0.25 ~ "Likely iVDPV (<25%)",
      TRUE ~ "Uncertain / Investigate (25–75%)"
    ), levels = c("Likely cVDPV (>75%)", "Uncertain / Investigate (25–75%)", "Likely iVDPV (<25%)"))
  )

# Landmark real-world viruses (medians per famous outbreak/patient/sewage lineage)
landmarks <- bind_rows(
  tr |> filter(lineage_group_id %in% c("PV1-HTI-2000-1", "PV1-MAD-ANO-2", "PV1-DEU-2000-1",
                                       "PV2-NGA-2005-8", "PV2-GBR-1995-1",
                                       "PV3-ISR-2021-1", "PV3-CHN-2013-1")) |>
    group_by(virus_type, classifier_class, lineage_group_id) |>
    summarise(d_s = median(d_s), d_n_core = median(d_n_core), .groups = "drop") |>
    mutate(label = recode(lineage_group_id,
      "PV1-HTI-2000-1" = "Haiti 2000\ncVDPV1",
      "PV1-MAD-ANO-2"  = "Madagascar\ncVDPV1",
      "PV1-DEU-2000-1" = "Germany 2000\niVDPV1",
      "PV2-NGA-2005-8" = "Nigeria 2005\ncVDPV2",
      "PV2-GBR-1995-1" = "UK 1995\niVDPV2",
      "PV3-ISR-2021-1" = "Israel 2021*\ncVDPV3",
      "PV3-CHN-2013-1" = "China 2013\niVDPV3"
    )),
  meta |> filter(as.character(poliovirus_classification) == "VDPV", virus_type == "PV2", country == "Slovakia", d_s >= 40) |>
    summarise(virus_type = factor("PV2", levels = c("PV1", "PV2", "PV3")),
              classifier_class = "Env VDPV",
              lineage_group_id = "SVK-ENV",
              d_s = median(d_s), d_n_core = median(d_n_core)) |>
    mutate(label = "Slovakia\nsewage VDPV2")
) |>
  mutate(
    vt_lbl = factor(vt_labels[as.character(virus_type)], levels = vt_labels),
    x_lbl = case_when(
      lineage_group_id == "PV1-HTI-2000-1" ~ 31,
      lineage_group_id == "PV1-MAD-ANO-2"  ~ 68,
      lineage_group_id == "PV1-DEU-2000-1" ~ 76,
      lineage_group_id == "PV2-NGA-2005-8" ~ 56,
      lineage_group_id == "PV2-GBR-1995-1" ~ 52,
      lineage_group_id == "SVK-ENV"        ~ 54,
      lineage_group_id == "PV3-ISR-2021-1" ~ 40,
      lineage_group_id == "PV3-CHN-2013-1" ~ 42,
      TRUE ~ d_s
    ),
    y_lbl = case_when(
      lineage_group_id == "PV1-HTI-2000-1" ~ 0.9,
      lineage_group_id == "PV1-MAD-ANO-2"  ~ 3.4,
      lineage_group_id == "PV1-DEU-2000-1" ~ 16.5,
      lineage_group_id == "PV2-NGA-2005-8" ~ 1.6,
      lineage_group_id == "PV2-GBR-1995-1" ~ 19.6,
      lineage_group_id == "SVK-ENV"        ~ 13.8,
      lineage_group_id == "PV3-ISR-2021-1" ~ 1.8,
      lineage_group_id == "PV3-CHN-2013-1" ~ 10.5,
      TRUE ~ d_n_core
    )
  )

diag_tot <- map_dfr(c(15, 30, 60), function(cc) {
  tibble(D = cc, d_s = c(0, cc), d_n_core = c(cc, 0))
})

p4_a <- ggplot() +
  geom_raster(data = grid_t, aes(x = d_s, y = d_n_core, fill = zone), alpha = 0.85) +
  geom_contour(data = grid_t, aes(x = d_s, y = d_n_core, z = p_core),
               breaks = 0.50, color = "#374151", linewidth = 0.55, linetype = "dashed") +
  geom_line(data = diag_tot, aes(x = d_s, y = d_n_core, group = D),
            color = "#6B7280", linetype = "dotted", linewidth = 0.45) +
  geom_segment(
    data = landmarks,
    aes(x = d_s, y = d_n_core, xend = x_lbl, yend = y_lbl),
    color = "#374151", linewidth = 0.45
  ) +
  geom_point(
    data = landmarks,
    aes(x = d_s, y = d_n_core, shape = classifier_class),
    fill = "#FFFFFF", color = "#111827", size = 2.8, stroke = 1.0
  ) +
  geom_label(
    data = landmarks,
    aes(x = x_lbl, y = y_lbl, label = label),
    size = 2.45, fontface = "bold", color = "#111827", fill = alpha("#FFFFFF", 0.85),
    linewidth = 0.2, label.padding = unit(0.15, "lines"), lineheight = 0.9
  ) +
  facet_grid(. ~ vt_lbl) +
  scale_fill_manual(
    values = c(
      "Likely cVDPV (>75%)" = "#F8BBD0",
      "Uncertain / Investigate (25–75%)" = "#F8FAFC",
      "Likely iVDPV (<25%)" = "#B3E5FC"
    ),
    name = "Triage zone"
  ) +
  scale_shape_manual(
    values = c("cVDPV" = 21, "iVDPV" = 24, "Env VDPV" = 22),
    name = "Example"
  ) +
  scale_x_continuous(
    breaks = seq(0, 100, by = 25),
    sec.axis = sec_axis(~ . / SYN_PER_YEAR, name = "Approximate time since OPV (years)", breaks = c(0, 3, 6, 9, 12))
  ) +
  coord_cartesian(xlim = c(0, 104), ylim = c(0, 22)) +
  labs(
    x = "Synonymous VP1 codon changes",
    y = "Core amino-acid changes",
    title = "A. Visual triage map: Core amino-acid changes vs. evolutionary age (dotted lines = constant total divergence)",
    subtitle = "Shaded zones show sequence-only 3:1 calls; dashed curve = 50/50 boundary. *For PV3, early N-Ag3a changes (287/288/290) provide additional cVDPV evidence"
  ) +
  theme_paper(base_size = 10.2) +
  theme(
    legend.position = "bottom",
    legend.box = "horizontal",
    legend.text = element_text(size = 8.8),
    legend.title = element_text(size = 9.0, face = "bold")
  )

# Panel B: Plain-language Prior-to-Posterior Lookup Curve
prior_curves <- tribble(
  ~scenario,                                  ~prior_c, ~col,      ~lty,
  "Type 2 (post-switch GPEI: 86% cVDPV)",     98 / 114, "#C2185B", "solid",
  "Neutral / no prior (50% / 50%)",           0.50,     "#374151", "dashed",
  "Type 1 (bOPV-era GPEI: 36% cVDPV)",        12 / 33,  "#E67E22", "solid",
  "Type 3 / Post-cessation (12% cVDPV)",      4 / 34,   "#0277BD", "solid"
) |>
  mutate(scenario = factor(scenario, levels = scenario))

llr_seq <- seq(-log(100), log(100), length.out = 250)
lookup_df <- expand_grid(llr = llr_seq, prior_curves) |>
  mutate(post_pct = 100 * plogis(llr + qlogis(prior_c)))

# Worked example points: 10:1 iVDPV sequence signal (llr = -log(10))
ex_pts <- prior_curves |>
  filter(prior_c %in% c(98 / 114, 12 / 33)) |>
  mutate(
    llr = -log(10),
    post_pct = 100 * plogis(llr + qlogis(prior_c)),
    lbl = sprintf("%.0f%% → %.0f%%", 100 * prior_c, post_pct)
  )

p4_b <- ggplot(lookup_df, aes(x = llr, y = post_pct, color = scenario, linetype = scenario)) +
  geom_vline(xintercept = 0, color = "#9CA3AF", linewidth = 0.45) +
  geom_hline(yintercept = 50, linetype = "dotted", color = "#9CA3AF", linewidth = 0.45) +
  geom_vline(xintercept = -log(10), linetype = "dotted", color = "#0277BD", linewidth = 0.5) +
  geom_line(linewidth = 1.15) +
  geom_point(data = ex_pts, aes(x = llr, y = post_pct), size = 3.2, show.legend = FALSE) +
  geom_text(
    data = ex_pts,
    aes(x = llr - 0.15, y = post_pct + 7, label = lbl),
    hjust = 1, size = 3.0, fontface = "bold", show.legend = FALSE
  ) +
  annotate(
    "label", x = -log(10) - 0.15, y = 84, hjust = 1, size = 2.85,
    fill = "#F8FAFC", color = "#1F2933", linewidth = 0.35,
    label = "Worked example (10:1 iVDPV sequence):\n• Type 2 baseline 86% → 38% cVDPV\n• Type 1 baseline 36% → 5% cVDPV"
  ) +
  scale_color_manual(values = setNames(prior_curves$col, prior_curves$scenario), name = "Epidemiological setting (baseline prior)") +
  scale_linetype_manual(values = setNames(prior_curves$lty, prior_curves$scenario), name = "Epidemiological setting (baseline prior)") +
  scale_x_continuous(
    breaks = c(-log(100), -log(10), -log(2), 0, log(2), log(10), log(100)),
    labels = c("100:1\niVDPV", "10:1\niVDPV", "2:1\niVDPV", "Equal\n(neutral)", "2:1\ncVDPV", "10:1\ncVDPV", "100:1\ncVDPV")
  ) +
  scale_y_continuous(breaks = seq(0, 100, by = 25), labels = function(x) paste0(x, "%"), limits = c(0, 100)) +
  labs(
    x = "Sequence evidence alone (odds ratio from VP1)",
    y = "Updated probability of cVDPV",
    title = "B. Combining the VP1 sequence score with local epidemiological context",
    subtitle = "Baseline probabilities reflect published 2016–2024 GPEI global emergence vs. WHO iVDPV Registry counts; surveillance teams can plug in any local prior"
  ) +
  theme_paper(base_size = 10.5) +
  theme(legend.position = "right")

fig4 <- p4_a / p4_b + plot_layout(heights = c(1.25, 1.0))
ggsave(file.path(out_dir, "Fig4_surveillance_triage_guide.png"), fig4, width = 12.2, height = 8.6, dpi = 300)

# ==============================================================================
# TABLES 1–4: Main tables (CSV + formatted Markdown)
# ==============================================================================

# Table 1 uses the same isolate-level medians for all populations.
median_iqr <- function(x) {
  sprintf("%.0f (%.0f–%.0f)", median(x), quantile(x, 0.25), quantile(x, 0.75))
}

dataset_row <- function(df, role) {
  df |> summarise(
    `Role in Study` = role,
    `Isolates (n)` = n(), `Distinct Lineages` = as.character(n_distinct(lineage_group_id)),
    Countries = n_distinct(country[!is.na(country) & nzchar(country)]),
    `Synonymous Changes, Median (IQR)` = median_iqr(d_s),
    `Approx. Age` = sprintf("~%.1f yr", median(d_s) / SYN_PER_YEAR),
    `Gatekeeper AA (Med)` = sprintf("%.0f", median(gk_nonsynonymous_codons)),
    `Core AA, Median (IQR)` = median_iqr(core_nonsynonymous_codons),
    `N-Ag Loop AA, Median (IQR)` = median_iqr(nag_nonsynonymous_codons),
    .groups = "drop"
  )
}

t1_train <- tr |>
  group_by(virus_type, classifier_class) |>
  dataset_row("Training and held-out validation") |>
  mutate(`Virus Group` = paste(vt_labels[as.character(virus_type)], classifier_class)) |>
  select(-virus_type, -classifier_class)

unclassified <- meta |>
  semi_join(active_vdpv, by = "accession") |>
  mutate(lineage_group_id = vdpv_lineage_group)

table1 <- bind_rows(
  t1_train,
  sl_ext |> mutate(lineage_group_id = NA_character_) |>
    dataset_row("External score distribution") |>
    mutate(`Virus Group` = "Sabin-like", `Distinct Lineages` = "—", `Approx. Age` = "—"),
  unclassified |> dataset_row("All active isolates including QC exclusions") |>
    mutate(`Virus Group` = "Unclassified VDPV / VDPV-n", `Approx. Age` = "—"),
  unclassified |> semi_join(env_ext, by = "accession") |>
    dataset_row("Descriptive comparison after QC") |>
    mutate(`Virus Group` = "Unclassified subset, >40 synonymous changes")
) |> relocate(`Virus Group`)

write.csv(table1, file.path(out_dir, "Table1_dataset_and_vp1_divergence.csv"), row.names = FALSE)

# Table 2 separates support and conditional accuracy from all-score AUC.
loco_ov <- art$loco_overall |> filter(model == "two_channel_core_nag")
loco_ds <- art$loco_ds_binned |> filter(model == "two_channel_core_nag")
chrono <- art$chronological_holdout |> filter(model == "two_channel_core_nag")

fraction_pct <- function(k, n) {
  case_when(
    is.na(k) | n == 0L ~ "—",
    n == 1L ~ sprintf("%d/1", k),
    TRUE ~ sprintf("%d/%d (%.1f%%)", k, n, 100 * k / n)
  )
}

table2 <- bind_rows(
  by_bin |> left_join(loco_ds |> select(ds_bin, auc_episode), by = "ds_bin") |>
    mutate(Stratum = paste(stage, "syn.")),
  by_type |> left_join(loco_ov |> select(scope, auc_episode), by = "scope") |>
    mutate(Stratum = if_else(scope == "All", "All serotypes", scope)),
  chrono |> transmute(Stratum = sprintf("First observed after %d", cutoff_year),
                      isolates = n_test_iso, lineages = n_test_grp_c + n_test_grp_i, auc_episode)
) |>
  transmute(
    Stratum, Isolates = isolates, Lineages = lineages,
    `≥2:1 incl. QC (lineages)` = if_else(is.na(n_dir), "—", sprintf("%d (%d)", n_dir, dir_lin)),
    `QC failures` = n_qc, `<2:1 after QC` = below, `≥2:1 indeterminate after QC` = indet,
    `Supported / all` = fraction_pct(calls, isolates),
    `Lineages with support` = call_lin, `Correct / supported` = fraction_pct(right, calls),
    `Episode AUC` = sprintf("%.4f", auc_episode)
  ) |>
  mutate(across(c(`QC failures`, `<2:1 after QC`, `≥2:1 indeterminate after QC`, `Lineages with support`),
                ~ replace_na(as.character(.x), "—")))

write.csv(table2, file.path(out_dir, "Table2_heldout_triage_performance.csv"), row.names = FALSE)

# --- Table 3: Practical Surveillance Triage Reference -------------------------
tiers <- tribble(
  ~Tier,                        ~Odds_label,     ~llr_ref,     ~Example_PV2_30syn,                                ~Guidance,
  "Strong cVDPV signal",        ">= 10:1 cVDPV",  log(10),     "<= 2 Core AA changes at ~4 yr (30 syn, 0 N-Ag)",  "Strongly consistent with circulation; prioritize outbreak response",
  "Moderate cVDPV signal",      "3:1 cVDPV",      log(3),      "3–5 Core AA changes at ~4 yr (30 syn, 0 N-Ag)",   "Leans toward circulation; integrate with field epi & coverage",
  "Uncertain / Too early",      "1:1 (neutral)",  0,           "6–7 Core AA at ~4 yr, or most isolates <1.5 yr",  "Sequence uninformative alone; rely on field investigation & repeat sampling",
  "Moderate iVDPV signal",      "3:1 iVDPV",     -log(3),      "8–9 Core AA changes at ~4 yr (30 syn, 0 N-Ag)",   "Leans toward chronic shedding; initiate PID search alongside standard response",
  "Strong iVDPV signal",        ">= 10:1 iVDPV", -log(10),     ">= 10 Core AA changes at ~4 yr (30 syn, 0 N-Ag)", "Strong intrahost signature; investigate chronic PID shedder (keep surveillance alert)"
)

fmt_pct <- function(llr, pr) sprintf("%.0f%%", 100 * plogis(llr + qlogis(pr)))

table3 <- tiers |>
  mutate(
    `Balanced (50%)` = fmt_pct(llr_ref, 0.50),
    `PV2 GPEI (86%)` = fmt_pct(llr_ref, 98 / 114),
    `PV1 GPEI (36%)` = fmt_pct(llr_ref, 12 / 33),
    `PV3 GPEI (12%)` = fmt_pct(llr_ref, 4 / 34)
  ) |>
  select(
    `Sequence Signal Tier` = Tier,
    `Sequence Odds` = Odds_label,
    `Concrete VP1 Example (Type 2)` = Example_PV2_30syn,
    `Balanced (50%)`,
    `PV2 GPEI (86%)`,
    `PV1 GPEI (36%)`,
    `PV3 GPEI (12%)`,
    `Suggested Surveillance Action` = Guidance
  )

write.csv(table3, file.path(out_dir, "Table3_surveillance_triage_reference.csv"), row.names = FALSE)

# --- Figure 5 & Table 4: Unclassified VDPV / VDPV-n Lineage Attribution -------
plot_vdpv_lineage_classification(
  lineage_tbl = vdpv_lin,
  primary_fit = primary_fit,
  out_path = file.path(out_dir, "Fig5_unclassified_vdpv_lineages.png")
)

table4 <- lineage_tier_counts(canon_vdpv)

write.csv(table4, file.path(out_dir, "Table4_unclassified_vdpv_attribution.csv"), row.names = FALSE)

# Accounting before the table-specific subsets and QC filters.
recomb <- canon_vdpv |> filter(is_vp1_capsid_recombinant)
flow <- tibble(
  Dataset = c("Labeled", "Unclassified", "Sabin-like"),
  Records = c(nrow(art$training_scores), nrow(vdpv_iso), nrow(sl_ext)),
  `Technical duplicates` = c(n_tr_dedup, sum(vdpv_iso$is_technical_replicate), "—"),
  `Held unresolved` = c(0, sum(vdpv_iso$is_unresolved_anomaly), "—"),
  `Active isolates` = c(n_tr_iso, nrow(active_vdpv), nrow(sl_ext)),
  `Distinct lineages` = c(n_tr_lin, nrow(canon_vdpv), "—"),
  `QC exclusions (isolates)` = c(sum(tr_stage$qc), sum(recomb$n_isolates_active), "—"),
  `QC exclusions (lineages)` = c("—", nrow(recomb), "—")
)

early <- tr_stage |> filter(ds_bin == "0-5", directional)
errors_mid <- tr_stage |> filter(ds_bin == "21-40", supported, !correct)
n_env_raw <- sum(art$ood_env_vdpv$n_ood[art$ood_env_vdpv$model == "two_channel_core_nag"])

# --- Write formatted Markdown tables document (paper_tables.md) ---------------
df_to_md <- function(df) {
  hdr <- paste0("| ", paste(names(df), collapse = " | "), " |")
  sep <- paste0("| ", paste(rep("---", ncol(df)), collapse = " | "), " |")
  rows <- apply(df, 1L, function(r) paste0("| ", paste(as.character(r), collapse = " | "), " |"))
  c(hdr, sep, rows)
}

md_lines <- c(
  "# Main paper tables",
  "",
  sprintf("The v2.1 analysis uses `enterovirus-genbank-curated` Release %s. Counts below precede the subsets in each table. Dashes mark inapplicable counts.", art$source_manifest$release_version),
  "",
  df_to_md(flow),
  "",
  sprintf("Training retained %d epidemiologically linked isolates below the VDPV threshold. Labeled QC failures remain in held-out denominators and cannot receive supported calls. Unclassified QC exclusions apply to whole lineages. The unresolved record `KX162715` contributes to neither attribution nor validation.", sum(tr$is_epi_subthreshold)),
  "",
  sprintf("Figure 3 includes all %s held-out Sabin-like scores. The early trajectory diagnostic restricts this set to %s records with ≤5.5 synonymous changes. The Sabin-like set has no cVDPV or iVDPV labels.", format(nrow(sl_ext), big.mark = ","), format(sum(art$sabin_like_validation$n), big.mark = ",")),
  "",
  "## Table 1. Dataset and VP1 divergence",
  "",
  df_to_md(table1),
  "",
  sprintf("Medians and interquartile ranges (IQR) describe isolates throughout. The last row is a subset of the preceding row. The six labeled rows count %d lineage–class pairs in %d distinct lineages. USA 2005 (`PV1-USA-2005-1`) contributes to both PV1 classes and was held out as one group.", n_tr_pairs, n_tr_lin),
  "",
  "Approximate ages assume eight synonymous VP1 codon changes per year (Kew et al. 2005, Jorba et al. 2008). We omit age for the Sabin-like group with zero median divergence and for the group that includes QC exclusions. Countries use isolate metadata. AA counts include in-frame deletions. Gatekeepers are reported separately from the N-Ag loops and the remaining structural Core.",
  "",
  "## Table 2. Held-out coverage, accuracy among supported calls and discrimination",
  "",
  df_to_md(table2),
  "",
  "The first nine rows use leave-one-lineage-out validation. Synonymous change counts can be fractional after adjustment for coverage. Parentheses in the ≥2:1 column count contributing lineages before QC. The four mutually exclusive isolate outcomes are QC failure, below 2:1, indeterminate despite ≥2:1 and supported.",
  "",
  sprintf("Supported calls have a moderate or strong `loco_support_flag`. This requires a QC pass, at least five synonymous changes, sequence odds of at least 2:1 and a 95%% interval excluding even odds. PV3 flags retain `pv3_limited_support` (%d cVDPV and %d iVDPV lineages). Of %d scores at ≥2:1, %d were indeterminate and %d failed QC.", n_pv3_c_lin, n_pv3_i_lin, sum(tr_stage$directional), sum(by_bin$indet), sum(tr_stage$qc & tr_stage$directional)),
  "",
  sprintf("At 0–5 changes, PV3 accounted for %d of %d scores reaching 2:1, including %d from one lineage. The support criteria retained %d call. This bin provides too little evidence to estimate accuracy among supported calls reliably. At >20 to 40 changes, %d of %d errors among supported calls came from `PV2-NIE-JIS-1`.", sum(early$virus_type == "PV3"), nrow(early), max(table(early$lineage_group_id)), sum(early$supported), sum(errors_mid$lineage_group_id == "PV2-NIE-JIS-1"), nrow(errors_mid)),
  "",
  "Coverage and conditional accuracy count isolates. Episode AUC uses all held-out scores, weighting each isolate by the inverse of its full lineage–class size, including within bins. A lineage can contribute to several bins. The last row reports the separate chronological holdout, which has no tabulated call counts.",
  "",
  "## Table 3. Combining sequence evidence with epidemiological context",
  "",
  df_to_md(table3),
  "",
  "The baseline scenarios use 2016–mid-2024 GPEI emergence counts (Bigouette et al. 2023, Namageyo-Funa et al. 2024, Peak et al. 2024) and the WHO Global iVDPV Registry (Estívariz et al. 2024). The cVDPV fractions are 98/114 for PV2, 12/33 for PV1 and 4/34 for PV3. Local epidemiology and sampling may differ.",
  "",
  "## Table 4. Descriptive sequence evidence in unclassified lineages",
  "",
  df_to_md(table4),
  "",
  lineage_evidence_note(scored_vdpv),
  "",
  sprintf("QC excluded %d lineages. Without screening, %d would have reached 2:1 in the cVDPV direction. Their true classes are unknown. See the [lineage report](../vdpv-classification/vdpv_classification_summary.md) for the individual scores.", nrow(recomb), sum(recomb$unscreened_median_p_balanced >= 2/3)),
  "",
  sprintf("**Figure 3B.** The raw diagnostic (`ood_env_vdpv_audit.csv`, ≥40 synonymous changes) counts %d records. Removing %d technical duplicates leaves %d active isolates, all with >40 changes. Of these, %d came from a single Slovakian lineage. At 2:1, %d/%d isolates favored iVDPV. Using one median per lineage gives %d/%d iVDPV-like, %d/%d cVDPV-like and %d/%d below 2:1. These are descriptive comparisons without reference labels.",
          n_env_raw, sum(vdpv_iso$is_technical_replicate & vdpv_iso$d_s >= 40 & !vdpv_iso$vp1_is_intertypic_recombinant),
          nrow(env_ext), n_svk, sum(env_ext$p_balanced <= 1/3), nrow(env_ext),
          sum(env_lin$p_balanced <= 1/3), nrow(env_lin), sum(env_lin$p_balanced >= 2/3), nrow(env_lin),
          sum(env_lin$p_balanced > 1/3 & env_lin$p_balanced < 2/3), nrow(env_lin))
)

writeLines(md_lines, file.path(out_dir, "paper_tables.md"))
cat("Successfully generated 5 main paper figures and 4 main tables in:", out_dir, "\n")
