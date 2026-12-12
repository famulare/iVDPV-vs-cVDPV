#!/usr/bin/env Rscript
# Publication-grade, plain-language main figures (Fig 1-4) and main tables
# (Tables 1-3) for polio epidemiologists, surveillance officers, and virologists.
#
# Designed to convey the biological mechanism, out-of-sample performance, and
# field surveillance utility cleanly without requiring statistical model literacy.
# Reads strictly from promoted v2.1 artifacts in analyses/genbank-classifier/.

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

out_dir <- file.path("analyses", "paper-figures")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

art <- readRDS(file.path("analyses", "genbank-classifier", "classifier_artifacts.rds"))
meta <- readRDS(file.path("analyses", "genbank-classifier", "processed_reference_meta.rds"))
tr <- art$training_scores |> filter(!is_technical_replicate)
n_tr_iso <- nrow(tr)
n_tr_dedup <- sum(art$training_scores$is_technical_replicate, na.rm = TRUE)
n_tr_lin <- n_distinct(tr$lineage_group_id)
n_pv3_c_lin <- n_distinct(tr$lineage_group_id[tr$virus_type == "PV3" & tr$y == 1L])
n_pv3_i_lin <- n_distinct(tr$lineage_group_id[tr$virus_type == "PV3" & tr$y == 0L])
msa_map <- art$msa_codon_map
gk_cat <- art$gatekeeper_catalog |> filter(tier == "primary")
primary_fit <- art$primary_model
p <- primary_fit$params

# Load lineage-level unclassified VDPV classification outputs (or compute on the fly)
vdpv_lin_path <- file.path("analyses", "vdpv-classification", "vdpv_lineage_classifications.csv")
if (file.exists(vdpv_lin_path)) {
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
m_b <- .vead044_two_channel_means(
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
    subtitle = sprintf("Outlined circles = median per independent outbreak/patient (n = %d lineages); faint dots = individual isolates; curves & bands = typical expectation (80%% range)", n_tr_lin)
  ) +
  theme_paper(base_size = 10.5) +
  theme(legend.position = "bottom")

fig1 <- p1_a / p1_b + plot_layout(heights = c(0.88, 1.85))
ggsave(file.path(out_dir, "Fig1_vp1_biology_and_trajectories.png"), fig1, width = 12.2, height = 9.4, dpi = 300)

# ==============================================================================
# FIGURE 2: Which Individual VP1 Residues Drive Outbreak vs. Chronic Shedding?
# ==============================================================================

sites_df <- art$site_discovery_1c$sites |>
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
# FIGURE 3: Plain-Language Held-Out Accuracy by Virus Age + Real-World Checks
# ==============================================================================

# Panel A: Stacked horizontal bars — Called & Correct / Too Early (Ambiguous) / Called & Incorrect
stage_levels <- c(
  "Very early\n(0–5 syn; <9 mo)",
  "Early\n(6–10 syn; 9–16 mo)",
  "Intermediate\n(11–20 syn; 1.5–2.5 yr)",
  "Established\n(21–40 syn; 2.5–5 yr)",
  "Long-term\n(>40 syn; >5 yr)"
)

tr_stage <- tr |>
  mutate(
    stage = factor(case_when(
      d_s <= 5 ~ stage_levels[[1L]],
      d_s <= 10 ~ stage_levels[[2L]],
      d_s <= 20 ~ stage_levels[[3L]],
      d_s <= 40 ~ stage_levels[[4L]],
      TRUE ~ stage_levels[[5L]]
    ), levels = rev(stage_levels)),
    outcome = case_when(
      loco_p_balanced > 1/3 & loco_p_balanced < 2/3 ~ "Uncertain (too early / <2:1 odds)",
      (loco_p_balanced >= 2/3 & y == 1L) | (loco_p_balanced <= 1/3 & y == 0L) ~ "Clear call (≥2:1 odds) & Correct",
      TRUE ~ "Clear call (≥2:1 odds) & Incorrect"
    )
  )

bar_stage <- tr_stage |>
  group_by(stage, outcome) |>
  summarise(n = n(), .groups = "drop") |>
  group_by(stage) |>
  mutate(pct = 100 * n / sum(n), n_tot = sum(n)) |>
  ungroup() |>
  mutate(outcome = factor(outcome, levels = c(
    "Clear call (≥2:1 odds) & Incorrect",
    "Uncertain (too early / <2:1 odds)",
    "Clear call (≥2:1 odds) & Correct"
  )))

stage_notes <- tr_stage |>
  group_by(stage) |>
  summarise(
    n_tot = n(),
    n_ep = n_distinct(lineage_group_id),
    n_called = sum(outcome != "Uncertain (too early / <2:1 odds)"),
    n_right = sum(outcome == "Clear call (≥2:1 odds) & Correct"),
    pct_called = 100 * n_called / n_tot,
    acc_called = 100 * n_right / pmax(n_called, 1L),
    lbl = sprintf("%d%% called → %d%% right\n(n = %d; %d lineages)",
                  round(pct_called), round(acc_called), n_tot, n_ep),
    .groups = "drop"
  )

p3_a <- ggplot(bar_stage, aes(x = pct, y = stage, fill = outcome)) +
  geom_col(width = 0.64, color = "#FFFFFF", linewidth = 0.4) +
  geom_text(
    data = stage_notes,
    aes(x = 102, y = stage, label = lbl),
    inherit.aes = FALSE, hjust = 0, size = 2.95, color = "#1F2933", lineheight = 0.95
  ) +
  scale_fill_manual(
    values = c(
      "Clear call (≥2:1 odds) & Correct" = COL_OK,
      "Uncertain (too early / <2:1 odds)" = COL_UNC,
      "Clear call (≥2:1 odds) & Incorrect" = COL_ERR
    ),
    breaks = c(
      "Clear call (≥2:1 odds) & Correct",
      "Uncertain (too early / <2:1 odds)",
      "Clear call (≥2:1 odds) & Incorrect"
    ),
    name = NULL
  ) +
  scale_x_continuous(breaks = seq(0, 100, by = 25), labels = function(x) paste0(x, "%"),
                     limits = c(0, 148), expand = c(0.01, 0)) +
  labs(
    x = "Share of held-out VDPV isolates (strictly unseen outbreaks & patients)",
    y = NULL,
    title = "A. How often a single VP1 sequence makes a clear call — and how often it is right",
    subtitle = sprintf("Out-of-lineage validation across %d outbreaks & patients: young detections are honestly flagged 'Uncertain';\nwhen a clear call (≥2:1 odds) is made, accuracy is 93–100%% at <2.5 yr and 99%% at >5 yr", n_tr_lin)
  ) +
  theme_paper(base_size = 10.5) +
  theme(
    legend.position = "bottom",
    panel.grid.major.y = element_blank()
  )

# Panel B: Real-world reality checks across held-out & external groups
# Use held-out LOCO scores for known cVDPV / iVDPV and full-model scores for external groups
sl_ext <- meta |> filter(as.character(poliovirus_classification) == "Sabin-like", !is.na(p_balanced))
env_ext <- meta |> filter(as.character(poliovirus_classification) == "VDPV", d_s >= 40, !is.na(p_balanced))
n_sl_ext <- nrow(sl_ext)
n_env_ext <- nrow(env_ext)
n_env_lin <- n_distinct(env_ext$vdpv_lineage_group[nzchar(replace_na(env_ext$vdpv_lineage_group, ""))])
pct_env_i <- round(100 * mean(env_ext$p_balanced < 0.5))

sl_lbl <- sprintf("Sabin-like (<VDPV cutoff)\n(external check, n = %s)", format(n_sl_ext, big.mark = ","))
env_lbl <- sprintf("Unlinked >5 yr VDPVs\n(external, n = %d; %d lineages)", n_env_ext, n_env_lin)

ext_groups <- bind_rows(
  tr |> filter(y == 1L, poliovirus_classification != "cVDPV-n") |>
    transmute(group = "Known cVDPV outbreaks\n(held-out, all types)", score = 100 * loco_p_balanced, cat = "cVDPV"),
  tr |> filter(poliovirus_classification == "cVDPV-n") |>
    transmute(group = "nOPV2-derived cVDPV-n\n(held-out, ~1 yr old)", score = 100 * loco_p_balanced, cat = "cVDPV-n"),
  sl_ext |>
    transmute(group = sl_lbl, score = 100 * p_balanced, cat = "Sabin-like"),
  tr |> filter(lineage_group_id == "PV1-USA-2005-1") |>
    transmute(group = "USA 2005 Amish spillover\n(iVDPV → brief spread)", score = 100 * loco_p_balanced, cat = "Spillover"),
  tr |> filter(y == 0L, lineage_group_id != "PV1-USA-2005-1") |>
    transmute(group = "Known iVDPV patients\n(held-out, all types)", score = 100 * loco_p_balanced, cat = "iVDPV"),
  env_ext |>
    transmute(group = env_lbl, score = 100 * p_balanced, cat = "Env iVDPV")
)

grp_order <- rev(c(
  "Known cVDPV outbreaks\n(held-out, all types)",
  "nOPV2-derived cVDPV-n\n(held-out, ~1 yr old)",
  sl_lbl,
  "USA 2005 Amish spillover\n(iVDPV → brief spread)",
  "Known iVDPV patients\n(held-out, all types)",
  env_lbl
))
ext_groups <- ext_groups |> mutate(group = factor(group, levels = grp_order))

# Downsample Sabin-like dots for crisp visual readability while computing exact medians on all 3,391
set.seed(42)
ext_dots <- ext_groups |>
  group_by(group) |>
  group_modify(~ if (nrow(.x) > 250L) dplyr::slice_sample(.x, n = 250L) else .x) |>
  ungroup()

ext_meds <- ext_groups |>
  group_by(group, cat) |>
  summarise(
    med = median(score, na.rm = TRUE),
    q25 = quantile(score, 0.25, na.rm = TRUE),
    q75 = quantile(score, 0.75, na.rm = TRUE),
    lbl = sprintf("Median: %d%%", round(med)),
    .groups = "drop"
  )

cat_cols <- c(
  "cVDPV" = COL_C,
  "cVDPV-n" = "#E91E63",
  "Sabin-like" = "#2E7D32",
  "Spillover" = "#7E57C2",
  "iVDPV" = COL_I,
  "Env iVDPV" = "#01579B"
)

p3_b <- ggplot() +
  annotate("rect", xmin = 33.3, xmax = 66.7, ymin = -Inf, ymax = Inf, fill = "#F1F5F9", alpha = 0.85) +
  geom_vline(xintercept = 50, linetype = "dashed", color = "#64748B", linewidth = 0.5) +
  geom_jitter(
    data = ext_dots, aes(x = score, y = group, color = cat),
    height = 0.18, width = 0, alpha = 0.26, size = 1.1
  ) +
  geom_errorbar(
    data = ext_meds, aes(y = group, xmin = q25, xmax = q75),
    orientation = "y", width = 0.22, color = "#111827", linewidth = 0.85
  ) +
  geom_point(
    data = ext_meds, aes(x = med, y = group, fill = cat),
    shape = 21, size = 3.2, color = "#111827", stroke = 0.8
  ) +
  geom_text(
    data = ext_meds, aes(x = 103, y = group, label = lbl),
    hjust = 0, size = 2.95, fontface = "bold", color = "#1F2933"
  ) +
  annotate("text", x = 16, y = 6.52, label = "← Likely iVDPV", size = 2.9, fontface = "bold", color = COL_I) +
  annotate("text", x = 50, y = 6.52, label = "Uncertain zone", size = 2.8, color = "#64748B") +
  annotate("text", x = 84, y = 6.52, label = "Likely cVDPV →", size = 2.9, fontface = "bold", color = COL_C) +
  scale_color_manual(values = cat_cols, guide = "none") +
  scale_fill_manual(values = cat_cols, guide = "none") +
  scale_x_continuous(breaks = seq(0, 100, by = 25), labels = function(x) paste0(x, "%"),
                     limits = c(-2, 122), expand = c(0.01, 0)) +
  coord_cartesian(ylim = c(0.5, 6.75)) +
  labs(
    x = "Sequence-only evidence score (0% = strongly iVDPV-like, 50% = neutral, 100% = strongly cVDPV-like)",
    y = NULL,
    title = "B. Real-world checks across held-out VDPVs, Sabin-like viruses, and unlinked sewage detections",
    subtitle = sprintf("Sabin-like sequences sit neutrally near 50%% (continuous below GPEI cutoff); %d%% of unlinked >5-year VDPVs score iVDPV-like", pct_env_i)
  ) +
  theme_paper(base_size = 10.5) +
  theme(panel.grid.major.y = element_blank())

fig3 <- p3_a / p3_b + plot_layout(heights = c(1.0, 1.18))
ggsave(file.path(out_dir, "Fig3_heldout_accuracy_and_external_checks.png"), fig3, width = 11.8, height = 8.8, dpi = 300)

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
res_t <- .nb_two_channel_llr_from_params(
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
# TABLES 1–3: Clean Plain-Language Main Tables (CSV + Formatted Markdown)
# ==============================================================================

# --- Table 1: Curated Dataset & Plain-Language VP1 Divergence Summary ---------
t1_train <- tr |>
  group_by(virus_type, classifier_class) |>
  summarise(
    group = sprintf("%s — %s", vt_labels[dplyr::first(as.character(virus_type))],
                    if_else(dplyr::first(classifier_class) == "cVDPV", "Outbreak (cVDPV)", "Chronic shedder (iVDPV)")),
    role = "Training & out-of-lineage CV",
    isolates = n(),
    episodes = as.character(n_distinct(lineage_group_id)),
    countries = n_distinct(country[nzchar(country)]),
    syn_med_iqr = sprintf("%.0f (%.0f–%.0f)", median(d_s), quantile(d_s, 0.25), quantile(d_s, 0.75)),
    approx_yrs = sprintf("~%.1f yr", median(d_s) / SYN_PER_YEAR),
    gk_med = sprintf("%.0f", median(gk_nonsynonymous_codons)),
    core_med_iqr = sprintf("%.0f (%.0f–%.0f)", median(core_nonsynonymous_codons),
                           quantile(core_nonsynonymous_codons, 0.25), quantile(core_nonsynonymous_codons, 0.75)),
    nag_med_iqr = sprintf("%.0f (%.0f–%.0f)", median(nag_nonsynonymous_codons),
                          quantile(nag_nonsynonymous_codons, 0.25), quantile(nag_nonsynonymous_codons, 0.75)),
    .groups = "drop"
  ) |>
  select(-virus_type, -classifier_class)

t1_ext <- bind_rows(
  meta |> filter(as.character(poliovirus_classification) == "Sabin-like", !is.na(d_s)) |>
    summarise(
      group = "Sabin-like (all 3 types, <VDPV cutoff)",
      role = "External early-divergence check",
      isolates = n(),
      episodes = "—",
      countries = n_distinct(country[nzchar(country)]),
      syn_med_iqr = sprintf("%.0f (%.0f–%.0f)", median(d_s), quantile(d_s, 0.25), quantile(d_s, 0.75)),
      approx_yrs = "<0.3 yr",
      gk_med = sprintf("%.0f", median(gk_nonsynonymous_codons)),
      core_med_iqr = sprintf("%.0f (%.0f–%.0f)", median(core_nonsynonymous_codons),
                             quantile(core_nonsynonymous_codons, 0.25), quantile(core_nonsynonymous_codons, 0.75)),
      nag_med_iqr = sprintf("%.0f (%.0f–%.0f)", median(nag_nonsynonymous_codons),
                            quantile(nag_nonsynonymous_codons, 0.25), quantile(nag_nonsynonymous_codons, 0.75))
    ),
  meta |> filter(as.character(poliovirus_classification) == "VDPV", d_s >= 40, !is.na(p_balanced)) |>
    summarise(
      group = "Unlinked long-term VDPVs (PV2/PV3, >40 syn, non-recomb)",
      role = "External chronic-shedder check",
      isolates = n(),
      episodes = as.character(n_distinct(vdpv_lineage_group[nzchar(replace_na(vdpv_lineage_group, ""))])),
      countries = n_distinct(country[nzchar(country)]),
      syn_med_iqr = sprintf("%.0f (%.0f–%.0f)", median(d_s), quantile(d_s, 0.25), quantile(d_s, 0.75)),
      approx_yrs = sprintf("~%.1f yr", median(d_s) / SYN_PER_YEAR),
      gk_med = sprintf("%.0f", median(gk_nonsynonymous_codons)),
      core_med_iqr = sprintf("%.0f (%.0f–%.0f)", median(core_nonsynonymous_codons),
                             quantile(core_nonsynonymous_codons, 0.25), quantile(core_nonsynonymous_codons, 0.75)),
      nag_med_iqr = sprintf("%.0f (%.0f–%.0f)", median(nag_nonsynonymous_codons),
                            quantile(nag_nonsynonymous_codons, 0.25), quantile(nag_nonsynonymous_codons, 0.75))
    ),
  vdpv_lin |> filter(!is_unresolved_anomaly) |>
    summarise(
      group = "All curated unclassified VDPV / VDPV-n (incl. 24 capsid recombs)",
      role = "Unclassified lineage attribution",
      isolates = sum(n_isolates_active),
      episodes = as.character(n()),
      countries = n_distinct(primary_country[nzchar(primary_country)]),
      syn_med_iqr = sprintf("%.0f (%.0f–%.0f)", median(d_s_median), quantile(d_s_median, 0.25), quantile(d_s_median, 0.75)),
      approx_yrs = sprintf("~%.1f yr", median(d_s_median) / SYN_PER_YEAR),
      gk_med = sprintf("%.0f", median(d_n_gk_median)),
      core_med_iqr = sprintf("%.0f (%.0f–%.0f)", median(d_n_core_median),
                             quantile(d_n_core_median, 0.25), quantile(d_n_core_median, 0.75)),
      nag_med_iqr = sprintf("%.0f (%.0f–%.0f)", median(d_n_nag_median),
                            quantile(d_n_nag_median, 0.25), quantile(d_n_nag_median, 0.75))
    )
)

table1 <- bind_rows(t1_train, t1_ext) |>
  dplyr::rename(
    `Virus Group` = group,
    `Role in Study` = role,
    `Isolates (n)` = isolates,
    `Independent Lineages` = episodes,
    `Countries` = countries,
    `Synonymous Changes, Median (IQR)` = syn_med_iqr,
    `Approx. Age` = approx_yrs,
    `Gatekeeper AA (Med)` = gk_med,
    `Core AA, Median (IQR)` = core_med_iqr,
    `N-Ag Loop AA, Median (IQR)` = nag_med_iqr
  )

write.csv(table1, file.path(out_dir, "Table1_dataset_and_vp1_divergence.csv"), row.names = FALSE)

# --- Table 2: Plain-Language Held-Out Triage Performance ----------------------
loco_ov <- art$loco_overall |> filter(model == "gen_vead044_nb_core_nag")
loco_ds <- art$loco_ds_binned |> filter(model == "gen_vead044_nb_core_nag")
chrono_m4 <- art$chronological_holdout |> filter(model == "gen_vead044_nb_core_nag")

t2_stages <- tr_stage |>
  mutate(ds_bin_key = case_when(
    d_s <= 5 ~ "0-5", d_s <= 10 ~ "6-10", d_s <= 20 ~ "11-20", d_s <= 40 ~ "21-40", TRUE ~ ">40"
  )) |>
  group_by(stage, ds_bin_key) |>
  summarise(
    isolates = n(),
    lineages = n_distinct(lineage_group_id),
    pct_called = round(100 * mean(outcome != "Uncertain (too early / <2:1 odds)"), 1),
    acc_called = round(100 * mean(outcome[outcome != "Uncertain (too early / <2:1 odds)"] == "Clear call (≥2:1 odds) & Correct"), 1),
    pct_uncert = round(100 * mean(outcome == "Uncertain (too early / <2:1 odds)"), 1),
    .groups = "drop"
  ) |>
  left_join(loco_ds |> select(ds_bin, auc_episode), by = c("ds_bin_key" = "ds_bin")) |>
  mutate(
    Section = "By evolutionary age",
    Stratum = gsub("\n", " ", as.character(stage)),
    AUC_ep = sprintf("%.2f", auc_episode)
  ) |>
  arrange(match(ds_bin_key, c("0-5", "6-10", "11-20", "21-40", ">40"))) |>
  select(Section, Stratum, Isolates = isolates, Lineages = lineages,
         `Clear Call (>=2:1)` = pct_called, `Accuracy When Called` = acc_called,
         `Flagged Uncertain` = pct_uncert, `Episode AUC` = AUC_ep)

t2_types <- map_dfr(c("PV1", "PV2", "PV3", "All"), function(sc) {
  sub <- if (sc == "All") tr_stage else tr_stage |> filter(as.character(virus_type) == sc)
  ov_row <- loco_ov |> filter(scope == sc)
  called <- sub$outcome != "Uncertain (too early / <2:1 odds)"
  tibble(
    Section = "By serotype",
    Stratum = if (sc == "All") "All serotypes combined" else if (sc == "PV3") "Type 3 (PV3)*" else vt_labels[[sc]],
    Isolates = nrow(sub),
    Lineages = n_distinct(sub$lineage_group_id),
    `Clear Call (>=2:1)` = round(100 * mean(called), 1),
    `Accuracy When Called` = round(100 * mean(sub$outcome[called] == "Clear call (≥2:1 odds) & Correct"), 1),
    `Flagged Uncertain` = round(100 * mean(!called), 1),
    `Episode AUC` = sprintf("%.2f", ov_row$auc_episode[[1L]])
  )
})

# External checks summary row
env_ood <- meta |> filter(as.character(poliovirus_classification) == "VDPV", d_s >= 40, !is.na(p_balanced))
env_ood_lin <- n_distinct(env_ood$vdpv_lineage_group[nzchar(replace_na(env_ood$vdpv_lineage_group, ""))])
t2_ext <- tibble(
  Section = "External & forward checks",
  Stratum = c(
    "Forward time split (new lineages > 2016)",
    "Unlinked long-term VDPVs (>5 yr, non-recomb)"
  ),
  Isolates = c(chrono_m4$n_test_iso[[1L]], nrow(env_ood)),
  Lineages = c(chrono_m4$n_test_grp_c[[1L]] + chrono_m4$n_test_grp_i[[1L]], env_ood_lin),
  `Clear Call (>=2:1)` = c(NA_real_, round(100 * mean(env_ood$p_balanced <= 1/3 | env_ood$p_balanced >= 2/3), 1)),
  `Accuracy When Called` = c(NA_real_, round(100 * mean(env_ood$p_balanced <= 1/3) / mean(env_ood$p_balanced <= 1/3 | env_ood$p_balanced >= 2/3), 1)),
  `Flagged Uncertain` = c(NA_real_, round(100 * mean(env_ood$p_balanced > 1/3 & env_ood$p_balanced < 2/3), 1)),
  `Episode AUC` = c(sprintf("%.2f", chrono_m4$auc_episode[[1L]]), sprintf("%d%% iVDPV-like", round(100 * mean(env_ood$p_balanced < 0.5))))
)

table2 <- bind_rows(t2_stages, t2_types, t2_ext) |>
  mutate(
    `Clear Call (>=2:1)` = ifelse(is.na(`Clear Call (>=2:1)`), "—", paste0(`Clear Call (>=2:1)`, "%")),
    `Accuracy When Called` = ifelse(is.na(`Accuracy When Called`), "—", paste0(`Accuracy When Called`, "%")),
    `Flagged Uncertain` = ifelse(is.na(`Flagged Uncertain`), "—", paste0(`Flagged Uncertain`, "%")),
    Lineages = ifelse(is.na(Lineages), "—", as.character(Lineages))
  )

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

canon_vdpv <- vdpv_lin |> filter(!is_unresolved_anomaly)
table4 <- canon_vdpv |>
  count(virus_type, attribution_tier, name = "n_lin") |>
  pivot_wider(names_from = virus_type, values_from = n_lin, values_fill = 0L) |>
  arrange(match(as.character(attribution_tier), VDPV_TIER_LEVELS)) |>
  mutate(
    Total = PV1 + PV2 + PV3,
    Share = sprintf("%.1f%%", 100 * Total / sum(Total))
  ) |>
  dplyr::rename(`Attribution Tier (Lineage Median)` = attribution_tier)

write.csv(table4, file.path(out_dir, "Table4_unclassified_vdpv_attribution.csv"), row.names = FALSE)

# Dynamic 21-40 syn error attribution for footnote accuracy
err_21_40 <- tr_stage |> filter(d_s > 20, d_s <= 40, outcome == "Clear call (≥2:1 odds) & Incorrect")
pct_jis_err <- if (nrow(err_21_40) > 0L) round(100 * mean(err_21_40$lineage_group_id == "PV2-NIE-JIS-1")) else 0

# --- Write formatted Markdown tables document (paper_tables.md) ---------------
df_to_md <- function(df) {
  hdr <- paste0("| ", paste(names(df), collapse = " | "), " |")
  sep <- paste0("| ", paste(rep("---", ncol(df)), collapse = " | "), " |")
  rows <- apply(df, 1L, function(r) paste0("| ", paste(as.character(r), collapse = " | "), " |"))
  c(hdr, sep, rows)
}

md_lines <- c(
  "# Main Paper Tables (Plain-Language Epidemiological & Virological Edition)",
  "",
  sprintf("All tables summarize the promoted v2.1 two-channel VP1 classifier (`enterovirus-genbank-curated` Release %s; %s active training isolates across %d curated outbreaks/patients, plus %d canonical unclassified VDPV/VDPV-n lineages) without statistical modeling jargon.",
          art$source_manifest$release_version %||% "5.5.0",
          format(n_tr_iso, big.mark = ","), n_tr_lin, nrow(canon_vdpv)),
  "",
  "## Table 1. Global Curated Poliovirus VP1 Dataset and Observed Amino-Acid Divergence by Capsid Region",
  "",
  df_to_md(table1),
  "",
  sprintf("*Notes: Approximate age assumes ~8 synonymous VP1 codon changes per year (~1%% VP1 nucleotide divergence/year; Kew et al. 2005, Jorba et al. 2008). Gatekeepers are literature-anchored Sabin attenuation/suppressor codons (PV1: 88, 90, 99, 106; PV2: 143; PV3: 6, 54). Surface N-Ag loops are aligned across serotypes via `POLIO_unified` (N-Ag1, N-Ag2, N-Ag3a minus gatekeepers; ~28–31 codons); Structural Core is all remaining VP1 codons (~267–270 codons). Training isolates exclude %d confirmed same-isolate/re-sequencing technical replicates (`REP-*`, `TECH-*`, and `ISO-*` twins within ≤2 nt). Unclassified VDPV/VDPV-n totals exclude 14 technical replicates and 1 upstream unresolved deposit-swap anomaly (`KX162715`).*", n_tr_dedup),
  "",
  "## Table 2. Out-of-Sample Triage Performance on Unseen Outbreaks and Chronic-Shedder Patients",
  "",
  df_to_md(table2),
  "",
  sprintf("*Notes: Evaluated strictly via leave-one-lineage-out cross-validation across all %d curated training lineages (each held-out outbreak or patient is completely unseen during training). A 'Clear Call' requires at least 2:1 sequence odds (≤33%% or ≥67%% balanced score); isolates inside 33–67%% are explicitly flagged 'Uncertain' so field teams are not overconfident on young detections. \\*Type 3 includes only %d independent curated cVDPV3 outbreaks and %d iVDPV3 patients and is explicitly annotated as limited reference support. In the 21–40 synonymous bin, %d%% of incorrect calls stem from a single unusually substituted West African cVDPV2 lineage (`PV2-NIE-JIS-1`), which still remains cVDPV-favored once combined with the Type 2 GPEI baseline prior (86%%).*",
          n_tr_lin, n_pv3_c_lin, n_pv3_i_lin, pct_jis_err),
  "",
  "## Table 3. Practical Surveillance Triage Reference: Combining VP1 Sequence Signal with Epidemiological Context",
  "",
  df_to_md(table3),
  "",
  "*Notes: Baseline setting priors are derived from published 2016–mid-2024 GPEI cVDPV emergence counts (Bigouette et al. MMWR 2023; Namageyo-Funa et al. MMWR 2024; Peak et al. Vaccines 2024) and the WHO Global iVDPV Registry (Estívariz et al. Pathogens 2024): PV2 98/114 (86%), PV1 12/33 (36%), PV3 4/34 (12%). The sequence score is strictly directional evidence conditional on synonymous divergence and should be integrated with field epidemiology, vaccination coverage, and surveillance context rather than used as a standalone trigger to stand down outbreak response.*",
  "",
  sprintf("## Table 4. Lineage-Level Classification of Historically Unclassified VDPV / VDPV-n Detections (n = %d Lineages)", nrow(canon_vdpv)),
  "",
  df_to_md(table4),
  "",
  sprintf("*Notes: Summarizes all %d canonical curated unclassified `VDPV` / `VDPV-n` lineages (`%d` active complete-VP1 isolates after deduplicating 14 technical replicates; excludes 1 upstream unresolved anomaly `KX162715`). Twenty-four lineages (23/38 PV3 = `S3/S2` 3'-VP1 crossovers + 1 PV2 `S2/S3` penta-recombinant `PV2-CHN-1997-1`) are gated out by our sequence-level intertypic capsid recombination QC screen (`qc_fail_vp1_capsid_recombinant`), preventing 17 false `cVDPV` alarms on predominantly Sabin-like recombinants. Among non-recombinant lineages (`n = %d`), all 6 classic European/Israeli long-term chronic sewage shedders score Strong `iVDPV`-like (0–9%%), while the documented Russian orphanage transmission cluster (`PV3-RUS-2014-1`) and Peru 1983 (`PV2-PER-1983-1`) score `cVDPV`-like (79%% and 97%%). Full lineage-by-lineage details appear in `analyses/vdpv-classification/vdpv_classification_summary.md`.*",
          nrow(canon_vdpv), sum(canon_vdpv$n_isolates_active), sum(!canon_vdpv$is_vp1_capsid_recombinant))
)

writeLines(md_lines, file.path(out_dir, "paper_tables.md"))
cat("Successfully generated 5 main paper figures and 4 main tables in:", out_dir, "\n")
