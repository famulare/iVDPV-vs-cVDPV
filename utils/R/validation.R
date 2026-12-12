suppressPackageStartupMessages({
  library(tidyverse)
  library(lubridate)
})

# Grouped cross-validation, chronological holdout, operational triage evaluation,
# and structural/OOD audit harness for the v2 iVDPV-vs-cVDPV classifier.
#
# Design contract:
#   - Pluggable lineage grouping via `attach_lineage_groups()`: consumes curated
#     emergence/patient lineage IDs from `enterovirus-genbank-curated` once
#     available (famulare/enterovirus-genbank-curated#9), and falls back cleanly
#     to clearly labeled provisional sequence+study groups for prototyping.
#   - Every model evaluated through `run_loco_cv()` or `run_chronological_holdout()`
#     implements `fit(train_df)` and `predict(fit_obj, newdata)` returning a tibble
#     with `llr`, `llr_se`, `llr_lo`, `llr_hi`, `p_balanced`, `p_lo`, `p_hi`, and
#     `support_flag`. All tuning/calibration occurs strictly inside training folds.

# --- 1. Reference feature preparation with gatekeeper split ------------------

load_v2_curated_metadata <- function(project_dir = getwd(),
                                     data_dir = file.path("data", "curated"),
                                     min_vp1_coverage = 0.95,
                                     allow_frameshift = FALSE,
                                     allow_internal_stop = FALSE) {
  meta_path <- file.path(project_dir, data_dir, "poliovirus_vp1_metadata.tsv.gz")
  if (!file.exists(meta_path)) stop("Curated metadata not found: ", meta_path)

  retained <- c("Sabin-like", "nOPV", "nOPV-L", "VDPV", "VDPV-n", "iVDPV", "cVDPV", "cVDPV-n", "wild")
  raw <- readr::read_tsv(
    meta_path,
    col_types = readr::cols(.default = readr::col_character()),
    na = character(),
    show_col_types = FALSE
  ) |>
    mutate(
      sequence_length_nt = as.integer(sequence_length_nt),
      vp1_ref_nt = as.integer(vp1_ref_nt),
      vp1_non_gap_nt = as.integer(vp1_non_gap_nt),
      vp1_acgt_nt = as.integer(vp1_acgt_nt),
      vp1_ambig_nt = as.integer(vp1_ambig_nt),
      vp1_coverage_frac = as.numeric(vp1_coverage_frac),
      vp1_internal_del_nt = as.integer(vp1_internal_del_nt),
      vp1_internal_del_events = as.integer(vp1_internal_del_events),
      vp1_internal_del_codons = as.integer(vp1_internal_del_codons),
      engineered_or_construct = engineered_or_construct == "TRUE",
      is_sabin_reference = is_sabin_reference == "TRUE",
      vp1_has_frameshift = vp1_has_frameshift == "TRUE",
      vp1_has_misphased_gap = vp1_has_misphased_gap == "TRUE",
      vp1_has_internal_stop = vp1_has_internal_stop == "TRUE"
    ) |>
    filter(
      virus_type %in% c("PV1", "PV2", "PV3"),
      curation_status == "vouched",
      !engineered_or_construct,
      !is_sabin_reference,
      poliovirus_classification %in% retained,
      vp1_coverage_frac >= min_vp1_coverage
    )

  if (!allow_frameshift) raw <- raw |> filter(!vp1_has_frameshift)
  if (!allow_internal_stop) raw <- raw |> filter(!vp1_has_internal_stop)

  raw |>
    mutate(
      classifier_class = case_when(
        poliovirus_classification %in% c("cVDPV", "cVDPV-n") ~ "cVDPV",
        poliovirus_classification == "iVDPV" ~ "iVDPV",
        TRUE ~ NA_character_
      )
    )
}

parse_collection_year <- function(collection_date, collection_year_earliest = NULL) {
  d <- as.character(collection_date)
  yr_str <- ifelse(grepl("^[0-9]{4}", d), substr(d, 1L, 4L), NA_character_)
  yr <- suppressWarnings(as.integer(yr_str))
  if (!is.null(collection_year_earliest)) {
    fallback <- suppressWarnings(as.integer(as.character(collection_year_earliest)))
    yr <- ifelse(is.na(yr), fallback, yr)
  }
  yr
}

parse_collection_sort_date <- function(collection_date, collection_year_earliest = NULL) {
  d <- trimws(as.character(collection_date))
  # Normalize YYYY -> YYYY-07-01, YYYY-MM -> YYYY-MM-15 for deterministic earliest-date ordering
  norm <- case_when(
    grepl("^[0-9]{4}-[0-9]{2}-[0-9]{2}$", d) ~ d,
    grepl("^[0-9]{4}-[0-9]{2}$", d) ~ paste0(d, "-15"),
    grepl("^[0-9]{4}$", d) ~ paste0(d, "-07-01"),
    TRUE ~ NA_character_
  )
  out <- suppressWarnings(as.Date(norm))
  if (!is.null(collection_year_earliest)) {
    fb_yr <- suppressWarnings(as.integer(as.character(collection_year_earliest)))
    fb_dt <- suppressWarnings(as.Date(ifelse(!is.na(fb_yr), paste0(fb_yr, "-07-01"), NA_character_)))
    out <- if_else(is.na(out), fb_dt, out)
  }
  out
}

prepare_v2_reference_table <- function(meta,
                                       gatekeeper_tier = c("primary", "expanded", "none"),
                                       project_dir = getwd(),
                                       data_dir = file.path("data", "curated"),
                                       reference_dir = file.path("data", "reference")) {
  gatekeeper_tier <- match.arg(gatekeeper_tier)
  gk_catalog <- if (gatekeeper_tier == "none") {
    NULL
  } else {
    validate_vp1_gatekeeper_catalog(
      project_dir = project_dir,
      data_dir = data_dir,
      reference_dir = reference_dir
    )
  }
  msa_map <- validate_vp1_msa_codon_map(
    project_dir = project_dir,
    data_dir = data_dir,
    reference_dir = reference_dir
  )

  div_cols <- c(
    "comparable_nt", "comparable_codons", "indel_codons", "indel_events",
    "internal_del_nt", "has_frameshift", "assessable_codons",
    "synonymous_codons", "nonsynonymous_sub_codons", "nonsynonymous_codons",
    "gk_total_codons", "gk_assessable_codons", "gk_nonsynonymous_codons",
    "bg_total_codons", "bg_assessable_codons", "bg_nonsynonymous_codons",
    "bg_exposure", "nag_total_codons", "nag_assessable_codons",
    "nag_nonsynonymous_codons", "nag_exposure", "core_total_codons",
    "core_assessable_codons", "core_nonsynonymous_codons", "core_exposure",
    "syn_nt_diffs", "gk_nt_diffs", "bg_nt_diffs", "nag_nt_diffs", "core_nt_diffs",
    "nt_substitutions", "nt_diff", "d_n", "d_s",
    "d_n_gk", "d_n_bg", "d_n_nag", "d_n_core", "d_total", "d_n_rate", "d_s_rate",
    "vdpv_nt_thresh", "is_epi_subthreshold", "y_min_bg", "y_min_core",
    "vp1_is_intertypic_recombinant", "vp1_recomb_partner",
    "vp1_recomb_msa_start_codon", "vp1_recomb_msa_end_codon",
    "vp1_recomb_nt_gain", "vp1_recomb_seg_own_mm",
    "vp1_recomb_seg_other_mm", "vp1_recomb_residual_nt"
  )

  base_meta <- meta |>
    select(-any_of(c(div_cols, "aligned_vp1", "aligned_vp1_id")))

  serotypes <- intersect(c("PV1", "PV2", "PV3"), unique(as.character(base_meta$virus_type)))
  ref_msa <- build_sabin_msa_reference_matrix(
    msa_map = msa_map,
    project_dir = project_dir,
    data_dir = data_dir,
    reference_dir = reference_dir
  )

  recomputed <- map_dfr(serotypes, function(vt) {
    sub <- base_meta |> filter(as.character(virus_type) == vt)
    fasta_path <- file.path(project_dir, data_dir, sprintf("%s_vp1.fasta.gz", vt))
    seqs <- read_fasta_sequences(fasta_path)
    ref_acc <- unname(sabin_ref_accession[[vt]])
    ref_nt <- unname(seqs[[ref_acc]])
    gk_codons <- vp1_gatekeeper_codons(
      serotype = vt,
      tier = gatekeeper_tier,
      catalog = gk_catalog,
      project_dir = project_dir,
      reference_dir = reference_dir
    )
    nag_codons <- vp1_nag_codons(
      serotype = vt,
      msa_map = msa_map,
      project_dir = project_dir,
      reference_dir = reference_dir
    )
    q_seqs <- seqs[sub$accession]
    div_tbl <- codon_divergence_table(
      ref_nt, q_seqs,
      gatekeeper_codons = gk_codons,
      nag_codons = nag_codons
    )

    non_wild_acc <- sub$accession[as.character(sub$poliovirus_classification) != "wild"]
    recomb_tbl <- detect_vp1_intertypic_recombinant_table(
      query_seqs = seqs[non_wild_acc],
      serotype = vt,
      ref_msa = ref_msa,
      msa_map = msa_map
    )

    # Exact aligned VP1 string ID within serotype (detects exact duplicates cleanly)
    vp1_str <- unname(q_seqs)
    uniq_str <- unique(vp1_str)
    vp1_id <- paste0(vt, "_VP1_", match(vp1_str, uniq_str))

    sub |>
      left_join(div_tbl, by = "accession") |>
      left_join(recomb_tbl, by = "accession") |>
      mutate(
        vp1_is_intertypic_recombinant = replace_na(vp1_is_intertypic_recombinant, FALSE),
        aligned_vp1_id = vp1_id,
        gatekeeper_tier = gatekeeper_tier
      )
  })

  recomputed |>
    mutate(
      virus_type = factor(as.character(virus_type), levels = c("PV1", "PV2", "PV3")),
      collection_year_num = parse_collection_year(collection_date, collection_year_earliest),
      collection_sort_date = parse_collection_sort_date(collection_date, collection_year_earliest),
      ds_bin = cut(
        d_s,
        breaks = c(-Inf, 5, 10, 20, 40, Inf),
        labels = c("0-5", "6-10", "11-20", "21-40", ">40"),
        right = TRUE
      ),
      ds_epoch = as.integer(floor(pmax(d_s, 0) / 5)),
      # Exact GPEI VDPV-definition left-truncation floors for the observation model:
      #   - Rows admitted via epidemiological linkage below the GPEI nt cutoff
      #     (syn_nt_diffs + gk_nt_diffs + bg_nt_diffs < T_s) are uncensored (y_min = 0).
      #   - Rows clearing the GPEI VDPV threshold carry the exact minimum background
      #     (or core) nonsynonymous codon count required to clear T_s given observed
      #     synonymous, gatekeeper, and multi-nt extra differences.
      vdpv_nt_thresh = unname(vdpv_nt_threshold[as.character(virus_type)]),
      .obs_nt_sum = syn_nt_diffs + gk_nt_diffs + bg_nt_diffs,
      is_epi_subthreshold = !is.na(.obs_nt_sum) & (.obs_nt_sum < vdpv_nt_thresh),
      .bg_extra_nt = pmax(bg_nt_diffs - bg_nonsynonymous_codons, 0L),
      .core_extra_nt = pmax(core_nt_diffs - core_nonsynonymous_codons, 0L),
      y_min_bg = if_else(
        is_epi_subthreshold,
        0L,
        pmax(0L, as.integer(vdpv_nt_thresh - syn_nt_diffs - gk_nt_diffs - .bg_extra_nt))
      ),
      y_min_core = if_else(
        is_epi_subthreshold,
        0L,
        pmax(0L, as.integer(vdpv_nt_thresh - syn_nt_diffs - gk_nt_diffs - nag_nt_diffs - .core_extra_nt))
      ),
      y = case_when(
        as.character(classifier_class) == "cVDPV" ~ 1L,
        as.character(classifier_class) == "iVDPV" ~ 0L,
        TRUE ~ NA_integer_
      )
    ) |>
    select(-.obs_nt_sum, -.bg_extra_nt, -.core_extra_nt)
}

# --- 2. Pluggable lineage / patient grouping interface -----------------------

.connected_components <- function(adj_mat) {
  n <- nrow(adj_mat)
  comp <- integer(n)
  cid <- 0L
  for (i in seq_len(n)) {
    if (comp[[i]] == 0L) {
      cid <- cid + 1L
      queue <- i
      comp[[i]] <- cid
      head_idx <- 1L
      while (head_idx <= length(queue)) {
        u <- queue[[head_idx]]
        head_idx <- head_idx + 1L
        nbrs <- which(adj_mat[u, ] & comp == 0L)
        if (length(nbrs) > 0L) {
          comp[nbrs] <- cid
          queue <- c(queue, nbrs)
        }
      }
    }
  }
  comp
}

build_provisional_lineage_groups <- function(df,
                                             project_dir = getwd(),
                                             data_dir = file.path("data", "curated"),
                                             syn_p_thresh = 1e-6,
                                             syn_overlap_min = 0.35,
                                             syn_min_shared = 3L,
                                             syn_leff = 200L,
                                             close_same_country_nt = 6L) {
  # Clearly provisional grouping used ONLY until curated emergence/patient IDs
  # arrive from famulare/enterovirus-genbank-curated#9.
  # Guarantees:
  #   1. Identical aligned VP1 strings (including cross-class Amish EF682343/EF682352)
  #      always share the same provisional lineage group.
  #   2. Ancestor-descendant longitudinal chronic shedders link via hypergeometric
  #      shared derived synonymous-codon overlap without birthday-paradox chaining.
  #   3. Strict mode additionally unions same (non-empty reference_title, country)
  #      so zero study-level leakage occurs in conservative stress tests.
  serotypes <- intersect(c("PV1", "PV2", "PV3"), unique(as.character(df$virus_type)))

  grouped <- map_dfr(serotypes, function(vt) {
    sub <- df |> filter(as.character(virus_type) == vt)
    n <- nrow(sub)
    if (n == 0L) return(tibble())
    if (n == 1L) {
      return(tibble(
        accession = sub$accession,
        provisional_lineage_id = paste0("PROV_LIN_", vt, "_1"),
        provisional_strict_group_id = paste0("PROV_STRICT_", vt, "_1")
      ))
    }

    seqs <- read_fasta_sequences(file.path(project_dir, data_dir, sprintf("%s_vp1.fasta.gz", vt)))
    ref_chr <- split_chars(unname(seqs[[sabin_ref_accession[[vt]]]]))
    mat <- do.call(rbind, strsplit(unname(seqs[sub$accession]), "", fixed = TRUE))
    vp1_codons <- ncol(mat) %/% 3L
    ref_cod <- vapply(seq_len(vp1_codons), function(k) {
      paste0(ref_chr[(3L * k - 2L):(3L * k)], collapse = "")
    }, character(1L))
    ref_aa <- unname(.CODON_TABLE[ref_cod])

    syn_mat <- matrix("", nrow = n, ncol = vp1_codons)
    for (k in seq_len(vp1_codons)) {
      cods <- paste0(mat[, 3L * k - 2L], mat[, 3L * k - 1L], mat[, 3L * k])
      aa <- unname(.CODON_TABLE[cods])
      is_syn_der <- !is.na(aa) & (aa == ref_aa[[k]]) & (cods != ref_cod[[k]])
      syn_mat[is_syn_der, k] <- cods[is_syn_der]
    }
    ds_int <- rowSums(syn_mat != "")

    shared_syn <- matrix(0L, n, n)
    for (k in seq_len(vp1_codons)) {
      vals <- syn_mat[, k]
      uniq_v <- unique(vals[vals != ""])
      for (v in uniq_v) {
        idx <- which(vals == v)
        if (length(idx) > 1L) shared_syn[idx, idx] <- shared_syn[idx, idx] + 1L
      }
    }
    diag(shared_syn) <- 0L

    is_acgt <- matrix(as.numeric(mat %in% .UNAMBIGUOUS_BASES), nrow = n)
    both_acgt <- is_acgt %*% t(is_acgt)
    same_b <- matrix(0, n, n)
    for (b in .UNAMBIGUOUS_BASES) {
      M <- matrix(as.numeric(mat == b), nrow = n)
      same_b <- same_b + (M %*% t(M))
    }
    pw_nt <- both_acgt - same_b
    diag(pw_nt) <- 0

    same_vp1 <- outer(sub$aligned_vp1_id, sub$aligned_vp1_id, "==")
    diag(same_vp1) <- FALSE

    adj_lin <- same_vp1
    for (i in seq_len(n - 1L)) {
      j <- (i + 1L):n
      sh <- shared_syn[i, j]
      pvals <- rep(1, length(j))
      cand <- which(sh >= syn_min_shared)
      if (length(cand) > 0L) {
        jj <- j[cand]
        pvals[cand] <- stats::phyper(
          q = sh[cand] - 1L,
          m = pmin(ds_int[[i]], syn_leff),
          n = pmax(syn_leff - ds_int[[i]], 1L),
          k = pmin(ds_int[jj], syn_leff),
          lower.tail = FALSE
        )
      }
      ovl <- sh / pmax(pmin(ds_int[[i]], ds_int[j]), 1)
      same_cty <- (sub$country[[i]] != "") & (sub$country[[i]] == sub$country[j])
      hit <- ((pvals < syn_p_thresh) & (ovl >= syn_overlap_min)) |
        (same_cty & (pw_nt[i, j] <= close_same_country_nt) & (sh >= 2L))
      if (any(hit)) {
        adj_lin[i, j[hit]] <- TRUE
        adj_lin[j[hit], i] <- TRUE
      }
    }

    same_ref <- outer(sub$reference_title, sub$reference_title, "==") &
      outer(sub$reference_title != "", sub$reference_title != "", "&")
    same_cty_exact <- outer(sub$country, sub$country, "==")
    adj_strict <- adj_lin | (same_ref & same_cty_exact)

    tibble(
      accession = sub$accession,
      provisional_lineage_id = paste0("PROV_LIN_", vt, "_", .connected_components(adj_lin)),
      provisional_strict_group_id = paste0("PROV_STRICT_", vt, "_", .connected_components(adj_strict))
    )
  })

  # Identify provisional specimen/timepoint keys & obvious platform technical replicates
  # (e.g., French Guiana PQ467716/PQ467718 differing only by `_nanopore` suffix,
  # and Guo et al. per-day clone names `Day115-9` -> `Day115`).
  df |>
    left_join(grouped, by = "accession") |>
    mutate(
      .iso_clean = trimws(as.character(isolate_name)),
      .iso_no_platform = sub("_(nanopore|illumina|minion|ont)$", "", .iso_clean, ignore.case = TRUE),
      .iso_no_platform = sub("_+$", "", .iso_no_platform),
      .iso_day_stem = if_else(
        grepl("^Day[0-9]+-[0-9]+$", .iso_no_platform),
        sub("-[0-9]+$", "", .iso_no_platform),
        .iso_no_platform
      ),
      provisional_specimen_id = case_when(
        nzchar(.iso_day_stem) ~ paste0(provisional_strict_group_id, "::", .iso_day_stem),
        nzchar(collection_date) ~ paste0(provisional_strict_group_id, "::date_", collection_date),
        TRUE ~ paste0(provisional_strict_group_id, "::epoch_", ds_epoch)
      ),
      .tech_rep_key = if_else(
        nzchar(.iso_no_platform) & grepl("_(nanopore|illumina|minion|ont)$|_+$", .iso_clean, ignore.case = TRUE),
        paste0(provisional_strict_group_id, "::", .iso_no_platform),
        accession
      )
    ) |>
    group_by(.tech_rep_key) |>
    mutate(
      is_technical_replicate = row_number() > 1L
    ) |>
    ungroup() |>
    select(-.iso_clean, -.iso_no_platform, -.iso_day_stem, -.tech_rep_key)
}

.flag_curated_technical_replicates <- function(df,
                                               project_dir = getwd(),
                                               data_dir = file.path("data", "curated"),
                                               iso_max_nt_diff = 2L) {
  # Flag confirmed same-specimen / same-isolate technical re-sequencing twins:
  #   - `REP-*` in `specimen_replicate_group` (e.g., French Guiana Illumina/Nanopore pair).
  #   - `ISO-*` in `specimen_replicate_group` ONLY when pairwise unambiguous VP1 distance
  #     to the kept representative is <= iso_max_nt_diff (2 nt). This deduplicates genuine
  #     same-isolate re-sequencing twins (e.g., Hispaniola AF405607-35 vs AF405662-90 and
  #     Nigeria/Chad KX162* NGS vs JX27*/KP143* VP1 twins) while protecting against upstream
  #     `strain_name` collisions (e.g., generic `strain_name == "cVDPV"` or AFP vs ENV pairs)
  #     and distinct co-circulating intrahost variants sharing an `isolate_name`.
  n <- nrow(df)
  is_rep <- rep(FALSE, n)

  if (!"specimen_replicate_group" %in% names(df)) {
    # Regex fallback when specimen_replicate_group column is absent
    iso_clean <- trimws(as.character(df$isolate_name))
    iso_base <- sub("_+$", "", sub("_(nanopore|illumina|minion|ont)$", "", iso_clean, ignore.case = TRUE))
    key <- ifelse(
      nzchar(iso_base) & grepl("_(nanopore|illumina|minion|ont)$|_+$", iso_clean, ignore.case = TRUE),
      paste0(df$lineage_group_id, "::", iso_base),
      df$accession
    )
    return(duplicated(key))
  }

  sg <- trimws(as.character(df$specimen_replicate_group))
  scope_rank <- case_when(
    df$sequence_scope == "complete_genome" ~ 1L,
    df$sequence_scope == "capsid" ~ 2L,
    df$sequence_scope == "vp1_complete" ~ 3L,
    TRUE ~ 4L
  )
  acgt_n <- if ("vp1_acgt_nt" %in% names(df)) as.integer(df$vp1_acgt_nt) else rep(900L, n)

  # Load aligned VP1 strings lazily only for serotypes that have multi-row ISO-* groups.
  # Both `REP-*` (same-specimen platform replicates) and `TECH-*` (confirmed same-isolate
  # VP1/complete-genome re-sequencing twins in curated Release 5.5.0+) deduplicate directly,
  # retaining the highest-scope / most-complete sequence.
  multi_sgs <- names(which(table(sg[nzchar(sg)]) >= 2L))
  iso_sgs <- multi_sgs[grepl("^ISO-", multi_sgs)]
  rep_sgs <- multi_sgs[grepl("^(REP|TECH)-", multi_sgs)]

  for (g in rep_sgs) {
    idx <- which(sg == g)
    ord <- idx[order(scope_rank[idx], -acgt_n[idx], df$accession[idx])]
    if (length(ord) >= 2L) is_rep[ord[-1L]] <- TRUE
  }

  if (length(iso_sgs) > 0L) {
    serotypes_needed <- unique(as.character(df$virus_type[sg %in% iso_sgs]))
    seqs_by_vt <- map(serotypes_needed, function(vt) {
      read_fasta_sequences(file.path(project_dir, data_dir, sprintf("%s_vp1.fasta.gz", vt)))
    }) |> set_names(serotypes_needed)

    vp1_nt_diff <- function(s1, s2) {
      c1 <- split_chars(s1); c2 <- split_chars(s2)
      valid <- (c1 %in% .UNAMBIGUOUS_BASES) & (c2 %in% .UNAMBIGUOUS_BASES)
      sum(valid & (c1 != c2))
    }

    for (g in iso_sgs) {
      idx <- which(sg == g)
      ord <- idx[order(scope_rank[idx], -acgt_n[idx], df$accession[idx])]
      vt <- as.character(df$virus_type[[ord[[1L]]]])
      seqs <- seqs_by_vt[[vt]]
      kept <- ord[[1L]]
      for (cand in ord[-1L]) {
        s_cand <- unname(seqs[[df$accession[[cand]]]])
        d_min <- min(vapply(kept, function(k_idx) {
          vp1_nt_diff(s_cand, unname(seqs[[df$accession[[k_idx]]]]))
        }, integer(1L)))
        if (d_min <= iso_max_nt_diff) {
          is_rep[[cand]] <- TRUE
        } else {
          kept <- c(kept, cand)
        }
      }
    }
  }

  is_rep
}

attach_lineage_groups <- function(df,
                                  group_col = NULL,
                                  specimen_col = NULL,
                                  provisional_mode = c("strict", "lineage"),
                                  project_dir = getwd(),
                                  data_dir = file.path("data", "curated")) {
  provisional_mode <- match.arg(provisional_mode)

  # Auto-detect curated emergence/lineage column if caller did not specify one
  curated_candidates <- c("vdpv_lineage_group", "emergence_group_id", "lineage_group_id", "vdpv_lineage_id")
  if (is.null(group_col)) {
    present <- intersect(curated_candidates, names(df))
    if (length(present) > 0L) group_col <- present[[1L]]
  }

  if (!is.null(group_col) && group_col %in% names(df)) {
    out <- df |>
      mutate(
        lineage_group_id = trimws(as.character(.data[[group_col]])),
        grouping_source = paste0("curated:", group_col)
      )
    if (any(is.na(out$lineage_group_id) | !nzchar(out$lineage_group_id))) {
      n_bad <- sum(is.na(out$lineage_group_id) | !nzchar(out$lineage_group_id))
      stop("Curated group column '", group_col, "' contains ", n_bad, " missing/blank values.")
    }
    tech_rep <- .flag_curated_technical_replicates(out, project_dir = project_dir, data_dir = data_dir)
    if (!is.null(specimen_col) && specimen_col %in% names(out)) {
      out <- out |>
        mutate(
          specimen_group_id = as.character(.data[[specimen_col]]),
          is_technical_replicate = tech_rep
        )
    } else if ("specimen_replicate_group" %in% names(out)) {
      out <- out |>
        mutate(
          specimen_group_id = if_else(
            nzchar(specimen_replicate_group) & grepl("^CLONE-", specimen_replicate_group),
            specimen_replicate_group,
            paste0(lineage_group_id, "::epoch_", ds_epoch)
          ),
          is_technical_replicate = tech_rep
        )
    } else {
      out <- out |>
        mutate(
          specimen_group_id = paste0(lineage_group_id, "::epoch_", ds_epoch),
          is_technical_replicate = tech_rep
        )
    }
  } else {
    prov <- build_provisional_lineage_groups(df, project_dir = project_dir, data_dir = data_dir)
    chosen_col <- if (provisional_mode == "strict") "provisional_strict_group_id" else "provisional_lineage_id"
    out <- prov |>
      mutate(
        lineage_group_id = .data[[chosen_col]],
        specimen_group_id = provisional_specimen_id,
        grouping_source = paste0("provisional:", provisional_mode)
      )
  }

  # Attach epoch-nested cluster weights computed ONLY over non-replicate records
  # (technical replicates receive weight 0 so every (lineage_group_id, class) sums
  # to exactly 1.0 after deduplication).
  # Weights sum to N_clusters (NOT N_isolates!) so REML/AIC/SEs reflect the
  # true cluster count rather than inflated clonal counts.
  out |>
    mutate(.active = !is_technical_replicate) |>
    group_by(virus_type, classifier_class, lineage_group_id, ds_epoch) |>
    mutate(.n_in_epoch = sum(.active)) |>
    ungroup() |>
    group_by(virus_type, classifier_class, lineage_group_id) |>
    mutate(
      .n_in_group = sum(.active),
      .n_epochs = n_distinct(ds_epoch[.active]),
      w_cluster_flat = if_else(.active & .n_in_group > 0L, 1 / .n_in_group, 0),
      w_cluster_epoch = if_else(.active & .n_epochs > 0L & .n_in_epoch > 0L, 1 / (.n_epochs * .n_in_epoch), 0)
    ) |>
    ungroup() |>
    select(-.active, -.n_in_epoch, -.n_in_group, -.n_epochs)
}

compute_balanced_cluster_weights <- function(df, base_weight_col = "w_cluster_epoch") {
  # Returns weights such that:
  #   (1) Within each (virus_type, y), classes sum to equal total weight (prior = 0.50).
  #   (2) Total sum of weights equals the number of distinct (lineage_group_id, y)
  #       units in `df` (NEVER rescaled to nrow(df)), preventing artificial SE shrinkage.
  w_raw <- df[[base_weight_col]]
  n_units <- nrow(distinct(df, lineage_group_id, y))
  tmp <- df |>
    mutate(.w = w_raw) |>
    group_by(virus_type, y) |>
    mutate(.W_sy = sum(.w)) |>
    ungroup() |>
    group_by(virus_type) |>
    mutate(.U_s = n_distinct(paste0(lineage_group_id, "::", y))) |>
    ungroup() |>
    mutate(.w_bal = (.w / pmax(.W_sy, 1e-12)) * (.U_s / 2))
  w_out <- tmp$.w_bal
  w_out * (n_units / sum(w_out))
}

# --- 3. Weighted proper scoring rules & discrimination metrics ---------------

weighted_auc <- function(y_bin, score, w = NULL) {
  if (is.null(w)) w <- rep(1, length(y_bin))
  ok <- !is.na(y_bin) & !is.na(score) & is.finite(score) & !is.na(w) & w > 0
  y_bin <- y_bin[ok]
  score <- score[ok]
  w <- w[ok]
  pos <- which(y_bin == 1L)
  neg <- which(y_bin == 0L)
  if (length(pos) == 0L || length(neg) == 0L) return(NA_real_)
  num <- 0
  for (i in pos) {
    num <- num + w[[i]] * sum(w[neg] * ((score[[i]] > score[neg]) + 0.5 * (score[[i]] == score[neg])))
  }
  num / (sum(w[pos]) * sum(w[neg]))
}

balanced_proper_scores <- function(y_bin, p_hat, w = NULL, eps = 1e-6) {
  if (is.null(w)) w <- rep(1, length(y_bin))
  ok <- !is.na(y_bin) & !is.na(p_hat) & is.finite(p_hat) & !is.na(w) & w > 0
  y_bin <- y_bin[ok]
  p_hat <- pmin(pmax(p_hat[ok], eps), 1 - eps)
  w <- w[ok]
  pos <- which(y_bin == 1L)
  neg <- which(y_bin == 0L)
  if (length(pos) == 0L || length(neg) == 0L) {
    return(list(logloss = NA_real_, brier = NA_real_, cal_slope = NA_real_, sens_at_spec90 = NA_real_))
  }
  # Equalize total class weight (50/50) so GenBank class ratio does not dominate log-loss/Brier
  w_bal <- numeric(length(w))
  w_bal[pos] <- 0.5 * w[pos] / sum(w[pos])
  w_bal[neg] <- 0.5 * w[neg] / sum(w[neg])

  ll <- -sum(w_bal * (y_bin * log(p_hat) + (1 - y_bin) * log(1 - p_hat)))
  brier <- sum(w_bal * (y_bin - p_hat)^2)

  # Weighted calibration slope on logit scale
  lp <- log(p_hat / (1 - p_hat))
  cal_slope <- tryCatch({
    if (stats::sd(lp) < 1e-8) {
      NA_real_
    } else {
      unname(stats::coef(suppressWarnings(
        stats::glm(y_bin ~ lp, family = stats::quasibinomial(), weights = w_bal * length(y_bin))
      ))[["lp"]])
    }
  }, error = function(e) NA_real_)

  # Sensitivity at >= 90% weighted specificity (strictly using held-out scores)
  ord_neg <- order(p_hat[neg])
  cw_neg <- cumsum(w[neg][ord_neg]) / sum(w[neg])
  thr_idx <- which(cw_neg >= 0.90)
  thr_90 <- if (length(thr_idx) > 0L) p_hat[neg][ord_neg[[thr_idx[[1L]]]]] else max(p_hat[neg])
  sens_90 <- sum(w[pos][p_hat[pos] > thr_90]) / sum(w[pos])

  list(logloss = ll, brier = brier, cal_slope = cal_slope, sens_at_spec90 = sens_90)
}

# --- 4. Outer CV runners (LOCO-CV & Forward-in-Time Holdout) -----------------

run_loco_cv <- function(training_df,
                        model_specs,
                        group_col = "lineage_group_id",
                        deduplicate_tech_reps = TRUE,
                        n_cores = NULL) {
  df <- training_df |> filter(!is.na(y))
  if (deduplicate_tech_reps && "is_technical_replicate" %in% names(df)) {
    df <- df |> filter(!is_technical_replicate)
  }

  groups <- unique(df[[group_col]])
  model_names <- names(model_specs)
  if (is.null(model_names) || any(!nzchar(model_names))) {
    stop("model_specs must be a named list of list(fit = ..., predict = ...)")
  }

  if (is.null(n_cores)) {
    n_cores <- if (.Platform$OS.type == "unix") {
      min(8L, max(1L, parallel::detectCores(logical = FALSE) - 1L))
    } else {
      1L
    }
  }
  n_cores <- max(1L, as.integer(n_cores))

  run_one_fold <- function(g) {
    te_idx <- which(df[[group_col]] == g)
    tr_fold <- df[-te_idx, , drop = FALSE]
    te_fold <- df[te_idx, , drop = FALSE]

    map_dfr(model_names, function(m_name) {
      spec <- model_specs[[m_name]]
      pred <- tryCatch({
        fit_obj <- spec$fit(tr_fold)
        spec$predict(fit_obj, te_fold)
      }, error = function(e) {
        tibble(
          llr = rep(NA_real_, nrow(te_fold)),
          llr_se = rep(NA_real_, nrow(te_fold)),
          llr_lo = rep(NA_real_, nrow(te_fold)),
          llr_hi = rep(NA_real_, nrow(te_fold)),
          p_balanced = rep(NA_real_, nrow(te_fold)),
          p_lo = rep(NA_real_, nrow(te_fold)),
          p_hi = rep(NA_real_, nrow(te_fold)),
          support_flag = rep(paste0("error:", conditionMessage(e)), nrow(te_fold))
        )
      })
      pred |>
        mutate(row_id = te_idx, model = m_name, .before = 1L)
    })
  }

  fold_results <- if (n_cores > 1L && length(groups) > 1L) {
    parallel::mclapply(groups, run_one_fold, mc.cores = n_cores)
  } else {
    lapply(groups, run_one_fold)
  }

  meta_cols <- df |>
    mutate(row_id = seq_len(nrow(df))) |>
    select(
      row_id, accession, virus_type, poliovirus_classification, classifier_class, y,
      country, collection_date, collection_year_num, collection_sort_date,
      reference_title, isolate_name, aligned_vp1_id,
      d_n, d_s, d_n_gk, d_n_bg, d_total, nt_diff, ds_bin, ds_epoch,
      gk_nonsynonymous_codons, bg_nonsynonymous_codons, bg_exposure,
      any_of(c(
        "d_n_nag", "d_n_core",
        "nag_nonsynonymous_codons", "nag_exposure",
        "core_nonsynonymous_codons", "core_exposure",
        "is_epi_subthreshold", "y_min_bg", "y_min_core"
      )),
      lineage_group_id, specimen_group_id, grouping_source,
      w_cluster_flat, w_cluster_epoch
    )

  bind_rows(fold_results) |>
    arrange(match(model, model_names), row_id) |>
    left_join(meta_cols, by = "row_id")
}

run_chronological_holdout <- function(training_df,
                                      model_specs,
                                      cutoff_year = 2016L,
                                      group_col = "lineage_group_id",
                                      deduplicate_tech_reps = TRUE) {
  df <- training_df |> filter(!is.na(y))
  if (deduplicate_tech_reps && "is_technical_replicate" %in% names(df)) {
    df <- df |> filter(!is_technical_replicate)
  }

  grp_years <- df |>
    group_by(.data[[group_col]]) |>
    summarise(
      first_year = if (all(is.na(collection_year_num))) NA_integer_ else min(collection_year_num, na.rm = TRUE),
      last_year = if (all(is.na(collection_year_num))) NA_integer_ else max(collection_year_num, na.rm = TRUE),
      .groups = "drop"
    )

  # Strict chronological split:
  #   - Training: groups whose ENTIRE span is <= cutoff_year (or undated historical studies <= cutoff)
  #   - Test: strictly NEW emergences/patients whose FIRST detection is > cutoff_year
  #   - Groups spanning across cutoff_year are excluded from test (never leak earlier isolates!)
  tr_groups <- grp_years |> filter(!is.na(last_year) & last_year <= cutoff_year) |> pull(1)
  te_groups <- grp_years |> filter(!is.na(first_year) & first_year > cutoff_year) |> pull(1)

  tr_df <- df |> filter(.data[[group_col]] %in% tr_groups)
  te_df <- df |> filter(.data[[group_col]] %in% te_groups)

  if (nrow(tr_df) == 0L || nrow(te_df) == 0L) {
    return(tibble())
  }

  map_dfr(names(model_specs), function(m_name) {
    spec <- model_specs[[m_name]]
    fit_obj <- spec$fit(tr_df)
    pred <- spec$predict(fit_obj, te_df)
    bind_cols(
      tibble(model = m_name, cutoff_year = cutoff_year),
      te_df |> select(
        accession, virus_type, poliovirus_classification, classifier_class, y,
        country, collection_date, collection_year_num, collection_sort_date,
        d_n, d_s, d_n_gk, d_n_bg, ds_bin, lineage_group_id, w_cluster_flat, w_cluster_epoch
      ),
      pred
    )
  })
}

# --- 5. Operational & diagnostic evaluation reports --------------------------

select_earliest_per_episode <- function(pred_df) {
  # Pick the earliest eligible specimen per (model, lineage_group_id, classifier_class).
  # Tie-break deterministically by lowest d_s, then accession.
  # Qualify dplyr::slice explicitly because Biostrings attaches S4Vectors/IRanges.
  pred_df |>
    group_by(model, virus_type, classifier_class, lineage_group_id) |>
    arrange(is.na(collection_sort_date), collection_sort_date, d_s, accession, .by_group = TRUE) |>
    dplyr::slice(1L) |>
    ungroup()
}

evaluate_cv_predictions <- function(cv_preds) {
  models <- unique(cv_preds$model)
  scopes <- c("All", "PV1", "PV2", "PV3")
  earliest_df <- select_earliest_per_episode(cv_preds)

  # 1. Overall & per-serotype metrics across ALL THREE granularities
  overall_tbl <- map_dfr(models, function(m) {
    sub_m <- cv_preds |> filter(model == m)
    ear_m <- earliest_df |> filter(model == m)
    map_dfr(scopes, function(sc) {
      d_all <- if (sc == "All") sub_m else sub_m |> filter(as.character(virus_type) == sc)
      d_ear <- if (sc == "All") ear_m else ear_m |> filter(as.character(virus_type) == sc)

      ep_ps <- balanced_proper_scores(d_all$y, d_all$p_balanced, d_all$w_cluster_flat)
      ear_ps <- balanced_proper_scores(d_ear$y, d_ear$p_balanced, rep(1, nrow(d_ear)))
      iso_ps <- balanced_proper_scores(d_all$y, d_all$p_balanced, rep(1, nrow(d_all)))

      is_indet <- grepl("indeterminate|low_support", d_all$support_flag, ignore.case = TRUE)
      indet_ep <- if (sum(d_all$w_cluster_flat) > 0) {
        sum(d_all$w_cluster_flat * is_indet) / sum(d_all$w_cluster_flat)
      } else {
        NA_real_
      }

      tibble(
        model = m,
        scope = sc,
        n_isolates = nrow(d_all),
        n_episodes_i = n_distinct(d_all$lineage_group_id[d_all$y == 0L]),
        n_episodes_c = n_distinct(d_all$lineage_group_id[d_all$y == 1L]),
        auc_episode = weighted_auc(d_all$y, d_all$llr, d_all$w_cluster_flat),
        logloss_episode = ep_ps$logloss,
        brier_episode = ep_ps$brier,
        cal_slope_episode = ep_ps$cal_slope,
        sens_at_spec90_episode = ep_ps$sens_at_spec90,
        indet_frac_episode = indet_ep,
        auc_earliest = weighted_auc(d_ear$y, d_ear$llr, rep(1, nrow(d_ear))),
        logloss_earliest = ear_ps$logloss,
        brier_earliest = ear_ps$brier,
        auc_isolate = weighted_auc(d_all$y, d_all$llr, rep(1, nrow(d_all))),
        logloss_isolate = iso_ps$logloss,
        brier_isolate = iso_ps$brier
      )
    })
  })

  # 2. Finer d_s-binned evaluation table (0-5, 6-10, 11-20, 21-40, >40)
  ds_binned_tbl <- map_dfr(models, function(m) {
    sub_m <- cv_preds |> filter(model == m)
    map_dfr(levels(sub_m$ds_bin), function(b) {
      d_b <- sub_m |> filter(as.character(ds_bin) == b)
      if (nrow(d_b) == 0L) return(tibble())
      ep_ps <- balanced_proper_scores(d_b$y, d_b$p_balanced, d_b$w_cluster_flat)
      is_indet <- grepl("indeterminate|low_support", d_b$support_flag, ignore.case = TRUE)
      tibble(
        model = m,
        ds_bin = b,
        n_isolates = nrow(d_b),
        n_i = sum(d_b$y == 0L),
        n_c = sum(d_b$y == 1L),
        n_groups = n_distinct(d_b$lineage_group_id),
        auc_episode = weighted_auc(d_b$y, d_b$llr, d_b$w_cluster_flat),
        auc_isolate = weighted_auc(d_b$y, d_b$llr, rep(1, nrow(d_b))),
        logloss_episode = ep_ps$logloss,
        indet_frac_isolate = mean(is_indet, na.rm = TRUE)
      )
    })
  })

  # 3. Per-episode scorecard (crucial for PV3 and major PV1/PV2 outbreaks/patients)
  per_episode_tbl <- cv_preds |>
    group_by(model, virus_type, classifier_class, lineage_group_id) |>
    arrange(is.na(collection_sort_date), collection_sort_date, d_s, accession, .by_group = TRUE) |>
    summarise(
      n_isolates = n(),
      earliest_year = if (all(is.na(collection_year_num))) NA_integer_ else min(collection_year_num, na.rm = TRUE),
      countries = paste(sort(unique(country[nzchar(country)])), collapse = ","),
      ds_med = median(d_s, na.rm = TRUE),
      dn_med = median(d_n, na.rm = TRUE),
      dn_bg_med = median(d_n_bg, na.rm = TRUE),
      dn_gk_med = median(d_n_gk, na.rm = TRUE),
      mean_llr = mean(llr, na.rm = TRUE),
      earliest_llr = llr[[1L]],
      mean_p_balanced = mean(p_balanced, na.rm = TRUE),
      earliest_p_balanced = p_balanced[[1L]],
      correct_mean_05 = mean((p_balanced >= 0.5) == (y == 1L), na.rm = TRUE),
      correct_earliest_05 = as.numeric((p_balanced[[1L]] >= 0.5) == (y[[1L]] == 1L)),
      .groups = "drop"
    ) |>
    arrange(model, virus_type, classifier_class, desc(n_isolates))

  # 4. Standalone cVDPV-n transportability summary
  cvdpv_n_tbl <- cv_preds |>
    filter(as.character(poliovirus_classification) == "cVDPV-n") |>
    group_by(model) |>
    summarise(
      n_isolates = n(),
      n_groups = n_distinct(lineage_group_id),
      ds_med = median(d_s, na.rm = TRUE),
      dn_bg_med = median(d_n_bg, na.rm = TRUE),
      mean_llr = mean(llr, na.rm = TRUE),
      median_p_balanced = median(p_balanced, na.rm = TRUE),
      frac_above_05 = mean(p_balanced >= 0.5, na.rm = TRUE),
      frac_indet = mean(grepl("indeterminate|low_support", support_flag, ignore.case = TRUE), na.rm = TRUE),
      .groups = "drop"
    )

  # 5. USA 2005 Amish spillover within-lineage audit (EF682343-EF682359)
  amish_tbl <- cv_preds |>
    filter(grepl("^EF6823(4[3-9]|5[0-9])$", accession)) |>
    group_by(model, classifier_class) |>
    summarise(
      n = n(),
      ds_med = median(d_s, na.rm = TRUE),
      dn_med = median(d_n, na.rm = TRUE),
      dn_bg_med = median(d_n_bg, na.rm = TRUE),
      mean_llr = mean(llr, na.rm = TRUE),
      mean_p_balanced = mean(p_balanced, na.rm = TRUE),
      .groups = "drop"
    )

  list(
    overall = overall_tbl,
    ds_binned = ds_binned_tbl,
    per_episode = per_episode_tbl,
    cvdpv_n_transport = cvdpv_n_tbl,
    amish_spillover = amish_tbl
  )
}

# --- 6. Structural extrapolation & OOD environmental VDPV audits -------------

audit_extrapolation_grid <- function(full_fits, model_specs, gatekeeper_tier = "primary",
                                     project_dir = getwd()) {
  gk_cat <- if (gatekeeper_tier == "none") NULL else read_vp1_gatekeeper_sites(project_dir = project_dir)
  msa_map <- read_vp1_msa_codon_map(project_dir = project_dir)
  serotypes <- c("PV1", "PV2", "PV3")
  gk_counts <- vapply(serotypes, function(vt) {
    length(vp1_gatekeeper_codons(vt, tier = gatekeeper_tier, catalog = gk_cat, project_dir = project_dir))
  }, integer(1L))
  nag_counts <- vapply(serotypes, function(vt) {
    gks <- vp1_gatekeeper_codons(vt, tier = gatekeeper_tier, catalog = gk_cat, project_dir = project_dir)
    length(setdiff(vp1_nag_codons(vt, msa_map = msa_map, project_dir = project_dir), gks))
  }, integer(1L))
  vp1_cods <- unname(vp1_nt_length[serotypes]) %/% 3L

  probes <- map_dfr(seq_along(serotypes), function(i) {
    vt <- serotypes[[i]]
    gk_tot <- gk_counts[[i]]
    nag_tot <- nag_counts[[i]]
    bg_tot <- vp1_cods[[i]] - gk_tot
    core_tot <- bg_tot - nag_tot
    tribble(
      ~scenario,                 ~d_s, ~bg_nonsyn, ~nag_nonsyn, ~gk_nonsyn,
      "origin_sabin",               0,          0,           0,          0,
      "early_sabin_reverted",       5,          1,           0,     gk_tot,
      "silent_circ_ds85_low_bg",   85,          2,           0,     gk_tot,
      "silent_circ_ds100_mod_bg", 100,          4,           1,     gk_tot,
      "chronic_ivdpv_ds80",        80,         20,           4,     gk_tot,
      "chronic_ivdpv_ds100",      100,         24,           4,     gk_tot
    ) |>
      mutate(
        virus_type = factor(vt, levels = serotypes),
        gk_total_codons = gk_tot,
        gk_assessable_codons = gk_tot,
        gk_nonsynonymous_codons = as.integer(gk_nonsyn),
        bg_total_codons = bg_tot,
        bg_assessable_codons = bg_tot,
        bg_nonsynonymous_codons = as.integer(bg_nonsyn),
        bg_exposure = 1.0,
        nag_total_codons = nag_tot,
        nag_assessable_codons = nag_tot,
        nag_nonsynonymous_codons = as.integer(nag_nonsyn),
        nag_exposure = 1.0,
        core_total_codons = core_tot,
        core_assessable_codons = core_tot,
        core_nonsynonymous_codons = as.integer(bg_nonsyn - nag_nonsyn),
        core_exposure = 1.0,
        d_n_gk = as.numeric(gk_nonsyn),
        d_n_bg = as.numeric(bg_nonsyn),
        d_n_nag = as.numeric(nag_nonsyn),
        d_n_core = as.numeric(bg_nonsyn - nag_nonsyn),
        d_n = as.numeric(gk_nonsyn + bg_nonsyn),
        d_total = d_n + d_s
      )
  })

  map_dfr(names(full_fits), function(m_name) {
    pred <- model_specs[[m_name]]$predict(full_fits[[m_name]], probes)
    bind_cols(
      tibble(model = m_name),
      probes |> select(virus_type, scenario, d_s, d_n, d_n_bg, d_n_gk),
      pred
    )
  })
}

audit_ood_environmental_vdpvs <- function(full_meta_v2, full_fits, model_specs, min_ds = 40) {
  ood <- full_meta_v2 |>
    filter(
      as.character(poliovirus_classification) == "VDPV",
      d_s >= min_ds,
      !replace_na(vp1_is_intertypic_recombinant, FALSE)
    )
  if (nrow(ood) == 0L) return(tibble())

  map_dfr(names(full_fits), function(m_name) {
    pred <- model_specs[[m_name]]$predict(full_fits[[m_name]], ood)
    bind_cols(
      tibble(model = m_name),
      ood |> select(accession, virus_type, country, collection_date, d_n, d_s, d_n_bg, d_n_gk),
      pred
    )
  }) |>
    group_by(model, virus_type) |>
    summarise(
      n_ood = n(),
      ds_med = median(d_s, na.rm = TRUE),
      dn_bg_med = median(d_n_bg, na.rm = TRUE),
      median_llr = median(llr, na.rm = TRUE),
      median_p_balanced = median(p_balanced, na.rm = TRUE),
      frac_ivdpv_like = mean(p_balanced < 0.5, na.rm = TRUE),
      frac_strong_ivdpv = mean(p_balanced < 0.1, na.rm = TRUE),
      .groups = "drop"
    )
}
