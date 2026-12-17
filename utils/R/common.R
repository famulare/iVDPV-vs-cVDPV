suppressPackageStartupMessages({
  library(tidyverse)
  library(Biostrings)
})

# Canonical VP1 nt length and Sabin reference accession per serotype.
# All length-sensitive code derives the expected length from the Sabin
# reference (`nchar(sabin$nt)`) or from these lookups directly; there is no
# scalar global, so PV2/PV3 code paths can never silently inherit PV1 defaults.
vp1_nt_length <- c(PV1 = 906L, PV2 = 903L, PV3 = 900L)
# Canonical P1 capsid (VP4+VP2+VP3+VP1) lengths for Sabin 1/2/3 references
# (verified against enterovirus-genbank-curated reference_region_coordinates.tsv)
p1_nt_length <- c(PV1 = 2643L, PV2 = 2637L, PV3 = 2634L)
# Full Sabin-2 genome length used in Wong, Gauld, & Famulare (2023) config.py
# (printed Eq. S1 uses 903 / 7400; released code uses 903 / 7440)
polio_genome_nt_wong <- 7440L
sabin_ref_accession <- c(PV1 = "AY184219", PV2 = "AY184220", PV3 = "AY184221")
# Canonical GPEI VP1 nucleotide divergence thresholds defining VDPVs:
#   >1% for PV1 (906 nt) & PV3 (900 nt) -> >= 10 nt
#   >0.6% for PV2 (903 nt)              -> >= 6 nt
vdpv_nt_threshold <- c(PV1 = 10L, PV2 = 6L, PV3 = 10L)

# Standard genetic code lookup for fast, vectorized codon-level counting.
.CODON_TABLE <- c(
  TTT = "F", TTC = "F", TTA = "L", TTG = "L",
  CTT = "L", CTC = "L", CTA = "L", CTG = "L",
  ATT = "I", ATC = "I", ATA = "I", ATG = "M",
  GTT = "V", GTC = "V", GTA = "V", GTG = "V",
  TCT = "S", TCC = "S", TCA = "S", TCG = "S",
  CCT = "P", CCC = "P", CCA = "P", CCG = "P",
  ACT = "T", ACC = "T", ACA = "T", ACG = "T",
  GCT = "A", GCC = "A", GCA = "A", GCG = "A",
  TAT = "Y", TAC = "Y", TAA = "*", TAG = "*",
  CAT = "H", CAC = "H", CAA = "Q", CAG = "Q",
  AAT = "N", AAC = "N", AAA = "K", AAG = "K",
  GAT = "D", GAC = "D", GAA = "E", GAG = "E",
  TGT = "C", TGC = "C", TGA = "*", TGG = "W",
  CGT = "R", CGC = "R", CGA = "R", CGG = "R",
  AGT = "S", AGC = "S", AGA = "R", AGG = "R",
  GGT = "G", GGC = "G", GGA = "G", GGG = "G"
)

.UNAMBIGUOUS_BASES <- c("A", "C", "G", "T")

.IUPAC_BASES <- list(
  A = "A", C = "C", G = "G", T = "T",
  R = c("A", "G"), Y = c("C", "T"), S = c("G", "C"),
  W = c("A", "T"), K = c("G", "T"), M = c("A", "C"),
  B = c("C", "G", "T"), D = c("A", "G", "T"),
  H = c("A", "C", "T"), V = c("A", "C", "G"),
  N = c("A", "C", "G", "T")
)

split_chars <- function(x) {
  strsplit(as.character(x), "", fixed = TRUE)[[1L]]
}

# Read a plain or gzipped FASTA file into a named character vector (id -> uppercased sequence).
read_fasta_sequences <- function(path) {
  if (!file.exists(path)) stop("FASTA file not found: ", path)
  con <- if (grepl("\\.gz$", path, ignore.case = TRUE)) gzfile(path, "rt") else file(path, "rt")
  on.exit(close(con), add = TRUE)
  lines <- readLines(con, warn = FALSE)
  lines <- trimws(lines)
  lines <- lines[nzchar(lines)]
  if (length(lines) == 0L) stop("FASTA file is empty: ", path)

  header_idx <- which(startsWith(lines, ">"))
  if (length(header_idx) == 0L) stop("FASTA file has no headers: ", path)

  ids <- sub("\\s.*$", "", sub("^>", "", lines[header_idx]))
  starts <- header_idx + 1L
  ends <- c(header_idx[-1L] - 1L, length(lines))
  seqs <- vapply(seq_along(ids), function(i) {
    if (starts[[i]] > ends[[i]]) "" else toupper(paste0(lines[starts[[i]]:ends[[i]]], collapse = ""))
  }, character(1L))
  seqs <- chartr("U.", "T-", seqs)
  setNames(seqs, ids)
}

# Translate a Sabin-anchored VP1 sequence while preserving clean in-frame codon
# deletions (`---` -> `-`) and resolving unambiguous IUPAC codons.
translate_vp1_ambiguity_aware <- function(sequence) {
  sequence <- chartr("U.", "T-", toupper(sequence))
  if (nchar(sequence) %% 3L != 0L) stop("Sequence length is not divisible by 3")

  codon_start <- seq(1L, nchar(sequence), by = 3L)
  codons <- substring(sequence, codon_start, codon_start + 2L)
  is_del <- codons == "---"
  is_partial_gap <- !is_del & grepl("-", codons, fixed = TRUE)

  aa <- character(length(codons))
  aa[is_del] <- "-"
  aa[is_partial_gap] <- "X"

  to_translate <- which(!is_del & !is_partial_gap)
  if (length(to_translate) > 0L) {
    sub_codons <- codons[to_translate]
    exact <- unname(.CODON_TABLE[sub_codons])
    unresolved <- which(is.na(exact))
    if (length(unresolved) > 0L) {
      fuzzy_seq <- paste0(sub_codons[unresolved], collapse = "")
      fuzzy_aa <- as.character(Biostrings::translate(
        Biostrings::DNAStringSet(fuzzy_seq),
        if.fuzzy.codon = "solve",
        no.init.codon = TRUE
      ))
      exact[unresolved] <- split_chars(fuzzy_aa)
    }
    aa[to_translate] <- exact
  }

  paste0(aa, collapse = "")
}

count_ambiguous_aa <- function(aa_sequence) {
  sum(split_chars(aa_sequence) == "X")
}

# Serotype-agnostic Sabin VP1 reference loader. Anchors explicitly on the
# canonical Sabin reference accession (AY184219 / AY184220 / AY184221) inside
# data/curated/PV{1,2,3}_vp1.fasta.gz rather than assuming row ordering.
read_sabin_vp1 <- function(serotype, project_dir = getwd(),
                           data_dir = file.path("data", "curated")) {
  serotype <- match.arg(serotype, c("PV1", "PV2", "PV3"))
  canonical_length <- unname(vp1_nt_length[[serotype]])
  ref_acc <- unname(sabin_ref_accession[[serotype]])

  fasta_path <- file.path(project_dir, data_dir, sprintf("%s_vp1.fasta.gz", serotype))
  seqs <- read_fasta_sequences(fasta_path)
  if (!ref_acc %in% names(seqs)) {
    stop("Sabin reference ", ref_acc, " not found in ", fasta_path)
  }
  nt <- unname(seqs[[ref_acc]])
  if (nchar(nt) != canonical_length) {
    stop(ref_acc, " VP1 length is ", nchar(nt), ", expected ", canonical_length, " nt.")
  }
  list(label = ref_acc, nt = nt, aa = translate_vp1_ambiguity_aware(nt))
}

# Literature-anchored VP1 gatekeeper / canonical attenuating-site catalog.
# Used to partition nonsynonymous VP1 differences into rapid gatekeeper/suppressor
# reversions (d_n_gk) and background non-gatekeeper changes (d_n_bg).
read_vp1_gatekeeper_sites <- function(project_dir = getwd(),
                                      reference_dir = file.path("data", "reference")) {
  path <- file.path(project_dir, reference_dir, "vp1_gatekeeper_sites.csv")
  if (!file.exists(path)) stop("Gatekeeper catalog not found: ", path)
  readr::read_csv(
    path,
    col_types = readr::cols(
      virus_type = readr::col_character(),
      vp1_codon = readr::col_integer(),
      sabin_ref_accession = readr::col_character(),
      sabin_codon = readr::col_character(),
      sabin_aa = readr::col_character(),
      canonical_reversion_aa = readr::col_character(),
      genome_nt_range = readr::col_character(),
      tier = readr::col_character(),
      role = readr::col_character(),
      primary_references = readr::col_character()
    ),
    show_col_types = FALSE
  )
}

vp1_gatekeeper_codons <- function(serotype,
                                  tier = c("primary", "expanded", "none"),
                                  catalog = NULL,
                                  project_dir = getwd(),
                                  reference_dir = file.path("data", "reference")) {
  serotype <- match.arg(serotype, c("PV1", "PV2", "PV3"))
  tier <- match.arg(tier)
  if (tier == "none") return(integer(0L))
  if (is.null(catalog)) {
    catalog <- read_vp1_gatekeeper_sites(project_dir = project_dir, reference_dir = reference_dir)
  }
  tiers_keep <- if (tier == "primary") "primary" else c("primary", "expanded")
  sort(unique(as.integer(
    catalog$vp1_codon[catalog$virus_type == serotype & catalog$tier %in% tiers_keep]
  )))
}

validate_vp1_gatekeeper_catalog <- function(project_dir = getwd(),
                                            data_dir = file.path("data", "curated"),
                                            reference_dir = file.path("data", "reference")) {
  cat_df <- read_vp1_gatekeeper_sites(project_dir = project_dir, reference_dir = reference_dir)
  for (vt in unique(cat_df$virus_type)) {
    ref <- read_sabin_vp1(vt, project_dir = project_dir, data_dir = data_dir)
    sub <- cat_df[cat_df$virus_type == vt, , drop = FALSE]
    for (i in seq_len(nrow(sub))) {
      pos <- sub$vp1_codon[[i]]
      obs_cod <- substr(ref$nt, 3L * pos - 2L, 3L * pos)
      obs_aa <- substr(ref$aa, pos, pos)
      if (!identical(sub$sabin_ref_accession[[i]], ref$label)) {
        stop("Gatekeeper catalog ref accession mismatch for ", vt, " codon ", pos)
      }
      if (!identical(obs_cod, sub$sabin_codon[[i]]) || !identical(obs_aa, sub$sabin_aa[[i]])) {
        stop(
          "Gatekeeper catalog mismatch for ", vt, " VP1-", pos, ": expected ",
          sub$sabin_aa[[i]], " (", sub$sabin_codon[[i]], "), found ", obs_aa, " (", obs_cod, ")"
        )
      }
    }
  }
  invisible(cat_df)
}

# POLIO_unified cross-serotype MSA codon map & canonical structural antigenic
# regions (Hogle et al. 1985; Minor et al. 1986; Page et al. 1988), derived from
# enterovirus-genbank-curated/final/alignments/POLIO_unified_aln.fasta.gz.
read_vp1_msa_codon_map <- function(project_dir = getwd(),
                                   reference_dir = file.path("data", "reference")) {
  path <- file.path(project_dir, reference_dir, "vp1_msa_codon_map.csv")
  if (!file.exists(path)) stop("VP1 MSA codon map not found: ", path)
  readr::read_csv(
    path,
    col_types = readr::cols(
      msa_codon = readr::col_integer(),
      polio_unified_nt_start = readr::col_integer(),
      polio_unified_nt_end = readr::col_integer(),
      structural_region = readr::col_character(),
      is_nag = readr::col_logical(),
      pv1_codon = readr::col_integer(),
      pv1_aa = readr::col_character(),
      pv2_codon = readr::col_integer(),
      pv2_aa = readr::col_character(),
      pv3_codon = readr::col_integer(),
      pv3_aa = readr::col_character()
    ),
    show_col_types = FALSE
  )
}

vp1_nag_codons <- function(serotype,
                           msa_map = NULL,
                           project_dir = getwd(),
                           reference_dir = file.path("data", "reference")) {
  serotype <- match.arg(serotype, c("PV1", "PV2", "PV3"))
  if (is.null(msa_map)) {
    msa_map <- read_vp1_msa_codon_map(project_dir = project_dir, reference_dir = reference_dir)
  }
  col_name <- paste0(tolower(serotype), "_codon")
  vals <- msa_map[[col_name]][msa_map$is_nag]
  sort(unique(as.integer(vals[!is.na(vals)])))
}

validate_vp1_msa_codon_map <- function(project_dir = getwd(),
                                       data_dir = file.path("data", "curated"),
                                       reference_dir = file.path("data", "reference")) {
  msa_map <- read_vp1_msa_codon_map(project_dir = project_dir, reference_dir = reference_dir)
  for (vt in c("PV1", "PV2", "PV3")) {
    ref <- read_sabin_vp1(vt, project_dir = project_dir, data_dir = data_dir)
    c_col <- paste0(tolower(vt), "_codon")
    a_col <- paste0(tolower(vt), "_aa")
    sub <- msa_map[!is.na(msa_map[[c_col]]), , drop = FALSE]
    expected_n <- unname(vp1_nt_length[[vt]]) %/% 3L
    if (!identical(as.integer(sub[[c_col]]), seq_len(expected_n))) {
      stop("MSA codon map indices are not 1..", expected_n, " for ", vt)
    }
    ref_aas <- split_chars(ref$aa)
    if (!identical(as.character(sub[[a_col]]), ref_aas)) {
      bad <- which(as.character(sub[[a_col]]) != ref_aas)[[1L]]
      stop("MSA codon map AA mismatch for ", vt, " codon ", bad, ": map=", sub[[a_col]][[bad]], " ref=", ref_aas[[bad]])
    }
  }
  invisible(msa_map)
}

# Codon-level Hamming divergence against a Sabin-anchored VP1 reference.
#
# Semantics match enterovirus-genbank-curated/site/pipeline/divergence.py:
#   - Leading/trailing `-` outside [first_material, last_material] are missing
#     coverage, not deletions.
#   - Internal `-` inside [first_material, last_material] are deletions; each
#     affected codon counts as +1 nonsynonymous difference (`indel_codons`),
#     and any run whose length is not divisible by 3 sets `has_frameshift = TRUE`.
#   - `comparable_codons`: codons where both reference and query have 3
#     unambiguous A/C/G/T bases.
#   - IUPAC ambiguity handling (Option 2 + uniform allele-mixture d_s):
#       * Nonsynonymous channels keep exact integer counts (Y in {0, 1}):
#         non-gap IUPAC codons whose expansions all translate to the Sabin AA
#         (e.g. `TTY` vs `TTT`, `CTY` vs `CTA`, or 4-fold 3rd-pos `N`) remain
#         in `assessable_codons` with Y = 0; codons where NO expansion matches
#         the Sabin AA (e.g. `ACY` vs `GCT`) remain in `assessable_codons` with
#         Y = 1; only genuinely AA-ambiguous codons drop from the nonsynonymous
#         denominator/exposure.
#       * Synonymous clock (`d_s`): strictly synonymous IUPAC diffs (`CTA` ->
#         `CTY`) count +1.0; non-`N` heterozygous ref/syn mixtures (`TTT` ->
#         `TTY`) contribute their uniform allele-mixture expectation
#         (`mean(alts != ref_codon)`, i.e. 0.5 for 2-base R/Y/S/W/K/M); `N`-
#         containing ref-or-syn codons and AA-ambiguous codons drop from
#         `syn_assessable_codons`.
#   - `assessable_codons`: AA-assessable codons (exact A/C/G/T + AA-resolved
#     IUPAC + in-frame indel codons).
#   - `d_n` and `d_s` are codon-level nonsynonymous (including in-frame indel
#     codons) and synonymous counts rescaled to full VP1 codon length so near-
#     complete or ambiguity-bearing VP1 sequences lie on the same scale as
#     complete unambiguous VP1s (where scale == 1.0 exactly).
#   - When `gatekeeper_codons` (1-based VP1 codon positions) is supplied,
#     nonsynonymous codons and assessable denominators are also partitioned
#     disjointly into gatekeeper (`gk_*`, `d_n_gk`) and background (`bg_*`,
#     `d_n_bg`, `bg_exposure`) components for integer count modeling.
#     Gatekeepers take precedence over both N-Ag and Core so canonical
#     attenuating sites never enter `core_nonsynonymous_codons` or
#     `nag_nonsynonymous_codons`.
codon_divergence_stats <- function(ref_nt, query_nt, label = "query",
                                   gatekeeper_codons = integer(0L),
                                   nag_codons = integer(0L)) {
  ref_nt <- chartr("U.", "T-", toupper(ref_nt))
  query_nt <- chartr("U.", "T-", toupper(query_nt))

  vp1_nt <- nchar(ref_nt)
  if (vp1_nt %% 3L != 0L) stop("Reference VP1 length (", vp1_nt, ") is not divisible by 3.")
  if (nchar(query_nt) != vp1_nt) {
    stop(label, " has length ", nchar(query_nt), "; expected ", vp1_nt, " nt.")
  }
  bad_chars <- unique(unlist(strsplit(gsub("[ACGTRYSWKMBDHVN-]", "", query_nt), "")))
  if (length(bad_chars) > 0L) {
    stop(label, " contains unsupported nucleotide characters: ", paste(bad_chars, collapse = ", "))
  }

  vp1_codons <- vp1_nt %/% 3L
  gk_idx <- sort(unique(as.integer(gatekeeper_codons)))
  if (length(gk_idx) > 0L && (any(is.na(gk_idx)) || any(gk_idx < 1L | gk_idx > vp1_codons))) {
    stop("gatekeeper_codons must be valid 1-based VP1 codon indices in 1..", vp1_codons)
  }
  nag_idx <- sort(unique(as.integer(nag_codons)))
  if (length(nag_idx) > 0L && (any(is.na(nag_idx)) || any(nag_idx < 1L | nag_idx > vp1_codons))) {
    stop("nag_codons must be valid 1-based VP1 codon indices in 1..", vp1_codons)
  }
  # Disjoint 3-way structural partition: gatekeepers take precedence over N-Ag,
  # so gk + nag_bg + core == vp1_codons and nag_bg + core == bg identically.
  is_gk_codon <- rep(FALSE, vp1_codons)
  if (length(gk_idx) > 0L) is_gk_codon[gk_idx] <- TRUE
  is_nag_codon <- rep(FALSE, vp1_codons)
  if (length(nag_idx) > 0L) is_nag_codon[nag_idx] <- TRUE
  is_nag_bg_codon <- is_nag_codon & !is_gk_codon
  is_core_codon <- !is_gk_codon & !is_nag_bg_codon

  gk_total_codons <- as.integer(sum(is_gk_codon))
  bg_total_codons <- as.integer(vp1_codons - gk_total_codons)
  nag_total_codons <- as.integer(sum(is_nag_bg_codon))
  core_total_codons <- as.integer(sum(is_core_codon))

  r_chr <- split_chars(ref_nt)
  q_chr <- split_chars(query_nt)
  r_is_base <- r_chr %in% .UNAMBIGUOUS_BASES
  q_is_base <- q_chr %in% .UNAMBIGUOUS_BASES
  q_mat <- q_chr != "-"

  if (!any(q_mat)) {
    return(tibble(
      comparable_nt = 0L,
      comparable_codons = 0L,
      indel_codons = 0L,
      indel_events = 0L,
      internal_del_nt = 0L,
      has_frameshift = FALSE,
      assessable_codons = 0L,
      syn_assessable_codons = 0L,
      synonymous_codons = 0.0,
      nonsynonymous_sub_codons = 0L,
      nonsynonymous_codons = 0L,
      gk_total_codons = gk_total_codons,
      gk_assessable_codons = 0L,
      gk_nonsynonymous_codons = 0L,
      bg_total_codons = bg_total_codons,
      bg_assessable_codons = 0L,
      bg_nonsynonymous_codons = 0L,
      bg_exposure = 0,
      nag_total_codons = nag_total_codons,
      nag_assessable_codons = 0L,
      nag_nonsynonymous_codons = 0L,
      nag_exposure = 0,
      core_total_codons = core_total_codons,
      core_assessable_codons = 0L,
      core_nonsynonymous_codons = 0L,
      core_exposure = 0,
      syn_nt_diffs = 0L,
      gk_nt_diffs = 0L,
      bg_nt_diffs = 0L,
      nag_nt_diffs = 0L,
      core_nt_diffs = 0L,
      nt_substitutions = 0L,
      nt_diff = NA_real_,
      d_n = NA_real_,
      d_s = NA_real_,
      d_n_gk = NA_real_,
      d_n_bg = NA_real_,
      d_n_nag = NA_real_,
      d_n_core = NA_real_,
      d_total = NA_real_,
      d_n_rate = NA_real_,
      d_s_rate = NA_real_
    ))
  }

  mat_idx <- which(q_mat)
  span_start <- mat_idx[[1L]]
  span_end <- mat_idx[[length(mat_idx)]]
  pos_idx <- seq_len(vp1_nt)
  int_gap <- (pos_idx >= span_start & pos_idx <= span_end) & (q_chr == "-")

  # Contiguous internal deletion runs
  if (any(int_gap)) {
    gap_rle <- rle(int_gap)
    del_lens <- gap_rle$lengths[gap_rle$values]
    indel_events <- length(del_lens)
    internal_del_nt <- sum(del_lens)
    has_frameshift <- any(del_lens %% 3L != 0L)
  } else {
    indel_events <- 0L
    internal_del_nt <- 0L
    has_frameshift <- FALSE
  }

  # Codon-level classification (exact A/C/G/T fast path + IUPAC Option 2 resolution)
  r_cod_mat <- matrix(r_chr, nrow = 3L, ncol = vp1_codons)
  q_cod_mat <- matrix(q_chr, nrow = 3L, ncol = vp1_codons)
  r_base_mat <- matrix(r_is_base, nrow = 3L, ncol = vp1_codons)
  comp_nt_mat <- matrix(r_is_base & q_is_base, nrow = 3L, ncol = vp1_codons)
  int_gap_mat <- matrix(int_gap, nrow = 3L, ncol = vp1_codons)
  any_gap_mat <- matrix(q_chr == "-", nrow = 3L, ncol = vp1_codons)

  comparable_codon <- colSums(comp_nt_mat) == 3L
  indel_codon <- colSums(int_gap_mat) > 0L
  iupac_codon <- !comparable_codon & !indel_codon & (colSums(any_gap_mat) == 0L) & (colSums(r_base_mat) == 3L)

  assessable_codon <- comparable_codon | indel_codon
  syn_assessable_codon <- comparable_codon | indel_codon
  syn_weight <- numeric(vp1_codons)
  nonsyn_sub_codon <- rep(FALSE, vp1_codons)
  codon_nt_diffs <- as.integer(ifelse(indel_codon, 1L, colSums(comp_nt_mat & (q_cod_mat != r_cod_mat))))

  if (any(comparable_codon)) {
    idx_c <- which(comparable_codon)
    r_codons <- paste0(r_cod_mat[1L, idx_c], r_cod_mat[2L, idx_c], r_cod_mat[3L, idx_c])
    q_codons <- paste0(q_cod_mat[1L, idx_c], q_cod_mat[2L, idx_c], q_cod_mat[3L, idx_c])
    differs <- q_codons != r_codons
    if (any(differs)) {
      idx_d <- idx_c[differs]
      same_aa <- unname(.CODON_TABLE[q_codons[differs]]) == unname(.CODON_TABLE[r_codons[differs]])
      syn_weight[idx_d[same_aa]] <- 1.0
      nonsyn_sub_codon[idx_d[!same_aa]] <- TRUE
    }
  }

  if (any(iupac_codon)) {
    for (k in which(iupac_codon)) {
      rb <- r_cod_mat[, k]
      qb <- q_cod_mat[, k]
      rc <- paste0(rb, collapse = "")
      ref_aa <- .CODON_TABLE[[rc]]
      b1 <- .IUPAC_BASES[[qb[[1L]]]]
      b2 <- .IUPAC_BASES[[qb[[2L]]]]
      b3 <- .IUPAC_BASES[[qb[[3L]]]]
      n1 <- length(b1); n2 <- length(b2); n3 <- length(b3)
      alts <- paste0(
        rep(b1, each = n2 * n3),
        rep(rep(b2, each = n3), times = n1),
        rep(b3, times = n1 * n2)
      )
      alt_aas <- unname(.CODON_TABLE[alts])
      has_N <- any(qb == "N")
      guaranteed_nt <- as.integer(!(rb[[1L]] %in% b1)) +
        as.integer(!(rb[[2L]] %in% b2)) +
        as.integer(!(rb[[3L]] %in% b3))

      if (all(alt_aas == ref_aa)) {
        # AA-unambiguous Sabin match: Y = 0 integer in nonsynonymous denominator
        assessable_codon[[k]] <- TRUE
        if (!(rc %in% alts)) {
          # Strictly synonymous IUPAC substitution (e.g. CTA -> CTY)
          syn_assessable_codon[[k]] <- TRUE
          syn_weight[[k]] <- 1.0
          codon_nt_diffs[[k]] <- guaranteed_nt
        } else if (!has_N) {
          # Non-N heterozygous ref/syn mixture (e.g. TTT -> TTY): uniform allele expectation (0.5 for 2-base)
          syn_assessable_codon[[k]] <- TRUE
          syn_weight[[k]] <- mean(alts != rc)
          codon_nt_diffs[[k]] <- 0L
        } else {
          # True missingness N at 4-fold site (e.g. GCA -> GCN): assessable Y=0 for AA, dropped from d_s
          syn_assessable_codon[[k]] <- FALSE
          codon_nt_diffs[[k]] <- 0L
        }
      } else if (!(ref_aa %in% alt_aas)) {
        # AA-unambiguous nonsynonymous substitution (e.g. GCT -> ACY): Y = 1 integer
        assessable_codon[[k]] <- TRUE
        nonsyn_sub_codon[[k]] <- TRUE
        syn_assessable_codon[[k]] <- TRUE
        codon_nt_diffs[[k]] <- guaranteed_nt
      } else {
        # Genuinely AA-ambiguous (e.g. het ref/nonsyn or N at pos 1/2): drop from both denominators
        assessable_codon[[k]] <- FALSE
        syn_assessable_codon[[k]] <- FALSE
        codon_nt_diffs[[k]] <- 0L
      }
    }
  }
  nonsyn_codon <- nonsyn_sub_codon | indel_codon

  synonymous_codons <- as.numeric(sum(syn_weight))
  nonsynonymous_sub_codons <- as.integer(sum(nonsyn_sub_codon))
  comparable_codons <- as.integer(sum(comparable_codon))
  indel_codons <- as.integer(sum(indel_codon))
  assessable_codons <- as.integer(sum(assessable_codon))
  syn_assessable_codons <- as.integer(sum(syn_assessable_codon))
  nonsynonymous_codons <- nonsynonymous_sub_codons + indel_codons

  gk_assessable_codons <- as.integer(sum(assessable_codon & is_gk_codon))
  gk_nonsynonymous_codons <- as.integer(sum(nonsyn_codon & is_gk_codon))
  bg_assessable_codons <- as.integer(sum(assessable_codon & !is_gk_codon))
  bg_nonsynonymous_codons <- as.integer(sum(nonsyn_codon & !is_gk_codon))
  bg_exposure <- if (bg_total_codons > 0L) bg_assessable_codons / bg_total_codons else 0

  nag_assessable_codons <- as.integer(sum(assessable_codon & is_nag_bg_codon))
  nag_nonsynonymous_codons <- as.integer(sum(nonsyn_codon & is_nag_bg_codon))
  nag_exposure <- if (nag_total_codons > 0L) nag_assessable_codons / nag_total_codons else 0

  core_assessable_codons <- as.integer(sum(assessable_codon & is_core_codon))
  core_nonsynonymous_codons <- as.integer(sum(nonsyn_codon & is_core_codon))
  core_exposure <- if (core_total_codons > 0L) core_assessable_codons / core_total_codons else 0

  # Per-codon guaranteed nucleotide difference contributions (1 per deleted codon,
  # 0..3 per unambiguous or strictly resolved codon) so GPEI left-truncation uses
  # exact integer nt counts.
  syn_nt_diffs <- as.integer(sum(codon_nt_diffs[syn_weight >= 1.0]))
  gk_nt_diffs <- as.integer(sum(codon_nt_diffs[nonsyn_codon & is_gk_codon]))
  bg_nt_diffs <- as.integer(sum(codon_nt_diffs[nonsyn_codon & !is_gk_codon]))
  nag_nt_diffs <- as.integer(sum(codon_nt_diffs[nonsyn_codon & is_nag_bg_codon]))
  core_nt_diffs <- as.integer(sum(codon_nt_diffs[nonsyn_codon & is_core_codon]))

  comparable_nt_mask <- r_is_base & q_is_base
  comparable_nt <- as.integer(sum(comparable_nt_mask))
  nt_substitutions <- as.integer(sum(comparable_nt_mask & (q_chr != r_chr)))

  if (assessable_codons > 0L) {
    d_n <- nonsynonymous_codons * (vp1_codons / assessable_codons)
    d_n_rate <- nonsynonymous_codons / assessable_codons
  } else {
    d_n <- NA_real_
    d_n_rate <- NA_real_
  }
  if (syn_assessable_codons > 0L) {
    d_s <- synonymous_codons * (vp1_codons / syn_assessable_codons)
    d_s_rate <- synonymous_codons / syn_assessable_codons
  } else {
    d_s <- NA_real_
    d_s_rate <- NA_real_
  }
  d_total <- if (!is.na(d_n) && !is.na(d_s)) d_n + d_s else NA_real_

  d_n_gk <- if (gk_total_codons == 0L) {
    0
  } else if (gk_assessable_codons > 0L) {
    gk_nonsynonymous_codons * (gk_total_codons / gk_assessable_codons)
  } else {
    NA_real_
  }

  d_n_bg <- if (bg_assessable_codons > 0L) {
    bg_nonsynonymous_codons * (bg_total_codons / bg_assessable_codons)
  } else {
    NA_real_
  }

  d_n_nag <- if (nag_total_codons == 0L) {
    0
  } else if (nag_assessable_codons > 0L) {
    nag_nonsynonymous_codons * (nag_total_codons / nag_assessable_codons)
  } else {
    NA_real_
  }

  d_n_core <- if (core_total_codons == 0L) {
    0
  } else if (core_assessable_codons > 0L) {
    core_nonsynonymous_codons * (core_total_codons / core_assessable_codons)
  } else {
    NA_real_
  }

  # Total VP1-equivalent nucleotide difference: unambiguous nt substitutions
  # scaled to comparable span plus 1 event per in-frame deleted codon.
  nt_diff <- if (comparable_nt > 0L) {
    nt_substitutions * (vp1_nt / comparable_nt) + indel_codons
  } else {
    NA_real_
  }

  tibble(
    comparable_nt = comparable_nt,
    comparable_codons = comparable_codons,
    indel_codons = indel_codons,
    indel_events = as.integer(indel_events),
    internal_del_nt = as.integer(internal_del_nt),
    has_frameshift = has_frameshift,
    assessable_codons = assessable_codons,
    syn_assessable_codons = syn_assessable_codons,
    synonymous_codons = synonymous_codons,
    nonsynonymous_sub_codons = nonsynonymous_sub_codons,
    nonsynonymous_codons = nonsynonymous_codons,
    gk_total_codons = gk_total_codons,
    gk_assessable_codons = gk_assessable_codons,
    gk_nonsynonymous_codons = gk_nonsynonymous_codons,
    bg_total_codons = bg_total_codons,
    bg_assessable_codons = bg_assessable_codons,
    bg_nonsynonymous_codons = bg_nonsynonymous_codons,
    bg_exposure = as.numeric(bg_exposure),
    nag_total_codons = nag_total_codons,
    nag_assessable_codons = nag_assessable_codons,
    nag_nonsynonymous_codons = nag_nonsynonymous_codons,
    nag_exposure = as.numeric(nag_exposure),
    core_total_codons = core_total_codons,
    core_assessable_codons = core_assessable_codons,
    core_nonsynonymous_codons = core_nonsynonymous_codons,
    core_exposure = as.numeric(core_exposure),
    syn_nt_diffs = syn_nt_diffs,
    gk_nt_diffs = gk_nt_diffs,
    bg_nt_diffs = bg_nt_diffs,
    nag_nt_diffs = nag_nt_diffs,
    core_nt_diffs = core_nt_diffs,
    nt_substitutions = nt_substitutions,
    nt_diff = as.numeric(nt_diff),
    d_n = as.numeric(d_n),
    d_s = as.numeric(d_s),
    d_n_gk = as.numeric(d_n_gk),
    d_n_bg = as.numeric(d_n_bg),
    d_n_nag = as.numeric(d_n_nag),
    d_n_core = as.numeric(d_n_core),
    d_total = as.numeric(d_total),
    d_n_rate = as.numeric(d_n_rate),
    d_s_rate = as.numeric(d_s_rate)
  )
}

# Batch codon-level Hamming divergence table for a named character vector of
# Sabin-anchored VP1 sequences.
codon_divergence_table <- function(ref_nt, query_seqs,
                                   gatekeeper_codons = integer(0L),
                                   nag_codons = integer(0L)) {
  ids <- names(query_seqs)
  if (is.null(ids)) stop("query_seqs must be a named character vector")
  map2_dfr(unname(query_seqs), ids, function(seq, id) {
    bind_cols(
      tibble(accession = id),
      codon_divergence_stats(
        ref_nt, seq, label = id,
        gatekeeper_codons = gatekeeper_codons,
        nag_codons = nag_codons
      )
    )
  })
}

# All classifier-style sequence features are derived here so the reference
# classifier and any downstream surveillance analyses share the exact same
# codon-level Hamming + in-frame deletion definitions of d_n, d_s, and nt_diff.
sequence_stats <- function(sequence, label, sabin_vp1_nt, sabin_vp1_aa = NULL,
                           gatekeeper_codons = integer(0L),
                           nag_codons = integer(0L)) {
  div <- codon_divergence_stats(
    sabin_vp1_nt, sequence, label = label,
    gatekeeper_codons = gatekeeper_codons,
    nag_codons = nag_codons
  )
  aa <- translate_vp1_ambiguity_aware(sequence)
  tibble(
    aa_sequence = aa,
    vp1_aa_length = nchar(aa),
    n_ambiguous_aa = count_ambiguous_aa(aa),
    aa_changes = div$nonsynonymous_codons
  ) |>
    bind_cols(div)
}

# --- Intertypic VP1 Capsid Recombinant QC Screen -----------------------------
#
# Routine OPV surveillance occasionally encounters natural intertypic capsid
# recombinants — most notably Sabin-3 / Sabin-2 3'-VP1 crossovers between MSA
# codons 256 and 300 (crossing N-Ag3a at codons 286-290) and rare S2/S3
# crossovers (e.g. China 1997 penta-recombinant CHN1025). A single intertypic
# crossover instantaneously injects 6-48 heterotypic nucleotides (and 4 N-Ag3a
# amino-acid changes for S3/S2), inflating apparent d_s and d_n_nag and falsely
# spoofing a cVDPV signal in evolutionarily Sabin-like isolates.
#
# Detection uses an exact O(L) Kadane maximum-gain contiguous subarray scan on
# POLIO_unified MSA coordinates comparing each query sequence against the two
# heterotypic Sabin references (AY184219 / AY184220 / AY184221).

.kadane_max_subarray <- function(x) {
  best_sum <- 0L
  best_s <- 1L
  best_e <- 0L
  cur_sum <- 0L
  cur_s <- 1L
  for (k in seq_along(x)) {
    v <- x[[k]]
    if (cur_sum + v <= 0L) {
      cur_sum <- 0L
      cur_s <- k + 1L
    } else {
      cur_sum <- cur_sum + v
      if (cur_sum > best_sum) {
        best_sum <- cur_sum
        best_s <- cur_s
        best_e <- k
      }
    }
  }
  c(gain = best_sum, start = best_s, end = best_e)
}

.msa_codon_to_serotype_nt_idx <- function(msa_map, serotype) {
  col_name <- paste0(tolower(serotype), "_codon")
  msa_codons <- msa_map[[col_name]]
  src_idx <- rep(NA_integer_, nrow(msa_map) * 3L)
  for (i in seq_len(nrow(msa_map))) {
    ck <- msa_codons[[i]]
    if (!is.na(ck)) {
      src_idx[(3L * i - 2L):(3L * i)] <- (3L * ck - 2L):(3L * ck)
    }
  }
  src_idx
}

build_sabin_msa_reference_matrix <- function(msa_map = NULL,
                                             project_dir = getwd(),
                                             data_dir = file.path("data", "curated"),
                                             reference_dir = file.path("data", "reference")) {
  if (is.null(msa_map)) {
    msa_map <- read_vp1_msa_codon_map(project_dir = project_dir, reference_dir = reference_dir)
  }
  n_nt <- nrow(msa_map) * 3L
  sts <- c("PV1", "PV2", "PV3")
  ref_mat <- matrix("-", nrow = length(sts), ncol = n_nt, dimnames = list(sts, NULL))
  for (st in sts) {
    ref <- read_sabin_vp1(st, project_dir = project_dir, data_dir = data_dir)
    r_chr <- split_chars(ref$nt)
    src_idx <- .msa_codon_to_serotype_nt_idx(msa_map, st)
    ok <- !is.na(src_idx)
    ref_mat[st, ok] <- r_chr[src_idx[ok]]
  }
  ref_mat
}

detect_vp1_intertypic_recombinant_table <- function(query_seqs,
                                                    serotype,
                                                    ref_msa = NULL,
                                                    msa_map = NULL,
                                                    project_dir = getwd(),
                                                    data_dir = file.path("data", "curated"),
                                                    reference_dir = file.path("data", "reference"),
                                                    min_nt_gain = 6L,
                                                    max_other_mm = 2L,
                                                    max_other_frac = 0.25) {
  serotype <- match.arg(serotype, c("PV1", "PV2", "PV3"))
  ids <- names(query_seqs)
  if (is.null(ids)) stop("query_seqs must be a named character vector")
  if (length(ids) == 0L) {
    return(tibble(
      accession = character(),
      vp1_is_intertypic_recombinant = logical(),
      vp1_recomb_partner = character(),
      vp1_recomb_msa_start_codon = integer(),
      vp1_recomb_msa_end_codon = integer(),
      vp1_recomb_nt_gain = integer(),
      vp1_recomb_seg_own_mm = integer(),
      vp1_recomb_seg_other_mm = integer(),
      vp1_recomb_residual_nt = integer()
    ))
  }

  if (is.null(msa_map)) {
    msa_map <- read_vp1_msa_codon_map(project_dir = project_dir, reference_dir = reference_dir)
  }
  if (is.null(ref_msa)) {
    ref_msa <- build_sabin_msa_reference_matrix(
      msa_map = msa_map, project_dir = project_dir,
      data_dir = data_dir, reference_dir = reference_dir
    )
  }

  n_nt <- ncol(ref_msa)
  src_idx <- .msa_codon_to_serotype_nt_idx(msa_map, serotype)
  ok_msa <- which(!is.na(src_idx))
  src_valid <- src_idx[ok_msa]
  own_ref <- ref_msa[serotype, ]
  other_types <- setdiff(c("PV1", "PV2", "PV3"), serotype)

  # Precompute masks for each heterotypic Sabin parent
  own_acgt <- own_ref %in% .UNAMBIGUOUS_BASES
  oth_refs <- lapply(other_types, function(ot) ref_msa[ot, ])
  oth_acgts <- lapply(oth_refs, function(r) r %in% .UNAMBIGUOUS_BASES)
  names(oth_refs) <- other_types
  names(oth_acgts) <- other_types

  n_seq <- length(ids)
  is_rec <- logical(n_seq)
  partner <- rep(NA_character_, n_seq)
  start_c <- rep(NA_integer_, n_seq)
  end_c <- rep(NA_integer_, n_seq)
  gain_v <- integer(n_seq)
  own_mm_v <- integer(n_seq)
  oth_mm_v <- integer(n_seq)
  resid_v <- rep(NA_integer_, n_seq)

  q_list <- strsplit(chartr("U.", "T-", toupper(unname(query_seqs))), "", fixed = TRUE)
  s_buf <- rep("-", n_nt)

  for (i in seq_len(n_seq)) {
    s_buf[] <- "-"
    s_buf[ok_msa] <- q_list[[i]][src_valid]
    s_acgt <- s_buf %in% .UNAMBIGUOUS_BASES

    best_gain <- 0L
    best_s <- 1L
    best_e <- 0L
    best_ot <- NA_character_
    best_own_mm <- 0L
    best_oth_mm <- 0L
    best_tot_own <- NA_integer_

    for (ot in other_types) {
      valid <- s_acgt & own_acgt & oth_acgts[[ot]]
      diff_vec <- as.integer(valid & (s_buf != own_ref)) - as.integer(valid & (s_buf != oth_refs[[ot]]))
      kres <- .kadane_max_subarray(diff_vec)
      if (kres[["gain"]] > best_gain) {
        best_gain <- as.integer(kres[["gain"]])
        best_s <- as.integer(kres[["start"]])
        best_e <- as.integer(kres[["end"]])
        best_ot <- ot
        idx <- best_s:best_e
        best_own_mm <- as.integer(sum(valid[idx] & (s_buf[idx] != own_ref[idx])))
        best_oth_mm <- as.integer(sum(valid[idx] & (s_buf[idx] != oth_refs[[ot]][idx])))
        best_tot_own <- as.integer(sum(valid & (s_buf != own_ref)))
      }
    }

    gain_v[[i]] <- best_gain
    own_mm_v[[i]] <- best_own_mm
    oth_mm_v[[i]] <- best_oth_mm
    if (best_gain > 0L) {
      partner[[i]] <- best_ot
      start_c[[i]] <- as.integer((best_s + 2L) %/% 3L)
      end_c[[i]] <- as.integer((best_e + 2L) %/% 3L)
      resid_v[[i]] <- as.integer(best_tot_own - best_gain)
      if (best_gain >= min_nt_gain &&
          best_oth_mm <= max_other_mm &&
          best_own_mm > 0L &&
          (best_oth_mm / best_own_mm) <= max_other_frac) {
        is_rec[[i]] <- TRUE
      }
    }
  }

  tibble(
    accession = ids,
    vp1_is_intertypic_recombinant = is_rec,
    vp1_recomb_partner = if_else(is_rec, partner, NA_character_),
    vp1_recomb_msa_start_codon = if_else(is_rec, start_c, NA_integer_),
    vp1_recomb_msa_end_codon = if_else(is_rec, end_c, NA_integer_),
    vp1_recomb_nt_gain = gain_v,
    vp1_recomb_seg_own_mm = own_mm_v,
    vp1_recomb_seg_other_mm = oth_mm_v,
    vp1_recomb_residual_nt = resid_v
  )
}

# Purely descriptive empirical lineage-weighted per-codon nonsynonymous
# substitution frequencies along POLIO_unified MSA coordinates (no per-site
# survival model or shrinkage priors). Uses the same IUPAC Option 2 AA-resolution
# rule as `codon_divergence_stats()`.
summarize_vp1_codon_frequencies <- function(training_df,
                                            gatekeeper_tier = "primary",
                                            project_dir = getwd(),
                                            data_dir = file.path("data", "curated"),
                                            reference_dir = file.path("data", "reference")) {
  df <- training_df |> filter(!is.na(y), !is.na(d_s))
  if ("is_technical_replicate" %in% names(df)) {
    df <- df |> filter(!is_technical_replicate)
  }

  gk_cat <- if (gatekeeper_tier == "none") NULL else read_vp1_gatekeeper_sites(project_dir, reference_dir)
  msa_map <- validate_vp1_msa_codon_map(project_dir, data_dir, reference_dir)

  extract_z_mat <- function(ref_nt, query_seqs) {
    ref_nt <- chartr("U.", "T-", toupper(ref_nt))
    vp1_nt <- nchar(ref_nt)
    vp1_codons <- vp1_nt %/% 3L
    r_chr <- split_chars(ref_nt)
    r_cod_mat <- matrix(r_chr, nrow = 3L, ncol = vp1_codons)
    r_cod <- paste0(r_cod_mat[1L, ], r_cod_mat[2L, ], r_cod_mat[3L, ])
    r_aa <- unname(.CODON_TABLE[r_cod])
    pos_idx <- seq_len(vp1_nt)

    n <- length(query_seqs)
    Z <- matrix(NA_integer_, nrow = n, ncol = vp1_codons)
    for (i in seq_len(n)) {
      q_nt <- chartr("U.", "T-", toupper(query_seqs[[i]]))
      q_chr <- split_chars(q_nt)
      q_mat <- q_chr != "-"
      if (!any(q_mat)) next
      mat_idx <- which(q_mat)
      int_gap <- (pos_idx >= mat_idx[[1L]] & pos_idx <= mat_idx[[length(mat_idx)]]) & (q_chr == "-")
      q_cod_mat <- matrix(q_chr, nrow = 3L, ncol = vp1_codons)
      comp_cod <- colSums(matrix(q_chr %in% .UNAMBIGUOUS_BASES, nrow = 3L, ncol = vp1_codons)) == 3L
      del_cod <- colSums(matrix(int_gap, nrow = 3L, ncol = vp1_codons)) > 0L
      any_gap_cod <- colSums(matrix(q_chr == "-", nrow = 3L, ncol = vp1_codons)) > 0L
      iupac_cod <- !comp_cod & !del_cod & !any_gap_cod

      row_z <- rep(NA_integer_, vp1_codons)
      if (any(comp_cod)) {
        idx_c <- which(comp_cod)
        q_cods <- paste0(q_cod_mat[1L, idx_c], q_cod_mat[2L, idx_c], q_cod_mat[3L, idx_c])
        row_z[idx_c] <- as.integer(unname(.CODON_TABLE[q_cods]) != r_aa[idx_c])
      }
      if (any(iupac_cod)) {
        for (k in which(iupac_cod)) {
          qb <- q_cod_mat[, k]
          b1 <- .IUPAC_BASES[[qb[[1L]]]]
          b2 <- .IUPAC_BASES[[qb[[2L]]]]
          b3 <- .IUPAC_BASES[[qb[[3L]]]]
          n1 <- length(b1); n2 <- length(b2); n3 <- length(b3)
          alts <- paste0(
            rep(b1, each = n2 * n3),
            rep(rep(b2, each = n3), times = n1),
            rep(b3, times = n1 * n2)
          )
          alt_aas <- unname(.CODON_TABLE[alts])
          if (all(alt_aas == r_aa[[k]])) {
            row_z[[k]] <- 0L
          } else if (!(r_aa[[k]] %in% alt_aas)) {
            row_z[[k]] <- 1L
          }
        }
      }
      if (any(del_cod)) row_z[del_cod] <- 1L
      Z[i, ] <- row_z
    }
    Z
  }

  map_dfr(c("PV1", "PV2", "PV3"), function(vt) {
    sub <- df |> filter(as.character(virus_type) == vt)
    if (nrow(sub) == 0L) return(tibble())
    w <- if ("w_cluster_epoch" %in% names(sub)) as.numeric(sub$w_cluster_epoch) else rep(1, nrow(sub))
    is_c <- as.integer(sub$y) == 1L
    w_c <- w[is_c]; w_i <- w[!is_c]

    seqs <- read_fasta_sequences(file.path(project_dir, data_dir, sprintf("%s_vp1.fasta.gz", vt)))
    ref_nt <- unname(seqs[[unname(sabin_ref_accession[[vt]])]])
    Z <- extract_z_mat(ref_nt, unname(seqs[sub$accession]))
    L <- ncol(Z)

    c_col <- paste0(tolower(vt), "_codon")
    a_col <- paste0(tolower(vt), "_aa")
    vt_map <- msa_map[!is.na(msa_map[[c_col]]), , drop = FALSE] |> arrange(.data[[c_col]])
    stopifnot(nrow(vt_map) == L)

    gk_idx <- vp1_gatekeeper_codons(
      vt, tier = gatekeeper_tier, catalog = gk_cat,
      project_dir = project_dir, reference_dir = reference_dir
    )
    comp_vec <- ifelse(seq_len(L) %in% gk_idx, "GK", ifelse(vt_map$is_nag, "N-Ag", "Core"))

    c_grps <- unique(sub$lineage_group_id[is_c])
    i_grps <- unique(sub$lineage_group_id[!is_c])

    map_dfr(seq_len(L), function(j) {
      zj <- Z[, j]
      zc <- zj[is_c]; zi <- zj[!is_c]
      ok_c <- !is.na(zc); ok_i <- !is.na(zi)
      wf_c <- if (any(ok_c) && sum(w_c[ok_c]) > 0) sum(w_c[ok_c] * zc[ok_c]) / sum(w_c[ok_c]) else NA_real_
      wf_i <- if (any(ok_i) && sum(w_i[ok_i]) > 0) sum(w_i[ok_i] * zi[ok_i]) / sum(w_i[ok_i]) else NA_real_
      tibble(
        virus_type = vt,
        msa_codon = vt_map$msa_codon[[j]],
        vp1_codon = j,
        ref_aa = vt_map[[a_col]][[j]],
        structural_region = vt_map$structural_region[[j]],
        compartment = comp_vec[[j]],
        n_c_lin_mut = length(unique(sub$lineage_group_id[is_c & !is.na(zj) & zj == 1L])),
        n_c_lin_tot = length(c_grps),
        n_i_lin_mut = length(unique(sub$lineage_group_id[!is_c & !is.na(zj) & zj == 1L])),
        n_i_lin_tot = length(i_grps),
        wfreq_c = wf_c,
        wfreq_i = wf_i,
        wfreq_diff_c_minus_i = wf_c - wf_i
      )
    })
  })
}
