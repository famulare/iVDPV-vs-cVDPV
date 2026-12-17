# iVDPV vs. cVDPV directional risk score (v2.2)

## What this project does

Polio eradication depends on telling apart two failure modes for vaccine-derived polioviruses (VDPV):

- **Circulating VDPV (cVDPV)** — OPV-derived virus (Sabin or nOPV) that has reverted toward neurovirulence and gained enough community transmission to sustain itself in an undervaccinated population. Outbreak driver.
- **Immunodeficiency-associated VDPV (iVDPV)** — OPV-derived virus that has continued evolving inside a single immunocompromised host who cannot clear the infection. Long-term shedder.

Both descend from oral polio vaccine, but they differ in *how* they evolve. Intrahost evolution accumulates nonsynonymous mutations with little inter-host purging, whereas community circulation imposes purifying selection on deleterious nonsynonymous mutations while allowing rapid reversion at canonical Sabin attenuation ("gatekeeper") sites and (in Sabin-3) rapid antigenic surface-loop adaptation (Wong, Gauld, & Famulare 2023, *Virus Evolution* 9(2):vead044).

This repository builds a **strictly $d_s$-conditional two-channel generative trajectory classifier** over Sabin-anchored VP1 sequences (`AY184219` / `AY184220` / `AY184221`):
1. **Three-way `POLIO_unified` MSA-aligned VP1 compartment partition (`data/reference/vp1_gatekeeper_sites.csv`, `data/reference/vp1_msa_codon_map.csv`)**:
   - **Gatekeepers (`d_n_gk`)**: primary literature-anchored Sabin VP1 attenuation/suppressor sites (`PV1`: `88, 90, 99, 106`; `PV2`: `143`; `PV3`: `6, 54`) stripped from background scoring.
   - **Antigenic Surface Loops (`N-Ag`, ~28–31 non-gatekeeper codons)**: canonical crystal-structure epitopes mapped homologously across serotypes via `POLIO_unified_aln.fasta.gz` — `N-Ag1`/BC-loop (MSA `90–107`: PV1/PV2 `89–106`, PV3 `87–104`), `N-Ag2`/EF-loop (MSA `222–229`: PV1/PV2 `221–226`, PV3 `219–225`), and `N-Ag3a`/C-term (MSA `290–296`: PV1 `286–292`, PV2 `286–291`, PV3 `285–290`).
   - **Structural Core (`Core`, ~267–270 codons)**: all remaining non-gatekeeper VP1 codons (`bg = Core + N-Ag`, including in-frame deletions, modeled as raw integer counts with exact assessable-codon exposures $E_{\text{core}}, E_{\text{nag}}$).
2. **Joint two-channel saturating Negative Binomial trajectory model (`two_channel_core_nag`)**:
   - **Core channel**: universal purifying-selection ODE with strictly ordered $\mu^{\text{core}}_{C,s}(t_s) < \mu^{\text{core}}_{I,s}(t_s)$ across all three serotypes, hierarchically regularized serotype-specific permissive-site ceilings $M_{I,\text{core},s} = L_{\text{core},s}\,\text{logit}^{-1}(-u_{I,s}) \in (0, L_{\text{core},s})$ (pooling PV3 cleanly to the cross-serotype mean while allowing PV1 ≈ `31` vs. PV2 ≈ `89` permissible core codons), and shared cVDPV purging increment $\Delta\kappa_{\text{core}}$ ($M_{C,\text{core}} \approx 2.2\text{--}2.3$).
   - **N-Ag channel**: same saturating ODE plus a zero-centered shrunk serotype early transmission-adaptation offset $\delta^{\text{nag}}_s$ gated smoothly by $(1 - e^{-d_s/\tau_{\text{rev}}})$ so Sabin origin neutrality holds identically at $d_s = 0$. Automatically shrinks to $\approx 0$ for PV1 (`-0.11`) and PV2 (`-0.32`) while accommodating PV3's early `N-Ag3a` burst (`+1.10`), un-inverting PV3 out-of-episode (LOCO-CV AUC `0.224 -> 0.617`, log-loss `0.865 -> 0.632`, cal slope `1.06`; overall episode AUC `0.734 -> 0.806`, log-loss `0.570 -> 0.536`, isolate AUC `0.879`).
3. **GPEI VDPV-threshold observation model (training only; untruncated prediction everywhere)**:
   - Training conditions GPEI threshold-ascertained rows (`PV1`/`PV3` $\ge 10$ nt, `PV2` $\ge 6$ nt) on $Y_{\text{core}} + Y_{\text{nag}} \ge y_{\min,\text{bg},i}$ via exact positive discrete convolution while keeping epidemiologically linked sub-threshold rows (`n = 20`) strictly uncensored.
   - Prediction always uses the smooth **untruncated generative LLR** ($\text{LLR}_{\text{core}} + \text{LLR}_{\text{nag}}$), enabling continuous scoring below, at, and above the GPEI VDPV cutoff. Figure 3 describes scores for `3,394` held-out `Sabin-like` sequences. The early trajectory diagnostic uses the `3,382` with $d_s \le 5.5$.
4. **Sequence-level intra-VP1 intertypic recombinant QC guardrail (`utils/R/common.R::detect_vp1_intertypic_recombinant_table`)**:
   - Exact $O(L)$ Kadane maximum-gain contiguous heterotypic-segment scan (Bentley 1984) on `POLIO_unified` MSA coordinates comparing each query sequence against heterotypic Sabin references (`AY184219`/`AY184220`/`AY184221`).
   - Flags intra-VP1 intertypic recombinants (e.g., `S3/S2` 3'-VP1 crossovers spanning `N-Ag3a` codons `286–290` and `S2/S3` crossovers) as `qc_fail_vp1_capsid_recombinant` and excludes them from scoring. The screen flagged the 24 curated recombinant lineages (23 PV3 and one PV2) and flagged no records among the 1,967 labeled or 3,394 Sabin-like sequences in this release.
5. **Descriptive empirical codon substitution frequencies (`utils/R/common.R::summarize_vp1_codon_frequencies`)**:
   - Computes lineage-weighted per-codon nonsynonymous substitution frequencies directly from aligned VP1 sequences on `POLIO_unified` MSA coordinates (no separate per-site Bayesian survival model, as independent sparse per-site priors over-shrink diffuse Core purifying selection), showing `PV3` `N-Ag3a` (`N287/N288/D290`) and `M105` enrichment alongside broad `Core` excess in `PV1`/`PV2`.
6. **Prior-free directional evidence + explicit prior composition & mechanistic proxy**:
   - Reports conditional $\text{LLR}$ (total, `Core`, and `N-Ag`), balanced `cVDPVness` $p_{0.5} = \text{logit}^{-1}(\text{LLR})$, approximate 95% parameter uncertainty intervals, explicit `support_flag` (including `pv3_limited_support` and `qc_fail_vp1_capsid_recombinant`), separate composition with illustrative 2016–2024 GPEI serotype scenarios, model-referenced excess VP1 Core differences $\Delta d_n^{\text{core}} = \max(d_n^{\text{core}} - \mu^{\text{core}}_{C,s}(d_s), 0)$, and an illustrative infectivity-scaling extrapolation from Wong, Gauld, & Famulare (2023) $0.95^{(7440 / L_{\text{VP1},s}) \Delta d_n^{\text{core}}}$ (applying the arithmetic reciprocal of Wong et al.'s `903/7,440` length ratio with $s_{\text{inf,nonsyn,del}} = -0.05$ under this study's uniform-genome deleteriousness assumption; uncalibrated modeling exercise, not a measured transmission outcome). Wild polioviruses (`wild`) remain strictly `out_of_scope_wild`. Operational Excel simplification is tabled for later transparency packaging (`two_channel_model_params.csv` carries exact `< 1e-10` R-parity parameters).

See [docs/modeling-plan.md](docs/modeling-plan.md) for the complete statistical design, validation protocol, and open research notes.

This repository is a self-contained, reproducible public-GenBank implementation — extracted reference VP1 alignments, canonical metadata, training/validation pipeline, unclassified VDPV lineage analysis, publication figures/tables, tests, and shared utilities in `utils/R/`. No opaque `.rds` binaries are committed to git; local R model caches are built transparently on first run.

## Canonical data source & refresh workflow

Reference VP1 alignments and epidemiology-first metadata are extracted from locked [`enterovirus-genbank-curated`](https://famulare.github.io/enterovirus-genbank-curated/) **`main`** (**Release 5.5.0**, commit `04d159b`, schema `2.4.1`; full provenance and SHA-256 digests in `data/curated/source_manifest.json`):

- `data/curated/PV{1,2,3}_vp1.fasta.gz` — Sabin-anchored codon-aligned VP1 nucleotide sequences (`906` / `903` / `900` nt), with `AY184219` / `AY184220` / `AY184221` placed first in each file.
- `data/curated/poliovirus_vp1_metadata.tsv.gz` — All canonical vouched poliovirus columns (including complete `vdpv_lineage_group` across `cVDPV`, `cVDPV-n`, `iVDPV`, `VDPV`, and `VDPV-n`), linked GenBank citation fields (`pubmed_id`, `reference_title`), reconciliation fields (`specimen_replicate_group`, `vdpv_lineage_reconciliation_action`), and VP1 alignment QC metrics.
- `data/curated/vdpv_lineage_groups.tsv.gz` — Canonical lineage-group catalog (`display_label`, `primary_country`, `event_first_year`/`event_last_year`, `key_evidence_references`, `notes`) across all curated VDPV emergences, chronic shedders, and unclassified VDPV lineages.
- `data/reference/vp1_gatekeeper_sites.csv` — Literature-anchored canonical VP1 gatekeeper codon catalog verified against `AY184219` / `AY184220` / `AY184221`.
- `data/reference/vp1_msa_codon_map.csv` — Cross-serotype `POLIO_unified` VP1 MSA codon homology map (`306` MSA columns) and canonical `N-Ag1`/`N-Ag2`/`N-Ag3a`/`Core` assignments verified against Sabin-1/2/3 references.

### Divergence, lineage-grouping, & inclusion conventions

- **Codon-level Hamming & IUPAC Option-2 counting (`utils/R/common.R::codon_divergence_stats`)**:
  - `comparable_codons`: VP1 codons where both Sabin reference and query carry three unambiguous `A/C/G/T` bases.
  - **IUPAC ambiguity resolution**: nonsynonymous channels keep exact integer counts ($Y \in \{0, 1\}$): non-gap IUPAC codons whose expansions all match the Sabin amino acid (`TTT` vs. `TTY`, `CTA` vs. `CTY`, or 4-fold 3rd-pos `N`) remain in `assessable_codons` with $Y = 0$; codons where no expansion matches the Sabin amino acid (`GCT` vs. `ACY`) count $Y = 1$; only genuinely AA-ambiguous codons drop from the nonsynonymous denominator. For continuous $d_s$, strictly synonymous IUPAC diffs count `+1.0`, non-`N` heterozygous `ref/syn` mixtures contribute their uniform allele-mixture expectation (`0.5` for 2-base `R/Y/S/W/K/M`), and `N`/AA-ambiguous codons drop from `syn_assessable_codons`.
  - **In-frame deletions as difference signal**: internal deletions inside a sequence's covered VP1 span count per affected codon (`indel_codons`) toward `d_n` / `bg_nonsynonymous_codons` and `assessable_codons`. Leading/trailing gaps are missing coverage, not deletions. Frameshifts and internal stops are excluded.
- **Retained canonical `poliovirus_classification` classes** (vouched, `engineered_or_construct == FALSE`, VP1 coverage ≥ 95%): `Sabin-like`, `nOPV`, `nOPV-L`, `VDPV`, `VDPV-n`, `iVDPV`, `cVDPV`, `cVDPV-n`, and `wild`.
- **Classifier training set (locked Release 5.5.0 `main`)**: `1,967` complete-VP1 records (`1,745` `cVDPV`/`cVDPV-n` vs. `222` `iVDPV`), yielding **`1,914` active records across `103` curated `vdpv_lineage_group`s** (`104` group×class units including the unified cross-class USA 2005 Amish spillover `PV1-USA-2005-1`) after collision-safe deduplication of `53` confirmed same-isolate / technical re-sequencing twins (`REP-*`, `TECH-*`, and `ISO-*` twins within ≤2 nt):
  - `PV1`: `10` cVDPV (`n = 262`), `8` iVDPV (`n = 55`)
  - `PV2`: `59` cVDPV (`n = 1,377`, incl. `4` `cVDPV-n` emergences, `n = 25`), `15` iVDPV (`n = 96`)
  - `PV3`: `4` cVDPV (`n = 53`), `8` iVDPV (`n = 71`) — explicitly annotated `pv3_limited_support`
- **Unclassified `VDPV` / `VDPV-n` corpus (`analyses/vdpv-classification/`)**: `375` complete-VP1 records = `360` active isolates across **`213` canonical curated lineages** (`14` technical duplicates deduplicated) + `1` explicitly held-out upstream unresolved anomaly (`KX162715`).

### Refreshing from a new `enterovirus-genbank-curated` release

```bash
python3 scripts/extract_curated_data.py --curated-dir /path/to/enterovirus-genbank-curated
Rscript analyses/genbank-classifier/run_classifier_pipeline.R
Rscript analyses/vdpv-classification/classify_unclassified_vdpvs.R
Rscript analyses/paper-figures/make_paper_figures_and_tables.R
Rscript tests/test_classifier_pipeline.R
Rscript tests/test_mechanistic_model.R
```

## Classifier artifacts (`analyses/genbank-classifier/`)

Running `Rscript analyses/genbank-classifier/run_classifier_pipeline.R` — or running any downstream script (`classify_unclassified_vdpvs.R`, `make_paper_figures_and_tables.R`, or `tests/test_classifier_pipeline.R`) on a fresh clone, which auto-builds the local cache transparently via `load_or_build_classifier_cache()` — writes:

- **Gitignored local R caches (`analyses/genbank-classifier/cache/`):**
  - `classifier_model_bundle.rds` (gzipped): model bundle (`schema_version = "v2.2"`) containing `primary_model` (`two_channel_core_nag`), `baseline_single_channel_model` (`single_channel_bg_saturating`), `gatekeeper_catalog`, `msa_codon_map`, `grouping_source`, `cluster_summary`, `training_scores` (with both full-fit and out-of-lineage `loco_*` predictions), `loco_overall` (4-model comparator table), `loco_ds_binned`, `loco_per_episode`, `loco_cvdpv_n`, `loco_amish_spillover`, `chronological_holdout`, `ood_env_vdpv`, `extrapolation_audit`, `sabin_like_validation`, `codon_frequencies`, `prior_scenarios`, `two_channel_params`, color maps, and `source_manifest`.
  - `scored_vp1_reference_metadata.rds` (gzipped): full scored reference table across all retained canonical classes. Automatically invalidated and rebuilt if `data/curated/source_manifest.json` changes.
- `scored_vp1_reference_metadata.csv.gz`: gzipped full scored reference table across all retained canonical classes with MSA-aligned `GK`/`N-Ag`/`Core` divergence metrics, GPEI truncation floors, intra-VP1 recombinant QC columns, curated lineage groups, `llr`/`llr_core`/`llr_nag`/`p_balanced`/`support_flag`, GPEI 2016–2024 posterior probabilities, and `core_deleterious_load_proxy`.
- Validation, codon-frequency, & parameter tables: `cluster_summary.csv`, `classifier_training_scores.csv`, `loco_model_comparison.csv` (scoped 4-model comparator table: `two_channel_core_nag`, `single_channel_bg_saturating`, `logistic_two_channel`, `hgam_reml_two_channel`), `loco_ds_binned.csv`, `loco_per_episode.csv`, `loco_cvdpv_n_transport.csv`, `loco_amish_spillover.csv`, `chronological_holdout.csv`, `ood_env_vdpv_audit.csv`, `extrapolation_audit.csv`, `sabin_like_early_validation.csv`, `vp1_codon_frequencies.csv`, `gpei_prior_scenarios.csv`, and `two_channel_model_params.csv`.
- `ood_env_vdpv_audit.csv` retains 138 raw records at $d_s \ge 40$ per model. The paper removes three technical duplicates and reports 135 active isolates across 11 lineages. All have $d_s > 40$. The cohort includes multiple surveillance streams.
- Figures:
  - `two_channel_trajectories.png` — two-channel (`Structural Core` + `Antigenic Loops N-Ag`) saturating cVDPV vs. iVDPV trajectories and 80% NB predictive bands.
  - `two_channel_trajectory_residuals.png` — cluster-epoch-weighted LOESS trajectory residuals across `Core` and `N-Ag` by serotype and class.
  - `triage_decision_surfaces.png` — two-panel GPEI decision surface on the universal monotone Structural Core channel: conditional $(d_s, d_n^{\text{core}})$ contours (Panel A) and transformed $(d_n^{\text{core}} + d_s,\, d_n^{\text{core}}/(d_n^{\text{core}} + d_s))$ view (Panel B).
  - `sabin_like_early_validation.png` — early trajectory and score diagnostic for 3,382 of 3,394 held-out Sabin-like sequences ($d_s \le 5.5$). These samples lack reference cVDPV or iVDPV labels.
  - `cvdpv_score_by_class.png` — prior-free balanced `cVDPVness` across all Sabin-derived poliovirus classes with indeterminate shading.
  - `core_deleterious_load_proxy.png` — Structural Core deleterious-load mechanistic proxy by serotype and class.
  - `gpei_prior_sensitivity.png` — mapping from sequence $\text{LLR}$ to posterior $P(\text{cVDPV})$ under neutral and published 2016–2024 GPEI serotype priors.

## Unclassified `VDPV` / `VDPV-n` lineage classification (`analyses/vdpv-classification/`)

Running `Rscript analyses/vdpv-classification/classify_unclassified_vdpvs.R` produces:
- `vdpv_classification_summary.md` — 213 canonical lineages from 360 active isolates. QC excludes 24 lineages. Of the 189 remaining, 13 have iVDPV-like and eight have cVDPV-like median scores at 2:1. The other 168 fall below 2:1. The tiers describe sequence evidence. For seven of the 21 directional lineages, median isolate interval endpoints span even odds.
- `vdpv_lineage_classifications.csv` & `vdpv_isolate_classifications.csv` — complete per-lineage (earliest/median/latest) and per-isolate attribution tables with counterfactual unscreened clock scores for QC-excluded recombinants.
- `vdpv_lineage_classification.png` — two-panel attribution breakdown and Core triage map of all unclassified VDPV lineages.

## Plain-language paper figures & tables (`analyses/paper-figures/`)

Running `Rscript analyses/paper-figures/make_paper_figures_and_tables.R` generates the main manuscript figures and tables.
- `Fig1_vp1_biology_and_trajectories.png` — VP1 structural partition schematic + Core/N-Ag trajectories over approximate years since OPV.
- `Fig2_vp1_site_hotspots.png` — empirical lineage-weighted VP1 amino-acid substitution prevalence differences across `POLIO_unified` MSA coordinates (purely descriptive, gatekeepers excluded).
- `Fig3_heldout_accuracy_and_external_checks.png` — isolate coverage and conditional accuracy by synonymous divergence using held-out support flags, followed by descriptive score distributions. The last two rows compare isolate and lineage weighting.
- `Fig4_surveillance_triage_guide.png` — 3-zone visual Core triage map with landmark viruses + prior-to-posterior lookup curves.
- `Fig5_unclassified_vdpv_lineages.png` — lineage-level attribution of all `213` curated unclassified `VDPV` / `VDPV-n` lineages.
- `Table1_dataset_and_vp1_divergence.csv`, `Table2_heldout_triage_performance.csv`, `Table3_surveillance_triage_reference.csv`, `Table4_unclassified_vdpv_attribution.csv`, and combined formatted `paper_tables.md`.
