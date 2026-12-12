# iVDPV vs. cVDPV classifier (v2.1)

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
2. **Joint two-channel saturating `vead044` Negative Binomial trajectory model (`gen_vead044_nb_core_nag`, Option 1A)**:
   - **Core channel**: universal purifying-selection ODE with strictly ordered $\mu^{\text{core}}_{C,s}(t_s) < \mu^{\text{core}}_{I,s}(t_s)$ across all three serotypes, hierarchically regularized serotype-specific permissive-site ceilings $M_{I,\text{core},s} = L_{\text{core},s}\,\text{logit}^{-1}(-u_{I,s}) \in (0, L_{\text{core},s})$ (pooling PV3 cleanly to the cross-serotype mean while allowing PV1 ≈ `20` vs. PV2 ≈ `65` permissible core codons), and shared cVDPV purging increment $\Delta\kappa_{\text{core}}$ ($M_{C,\text{core}} \approx 2.3$).
   - **N-Ag channel**: same saturating ODE plus a zero-centered shrunk serotype early transmission-adaptation offset $\delta^{\text{nag}}_s$ gated smoothly by $(1 - e^{-d_s/\tau_{\text{rev}}})$ so Sabin origin neutrality holds identically at $d_s = 0$. Automatically shrinks to $\approx 0$ for PV1 (`-0.06`) and PV2 (`-0.31`) while accommodating PV3's early `N-Ag3a` burst (`+1.06`), completely un-inverting PV3 out-of-episode (LOCO-CV AUC `0.259 -> 0.641`, log-loss `0.793 -> 0.615`, cal slope `-3.38 -> +1.30`; overall episode AUC `0.734 -> 0.803`, log-loss `0.577 -> 0.543`).
3. **GPEI VDPV-threshold observation model (training only; untruncated prediction everywhere)**:
   - Training conditions GPEI threshold-ascertained rows (`PV1`/`PV3` $\ge 10$ nt, `PV2` $\ge 6$ nt) on $Y_{\text{core}} + Y_{\text{nag}} \ge y_{\min,\text{bg},i}$ via exact positive discrete convolution while keeping epidemiologically linked sub-threshold rows (`n = 20`) strictly uncensored.
   - Prediction always uses the smooth **untruncated generative LLR** ($\text{LLR}_{\text{core}} + \text{LLR}_{\text{nag}}$), enabling continuous scoring below, at, and above the GPEI VDPV cutoff and validated externally against `n = 3,391` held-out `Sabin-like` sequences.
4. **Companion `1C` site-level cloglog survival discovery layer (`utils/R/site_discovery.R`)**:
   - Fits single-codon survival hazards $P(z_{i,j}=1) = 1 - \exp(-h_{j,k,s}\,\tau_{r,k,s}(t_s))$ with sparse Student-$t_3$ shrinkage on `POLIO_unified` MSA coordinates, directly explaining `1A` at residue resolution (`PV3` `N-Ag3a` `D290/N287/N288` + `M105`, `PV2` `P21` vs. C-purified `V77/R103/N171/A218/F280/P294`, and homologous `MSA 299` `PV1:S295 / PV2:P294`).
5. **Prior-free directional evidence + explicit prior composition & mechanistic proxy**:
   - Reports conditional $\text{LLR}$ (total, `Core`, and `N-Ag`), balanced `cVDPVness` $p_{0.5} = \text{logit}^{-1}(\text{LLR})$, 95% CIs, explicit `support_flag` (including `pv3_limited_support`), separate composition with fetch-verified 2016–2024 GPEI serotype priors, and `relative_fitness_proxy_vead044` $= 0.95^{(2200/900)\max(d_n^{\text{core}} - \mu^{\text{core}}_{C,s}(d_s), 0)}$ (sequence-based proxy, not an empirically fitted transmission outcome). Wild polioviruses (`wild`) remain strictly `out_of_scope_wild`. Excel operational simplification is tabled for later transparency packaging (`vead044_two_channel_params.csv` carries exact `< 1e-10` R-parity parameters).

See [docs/modeling-plan.md](docs/modeling-plan.md) for the complete statistical design, validation protocol, and open research notes.

This repository contains only the public curated-GenBank classifier — extracted reference VP1 alignments, canonical metadata, training/validation pipeline, figures, tests, Excel formulas, and shared utilities in `utils/R/`. Country-specific surveillance applications and any non-public surveillance data live in a private continuation not published here.

## Canonical data source & refresh workflow

Reference VP1 alignments and epidemiology-first metadata are extracted from [`enterovirus-genbank-curated`](https://famulare.github.io/enterovirus-genbank-curated/) (currently extracted from working **Release 5.5.0** / `feat/vdpv-lineage-groups`, schema `2.4.1`; full provenance and SHA-256 digests in `data/curated/source_manifest.json`):

- `data/curated/PV{1,2,3}_vp1.fasta.gz` — Sabin-anchored codon-aligned VP1 nucleotide sequences (`906` / `903` / `900` nt), with `AY184219` / `AY184220` / `AY184221` placed first in each file.
- `data/curated/poliovirus_vp1_metadata.tsv.gz` — All 28 canonical vouched poliovirus columns (including curated `vdpv_lineage_group` and `vdpv_lineage_group_status`), linked GenBank citation fields (`pubmed_id`, `reference_title`), optional reconciliation fields (`specimen_replicate_group`, `vdpv_lineage_reconciliation_action`), and VP1 alignment QC metrics.
- `data/reference/vp1_gatekeeper_sites.csv` — Literature-anchored canonical VP1 gatekeeper codon catalog verified against `AY184219` / `AY184220` / `AY184221`.
- `data/reference/vp1_msa_codon_map.csv` — Cross-serotype `POLIO_unified` VP1 MSA codon homology map (`306` MSA columns) and canonical `N-Ag1`/`N-Ag2`/`N-Ag3a`/`Core` assignments verified against Sabin-1/2/3 references.

### Divergence, lineage-grouping, & inclusion conventions

- **Codon-level Hamming counting (`utils/R/common.R::codon_divergence_stats`)**:
  - `comparable_codons`: VP1 codons where both Sabin reference and query carry three unambiguous `A/C/G/T` bases; IUPAC ambiguity codes reduce the denominator instead of creating false mismatches.
  - **In-frame deletions as difference signal**: internal deletions inside a sequence's covered VP1 span count per affected codon (`indel_codons`) toward `d_n` / `bg_nonsynonymous_codons` and `assessable_codons = comparable_codons + indel_codons`. Leading/trailing gaps are missing coverage, not deletions. Frameshifts and internal stops are excluded.
- **Retained canonical `poliovirus_classification` classes** (vouched, `engineered_or_construct == FALSE`, VP1 coverage ≥ 95%): `Sabin-like`, `nOPV`, `nOPV-L`, `VDPV`, `VDPV-n`, `iVDPV`, `cVDPV`, `cVDPV-n`, and `wild`.
- **Classifier training set (Release 5.5.0)**: `1,718` complete-VP1 records (`1,539` `cVDPV`/`cVDPV-n` vs. `179` `iVDPV`), yielding **`1,673` active records across `96` curated `vdpv_lineage_group`s** (`97` group×class units including the unified cross-class USA 2005 Amish spillover `PV1-USA-2005-1`) after collision-safe deduplication of `45` confirmed same-isolate / technical re-sequencing twins (`29` PV1, `15` PV2, `1` PV3):
  - `PV1`: `9` cVDPV (`n = 259`), `7` iVDPV (`n = 50`)
  - `PV2`: `56` cVDPV (`n = 1,182`, incl. `4` `cVDPV-n` emergences, `n = 25`), `14` iVDPV (`n = 71`)
  - `PV3`: `4` cVDPV (`n = 53`), `7` iVDPV (`n = 58`) — explicitly annotated `pv3_limited_support`

### Refreshing from a new `enterovirus-genbank-curated` release

```bash
python3 scripts/extract_curated_data.py --curated-dir /path/to/enterovirus-genbank-curated
Rscript analyses/genbank-classifier/distinguish_i_from_c.R
Rscript tests/test_classifier.R
Rscript tests/test_v2_modeling.R
```

For the extended 14-model + 3-tier gatekeeper ablation benchmark, run:

```bash
Rscript analyses/genbank-classifier/run_benchmark_ablation.R
```

## Classifier artifacts (`analyses/genbank-classifier/`)

Running `Rscript analyses/genbank-classifier/distinguish_i_from_c.R` writes:

- `classifier_artifacts.rds`: v2.1 (`schema_version = "v2.1"`) bundle containing `primary_model` (`gen_vead044_nb_core_nag`), `baseline_1ch_model`, `gatekeeper_catalog`, `msa_codon_map`, `grouping_source`, `cluster_summary`, `training_scores` (with both full-fit and out-of-lineage `loco_*` predictions), `loco_overall`, `loco_ds_binned`, `loco_per_episode`, `loco_cvdpv_n`, `loco_amish_spillover`, `chronological_holdout`, `ood_env_vdpv`, `extrapolation_audit`, `sabin_like_validation`, `site_discovery_1c`, `prior_scenarios`, `two_channel_params`, `excel_export`, color maps, and `source_manifest`.
- `processed_reference_meta.rds` & `.csv`: full processed reference table across all retained canonical classes with MSA-aligned `GK`/`N-Ag`/`Core` divergence metrics, GPEI truncation floors, curated lineage groups, v2.1 `llr`/`llr_core`/`llr_nag`/`p_balanced`/`support_flag`, GPEI 2016–2024 posterior probabilities, and `relative_fitness_proxy_vead044`.
- Validation, discovery, & parameter tables: `cluster_summary.csv`, `classifier_training_scores.csv`, `loco_model_comparison.csv`, `loco_ds_binned.csv`, `loco_per_episode.csv`, `loco_cvdpv_n_transport.csv`, `loco_amish_spillover.csv`, `chronological_holdout.csv`, `ood_env_vdpv_audit.csv`, `extrapolation_audit.csv`, `sabin_like_early_validation.csv`, `site_discovery_1c_{sites,baselines,permissibility,micro_closure,msa_homologs}.csv`, `gpei_prior_scenarios.csv`, `vead044_two_channel_params.csv`, `vead044_excel_params.csv`, `excel_lambda_formulas.txt`, and `classifier_color_map.csv`.
- Figures:
  - `vead044_trajectories.png` — two-channel (`Structural Core` + `Antigenic Loops N-Ag`) saturating cVDPV vs. iVDPV trajectories and 80% NB predictive bands.
  - `vead044_trajectory_residuals.png` — cluster-epoch-weighted LOESS trajectory residuals across `Core` and `N-Ag` by serotype and class.
  - `classifier_serotype_dnds.png` — two-panel GPEI decision surface on the universal monotone Structural Core channel: conditional $(d_s, d_n^{\text{core}})$ contours (Panel A) and transformed $(d_n^{\text{core}} + d_s,\, d_n^{\text{core}}/(d_n^{\text{core}} + d_s))$ view (Panel B).
  - `sabin_like_early_validation.png` — external held-out validation (`n = 3,391` `Sabin-like` sequences, zero training leakage) comparing untruncated vs. left-truncated early trajectories and below-threshold scoring smoothness.
  - `site_discovery_1c_msa.png` — `1C` single-codon cloglog survival discovery Manhattan plot across `POLIO_unified` VP1 MSA coordinates (`1..306`) with shaded `N-Ag1`/`N-Ag2`/`N-Ag3a` bands.
  - `cVDPVness.png` — prior-free balanced `cVDPVness` across all Sabin-derived poliovirus classes with indeterminate shading.
  - `relative_fitness_model.png` — updated `vead044` Core deleterious-load mechanistic proxy by serotype and class.
  - `gpei_prior_sensitivity.png` — mapping from sequence $\text{LLR}$ to posterior $P(\text{cVDPV})$ under neutral and published 2016–2024 GPEI serotype priors.
