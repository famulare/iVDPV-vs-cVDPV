# iVDPV vs. cVDPV classifier (v2)

## What this project does

Polio eradication depends on telling apart two failure modes for vaccine-derived polioviruses (VDPV):

- **Circulating VDPV (cVDPV)** — OPV-derived virus (Sabin or nOPV) that has reverted toward neurovirulence and gained enough community transmission to sustain itself in an undervaccinated population. Outbreak driver.
- **Immunodeficiency-associated VDPV (iVDPV)** — OPV-derived virus that has continued evolving inside a single immunocompromised host who cannot clear the infection. Long-term shedder.

Both descend from oral polio vaccine, but they differ in *how* they evolve. Intrahost evolution accumulates nonsynonymous mutations with little inter-host purging, whereas community circulation imposes purifying selection on deleterious nonsynonymous mutations while allowing rapid reversion at canonical Sabin attenuation ("gatekeeper") sites (Wong, Gauld, & Famulare 2023, *Virus Evolution* 9(2):vead044).

This repository builds a **strictly $d_s$-conditional generative trajectory classifier** over Sabin-anchored VP1 sequences (`AY184219` / `AY184220` / `AY184221`):
1. **Gatekeeper site decomposition (`data/reference/vp1_gatekeeper_sites.csv`)**: strips primary literature-anchored Sabin VP1 attenuation/suppressor sites (`PV1`: codons `88, 90, 99, 106`; `PV2`: `143`; `PV3`: `6, 54`) from total nonsynonymous codon differences $d_n$, modeling raw integer non-gatekeeper counts (`bg_nonsynonymous_codons`, including in-frame deletions) with exact assessable-codon exposure $E$.
2. **Unified saturating `vead044` Negative Binomial trajectory model (`gen_vead044_nb_unified`)**: both regimes $k \in \{C, I\}$ share the same immigration–purging / permissive-site saturation ODE with fitted ceilings $M_k = \omega_0 / \kappa_k$ ($\kappa_C = \kappa_I + \Delta\kappa > \kappa_I \ge 0$), an additive serotype early-reversion burst $\alpha_s(1 - e^{-t_s/\tau_{\text{rev}}})$, and shared NB dispersion $\theta$:
   $$\mu_{k,s}(t_s) = E \cdot \left[\alpha_s\!\left(1 - e^{-t_s/\tau_{\text{rev}}}\right) + \frac{\omega_0}{\kappa_k}\!\left(1 - e^{-\kappa_k t_s}\right)\right], \qquad t_s = d_s + 0.5$$
3. **Prior-free directional evidence + explicit prior composition**: reports the conditional log-likelihood ratio $\text{LLR}(d_n^{\text{bg}} \mid d_s, s)$, balanced `cVDPVness` $p_{0.5} = \text{logit}^{-1}(\text{LLR})$, 95% uncertainty intervals, an explicit early-divergence / low-support status flag (`support_flag`, including `pv3_limited_support`), and separate composition with published GPEI 2016–2024 serotype priors or custom local priors.
4. **Closed-form Excel 365 `LAMBDA` export**: GAMMALN-free self-contained formulas (`=CVDPV_PROB(...)` and `=CVDPV_LLR(...)`) verified to `< 1e-10` numerical parity against R.
5. **Mechanistic deleterious-load proxy**: `relative_fitness_proxy_vead044` $= 0.95^{(2200/900)\max(d_n^{\text{bg}} - \mu_{C,s}(d_s), 0)}$ (sequence-based mechanistic proxy, not an empirically fitted transmission outcome). Wild polioviruses (`wild`) are retained in `processed_reference_meta` for downstream science but strictly marked `out_of_scope_wild` for the Sabin-anchored classifier.

See [docs/modeling-plan.md](docs/modeling-plan.md) for the complete statistical design, validation protocol, and open research notes.

This repository contains only the public curated-GenBank classifier — extracted reference VP1 alignments, canonical metadata, training/validation pipeline, figures, tests, Excel formulas, and shared utilities in `utils/R/`. Country-specific surveillance applications and any non-public surveillance data live in a private continuation not published here.

## Canonical data source & refresh workflow

Reference VP1 alignments and epidemiology-first metadata are extracted from [`enterovirus-genbank-curated`](https://famulare.github.io/enterovirus-genbank-curated/) (currently extracted from working **Release 5.5.0** / `feat/vdpv-lineage-groups`, schema `2.4.1`; full provenance and SHA-256 digests in `data/curated/source_manifest.json`):

- `data/curated/PV{1,2,3}_vp1.fasta.gz` — Sabin-anchored codon-aligned VP1 nucleotide sequences (`906` / `903` / `900` nt), with `AY184219` / `AY184220` / `AY184221` placed first in each file.
- `data/curated/poliovirus_vp1_metadata.tsv.gz` — All 28 canonical vouched poliovirus columns (including curated `vdpv_lineage_group` and `vdpv_lineage_group_status`), linked GenBank citation fields (`pubmed_id`, `reference_title`), optional reconciliation fields (`specimen_replicate_group`, `vdpv_lineage_reconciliation_action`), and VP1 alignment QC metrics.
- `data/reference/vp1_gatekeeper_sites.csv` — Literature-anchored canonical VP1 gatekeeper codon catalog verified against `AY184219` / `AY184220` / `AY184221`.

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

- `classifier_artifacts.rds`: v2 (`schema_version = "v2.0"`) bundle containing `primary_model` (`gen_vead044_nb_unified`), `gatekeeper_catalog`, `grouping_source`, `cluster_summary`, `training_scores` (with both full-fit and out-of-lineage `loco_*` predictions), `loco_overall`, `loco_ds_binned`, `loco_per_episode`, `loco_cvdpv_n`, `loco_amish_spillover`, `chronological_holdout`, `ood_env_vdpv`, `extrapolation_audit`, `prior_scenarios`, `excel_export`, color maps, and `source_manifest`.
- `processed_reference_meta.rds` & `.csv`: full processed reference table across all retained canonical classes with gatekeeper-split divergence metrics, curated lineage groups, v2 `llr`/`p_balanced`/`support_flag`, GPEI 2016–2024 posterior probabilities, and `relative_fitness_proxy_vead044`.
- Validation & export tables: `cluster_summary.csv`, `classifier_training_scores.csv`, `loco_model_comparison.csv`, `loco_ds_binned.csv`, `loco_per_episode.csv`, `loco_cvdpv_n_transport.csv`, `loco_amish_spillover.csv`, `chronological_holdout.csv`, `ood_env_vdpv_audit.csv`, `extrapolation_audit.csv`, `gpei_prior_scenarios.csv`, `vead044_excel_params.csv`, `excel_lambda_formulas.txt`, and `classifier_color_map.csv`.
- Figures:
  - `vead044_trajectories.png` — fitted unified saturating cVDPV vs. iVDPV trajectories and 80% NB predictive bands.
  - `vead044_trajectory_residuals.png` — cluster-epoch-weighted LOESS trajectory residuals across $d_s$.
  - `classifier_serotype_dnds.png` — two-panel GPEI decision surface: conditional $(d_s, d_n^{\text{bg}})$ contours with constant-$D_{\text{tot}}$ diagonals (Panel A) and transformed $(D_{\text{tot}}, d_n^{\text{bg}}/D_{\text{tot}})$ view (Panel B).
  - `cVDPVness.png` — prior-free balanced `cVDPVness` across all Sabin-derived poliovirus classes with indeterminate shading.
  - `relative_fitness_model.png` — updated `vead044` deleterious-load mechanistic proxy by serotype and class.
  - `gpei_prior_sensitivity.png` — mapping from sequence $\text{LLR}$ to posterior $P(\text{cVDPV})$ under neutral and published 2016–2024 GPEI serotype priors.
