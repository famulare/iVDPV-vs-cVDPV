# Statistical Modeling & Validation Plan (Classifier v2 Revision)

*Status: Promoted into production (`analyses/genbank-classifier/`) on curated `enterovirus-genbank-curated` Release 5.5.0 (`feat/vdpv-lineage-groups`, `n = 1,673` active training isolates across `96` curated `vdpv_lineage_group`s after deduplicating `45` confirmed technical replicates; all production tests passing). Will be refreshed cleanly once upstream `5.5.0` merges to `main`.*  
*Curated baseline: `enterovirus-genbank-curated` Release 5.5.0 (`n = 1,718` complete-VP1 training sequences → `1,673` active after replicate dedup: PV1 `7` iVDPV / `9` cVDPV groups; PV2 `14` iVDPV / `56` cVDPV incl. `4` cVDPV-n groups; PV3 `7` iVDPV / `4` cVDPV groups).*  
*Upstream dependency: [famulare/enterovirus-genbank-curated#9](https://github.com/famulare/enterovirus-genbank-curated/issues/9) (`vdpv_lineage_group` landed on `feat/vdpv-lineage-groups`; Stage 2 unclassified `VDPV` grouping and minor `specimen_replicate_group` collision fixes pending upstream merge).*

---

## 1. Goals, Target Semantics, & Scope Boundaries

### What `cVDPVness` means (target semantics)
- **`cVDPVness` is a description of the virus in its association with epidemiological outcomes—not a standalone predictor of epidemiological outcomes.**
- Specifically, it quantifies the directional evidence in a VP1 sequence's mutational pattern for compatibility with the **circulating-selection evolutionary regime (`cVDPV`)** versus the **intrahost chronic-shedding drift regime (`iVDPV`)**, **strictly conditional on elapsed synonymous divergence $d_s$**.
- Identical VP1 sequences can arise in different epidemiological contexts (for example, `EF682343` labeled `cVDPV` and `EF682352` labeled `iVDPV` in the USA 2005 Amish spillover share a 100% identical aligned VP1 sequence). Any deterministic VP1 scorer must assign them the same evolutionary-regime score; epidemiological provenance, immunity, and surveillance context live outside VP1.

### Narrow operational goal (in scope)
Build a principled, non-overfit VP1 sequence risk-scoring model that places a novel post-cessation VDPV isolate on the `cVDPV` vs. `iVDPV` spectrum, providing:
1. A **prior-free, $d_s$-conditional directional evidence signal** (log-likelihood ratio $\text{LLR}$ / balanced-prior `cVDPVness` $p_{0.5}$) with **honest uncertainty bands** and an explicit **early-divergence / low-support flag**, designed to slot cleanly into the Global Polio Eradication Initiative's (GPEI) broader risk-assessment framework.
2. **Modular separation from elapsed time / divergence and epidemiological priors**:
   - In GPEI's existing risk assessment, elapsed time / total VP1 divergence (`nt_diff` $\approx d_n + d_s$) is already its own explicit variable. Conditioning the classifier strictly on $d_s$ avoids double-counting elapsed time and prevents historical GenBank detection-delay artifacts ($P_{\text{GenBank}}(d_s \mid \text{class})$) from distorting post-cessation triage.
   - Epidemiological priors are composed explicitly outside the sequence score—using neutral `0.50` by default, or published GPEI cVDPV-emergence vs. iVDPV counts (and gracefully accommodating a future private full-GPEI corpus if applicable).
3. **Downstream Excel packaging** derived from the validated primary model (either directly if the generative model is compact enough, or as a clean clinical-style reduction):
   - Core scientific model quality comes first; Excel simplicity is derived afterward rather than constraining the primary model upfront.
   - Modern Excel `LAMBDA` (no VBA macros) can wrap scoring for an already-aligned VP1 + serotype, paired with a **QC / reference-support status flag** and an **automated R-vs-Excel numerical parity test** covering ambiguities, terminal gaps, and in-frame deletions.
4. **GPEI-facing communication view (nice-to-have diagnostic / visualization layer)**:
   - Model internally on $(d_n^{\text{bg}}, [d_n^{\text{gk}}], d_s)$ because synonymous and nonsynonymous evolution are distinct biological processes.
   - As an interpretable presentation layer for GPEI audiences (who currently work primarily with total VP1 change, `nt_diff` $\approx d_n + d_s$), also project the fitted surface onto **total divergence ($D_{\text{tot}} = d_n + d_s$ or `nt_diff`) vs. nonsynonymous count/proportion** (and/or overlay constant-total-divergence diagonals $d_n + d_s = \text{const}$ on the $(d_s, d_n)$ contour plots) so stakeholders can see directly how much incremental directional signal nonsynonymous composition adds to the single total-divergence metric they already track.

### Broader scientific horizon (explicitly out of scope for the v2 classifier)
Explaining transmissibility vs. host-persistence phenotype variability across poliovirus lineages, **including wild poliovirus (WPV1/2/3)**—motivated in part by the observation that among WPV isolates, two of the three most iVDPV-like sequences are the last detections ever found in their regions (consistent with a long tail of persistent WPV shedding).

**Why WPV stays strictly out of the Sabin-anchored classifier (and is NOT used as an external calibration anchor):**
- All Sabin-derived classes (`Sabin-like`, `iVDPV`, `cVDPV`, `cVDPV-n`) start from the same Sabin reference genotype with little evolutionary time for epistatic reorganization of the local fitness landscape.
- Contemporary WPV sequences have 60+ years of neutral divergence, multiple-hit Hamming saturation (`d_s` saturating relative to substitution-model `dS`), and epistatic fitness-landscape drift away from the historical Sabin progenitors. Extrapolated Sabin lines landing near WPV1 (`d_s ≈ 156, d_n ≈ 16`) are not a reliable calibration constraint (e.g., WPV2 misses the extrapolated cVDPV2 line substantially), and using contemporary WPV allele frequencies to weight Sabin-anchored sites would confound Sabin reversion with 60 years of WPV drift.
- Future WPV1 transmissibility science should operate on within-WPV-centroid sequence departures evaluated against independent epidemiological transmission-chain outcomes (accounting for immunity, geography, and surveillance intensity), rather than circularly against a prescribed fitness formula.

### Legacy compatibility stance
We have **no requirement to preserve the assumptions or artifacts of the legacy GAMs** (`mod3`, `mod_factor_dnds`, `mod_independent_dnds`). Legacy GAMs will be retained only as a historical "before" baseline in grouped CV benchmark tables. **`mod5` (`s(d_n) + s(years)`) will be retired from all predictive modeling** due to direct label leakage (Section 2.4).

---

## 2. Empirical Diagnosis of Current Failure Modes

Read-only inspection of Release 5.4.0 (`data/curated/` and `analyses/genbank-classifier/processed_reference_meta.rds`) identified five structural causes behind the current overfitting and boundary pathologies:

### 2.1 Extreme clonal, specimen, and longitudinal clustering ($N_{\text{eff}} \ll N$)
The legacy GAMs are not literally unregularized—`mgcv::gam(..., family = "binomial")` uses default UBRE smoothness selection—but UBRE assumes 1,707 independent observations, giving 33 Israeli clones 33 independent votes and 34 Chinese longitudinal patient clones 34 independent votes.

Provisional sequence-level synonymous-trunk clustering (hypergeometric test correcting for random transition collisions) unioned with `(reference_title, country)` shows how few independent emergences and chronic patients actually underlie the 1,707 training rows:

| Serotype | Class | Isolates ($N$) | Provisional lineage clusters ($N_{\text{eff}}$ Kish) | Strict study+seq groups ($N_{\text{eff}}$) | Composition & replicate highlights |
| :--- | :--- | ---: | ---: | ---: | :--- |
| **PV1** | `iVDPV` | 50 | 10 (5.5) | 7 (4.9) | ~7 patients; two German papers share 62 derived VP1 nt (= 1 patient, `n = 14`). |
| **PV1** | `cVDPV` | 291 | 22 (4.3) | 12 (2.0) | Madagascar 2020–22 (`n = 206`, **71%**, split across blank-ref + PMID 39357254); Hispaniola (`n = 62`, **21%**). |
| **PV2** | `iVDPV` | 71 | 16 (3.9) | 11 (3.9) | Israel 2018 (`n = 29`) + Spain (`n = 17`) = **65%**; **zero isolates** in `d_s ∈ [25, 68]`; entire `d_s > 65` tail is 2 patients (UK 28-yr CVID `n = 12` across 2 papers + USA `n = 4`). |
| **PV2** | `cVDPV` | 1,183 | 189 (20.0) | 20 (5.8) | Includes cross-country clones (Europe 2024 `n = 68`; West Africa 2021 `n = 90`) and multi-emergence surveys (Burns Nigeria `n = 387`). |
| **PV3** | `iVDPV` | 58 | 10 (2.7) | 6 (2.5) | China Guo et al. `PMID:37479187` (`n = 34`, **59%**, per-day clone replicates + multi-lineage single patient), China 2011–12 (`n = 12`), Tunisia (`n = 8`), Iran (`n = 2`), Albania (`n = 1`), China 2023 (`n = 1`). **All `d_s ≤ 19`.** |
| **PV3** | `cVDPV` | 54 | 7 (2.4) | 4 (2.1) | **Only 4 outbreaks:** Israel 2021–22 (`n = 33`, **61%**), Madagascar 2005 (`n = 16` across 2 papers = only 8 unique VP1s, **30%**), French Guiana 2024 (`n = 4`, incl. 1 specimen sequenced twice on standard + Nanopore), Cameroon 2025 (`n = 1`, `d_s = 40`). |

Across the full 1,707 training rows, there are only **1,441 distinct aligned VP1 strings** (`185` repeated-VP1 groups, `65` spanning multiple non-empty reference titles). Under preliminary strict leave-one-cluster-out CV (LOCO-CV), the independent PV3 GAM collapses from **0.909 in-sample AUC** to **0.565 cluster-weighted LOCO-AUC**—pure memorization of the Israel 2021–2022 pocket (`edf = 10.9` on `n = 112`).

### 2.2 Bayes' rule conflation in discriminative `(d_n, d_s)` models
Any discriminative log-odds model on `(d_n, d_s)` silently sums three distinct quantities:
$$\log\frac{P(C \mid d_n, d_s, s)}{P(I \mid d_n, d_s, s)} = \underbrace{\log\frac{P(d_n \mid d_s, C, s)}{P(d_n \mid d_s, I, s)}}_{\text{1. Evolutionary regime LLR (conditional on } d_s\text{)}} + \underbrace{\log\frac{P(d_s \mid C, s)}{P(d_s \mid I, s)}}_{\text{2. GenBank duration / ascertainment LLR}} + \underbrace{\log\frac{P(C \mid s)}{P(I \mid s)}}_{\text{3. GenBank class prior odds}}$$
- **Term 2 (`P(d_s | C) / P(d_s | I)`)** is what makes pooled and factor GAM contours plunge back toward `d_n = 0` at `d_s ≈ 85` (zero cVDPVs with `d_s > 61` vs. UK/USA iVDPVs at `d_s = 70–107`) and drives multi-hump wiggles around PV2's empty `d_s ∈ [25, 68]` iVDPV gap.
- **Term 3** bakes GenBank's historical sampling ratio (94% cVDPV in PV2 vs. 48% in PV3) directly into `cVDPVness`.
- **Reviewer-2 Bayes' rule note**: Combining the $d_s$-conditional score (Term 1) with an unconditional prior $\pi_0 / (1 - \pi_0)$ implicitly assumes no extra $d_s$-dependent prior shift (i.e., $P(C \mid d_s, s) = P(C \mid s)$). Because elapsed time / divergence is already handled separately in GPEI's risk assessment, reporting Term 1 strictly conditional on $d_s$ (with observed $d_s$ / divergence percentile reported alongside as separate context) is the right modular interface—and we will benchmark conditional vs. joint (`+ Term 2`) explicitly to quantify how much discriminative AUC comes from GenBank sampling age versus evolutionary pattern.

### 2.3 Raw `d_n` conflates gatekeeper reversion with background deleterious drift (and explains the PV3 inversion)
- Raw `d_n` sums **rapid, strongly selected Sabin attenuation reversions** (gatekeepers) with **background non-gatekeeper nonsynonymous changes** (weakly deleterious for transmission, tolerated or positively selected for intrahost gut persistence).
- Because PV1, PV2, and PV3 differ in how many rapid attenuating/suppressor sites sit inside VP1 (PV2 has 1 primary VP1 gatekeeper, `VP1-143`, while PV1 and PV3 have multiple), raw `d_n` has large serotype offsets.
- In PV3 specifically, almost all training isolates are early-divergence (`d_s ≤ 19`). The 4 cVDPV3 outbreaks have rapidly fixed ~5–6 Sabin-3 VP1 reversions (`min d_n = 6`, cluster-weighted mean `8.1`), whereas 3 of the 6 iVDPV3 patients have only `d_n = 4` (incomplete reversion, cluster-weighted mean `5.7`). Consequently, any strictly monotone-decreasing-in-`d_n` model on raw `(d_n, d_s)` inverts on PV3.

### 2.4 Existing pipeline bugs to fix directly in v2
1. **Label leakage in `years` / `mod5`** (`utils/R/classifier_workflow.R:162`): `years` selects its clock formula (`nt_diff / 0.0072` vs. `d_s / 0.01`) using `poliovirus_classification %in% config$ivdpv_classes`, leaking the label into `mod5` and leaving `mod5` undefined at prediction time for an unlabeled isolate. **Action**: keep `years` only for retrospective descriptive figures (if wanted) and formally retire `mod5` from predictive models and benchmarks.
2. **Hardcoded `consensus_d_n = 3` in `relative_fitness`** (`utils/R/classifier_workflow.R:62, 198`): `abs(d_n - 3)` applies a single PV2-centric count offset across all three serotypes (penalizing normal PV1/PV3 cVDPVs with `d_n ≈ 6–7` as if they carried 3–4 deleterious mutations) and is a count difference rather than an estimated transmissibility phenotype. **Action**: update the relative-fitness proxy to use non-gatekeeper load $d_n^{\text{bg}}$ (excess above $n_{\text{eq}}$ under the `vead044` infectivity slope) and label it explicitly as a mechanistic proxy rather than an empirical transmissibility estimate.

### 2.5 Data-hygiene edge cases & external OOD check
(Tracked for verification upstream in [famulare/enterovirus-genbank-curated#9](https://github.com/famulare/enterovirus-genbank-curated/issues/9)):
- **Madagascar PV1 `nt_diff ≤ 2` (`OR778157`–`59`)**: Labeled `cVDPV` at `(0, 0)`, `(2, 0)`, `(0, 2)`; check PMID 39357254 upstream and fix if misclassified.
- **USA 2005 Amish PV1 spillover (`EF682343`–`59`)**: Single lineage with 13 `iVDPV` (index PID patient) and 4 `cVDPV` (community contacts), including exact VP1 match `EF682343`/`EF682352`. **Preserve, do not hide**: keep unified as one lineage group in CV, and inspect its within-lineage score progression as an empirical spillover test.
- **Nigeria/Minnesota comparator citations (`GU390705`–`06`)** and **French Guiana technical replicate (`PQ467716` / `PQ467718`)**: Verify upstream; deduplicate confirmed same-specimen technical replicates during model fitting.
- **Unclassified environmental `VDPV`s**: Excluded from training because they lack epidemiological confirmation of an immunodeficient host, but long-term environmental sheds (e.g., Slovakia PV2 `n = 107` at `d_s ≈ 101, d_n ≈ 18`; Estonia/Finland/China PV3 at `d_s = 55–114, d_n = 12–22`) provide a valuable **out-of-distribution sanity check** where the classifier should score strongly iVDPV-like.

---

## 3. Core Modeling Design: Mechanistic Generative Trajectory Model

### 3.1 Biological grounding (Wong, Gauld, & Famulare 2023, *Virus Evolution*, `vead044`)
In `vead044`, Sabin 2 molecular evolution separates cleanly into:
1. **Gatekeeper / attenuating reversion sites**: rapid fixation under strong positive selection ($\lambda_{U2909C} \approx 0.047/\text{day}$ for `VP1-143`; non-VP1 `A481G` and `U398C` are unobserved in VP1-only surveillance sequences).
2. **Non-gatekeeper deleterious nonsynonymous mutations**: arise at an elevated rate ($\lambda_{\text{nonsyn,del}} \approx 1.83 \times 10^{-5}/\text{bp/day}$) and, during community circulation, are purged by selection/recombination ($\lambda_{\text{recomb}} \approx 5.24 \times 10^{-6}/\text{bp/day}$) to a low steady-state load $n_{\text{eq}}$ within ~1 year (`vead044` Fig. 2E).
3. **Neutral nonsynonymous mutations**: accumulate linearly at a much lower background clock ($\lambda_{\text{nonsyn,neutral}} \approx 3.34 \times 10^{-6}/\text{bp/day} \approx 0.106\,\lambda_{\text{syn}}$).

Crucially, `vead044` found **no detectable deleterious cost of $n_{\text{nonsyn,del}}$ on intra-host shedding duration** ($s_{\text{dur,nonsyn,del}} \approx 0$), but a **clear fitness penalty on inter-host infectiousness** ($s_{\text{inf,nonsyn,del}} = -0.05$). That asymmetry is the exact mechanism distinguishing `iVDPV` (relaxed/absent inter-host purging, plus possible intrahost antigenic/gut-persistence selection) from `cVDPV` (active inter-host purifying selection capping deleterious load).

### 3.2 VP1 site decomposition (literature-anchored, Sabin-local)
For each serotype $s \in \{\text{PV1}, \text{PV2}, \text{PV3}\}$, partition VP1 codon differences from the matching Sabin reference (`AY184219` / `AY184220` / `AY184221`) into:
- **$d_n^{\text{gk}}$**: nonsynonymous substitutions at **literature-defined canonical VP1 gatekeeper / attenuating / suppressor sites** $\mathcal{G}_s$ (strictly anchored to established poliovirus reversion literature—Stern et al. 2017, Famulare et al. 2015, Kew et al. 2005, Minor / Almond / Macadam / Bouchard / Georgescu—not data-mined from training frequencies and not derived from WPV). Frozen and codon-verified against `AY184219`/`AY184220`/`AY184221` in [vp1_gatekeeper_sites.csv](file:///Users/famulare/git/famulare/iVDPV-vs-cVDPV/data/reference/vp1_gatekeeper_sites.csv):
  - **`primary` tier (default)**: **PV1** `VP1-88, 90, 99, 106`; **PV2** `VP1-143` (`U2909C`); **PV3** `VP1-6` (`C2493U`), `VP1-54` (`VP3-91` suppressor).
  - **`expanded` tier (ablation)**: adds Sabin-vs-parent VP1 substitutions (`PV1-36, 95, 134`; `PV3-286`) and Stern et al. nonsynonymous `PV2-280` (`U3320A`; confirmed `U2523C` at `VP1-14` is synonymous and excluded).
- **$d_n^{\text{bg}} = d_n - d_n^{\text{gk}}$**: non-gatekeeper VP1 nonsynonymous differences (including in-frame internal codon deletions).
- **$d_s$**: synonymous VP1 codon differences (neutral molecular clock proxy, $t \propto d_s$; note multiple-hit Hamming saturation as a documented limitation above `d_s ≳ 100`).

**Count-scale convention**: Fit count likelihoods to the **raw integer count** `bg_nonsynonymous_codons` with exact assessable-codon exposure $E = \text{bg\_assessable\_codons} / \text{bg\_total\_codons}$, rather than rescaled non-integer `d_n`.

### 3.3 Locked Generative Trajectory Model Conditional on $d_s$
Conditioning on $d_s$ removes both Term 2 (GenBank duration/ascertainment) and Term 3 (GenBank class prevalence), modeling the forward evolutionary process using a small-$d_s$ clock buffer $t_s = d_s + c$ ($c = 0.5$) so $(d_n^{\text{bg}}, d_s) = (0, 0)$ is well-defined and neutral:

1. **Unified saturating background non-gatekeeper trajectory $P(d_n^{\text{bg}} \mid d_s, k, s)$ (LOCKED PRIMARY FORM)**:
   Both regimes $k \in \{C, I\}$ share the **same functional form**—directly implied by the `vead044` immigration–purging ODE combined with finite permissive-site saturation inside VP1—differing only in their fitted saturation ceilings $M_k = \omega_0 / \kappa_k$ (parameterized via nonnegative purging/saturation rates $\kappa_I \ge 0$ and $\kappa_C = \kappa_I + \Delta\kappa$ with $\Delta\kappa > 0$):
   $$\mu_{k, s}(t_s) = E \cdot \left[\underbrace{\alpha_s\!\left(1 - e^{-t_s / \tau_{\text{rev}}}\right)}_{\text{shared rapid residual reversion}} \;+\; \underbrace{\frac{\omega_0}{\kappa_k}\!\left(1 - e^{-\kappa_k t_s}\right)}_{\text{unified saturating ODE, } M_k = \omega_0/\kappa_k}\right]$$
   using the smooth analytic limit $\frac{1 - e^{-\kappa t_s}}{\kappa} \to t_s$ as $\kappa_I \to 0$ (and evaluating an optional tiny shared neutral drift $+\,\omega_{\text{neut}}\, t_s$ as a nested check).
   - **Why a single unified saturating form is locked over a linear-only slope**:
     - *Empirical VP1 flattening in `cVDPV` vs. near-linear `iVDPV`*: Empirical PV2 `cVDPV` `d_n_bg` flattens around `3–4` codons for `d_s = 40–65` (reflecting both inter-host deleterious-load purging and saturation of VP1's small pool of transmission-permissive sites $M_C$), whereas chronic `iVDPV` shedders access a much larger tolerated/gut-selected site pool ($M_I \gg M_C$) and reach `d_n_bg = 20–28` at `d_s = 80–107`.
     - *Linear `iVDPV` is a smooth nested boundary*: We do not hardcode different math families for `C` and `I`. If the `iVDPV` data show negligible saturation over `d_s = 0–110`, $\kappa_I$ smoothly approaches $0$ ($M_I \to \infty$, linear slope $\omega_0 t_s$) without numerical blow-up; if `iVDPV` eventually bends, $\kappa_I > 0$ captures it cleanly.
     - *Exact origin symmetry*: as $t_s \to 0$, both regimes share identical initial slope $\alpha_s / \tau_{\text{rev}} + \omega_0$, so $\mu_{C,s}/\mu_{I,s} \to 1 \implies \text{LLR} \to 0$ (honest early indeterminacy rather than overfit pockets).
     - *Strict ordering and sane tail extrapolation*: $\Delta\kappa > 0 \implies \kappa_C > \kappa_I \implies M_C < M_I \implies \mu_{C,s}(t_s) < \mu_{I,s}(t_s)$ strictly for all $t_s > 0$. Trajectories never cross, and silent high-$d_s$ circulation vs. chronic high-$d_s$ shedding remain cleanly separated out past `d_s = 120`.
     - *Additive serotype early burst (partial pooling for PV3)*: Serotype differences enter solely through the additive rapid reversion burst $\alpha_s(1 - e^{-t_s/\tau_{\text{rev}}})$ (shrunk across PV1/PV2/PV3), while $\omega_0, \kappa_C, \kappa_I, \theta$ are shared across serotypes—rescuing PV3's tiny sample size (`4 cVDPV` / `6 iVDPV` clusters) without distorting PV3's high-$d_s$ asymptotes.
     - *Negative Binomial count likelihood with shared dispersion $\theta$*: Marginalizing a $\text{Gamma}(\theta, \theta)$ multiplicative between-lineage rate random effect yields exact Negative Binomial predictive counts ($\text{Var} = \mu + \mu^2/\theta$, quadratic tail variance $\propto \mu^2$ preventing high-$d_s$ overconfidence). Sharing $\theta_C = \theta_I = \theta$ cancels all `lgamma` terms identically, guaranteeing strict monotonicity in $d_n^{\text{bg}}$, zero lower-tail artifact at $d_n^{\text{bg}} = 0$, and a closed-form GAMMALN-free 1-line Excel `LAMBDA`.

2. **Gatekeeper factor $P(d_n^{\text{gk}} \mid d_s, \text{class}, s)$** *(optional second factor; see Open Question 2)*:
   - Compare excluding $d_n^{\text{gk}}$ (scoring strictly on $d_n^{\text{bg}} \mid d_s$) vs. adding an explicit gatekeeper likelihood term $P(d_n^{\text{gk}} \mid d_s, \text{class}, s)$ if gatekeeper completion improves held-out episode scoring (especially for early PV3).

3. **Handling clonal, specimen, and longitudinal non-independence**:
   - **Why mixed effects belong in the generative model (not a binary discriminative classifier)**: in a binary GLMM `glmer(y ~ ... + (1 | lineage))`, class `y` is constant within each lineage, making the random intercept confounded with `y`. In the generative trajectory model (`d_n_bg` as outcome), `d_n_bg` varies both *within* and *between* lineages.
   - **Nested lineage + specimen/epoch structure**:
     - Deduplicate confirmed same-specimen technical replicates (e.g., French Guiana Illumina/Nanopore pair).
     - Account for both **between-lineage variation** `(1 + d_s | lineage_group)` (including **random slopes**, so marginal predictive variance grows as $\sigma^2_\beta d_s^2$ and prevents overconfident $\pm 40$ logit saturation at large `d_s`) and **within-lineage specimen/epoch clustering** (nesting or weighting by specimen/timepoint or $\Delta d_s = 5$ epochs so 10 Day-115 clone replicates do not swamp a lineage's later timepoints).
     - Marginalizing over lineage random effects yields the exact predictive distribution for a **brand-new unseen emergence/patient**.
   - **Weight-scaling guardrail for any weighted GLM/GAM benchmark**: whenever fractional cluster/epoch weights are used in `glm`/`gam`, scale weights so $\sum w_i = N_{\text{clusters}}$ (never $N = 1{,}707$) so smoothing penalties, AIC, and SEs reflect the true number of independent clusters.

### 3.4 Scoring, Priors, Uncertainty, & Operational Outputs
- **Primary sequence score (strictly conditional on $d_s$)**:
  $$\text{LLR}(d_n^{\text{bg}}, [d_n^{\text{gk}}] \mid d_s, s) = \log P(d_n^{\text{bg}}, [d_n^{\text{gk}}] \mid d_s, C, s) - \log P(d_n^{\text{bg}}, [d_n^{\text{gk}}] \mid d_s, I, s)$$
  reported as $\text{LLR}$ (or $\log_{10}\text{BF}$ / decibans) and balanced-prior `cVDPVness` $p_{0.5} = \text{logit}^{-1}(\text{LLR})$, alongside **observed $d_s$ / divergence context** reported separately.
- **Explicit prior & cost-ratio composition**:
  $$\text{logit}\, P(C \mid \text{seq}, \pi_0) = \text{LLR} + \log\frac{\pi_0}{1 - \pi_0}$$
  with $\pi_0 = 0.50$ default (neutral directional signal) and separate user-adjustable cells for epidemiological prior $\pi_0$ (e.g., published GPEI cVDPV-emergence vs. iVDPV counts, or future full-GPEI corpus prior) and asymmetric decision cost ratio $R = C_{\text{miss cVDPV}} / C_{\text{false alarm}}$.
- **Uncertainty bands & low-support / indeterminacy flag**:
  - Propagate parameter and between-lineage uncertainty into intervals on $\text{LLR}$ and $p_{0.5}$.
  - Surface an explicit **status / support flag** distinguishing: QC failure, early-divergence indeterminate zone (where intervals straddle $\text{LLR} = 0$ / $d_s$ is below the purging separation horizon), limited serotype reference support (notably PV3), and high-confidence directional signal.

---

## 4. Validation & Benchmarking Protocol

Validation infrastructure is built **before** selecting the final model specification, with **all hyperparameter tuning, dispersion estimation, calibration, and threshold selection strictly nested inside outer training splits**.

1. **Grouping variable**:
   - **Target**: Consume the curated emergence/patient lineage groups from [famulare/enterovirus-genbank-curated#9](https://github.com/famulare/enterovirus-genbank-curated/issues/9) once released.
   - **Interim (if prototyping prior to upstream release)**: Use the two-tier provisional grouping (synonymous-trunk hypergeometric clustering + strict study/country union), keeping all exact VP1 duplicates and the USA 2005 Amish spillover (`EF682343`–`59`) unified inside one held-out group.
2. **Outer validation schemes**:
   - **Primary — Exact Leave-One-Cluster-Out CV (LOCO-CV)** across all emergence/patient groups (deterministic, fast, zero fold-split noise; avoids PV3 fold-splitting artifacts).
   - **Transportability — Forward-in-time (chronological) holdout**: train on older emergences (e.g., $\le 2015$ / $\le 2018$), evaluate on strictly *new* emergences detected later (excluding any earlier members of held-out emergences).
   - **Transportability — `cVDPV-n` evaluation**: report held-out scores on the 25 PV2 `cVDPV-n` records separately (3 country/study sets; zero `iVDPV-n` comparators in training).
   - **Sensitivity — Sequence-distance / phylogenetic blocking** at multiple prespecified thresholds (and with/without Madagascar PV1 `nt_diff ≤ 2` records until resolved upstream).
3. **Evaluation views & metrics (all computed out-of-cluster)**:
   - **Three evaluation granularities reported together**:
     1. **Earliest eligible specimen per held-out episode** (primary operational triage view: scoring the first detection of a novel emergence/patient, where credible dates exist).
     2. **Episode-weighted all-specimens** (each held-out outbreak/patient sums to weight 1—primary discrimination/calibration benchmark).
     3. **Isolate-weighted all-specimens** (continuity with legacy reporting).
   - **Metrics**: per-serotype and overall AUC, **balanced proper scoring rules** (log-loss, Brier score, calibration slope/reliability curves), sensitivity at prespecified specificity / review burden, and **fraction flagged as indeterminate / unsupported**.
   - **Finer `d_s`-stratified table**: report grouped-CV AUC, log-loss, and indeterminate fraction across `d_s` bins (`0–5`, `6–10`, `11–20`, `21–40`, `>40`) alongside the analytic detectability curve $d'(d_s)$, so headline performance is never masked by the easy `d_s > 40` tail.
   - **Per-episode PV3 (and major PV1/PV2) scorecard**: print individual held-out episode scores for Israel `cVDPV3`, Madagascar `cVDPV3`, French Guiana `cVDPV3`, Cameroon `cVDPV3`, China Guo `iVDPV3`, China 2011–12 `iVDPV3`, and Tunisia `iVDPV3`—so an average never hides complete failure on a single novel history.
   - **Structural & external audits**:
     - Synthetic extrapolation grid (`d_s = 0..120`, `d_n = 0..35`) verifying smooth boundaries, neutrality at `(0, 0)`, and non-re-entry at high `d_s`.
     - Out-of-distribution audit on unclassified environmental `VDPV`s (Slovakia PV2, Estonia/Finland/China PV3).
     - Within-lineage score trajectory inspection on the USA 2005 Amish spillover (`iVDPV` index → `cVDPV` contacts).
     - **Conditional-vs-joint ablation**: compare strictly $d_s$-conditional models against joint (`+ P(d_s | class)`) models on held-out earliest detections and all-specimens to measure explicitly how much apparent discriminative AUC comes from GenBank sampling duration vs. evolutionary regime.
4. **Benchmark ladder** (evaluated identically under the outer splits):
   - **Baseline (historical)**: Legacy UBRE-penalized GAMs (`pooled`, `factor`, `independent`). (`mod5` retired.)
   - **Nonparametric reference**: Strongly regularized REML hierarchical GAM (`k = 4–5`, shared smooth + penalized serotype departures `bs = "sz"`/`"fs"`, weights scaled to $N_{\text{clusters}}$) as a ceiling check to verify no major smooth curvature is missed.
   - **Low-dimensional discriminative reference**: Cluster-weighted ridge/GLM on raw `(d_n, log1p(d_s), serotype)` (including shrunk serotype-specific slopes) and on gatekeeper-split `(d_n_bg, d_n_gk, log1p(d_s), serotype)`.
   - **Primary candidate family**: Locked unified saturating `vead044` Negative Binomial trajectory model (`gen_vead044_nb_unified`) on raw integer counts `bg_nonsynonymous_codons` + exact exposure $E$, benchmarked head-to-head against its nested variants (`+ omega_neut * t_s` drift, linear-slope `gen_vead044_nb_linear`, class-specific dispersion, `+ d_n_gk` factor, joint-`d_s` ablation) and the `lme4::glmer` Poisson-lognormal mixed-effects model (15-point Gauss–Hermite marginalization).

---

## 5. Locked Decisions & Remaining Data-Dependent Checks

### Locked design decisions (implemented in `utils/R/` & `tests/test_v2_modeling.R`)
1. **Primary model functional form**: Unified saturating `vead044` Negative Binomial trajectory model with fitted saturation ceilings $M_k = \omega_0 / \kappa_k$ ($\kappa_I \ge 0$, $\kappa_C = \kappa_I + \Delta\kappa$, $\Delta\kappa > 0$), additive serotype early-reversion burst $\alpha_s(1 - e^{-t_s/\tau_{\text{rev}}})$, shared dispersion $\theta$, and clock buffer $t_s = d_s + 0.5$.
2. **Literature-anchored VP1 gatekeeper catalog**: Verified codon-for-codon against `AY184219`/`AY184220`/`AY184221` in [vp1_gatekeeper_sites.csv](file:///Users/famulare/git/famulare/iVDPV-vs-cVDPV/data/reference/vp1_gatekeeper_sites.csv) (`primary` default; `expanded` and `none` retained for ablation). `cVDPV-n` shares `PV2`'s `VP1-143` gatekeeper and is verified via the standalone transportability check.
3. **Strict $d_s$-conditional readout & explicit prior/cost separation**: Report $\text{LLR}$ / balanced $p_{0.5}$ strictly conditional on $d_s$, with `d_s` context, support/indeterminacy flags (including PV3 limited-support annotation), and user-adjustable prior $\pi_0$ and cost ratio $R$ kept outside the fitted model.
4. **Pipeline hygiene**: Retire `mod5` (`years`), fold in-frame codon deletions into `bg_nonsynonymous_codons`, replace hardcoded `abs(d_n - 3)` with `relative_fitness_proxy_vead044` (excess `d_n_bg` above fitted $\mu_{C,s}(t_s)$ under `vead044`'s $s_{\text{inf,del}} = -0.05$), and ship both the $(d_s, d_n^{\text{bg}})$ contour surface (with constant-$D_{\text{tot}}$ diagonals) and the transformed $(D_{\text{tot}}, d_n^{\text{bg}}/D_{\text{tot}})$ GPEI view.
5. **Closed-form Excel `LAMBDA` packaging**: GAMMALN-free self-contained Excel 365 `LAMBDA` formulas (`=CVDPV_PROB(...)` and `=CVDPV_LLR(...)`) backed by automated `< 1e-10` R-vs-Excel numerical parity tests.

### v2.1 Structural Promotion & Completed Follow-Ups (promoted after M0–M4 LOCO-CV benchmark)
1. **Two-channel `POLIO_unified` MSA-aligned structural partition (`gen_vead044_nb_core_nag`, Option 1A)**:
   - Derived exact cross-serotype codon homology (`data/reference/vp1_msa_codon_map.csv`, `306` MSA columns) directly from `enterovirus-genbank-curated/final/alignments/POLIO_unified_aln.fasta.gz`, partitioning non-gatekeeper VP1 codons a priori into `Structural Core` (`270 / 270 / 267` codons) and `Antigenic Surface Loops N-Ag1/2/3a` (`28 / 30 / 31` codons).
   - `Core` follows the universal `vead044` purifying-selection ODE with strictly ordered $\mu^{\text{core}}_{C,s} < \mu^{\text{core}}_{I,s}$ across all 3 serotypes; `N-Ag` uses the same saturating ODE plus a zero-centered shrunk serotype early adaptation offset $\delta^{\text{nag}}_s$ gated smoothly by $(1 - e^{-d_s/\tau_{\text{rev}}})$ (exact Sabin origin neutrality at $d_s = 0$). Automatically shrinks to $\approx 0$ for PV1 (`-0.06`) and PV2 (`-0.31`) while accommodating PV3's early `N-Ag3a` burst (`+1.06`).
   - Decisive 96-group LOCO-CV gains over v2.0 (`M0`): Overall Episode AUC `0.734 -> 0.803`, Log-Loss `0.577 -> 0.543`, Earliest AUC `0.726 -> 0.798`, Isolate AUC `0.817 -> 0.885`; PV3 Episode AUC `0.259 -> 0.641`, Log-Loss `0.793 -> 0.615`, Cal Slope `-3.38 -> +1.30`, Isolate AUC `0.373 -> 0.867`; hard `d_s = 6–10` triage AUC `0.553 -> 0.743`.
2. **Exact GPEI VDPV-threshold left-truncation observation model (training only; untruncated prediction everywhere)**:
   - Threshold-gated training rows (`PV1`/`PV3` $\ge 10$ nt, `PV2` $\ge 6$ nt; `n = 105` with $y_{\min,\text{bg}} > 0$) use exact positive-sum discrete convolution truncation on $Y_{\text{core}} + Y_{\text{nag}} \ge y_{\min,\text{bg}}$; epidemiologically linked sub-threshold rows (`n = 20`) enter strictly uncensored.
   - Prediction always uses the smooth untruncated generative LLR (continuous below, at, and above the GPEI cutoff), validated externally against `n = 3,391` held-out `Sabin-like` sequences (`sabin_like_early_validation.png`).
3. **Hierarchically regularized serotype $\kappa_{I,\text{core},s}$ bounded by VP1 length**:
   - Parameterized via permissible core fraction $p_{\text{perm},I,s} = M_{I,\text{core},s}/L_{\text{core},s} = \text{logit}^{-1}(-u_{I,s}) \in (0,1)$ with symmetric shrinkage on $\log \kappa_{I,\text{core},s}$ so PV3 pools directly to the cross-serotype mean (`M_{I,core} = [PV1 19.9, PV2 64.6, PV3 40.2]`, shared `M_{C,core} ~ 2.29`), cutting PV1 late-iVDPV core residual from `-4.45` (bg) to `-1.00` (core).
4. **Companion `1C` cloglog site-level discovery (`utils/R/site_discovery.R`)**:
   - Fits single-codon survival hazards $1 - \exp(-h_{j,k,s}\,\tau_{r,k,s}(t_s))$ with sparse Student-$t_3$ shrinkage on `POLIO_unified` MSA coordinates, directly explaining `1A`: `PV3` `N-Ag3a` (`D290`, `N287`, `N288`) + `M105` (`MSA 108`); `PV2` `P21` vs. C-purified `V77`, `R103`, `N171`, `A218`, `A231`, `F280`, `P294` (homologous to `PV1:S295` at `MSA 299`); microscopic saturating closure matches `1A` across `d_s = 0..100`.

### Locked `main` Refresh & Unclassified VDPV Classification (Release 5.5.0, `04d159b`)
1. **Locked canonical training refresh (`1,914` active isolates across `103` curated `vdpv_lineage_group`s)**:
   - Re-extracted from merged `enterovirus-genbank-curated` `main` (`04d159b`, Release `5.5.0`, including `vdpv_lineage_groups.tsv.gz`) and extended `.flag_curated_technical_replicates()` to deduplicate `TECH-*` same-isolate twins alongside `REP-*` and ≤2-nt `ISO-*` pairs (`53` technical duplicates removed from `1,967` training rows -> `1,914` active rows across `103` lineages: PV1 `10c/8i`, PV2 `59c/15i`, PV3 `4c/8i`).
   - Exact `103`-group LOCO-CV strengthens across the board: Overall Episode AUC `0.809` (vs. `0.735` `M0`, `0.760` legacy GAM), Log-Loss `0.531` (vs. `0.570` `M0`, `0.818` legacy GAM), Earliest AUC `0.805`, Isolate AUC `0.891`; PV1 Ep AUC `0.827`, PV2 Ep AUC `0.792`, PV3 Ep AUC `0.614` (Cal Slope `1.01`, Log-Loss `0.637` vs. `2.430` legacy GAM). Parameters remain rock-solid (`M_{I,core} = [22.2, 69.9, 42.6]`, `M_{C,core} = [2.14, 2.29, 2.25]`, `delta_nag = [-0.12, -0.35, +1.10]`).
2. **Sequence-level intra-VP1 intertypic capsid recombinant QC guardrail (`utils/R/common.R::detect_vp1_intertypic_recombinant_table`)**:
   - Exact $O(L)$ Kadane maximum-gain contiguous heterotypic-segment scan on `POLIO_unified` MSA coordinates comparing query VP1 against heterotypic Sabin references (`min_nt_gain >= 6`, `max_other_mm <= 2`, `other_mm / own_mm <= 0.25`).
   - Achieves 100% concordance with upstream literature curation (`24` unclassified `VDPV` lineages = `23/38` PV3 `S3/S2` 3'-VP1 crossovers + `1` PV2 `S2/S3` penta-recombinant `PV2-CHN-1997-1`) and 0% false positives across all `1,967` training isolates and `3,394` `Sabin-like` sequences.
   - Gated as `qc_fail_vp1_capsid_recombinant` (`NA` clock score), preventing `17` false `cVDPV` alarms on predominantly Sabin-like (`<10` residual nt) recombinants whose Sabin-2 3'-VP1 crossover instantaneously imports `6–48` heterotypic nucleotides including `N-Ag3a` (`R286K/N287D/N288G/D290T`).
3. **Lineage-level unclassified `VDPV` / `VDPV-n` attribution (`analyses/vdpv-classification/`) & plain-language paper package (`analyses/paper-figures/`)**:
   - Classifies all `213` canonical curated unclassified `VDPV`/`VDPV-n` lineages (`360` active isolates after deduplicating `14` technical twins; `1` upstream unresolved anomaly `KX162715` held out explicitly): `24` QC-excluded capsid recombinants, `166` honestly flagged `Uncertain / Too early (<2:1)` (median `d_s = 5.0`), `14` `iVDPV`-like (`6` Strong = all 6 classic European/Israeli long-term sewage shedders at `0–9%` + `8` Moderate), and `9` `cVDPV`-like (`1` Strong `PV2-PER-1983-1` at `96.7%` + `8` Moderate including the non-recombinant Russian orphanage transmission cluster `PV3-RUS-2014-1` at `79.1%`, independently validating PV3 `N-Ag3a + M105`!).
   - Plain-language epidemiology/virology manuscript package generated in `analyses/paper-figures/` (`Fig1`–`Fig5`, `Table1`–`Table4`, `paper_tables.md`).

### Remaining Follow-Ups
1. **Operational Excel transparency simplification (tabled)**: Derive a simple transparent Excel reduction of v2.1 once final manuscript model decisions lock.
2. **Structural biology & external PV3 sequence expansion**: Test whether PV1 (`M_{I,core} ~ 22`) vs. PV2 (`M_{I,core} ~ 70`) permissible-site divergence maps to VP1 capsid stability/packing constraints, and validate PV3's `N-Ag3a` adaptive signal against additional non-public GPEI/CDC `cVDPV3`/`iVDPV3` lineages.
