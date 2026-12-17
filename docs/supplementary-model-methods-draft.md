# Supplementary Methods Pre-Run (v2.2)

**Status:** Technical pre-run for author review, aligned 1:1 to Main Methods `§2.1–§2.6` → `Text S1–S6` plus standalone Supplement module `Text S7` (backing Main Discussion Block 2), and locked to the pruned v2.2 codebase (`enterovirus-genbank-curated` Release `5.5.0`, commit `04d159b`). All numerical summaries reflect the v2.2 pipeline with IUPAC Option-2 + uniform allele-mixture $d_s$ counting and the scoped 4-model comparator table; counts will be refreshed from the latest curated release at manuscript drafting.

---

## Text S1. Curated VP1 Corpus, Inclusion Filters, and Lineage Grouping *(← Main §2.1)*

### S1.1 Source Extraction and Sequence Quality Control
All VP1 nucleotide sequences and curated epidemiology-first metadata were extracted from `enterovirus-genbank-curated` (Release `5.5.0`, commit `04d159b`, schema `2.4.1`; SHA-256 provenance recorded in `data/curated/source_manifest.json`). Canonical Sabin references (`AY184219` [PV1, `906` nt / `302` codons], `AY184220` [PV2, `903` nt / `301` codons], `AY184221` [PV3, `900` nt / `300` codons]) anchor codon-level alignments in `data/curated/PV{1,2,3}_vp1.fasta.gz`.

Records were retained if they satisfied all inclusion criteria:
1. Serotype in `{PV1, PV2, PV3}` with `curation_status == "vouched"`.
2. `engineered_or_construct == FALSE` and `is_sabin_reference == FALSE`.
3. Canonical `poliovirus_classification` in `{Sabin-like, nOPV, nOPV-L, VDPV, VDPV-n, iVDPV, cVDPV, cVDPV-n, wild}`.
4. VP1 coverage fraction `vp1_coverage_frac >= 0.95` with zero frameshift indels (`vp1_has_frameshift == FALSE`) and zero internal stop codons (`vp1_has_internal_stop == FALSE`).

Wild polioviruses (`wild`) were retained in the reference table for completeness but strictly excluded from training and clock-based scoring (`support_flag = "out_of_scope_wild"`), because 60+ years of neutral drift and epistatic landscape reconfiguration invalidate Sabin-anchored divergence coordinates.

### S1.2 Canonical Lineage Grouping and Collision-Safe Replicate Deduplication
Training sequences (`cVDPV` and `cVDPV-n` coded $y_i = 1$; `iVDPV` coded $y_i = 0$) and unclassified sequences (`VDPV`, `VDPV-n`) were grouped by canonical outbreak or chronic-shedding lineage (`vdpv_lineage_group`). Within each `(virus_type, classifier_class, lineage_group_id)` unit, confirmed technical re-sequencing twins (`specimen_replicate_group` prefixes `REP-*`, `TECH-*`, and `ISO-*` pairs within $\le 2$ nt) were deduplicated deterministically (keeping the record with highest `vp1_acgt_nt`, earliest collection date, and lexicographically first accession).

Corpus accounting (Release `5.5.0`):
- **Labeled training corpus:** `1,967` records → `53` technical duplicates removed → **`1,914` active isolates across `103` distinct curated lineages** (`104` lineage–class units because the USA 2005 Amish spillover `PV1-USA-2005-1` contains both `iVDPV` and `cVDPV` isolates sharing an identical VP1 pair [`EF682343`/`EF682352`] and is held out as a single unit during cross-validation):
  - `PV1`: `10` cVDPV (`n = 262`), `8` iVDPV (`n = 55`).
  - `PV2`: `59` cVDPV (`n = 1,377`, including `4` nOPV2-derived `cVDPV-n` emergences, `n = 25`), `15` iVDPV (`n = 96`).
  - `PV3`: `4` cVDPV (`n = 53`), `8` iVDPV (`n = 71`).
  - `20` epidemiologically linked isolates fall below the GPEI nucleotide VDPV cutoff and enter training uncensored (`Text S3.3`).
- **External `Sabin-like` control set:** `3,394` complete-VP1 sequences (`3,382` with $d_s \le 5.5$ in the early-trajectory validation).
- **Historically unclassified `VDPV` / `VDPV-n` corpus:** `375` records (`373` `VDPV`, `2` `VDPV-n`) → `14` technical duplicates deduplicated and `1` upstream unresolved record (`KX162715`) held out → **`360` active isolates across `213` curated lineages** (`24` lineages / `25` isolates excluded by intra-VP1 recombinant QC; `189` lineages / `335` isolates scored).

---

## Text S2. Codon Divergence, IUPAC Handling, VP1 Partition, and Intra-VP1 Recombinant Screen *(← Main §2.2)*

### S2.1 Codon-Level Divergence and IUPAC Ambiguity Resolution
For each query sequence $q$ aligned to its homotypic Sabin reference $r$ of length $L_s$ codons ($L_{\text{PV1}} = 302$, $L_{\text{PV2}} = 301$, $L_{\text{PV3}} = 300$), leading and trailing gap runs outside the query's covered span $[s_{\text{start}}, s_{\text{end}}]$ are treated as missing coverage rather than deletions. Any internal in-frame codon deletion (`---` inside $[s_{\text{start}}, s_{\text{end}}]$) counts as $+1$ assessable nonsynonymous codon change and $+1$ guaranteed nucleotide difference (`indel_codons`).

Because uncloned Sanger consensus sequences from prolonged intrahost infections frequently contain heterozygous 3rd-position IUPAC peaks (e.g., `TTY` vs. Sabin `TTT`, both encoding Phe), dropping every IUPAC-bearing codon as missing completely at random artificially shrinks nonsynonymous exposures and underestimates synonymous age $d_s$. We therefore resolve non-gap IUPAC codons via **Option-2 amino-acid resolution with exact integer nonsynonymous counts ($Y \in \{0, 1\}$) and uniform allele-mixture expectation for continuous $d_s$** (`utils/R/common.R::codon_divergence_stats`):

Let $\mathcal{A}_k \subseteq \{\text{A,C,G,T}\}^3$ be the set of codons obtained by expanding IUPAC codes in query codon $q_k$, let $\mathcal{AA}_k = \{\text{AA}(c) : c \in \mathcal{A}_k\}$ be their translated amino acids, and let $r_k$ and $\text{aa}_k = \text{AA}(r_k)$ denote the Sabin reference codon and amino acid:

1. **Unambiguous A/C/G/T codon ($|\mathcal{A}_k| = 1$):** Assessable in both channels. Counts as $Y_k = 1$ if $\text{AA}(q_k) \ne \text{aa}_k$, else $Y_k = 0$ with synonymous weight $s_k = \mathbb{I}(q_k \ne r_k)$.
2. **AA-unambiguous Sabin match ($\mathcal{AA}_k = \{\text{aa}_k\}$):** Kept in the nonsynonymous assessable denominator with strict integer $Y_k = 0$:
   - *Strictly synonymous IUPAC substitution* ($r_k \notin \mathcal{A}_k$, e.g., `CTA` → `CTY`): assessable for $d_s$ with $s_k = 1.0$ and guaranteed integer nucleotide difference $n^{\text{guar}}_k = \sum_{p=1}^3 \mathbb{I}(r_{k,p} \notin \text{IUPAC}(q_{k,p})) \ge 1$.
   - *Non-`N` heterozygous reference/synonymous mixture* ($r_k \in \mathcal{A}_k$, no `N` in $q_k$, e.g., `TTT` → `TTY`): assessable for $d_s$ with uniform allele-mixture expectation $s_k = \frac{1}{|\mathcal{A}_k|}\sum_{c \in \mathcal{A}_k} \mathbb{I}(c \ne r_k)$ (`0.5` for 2-base `R/Y/S/W/K/M`; `2/3` for 3-base `B/D/H/V`) and $n^{\text{guar}}_k = 0$.
   - *4-fold 3rd-position sequencing dropout `N`* ($r_k \in \mathcal{A}_k$ with `N` in $q_k$, e.g., `GCA` → `GCN`): retained in the nonsynonymous denominator ($Y_k = 0$) but dropped from the synonymous denominator (`syn_assessable_codons`).
3. **AA-unambiguous nonsynonymous change ($\text{aa}_k \notin \mathcal{AA}_k$, e.g., `GCT` → `ACY`):** Assessable in both channels with strict integer $Y_k = 1$, $s_k = 0$, and $n^{\text{guar}}_k \ge 1$.
4. **Genuinely AA-ambiguous codon ($\text{aa}_k \in \mathcal{AA}_k$ and $|\mathcal{AA}_k| > 1$, e.g., `GCT` → `RCT`, or `N` at pos 1/2):** Dropped from both nonsynonymous and synonymous denominators.

With $A_{\text{syn}}$ denoting `syn_assessable_codons` and $A_{\text{ch}}$ denoting AA-assessable codons in structural compartment $\text{ch} \in \{\text{GK}, \text{N-Ag}, \text{Core}\}$ of total length $L_{s,\text{ch}}$, continuous synonymous divergence and compartment exposures are:

$$
d_s = \left(\sum_{k=1}^{L_s} s_k\right)\frac{L_s}{A_{\text{syn}}}, \qquad E_{\text{core}} = \frac{A_{\text{core}}}{L_{s,\text{core}}}, \qquad E_{\text{nag}} = \frac{A_{\text{nag}}}{L_{s,\text{nag}}}.
$$

In Release `5.5.0`, Option-2 resolution rescues all `3` previously QC-failed chronic `iVDPV2` isolates (`PV2-IRN-2017-1`, which carried 30–36 heterozygous 3rd-position `R/Y` calls that previously reduced `bg_exposure` below `0.90`), bringing labeled QC failures to `0`.

### S2.2 Three-Way Disjoint VP1 Partition on `POLIO_unified` MSA Coordinates
Using the cross-serotype `POLIO_unified` VP1 alignment (`306` codon columns; `data/reference/vp1_msa_codon_map.csv`), each serotype's VP1 codons are partitioned **disjointly** with **primary Sabin attenuation gatekeepers stripped first** (taking precedence over both `N-Ag` and `Core`):

| Compartment | PV1 (`302` codons) | PV2 (`301` codons) | PV3 (`300` codons) | Role in Two-Channel Model |
|---|---|---|---|---|
| **Gatekeepers (`GK`, primary tier)** | `4` codons: non-antigenic `88` (`A→T`); `N-Ag1` `90` (`I→M`), `99` (`K→T/E/N`), `106` (`T→A`) | `1` codon: non-antigenic `143` (`I→T/V/N/S`) | `2` codons: non-antigenic `6` (`T→I`), `54` (`A→V/T`) | **Excluded from scored counts ($Y_{\text{core}}, Y_{\text{nag}}$)**; enters training only via GPEI nucleotide truncation (`gk_nt_diffs`) and purely synonymous changes in $d_s$ |
| **Neutralizing Antigenic Loops (`N-Ag`, non-GK)** | `28` codons (`N-Ag1` `89, 91–98, 100–105`; `N-Ag2` `221–226`; `N-Ag3a` `286–292`) | `30` codons (`N-Ag1` `89–106`; `N-Ag2` `221–226`; `N-Ag3a` `286–291`) | `31` codons (`N-Ag1` `87–104`; `N-Ag2` `219–225`; `N-Ag3a` `285–290`) | Scored integer count $Y_{\text{nag}}$ with exposure $E_{\text{nag}}$ |
| **Structural Core (`Core`, non-GK)** | `270` codons | `270` codons | `267` codons | Scored integer count $Y_{\text{core}}$ with exposure $E_{\text{core}}$ |

By construction, $L_{s,\text{gk}} + L_{s,\text{nag}} + L_{s,\text{core}} = L_s$ and $Y_{\text{bg}} = Y_{\text{core}} + Y_{\text{nag}}$ identically. Non-antigenic canonical attenuating sites (`PV1-88`, `PV2-143`, `PV3-6`, `PV3-54`) and `N-Ag1` attenuating sites (`PV1-90/99/106`) revert rapidly under strong positive selection in both `cVDPV` and `iVDPV` (identical class medians within every serotype: `3`, `1`, and `2` AA changes), so stripping them removes shared baseline offset without sacrificing regime discrimination. Secondary (`expanded`-tier) Sabin-vs-parental sites (`PV1`: `36, 95, 134`; `PV2`: `280`; `PV3`: `286`) remain in `Core`/`N-Ag`, with any shared rapid reversion absorbed into class-neutral baseline bursts $\alpha_s$ that cancel out of the LLR.

### S2.3 Exact $O(L)$ Intra-VP1 Intertypic Recombinant Screen
Before clock scoring, each query sequence $q$ of serotype $s$ is mapped onto `POLIO_unified` nucleotide coordinates ($N = 918$ positions) and compared against each heterotypic Sabin reference $o \in \{\text{PV1, PV2, PV3}\} \setminus \{s\}$ (`utils/R/common.R::detect_vp1_intertypic_recombinant_table`). At every position $m \in \{1, \dots, N\}$ where $q_m$, $r^{(s)}_m$, and $r^{(o)}_m$ are all unambiguous bases in $\{\text{A,C,G,T}\}$, define the signed mismatch-gain indicator:

$$
g^{(o)}_m = \mathbb{I}\!\left(q_m \ne r^{(s)}_m\right) - \mathbb{I}\!\left(q_m \ne r^{(o)}_m\right) \in \{-1, 0, +1\},
$$

with $g^{(o)}_m = 0$ at non-comparable positions. Finding the contiguous tract $[a^*, b^*]$ maximizing total nucleotide mismatch reduction $G^{(o)} = \sum_{m=a}^{b} g^{(o)}_m$ is the exact maximum-subarray problem, solved deterministically in $O(N)$ time via Kadane's algorithm (Bentley 1984). Let $M_{\text{own}} = \sum_{m=a^*}^{b^*} \mathbb{I}(q_m \ne r^{(s)}_m)$ and $M_{\text{other}} = \sum_{m=a^*}^{b^*} \mathbb{I}(q_m \ne r^{(o)}_m)$ be the homotypic and heterotypic mismatches inside $[a^*, b^*]$ for the partner $o^*$ attaining $G = \max_o G^{(o)}$. A sequence is flagged as `qc_fail_vp1_capsid_recombinant` and withheld from clock scoring if and only if:

$$
G \ge 6 \;\text{nt}, \qquad M_{\text{other}} \le 2 \;\text{nt}, \qquad \frac{M_{\text{other}}}{M_{\text{own}}} \le 0.25.
$$

In Release `5.5.0`, this screen flags `24` unclassified lineages (`23/38` `PV3` `S3/S2` 3'-VP1 crossovers spanning MSA codons `259–305` and `1` `PV2` `S2/S3` crossover `PV2-CHN-1997-1`) and `0` sequences across all `1,967` labeled and `3,394` `Sabin-like` records.

---

## Text S3. Two-Channel Evolutionary Model, Observation Truncation, Weighting, and Inference *(← Main §2.3)*

### S3.1 Saturating Immigration–Purging Mean Trajectories (`two_channel_core_nag`)
Conditioned on synonymous clock age $d_{s,i} \ge 0$, define $t_{s,i} = d_{s,i} + \Delta_s$ with small-time clock buffer $\Delta_s = 0.5$ synonymous codons (regularizing $d_s = 0$ without breaking origin neutrality). Following the immigration–purging ODE of Wong, Gauld, & Famulare (2023), a compartment with initial nonsynonymous accumulation rate $\omega_0$ and effective purging/saturation rate $\kappa \ge 0$ satisfies $\frac{d\mu}{dt} = \omega_0 - \kappa\,\mu$, whose exact integral is $\omega_0\,\phi(\kappa, t_s)$ where:

$$
\phi(\kappa, t_s) = \frac{1 - e^{-\kappa t_s}}{\kappa} = \begin{cases} t_s\left(1 - \tfrac{1}{2}\kappa t_s + \tfrac{1}{6}(\kappa t_s)^2\right), & \kappa t_s < 10^{-4}, \\ \left(1 - e^{-\kappa t_s}\right)/\kappa, & \kappa t_s \ge 10^{-4}, \end{cases}
$$

with implied asymptotic ceiling $M = \omega_0 / \kappa$ (and smooth linear drift limit $\phi(\kappa, t_s) \to t_s$ as $\kappa \to 0$).

For class $k \in \{I, C\}$ and serotype $s \in \{\text{PV1, PV2, PV3}\}$ with exposures $(E_{i,\text{core}}, E_{i,\text{nag}})$ and shared early reversion ramp $r(t_s) = 1 - e^{-t_s / \tau_{\text{rev}}}$:

1. **Structural Core channel** (universal purifying selection, strictly ordered $\mu^{\text{core}}_{C,s}(t_s) < \mu^{\text{core}}_{I,s}(t_s)$ for all $t_s > 0$):

$$
\mu^{\text{core}}_{I,s}(t_s) = E_{\text{core}}\left[\alpha^{\text{core}}_s\, r(t_s) + \omega^{\text{core}}_0\, \phi\!\left(\kappa^{\text{core}}_{I,s}, t_s\right)\right],
$$

$$
\mu^{\text{core}}_{C,s}(t_s) = E_{\text{core}}\left[\alpha^{\text{core}}_s\, r(t_s) + \omega^{\text{core}}_0\, \phi\!\left(\kappa^{\text{core}}_{C,s}, t_s\right)\right],
$$

where each serotype's intrahost Core ceiling is physically bounded by the compartment codon length $L_{s,\text{core}}$ via:

$$
p^{\text{perm}}_{I,s} = \text{logit}^{-1}\!\left(-u^{\text{core}}_{I,s}\right) \in (0, 1), \qquad M^{\text{core}}_{I,s} = L_{s,\text{core}}\, p^{\text{perm}}_{I,s}, \qquad \kappa^{\text{core}}_{I,s} = \frac{\omega^{\text{core}}_0}{M^{\text{core}}_{I,s}},
$$

and circulating purifying selection adds a strictly positive shared purging increment $\Delta\kappa^{\text{core}} > 0$:

$$
\kappa^{\text{core}}_{C,s} = \kappa^{\text{core}}_{I,s} + \Delta\kappa^{\text{core}} > \kappa^{\text{core}}_{I,s} \implies M^{\text{core}}_{C,s} = \frac{\omega^{\text{core}}_0}{\kappa^{\text{core}}_{C,s}} < M^{\text{core}}_{I,s}.
$$

2. **Neutralizing Antigenic Loop (`N-Ag`) channel** (origin-neutral serotype early adaptation + late intrahost divergence):

$$
\mu^{\text{nag}}_{I,s}(t_s) = E_{\text{nag}}\left[\alpha^{\text{nag}}_{I,s}\, r(t_s) + \omega^{\text{nag}}_0\, \phi\!\left(\kappa^{\text{nag}}_I, t_s\right)\right],
$$

$$
\mu^{\text{nag}}_{C,s}(t_s) = E_{\text{nag}}\left[\alpha^{\text{nag}}_{I,s}\, r(t_s)\, \exp\!\left(\delta^{\text{nag}}_s\, g(d_s)\right) + \omega^{\text{nag}}_0\, \phi\!\left(\kappa^{\text{nag}}_C, t_s\right)\right],
$$

where $g(d_s) = 1 - e^{-d_s / \tau_{\text{rev}}}$ vanishes identically at $d_s = 0$ (preserving exact Sabin origin neutrality) and approaches $1$ for $d_s \gtrsim 3$, $\kappa^{\text{nag}}_I = \omega^{\text{nag}}_0 / (\bar{L}_{\text{nag}}\,\text{logit}^{-1}(-u^{\text{nag}}_I))$ with $\bar{L}_{\text{nag}} = \frac{1}{3}\sum_s L_{s,\text{nag}} = 29.67$ codons, and $\kappa^{\text{nag}}_C = \kappa^{\text{nag}}_I + \Delta\kappa^{\text{nag}}$. Under zero-centered shrinkage $\delta^{\text{nag}}_s \sim \mathcal{N}(0, 0.75^2)$, PV1 and PV2 shrink near/below zero while PV3 accommodates rapid early `N-Ag3a` outbreak adaptation.

### S3.2 Negative Binomial Count Likelihood with Shared Channel Dispersion
Given $(d_{s,i}, s_i, k_i)$, raw integer nonsynonymous counts are modeled as conditionally independent Negative Binomial draws with **class-shared** dispersion $\theta_{\text{core}} > 0$ and $\theta_{\text{nag}} > 0$ (parameterization $\text{Var}(Y) = \mu + \mu^2 / \theta$):

$$
Y_{i,\text{core}} \sim \text{NB}\!\left(\mu^{\text{core}}_{k_i, s_i}(t_{s,i}),\, \theta_{\text{core}}\right), \qquad Y_{i,\text{nag}} \sim \text{NB}\!\left(\mu^{\text{nag}}_{k_i, s_i}(t_{s,i}),\, \theta_{\text{nag}}\right).
$$

Sharing $\theta_{\text{ch}}$ across classes $C$ and $I$ reflects Gamma-distributed between-lineage rate heterogeneity and ensures all $\log\Gamma(Y + \theta)$ terms cancel identically in the log-likelihood ratio (`Text S3.6`), guaranteeing strict monotonicity of $\text{LLR}_{\text{core}}$ in $Y_{\text{core}}$ with zero lower-tail artifacts at $Y_{\text{core}} = 0$.

### S3.3 Definitional GPEI VDPV-Threshold Left-Truncation (Training Only)
Public surveillance ascertains VDPVs using serotype-specific VP1 nucleotide cutoffs ($T_{\text{PV1}} = T_{\text{PV3}} = 10$ nt; $T_{\text{PV2}} = 6$ nt). Let $n^{\text{tot}}_i = n^{\text{syn}}_i + n^{\text{gk}}_i + n^{\text{bg}}_i$ be the isolate's total guaranteed VP1 nucleotide differences.

- **Epidemiologically linked sub-threshold isolates** ($n^{\text{tot}}_i < T_{s_i}$; `n = 20` active training isolates): admitted via epidemiological linkage rather than the nucleotide threshold, so they enter the training likelihood **uncensored** ($y_{\min,\text{bg},i} = 0$).
- **Threshold-ascertained isolates** ($n^{\text{tot}}_i \ge T_{s_i}$): conditioned on the exact minimum background nonsynonymous codon count required to clear $T_{s_i}$ given observed synonymous, gatekeeper, and multi-nucleotide codon differences ($n^{\text{bg,extra}}_i = \max(n^{\text{bg}}_i - Y_{i,\text{core}} - Y_{i,\text{nag}}, 0)$):

$$
y_{\min,\text{bg},i} = \max\!\left(0,\, T_{s_i} - n^{\text{syn}}_i - n^{\text{gk}}_i - n^{\text{bg,extra}}_i\right).
$$

In Release `5.5.0`, `173` active training isolates have $y_{\min,\text{bg},i} > 0$. For those isolates, the joint training log-likelihood subtracts the exact left-truncation normalizing probability $\log P(Y_{\text{core}} + Y_{\text{nag}} \ge y_{\min,\text{bg},i})$, evaluated without approximation via positive discrete convolution (`utils/R/generative_models.R::log_prob_nb_sum_ge`):

$$
P(Y_{\text{core}} + Y_{\text{nag}} \ge m) = P(Y_{\text{core}} \ge m) + \sum_{u=0}^{m-1} P(Y_{\text{core}} = u)\, P(Y_{\text{nag}} \ge m - u),
$$

computed in log-space via log-sum-exp. **At prediction time, scoring always uses the untruncated generative LLR** so risk scores vary smoothly below, at, and above the GPEI VDPV threshold (allowing direct evaluation on `Sabin-like` controls and early detections). Because GPEI left-truncation reflects a definitional ascertainment rule rather than a modeling option, it is retained in both `two_channel_core_nag` and `single_channel_bg_saturating`.

### S3.4 Epoch-Nested Cluster-Balanced Weights (and Why Lineage Random Effects Were Not Used)
GenBank deposits are heavily clumped within major outbreaks and intensively sampled chronic shedders (`1,914` active isolates span only `103` distinct lineages / `104` lineage–class units; e.g., Nigeria 2005–08 contributes `>400` `cVDPV2` sequences, and one China patient contributes `34` `iVDPV3` sequences). To prevent sampling intensity from dominating trajectory estimation while preserving longitudinal range within multi-year lineages, we construct two-stage composite weights (`utils/R/validation.R::compute_balanced_cluster_weights`):

1. **Epoch-nested within-lineage weighting (`w_cluster_epoch`):** Partition $d_s$ into `5`-synonymous-codon epochs $e(i) = \lfloor \max(d_{s,i}, 0) / 5 \rfloor$. Within each `(virus_type, class, lineage_group_id)` unit $g$ occupying $E_g$ distinct epochs with $n_{g,e}$ active isolates in epoch $e$, assign raw weight $w^{\text{raw}}_i = \frac{1}{E_g \, n_{g,e}}$, so every lineage–class unit sums to exactly `1.0`. Unlike flat inverse-cluster weighting ($1/n_g$), epoch nesting ensures that a dense early sequencing burst inside a multi-year outbreak or chronic shedder does not silence its late-divergence tail observations, which identify saturation curvature ($M, \kappa$).
2. **Within-serotype class balancing and effective-sample scaling:** Within each serotype $s$ containing $U_s$ distinct lineage–class units, rescale $w^{\text{raw}}_i$ so total `cVDPV` weight equals total `iVDPV` weight ($U_s / 2$ each), and normalize globally so $\sum_{i=1}^{N} w_i = N_{\text{units}} = 104$ (never $N_{\text{isolates}} = 1,914$). This prevents `59` `cVDPV2` lineages from drowning out `15` `iVDPV2` lineages when estimating shared rates ($\omega_0, \tau_{\text{rev}}, \alpha_s$) and keeps Laplace posterior covariance calibrated to the lineage count rather than artificially shrunk by clonal replicates.

*Why lineage-level random effects (NB-GLMM) were not used:* Approximately `40%` of curated lineages are singletons or small clusters in which a lineage-specific random intercept is confounded with the Negative Binomial dispersion parameter $\theta$. Moreover, when scoring a **newly encountered** lineage with no prior samples, marginalizing over an unseen lineage's random effect simply yields a heavier-tailed marginal count distribution — which the weighted composite NB likelihood with freely estimated overdispersion $\theta_{\text{core}}, \theta_{\text{nag}}$ approximates cleanly in closed form without numerical quadrature or singleton identifiability pathology.

### S3.5 MAP Estimation, Laplace Covariance, and Complete Parameter Table (with Units)
All `20` unconstrained parameters $\boldsymbol{\psi} \in \mathbb{R}^{20}$ are estimated in base R by minimizing the penalized negative weighted log-likelihood:

$$
\mathcal{L}(\boldsymbol{\psi}) = -\sum_{i=1}^{N} w_i \, \ell_i(\boldsymbol{\psi}) + \Pi(\boldsymbol{\psi}),
$$

via BFGS (`stats::optim(..., method = "BFGS", hessian = TRUE, control = list(maxit = 600, reltol = 1e-8))`). Posterior parameter covariance is obtained by Laplace inversion of the symmetrized Hessian $\mathbf{H} = \frac{1}{2}(\hat{\mathbf{H}} + \hat{\mathbf{H}}^\top)$ with eigenvalue flooring at `1e-4`: $\hat{\boldsymbol{\Sigma}} = \mathbf{V}\,\text{diag}(\max(\lambda_j, 10^{-4})^{-1})\,\mathbf{V}^\top$. Standard errors on each isolate's predicted $\text{LLR}$ are computed via central finite-difference Delta method ($\varepsilon = 10^{-4}$): $\text{SE}(\widehat{\text{LLR}}_i) = \sqrt{\mathbf{J}_i^\top \hat{\boldsymbol{\Sigma}} \mathbf{J}_i}$.

#### Table S1. Complete `two_channel_core_nag` Parameters, Hierarchical Priors, Units, and v2.2 MAP Estimates (Release `5.5.0`)

| # | Parameter (unconstrained / natural) | Biological Interpretation | Natural-Scale Units | Prior Specification (on unconstrained / natural scale) | Prior Hyperparameter Units | v2.2 MAP Estimate (natural scale) | Unconstrained MAP ± Laplace SE |
|---:|---|---|---|---|---|---|---|
| 1–3 | $\log \alpha^{\text{core}}_s \to \alpha^{\text{core}}_s$ | Shared early VP1 Core burst amplitude (PV1, PV2, PV3) | Expected Core AA substitutions | $\overline{\log \alpha^{\text{core}}} \sim \mathcal{N}(\log 1.0,\, 1.5^2)$; $\sum_s (\log \alpha^{\text{core}}_s - \overline{\log \alpha^{\text{core}}})^2 / (2 \cdot 0.75^2)$ | Mean: `log(AA subs)`; SDs: `log-units` | PV1 `0.87`, PV2 `0.94`, PV3 `1.55` | `-0.14 ± 0.49`, `-0.06 ± 0.31`, `+0.44 ± 0.38` |
| 4 | $\log \tau_{\text{rev}} \to \tau_{\text{rev}}$ | Shared early-reversion & `N-Ag` adaptation timescale | Synonymous VP1 codons | $\log \tau_{\text{rev}} \sim \mathcal{N}(\log 2.5,\, 1.0^2)$ | Mean: `log(syn codons)`; SD: `log-units` | `0.80` syn codons | `-0.22 ± 0.55` |
| 5 | $\log \omega^{\text{core}}_0 \to \omega^{\text{core}}_0$ | Shared initial VP1 Core AA immigration rate ($t_s \to 0$) | Core AA substitutions / synonymous codon | $\log \omega^{\text{core}}_0 \sim \mathcal{N}(\log 0.18,\, 1.2^2)$ | Mean: `log(AA / syn)`; SD: `log-units` | `0.180` AA/syn | `-1.71 ± 0.20` |
| 6–8 | $u^{\text{core}}_{I,s} \to M^{\text{core}}_{I,s}$ (and $\kappa^{\text{core}}_{I,s}$) | Intrahost VP1 Core permissive-site ceiling $M^{\text{core}}_{I,s} = L_{s,\text{core}}\,\text{logit}^{-1}(-u^{\text{core}}_{I,s})$ (PV1, PV2, PV3) | $M$: Expected Core AA substitutions (asymptote); $\kappa$: `(syn codon)^(-1)` | $\sum_s (\log \kappa^{\text{core}}_{I,s} - \overline{\log \kappa^{\text{core}}_I})^2 / (2 \cdot 1.25^2) + \frac{1}{2}(\overline{\kappa^{\text{core}}_I}/0.10)^2 + 10^{-3}\sum_s (u^{\text{core}}_{I,s})^2$ | Hierarchy SD: `log-units`; $\kappa$ scale: `(syn codon)^(-1)`; stabilizer: `logit^(-2)` | $M_I$: PV1 `31.1` (`11.5%`), PV2 `89.0` (`33.0%`), PV3 `56.2` (`21.1%`) | `+2.04 ± 2.70`, `+0.71 ± 2.57`, `+1.32 ± 2.98` |
| 9 | $\log \Delta\kappa^{\text{core}} \to \Delta\kappa^{\text{core}}$ | Shared cVDPV Core purifying-selection increment ($\kappa_C = \kappa_I + \Delta\kappa$) | `(synonymous codon)^(-1)` (implied $M^{\text{core}}_{C,s}$ in AA subs) | $\log \Delta\kappa^{\text{core}} \sim \mathcal{N}(\log 0.05,\, 1.5^2)$ | Mean: `log(syn^(-1))`; SD: `log-units` | `0.0763` syn$^{-1}$ ($M_C$: `2.20`, `2.30`, `2.27` AA) | `-2.57 ± 0.42` |
| 10 | $\log \theta_{\text{core}} \to \theta_{\text{core}}$ | Class-shared NB dispersion on Core ($\text{Var} = \mu + \mu^2/\theta$) | Dimensionless inverse overdispersion | $\log \theta_{\text{core}} \sim \mathcal{N}(\log 8.0,\, 1.2^2)$ | Mean: `log(dimensionless)`; SD: `log-units` | `25.37` | `+3.23 ± 0.77` |
| 11–13 | $\log \alpha^{\text{nag}}_{I,s} \to \alpha^{\text{nag}}_{I,s}$ | Baseline (`iVDPV`) early `N-Ag` loop burst amplitude (PV1, PV2, PV3) | Expected N-Ag AA substitutions | $\overline{\log \alpha^{\text{nag}}_I} \sim \mathcal{N}(\log 0.4,\, 1.5^2)$; $\sum_s (\log \alpha^{\text{nag}}_{I,s} - \overline{\log \alpha^{\text{nag}}_I})^2 / (2 \cdot 0.75^2)$ | Mean: `log(AA subs)`; SDs: `log-units` | PV1 `0.83`, PV2 `0.19`, PV3 `0.54` | `-0.18 ± 0.50`, `-1.66 ± 0.57`, `-0.61 ± 0.46` |
| 14–16 | $\delta^{\text{nag}}_s$ | Serotype `cVDPV` early `N-Ag` log-multiplier ($\alpha^{\text{nag}}_{C,s} = \alpha^{\text{nag}}_{I,s} e^{\delta^{\text{nag}}_s}$) | Dimensionless log fold-change ($e^{\delta}$ = fold ratio) | $\delta^{\text{nag}}_s \stackrel{\text{i.i.d.}}{\sim} \mathcal{N}(0,\, 0.75^2)$ | SD: `log fold-change` | PV1 `-0.11` (`0.89×`), PV2 `-0.32` (`0.72×`), PV3 `+1.10` (`3.01×`) | `-0.11 ± 0.54`, `-0.32 ± 0.62`, `+1.10 ± 0.50` |
| 17 | $\log \omega^{\text{nag}}_0 \to \omega^{\text{nag}}_0$ | Shared initial `N-Ag` AA immigration rate | N-Ag AA substitutions / synonymous codon | $\log \omega^{\text{nag}}_0 \sim \mathcal{N}(\log 0.05,\, 1.2^2)$ | Mean: `log(AA / syn)`; SD: `log-units` | `0.0585` AA/syn | `-2.84 ± 0.17` |
| 18 | $u^{\text{nag}}_I \to M^{\text{nag}}_I$ (and $\kappa^{\text{nag}}_I$) | Shared intrahost `N-Ag` ceiling $M^{\text{nag}}_I = \bar{L}_{\text{nag}}\,\text{logit}^{-1}(-u^{\text{nag}}_I)$ | $M$: Expected N-Ag AA substitutions; $\kappa$: `(syn codon)^(-1)` | $\frac{1}{2}(\kappa^{\text{nag}}_I / 0.15)^2 + 10^{-3}(u^{\text{nag}}_I)^2$ | $\kappa$ scale: `(syn codon)^(-1)`; stabilizer: `logit^(-2)` | $M_I$: `28.6` AA (`96.5%` of `29.7`); $\kappa_I$: `0.0020` | `-3.31 ± 10.71` *(flat linear tail)* |
| 19 | $\log \Delta\kappa^{\text{nag}} \to \Delta\kappa^{\text{nag}}$ | Shared cVDPV `N-Ag` late purifying-selection increment | `(synonymous codon)^(-1)` (implied $M^{\text{nag}}_C$ in AA subs) | $\log \Delta\kappa^{\text{nag}} \sim \mathcal{N}(\log 0.05,\, 1.5^2)$ | Mean: `log(syn^(-1))`; SD: `log-units` | `0.1285` syn$^{-1}$ ($M_C$: `0.45` AA) | `-2.05 ± 0.71` |
| 20 | $\log \theta_{\text{nag}} \to \theta_{\text{nag}}$ | Class-shared NB dispersion on `N-Ag` | Dimensionless inverse overdispersion | $\log \theta_{\text{nag}} \sim \mathcal{N}(\log 5.0,\, 1.2^2)$ | Mean: `log(dimensionless)`; SD: `log-units` | `15.09` | `+2.71 ± 0.78` |

*(Fixed constants: small-time clock buffer $\Delta_s = 0.5$ synonymous codons; compartment lengths $L_{s,\text{core}} = (270, 270, 267)$ codons and $\bar{L}_{\text{nag}} = 29.67$ codons; approximate visual age conversion `~8` synonymous VP1 codons/yr [Kew et al. 2005, Jorba et al. 2008].)*

### S3.6 Untruncated Closed-Form LLR, Support Flags, and Prior Composition
For any new sequence with $(Y_{\text{core}}, Y_{\text{nag}}, d_s, s, E_{\text{core}}, E_{\text{nag}})$, the channel log-likelihood ratios reduce to closed-form expressions free of gamma functions:

$$
\text{LLR}_{\text{ch}} = Y_{\text{ch}}\, \log\!\left(\frac{\mu^{\text{ch}}_{C,s}(\theta_{\text{ch}} + \mu^{\text{ch}}_{I,s})}{\mu^{\text{ch}}_{I,s}(\theta_{\text{ch}} + \mu^{\text{ch}}_{C,s})}\right) + \theta_{\text{ch}}\, \log\!\left(\frac{\theta_{\text{ch}} + \mu^{\text{ch}}_{I,s}}{\theta_{\text{ch}} + \mu^{\text{ch}}_{C,s}}\right), \qquad \text{LLR} = \text{LLR}_{\text{core}} + \text{LLR}_{\text{nag}}.
$$

The prior-free directional risk score is `cVDPVness` $= p_{0.5} = \text{logit}^{-1}(\text{LLR}) \in (0, 1)$, with Wald 95% confidence interval $\text{logit}^{-1}(\text{LLR} \pm 1.96\,\text{SE})$. Under case-control Bayes updating (Prentice & Pyke 1979), any user-supplied operational prior $\pi_C = P(\text{cVDPV} \mid \text{context})$ maps identically to posterior probability:

$$
P(\text{cVDPV} \mid \text{sequence, context}) = \text{logit}^{-1}\!\left(\text{LLR} + \text{logit}(\pi_C)\right),
$$

with published 2016–mid-2024 GPEI emergence vs. WHO Global iVDPV Registry baseline scenarios tabulated in `analyses/genbank-classifier/gpei_prior_scenarios.csv` (`PV2`: `98/114 = 86.0%`; `PV1`: `12/33 = 36.4%`; `PV3`: `4/34 = 11.8%`).

Strict isolate-level **supported-call criteria** (`classify_support_flag`):
- `qc_fail`: frameshift, `bg_exposure < 0.90`, missing/non-finite inputs, or `qc_fail_vp1_capsid_recombinant`.
- `early_indeterminate`: QC pass with $d_s < 5$ synonymous codons.
- `indeterminate`: QC pass and $d_s \ge 5$, but $|\text{LLR}| < \log 2$ (`<2:1` odds) or the 95% CI $[\text{LLR}_{\text{lo}}, \text{LLR}_{\text{hi}}]$ straddles $0$.
- `moderate_cVDPV` / `moderate_iVDPV`: supported call with $\log 2 \le |\text{LLR}| < \log 10$ (`2:1` to `10:1` odds).
- `strong_cVDPV` / `strong_iVDPV`: supported call with $|\text{LLR}| \ge \log 10$ ($\ge 10:1$ odds).
- All `PV3` non-QC-fail calls carry the explicit qualifier `|pv3_limited_support` reflecting the small curated `cVDPV3` reference base (`4` outbreaks, `8` `iVDPV3` lineages).

---

## Text S4. Empirical Lineage-Weighted Per-Codon Alignment Frequencies *(← Main §2.4)*

To visualize which individual VP1 residues underlie the macroscopic `Core` and `N-Ag` compartment trajectories without imposing a second parametric model, we compute purely descriptive lineage-weighted nonsynonymous substitution frequencies at every VP1 codon $j \in \{1, \dots, L_s\}$ mapped to `POLIO_unified` MSA coordinates (`utils/R/common.R::summarize_vp1_codon_frequencies`, exported to `analyses/genbank-classifier/vp1_codon_frequencies.csv` and plotted in `Fig 2` / `Fig S1`). Using the identical Option-2 AA-resolution indicator $Z_{i,j} \in \{0, 1, \text{NA}\}$ and epoch-nested cluster weights $w^{\text{epoch}}_i$, we calculate within each serotype $s$ and class $k \in \{C, I\}$:

$$
\bar{f}_{k,s,j} = \frac{\sum_{i \in (k,s),\, Z_{i,j} \ne \text{NA}} w^{\text{epoch}}_i \, Z_{i,j}}{\sum_{i \in (k,s),\, Z_{i,j} \ne \text{NA}} w^{\text{epoch}}_i}, \qquad \Delta f_{s,j} = \bar{f}_{C,s,j} - \bar{f}_{I,s,j},
$$

alongside exact counts of distinct mutated `cVDPV` and `iVDPV` lineages (`n_c_lin_mut / n_c_lin_tot`, `n_i_lin_mut / n_i_lin_tot`).

*Methodological note on why a separate per-site Bayesian survival model was retired:* During development, we tested an independent per-codon complementary log-log survival model with sparse Student-$t_3$ shrinkage on per-site `C`-vs-`I` log-hazard contrasts $\gamma_j$. Because purifying selection in VP1 `Core` acts **diffusely** across dozens of individually low-frequency codons (`64` polymorphic Core sites in PV1, `115` in PV2), independent zero-centered per-site priors systematically over-shrink every individual Core site toward zero — erasing the true compartment-level `PV1 Core` signal (`0` individual site hits despite a strong compartment difference). This is the exact statistical reason to pool across physiologically coherent structural compartments (`Core` vs. `N-Ag`) rather than building a site-by-site classifier, while the localized `PV3` `N-Ag3a` hotspot (`D290` `4/4` `cVDPV3`, `N287/288` `3/4` vs. `0/8`, plus `M105` `4/4`) is immediately visible directly from empirical alignment frequencies.

---

## Text S5. Out-of-Lineage Validation Protocol and Scoped 4-Model Comparator Table *(← Main §2.5)*

### S5.1 Leave-One-Lineage-Out CV and Chronological Holdout
All predictive evaluations hold out entire curated `vdpv_lineage_group`s (`roberts2017`; `utils/R/validation.R::run_loco_cv`). In each of `103` folds, every active isolate from the held-out lineage (including both classes of the unified USA 2005 Amish spillover `PV1-USA-2005-1`) is removed prior to recomputing balanced training weights and fitting each candidate model from scratch.

In addition to primary isolate-level supported-call coverage and conditional agreement (`Main Table 2`), we report secondary out-of-lineage proper scoring rules (episode-weighted balanced log-loss, Brier score, logistic calibration slope, and Episode AUC giving each held-out lineage–class unit equal weight via `w_cluster_flat`, plus earliest-isolate AUC and unweighted isolate AUC). As a forward-in-time transportability check, we evaluate a strict chronological holdout (`cutoff_year = 2016`), training exclusively on lineages whose last observed isolate occurred in or before `2016` and testing strictly on lineages whose first observed isolate occurred after `2016` (`46` held-out lineages: `39` `cVDPV`, `7` `iVDPV`; `1,058` isolates), excluding any lineage spanning `2016`.

### S5.2 Scoped 4-Model Comparator Architecture (`Table S2`)
To isolate the contribution of (i) splitting `N-Ag` from `Core` and (ii) mechanistic saturating NB trajectories versus linear and smoothed discriminative classifiers, all four models share the exact same `103`-lineage folds and balanced `w_cluster_epoch` training weights summing to $N_{\text{units}} = 104$:

1. **`two_channel_core_nag` (Primary):** Joint 2-channel (`Core + N-Ag`) saturating NB model with GPEI left-truncation (`Text S3`).
2. **`single_channel_bg_saturating` (Channel-split check):** Identical saturating NB ODE with hierarchically pooled serotype $M_{I,s}$ and GPEI left-truncation, applied to unpartitioned non-gatekeeper background counts ($Y_{\text{bg}} = Y_{\text{core}} + Y_{\text{nag}}$).
3. **`logistic_two_channel` (Linear discriminative baseline):** Weighted `stats::glm(..., family = quasibinomial())` on the identical two-channel features: $y \sim d_n^{\text{core}} + d_n^{\text{nag}} \times \text{serotype} + \log(1 + d_s) + \text{serotype}$.
4. **`hgam_reml_two_channel` (Regularized GAM baseline):** Hierarchical REML GAM via `mgcv` (Pedersen et al. 2019; `family = quasibinomial(), method = "REML", gamma = 1.5, select = TRUE`) with shared low-rank smooths (`k = 5`) on $d_n^{\text{core}}$, $d_n^{\text{nag}}$, and $\log(1 + d_s)$ plus zero-sum constrained factor-smooth serotype departures (`bs = "sz", k = 4`) on both `Core` and `N-Ag`, matching the hierarchical serotype pooling and $N_{\text{units}} = 104$ effective sample size of `two_channel_core_nag`.

#### Table S2. Exact `103`-Lineage LOCO-CV and Post-2016 Chronological Holdout Comparison (v2.2, Release `5.5.0`)

| Model | All Ep. AUC | All Ep. Log-Loss | All Ep. Brier | All Cal. Slope | PV1 Ep. AUC (LL) | PV2 Ep. AUC (LL) | PV3 Ep. AUC (LL / Cal. Slope) | Earliest-Iso. AUC | Post-2016 Ep. AUC (LL / Iso. AUC) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **`two_channel_core_nag` (Primary)** | **0.806** | **0.536** | **0.184** | 1.62 | 0.829 (`0.509`) | **0.784** (`0.534`) | 0.617 (**`0.632`** / **1.06**) | **0.810** | 0.688 (`0.637` / **0.780**) |
| `single_channel_bg_saturating` | 0.734 | 0.570 | 0.201 | 1.19 | **0.833** (`0.504`) | 0.783 (`0.529`) | 0.224 (`0.865` / `-2.68`) | 0.724 | 0.691 (`0.636` / 0.713) |
| `logistic_two_channel` (Linear GLM) | 0.781 | 0.559 | 0.185 | 0.69 | 0.787 (`0.606`) | 0.740 (`0.561`) | 0.746 (`0.890` / `0.28`) | 0.791 | 0.714 (`0.666` / 0.664) |
| `hgam_reml_two_channel` (REML HGAM) | 0.746 | 0.683 | 0.205 | 0.37 | 0.765 (`0.750`) | 0.667 (`0.763`) | **0.795** (`0.809` / `0.32`) | 0.755 | 0.714 (`1.385` / 0.667) |

*Key comparator takeaways:* (1) Partitioning `N-Ag` out of `Core` resolves `PV3` inversion cleanly (`single_channel` `PV3` AUC `0.224` / cal slope `-2.68` → `two_channel` `0.617` / cal slope `1.06`) while improving overall Episode AUC (`0.734 → 0.806`) and log-loss (`0.570 → 0.536`). (2) Even when given the exact same two-channel features and balanced $N_{\text{units}} = 104$ weights, both linear GLM and REML HGAM degrade `PV1`/`PV2` discrimination, exhibit severe probability overconfidence (`PV3` cal slopes `0.28–0.32`, `PV3` log-loss `0.809–0.890`), and the flexible GAM suffers sharp temporal degradation on the post-2016 holdout (log-loss `1.385` vs. `0.637`).

---

## Text S6. Simplified Operational / Spreadsheet Field Risk Score *(← Main §2.6 — Pending Pre-Drafting Punch List #1)*

*[Placeholder — to be completed under Punch List #1 before drafting: derive and benchmark a compact cross-serotype formula implementable directly in a spreadsheet (primary gatekeepers stripped + simple VP1 Core-vs-$d_s$ function + PV3 `N-Ag3a` indicator + mandatory intra-VP1 recombinant QC pass), reporting AIC/parsimony, correlation ($R^2$/Spearman), and held-out `103`-lineage LOCO-CV parity against `two_channel_core_nag` in **Table S5**.]*

---

## Text S7. Mechanistic VP1 Core Deleterious-Load Proxy *(Supplement Methods + Results → Main Discussion Block 2)*

### S7.1 Supplementary Methods: Derivation Anchored to Wong, Gauld, & Famulare (2023)
To ground the epidemiological interpretation of `cVDPVness` in an explicit within-host / transmission fitness mechanism without claiming empirical transmissibility estimation from VP1 alone, we compute a mechanistic **VP1 Core deleterious-load proxy** (`utils/R/scoring_export.R::compute_core_deleterious_load_proxy`) anchored to the deleterious nonsynonymous infectivity effect estimated by Wong, Gauld, & Famulare (2023, *Virus Evolution* 9(2):vead044, Supplemental Table 5): $s_{\text{inf,del}} = -0.05$ per deleterious nonsynonymous capsid substitution.

For each non-wild, non-recombinant sequence $i$, let $\mu^{\text{core}}_{C,s_i}(d_{s,i})$ be the full-exposure expected VP1 `Core` amino-acid count along the fitted circulating trajectory. Measuring excess nonsynonymous burden strictly on `Core` (excluding both rapid `GK` reversions and antigenic-loop `N-Ag` substitutions so immune-escape changes are never miscounted as deleterious structural load) and scaling from VP1 (`~900` nt) to the full P1 structural-protein coding region (`~2,200` nt):

$$
\Delta d^{\text{core}}_{n,i} = \max\!\left(d^{\text{core}}_{n,i} - \mu^{\text{core}}_{C,s_i}(d_{s,i}),\, 0\right), \qquad \widehat{\text{LoadProxy}}_i = \left(1 + s_{\text{inf,del}}\right)^{\frac{2200}{900}\,\Delta d^{\text{core}}_{n,i}} = 0.95^{2.444\,\Delta d^{\text{core}}_{n,i}} \in (0, 1].
$$

Because this quantity combines a fixed literature parameter ($s_{\text{inf,del}} = -0.05$) with VP1 Core divergence rather than fitting to observed secondary attack rates or $R_e$, it is explicitly labeled a **mechanistic sequence proxy** (`core_deleterious_load_proxy`), consistent with — rather than proof of — reduced relative transmissibility along the immunocompromised evolutionary trajectory.

### S7.2 Supplementary Results: Gradient Across Regimes, Extremes, and Borderline Spillovers
Across all `1,914` active labeled isolates (`Fig S5`, `analyses/genbank-classifier/core_deleterious_load_proxy.png`), `cVDPV` isolates remain tightly concentrated near unity (mean/median $\approx 0.90\text{--}1.00$ across all three serotypes, reflecting persistent purifying selection maintaining $\Delta d^{\text{core}}_n \approx 0$), whereas prolonged `iVDPV` shedders exhibit a steep monotonic drop in `core_deleterious_load_proxy` as Core mutations accumulate (down to `<0.15` in decades-long shedders such as the UK Birmingham ~28-year excretor [`dunn2015`] and chronic European sewage lineages such as Estonia/Slovakia). Intermediate/borderline spillover isolates such as USA 2005 Amish (`PV1-USA-2005-1`, `alexander2009`; balanced `cVDPVness` `~25%`) sit at an intermediate excess Core load between fully purged major `cVDPV` outbreaks (`burns2013`) and extreme chronic shedders — consistent with, though not proving, that an intermediate transmissibility phenotype exists along the immunocompromised evolutionary trajectory.
