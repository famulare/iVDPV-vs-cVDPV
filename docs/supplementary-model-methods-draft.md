# Supplementary Methods (v2.2)

What can a single VP1 nucleotide sequence tell surveillance teams about whether a newly detected vaccine-derived poliovirus arose from community circulation (circulating vaccine-derived poliovirus, cVDPV; class $C$) or prolonged replication in a person with primary immunodeficiency (immunodeficiency-associated vaccine-derived poliovirus, iVDPV; class $I$), once its serotype and synonymous divergence from the Sabin vaccine reference are already known?

The sections below expand Main Methods §2.1–§2.6 one-to-one into Texts S1–S6 and document the excess Core divergence and illustrative infectivity-scaling analysis backing Main Discussion Block 2 in Text S7.

---

## Text S1. Curated VP1 Corpus, Inclusion Criteria, and Lineage Grouping *(← Main §2.1)*

### S1.1 Extraction, Analytic Eligibility, and Reference Labels
Sequence records and curated metadata were extracted from `enterovirus-genbank-curated` (Release 5.5.0, commit `04d159b`, schema 2.4.1; minimum one VP1 nucleotide at extraction; SHA-256 provenance recorded in `data/curated/source_manifest.json`). Homotypic Sabin reference VP1 sequences (`AY184219` [PV1, 906 nt / 302 codons], `AY184220` [PV2, 903 nt / 301 codons], `AY184221` [PV3, 900 nt / 300 codons]) anchor the codon-aligned FASTAs in `data/curated/PV{1,2,3}_vp1.fasta.gz`.

Records entered analytic tables if they met all eligibility criteria (`utils/R/validation.R::load_curated_vp1_metadata`):
1. Serotype in {PV1, PV2, PV3} with release curation status `curation_status == "vouched"`.
2. Non-construct (`engineered_or_construct == FALSE`) and non-reference (`is_sabin_reference == FALSE`).
3. Canonical `poliovirus_classification` in {`Sabin-like`, `nOPV`, `nOPV-L`, `VDPV`, `VDPV-n`, `iVDPV`, `cVDPV`, `cVDPV-n`, `wild`}.
4. Aligned VP1 coverage `vp1_coverage_frac >= 0.95`, zero frameshift indels (`vp1_has_frameshift == FALSE`), and zero internal stop codons (`vp1_has_internal_stop == FALSE`). Because `vp1_coverage_frac` can lie between 0.95 and 1.00 (e.g., 200 of 3,394 `Sabin-like` controls have coverage below 100%), we describe retained records as meeting the ≥95% VP1 coverage criterion rather than strictly complete VP1s.

Wild polioviruses (`wild`) remain in the reference metadata table for downstream work but are excluded from training and clock-based scoring (`support_flag = "out_of_scope_wild"`), because a Sabin-anchored divergence clock presupposes vaccine descent.

Reference class labels and curated lineage groupings (`vdpv_lineage_group`) in Release 5.5.0 are synthesized from published epidemiological investigations, GenBank depositor records, and phylogenetic curation rather than being wholly independent of sequence data. Across the 1,914 active labeled records, 1,658 final labels derive from curated ledger decisions and 256 from explicit record text (244 refinements and 12 depositor attestations overriding a divergence-band `Sabin-like` call). The `vouched` status reflects the curated release ledger; 164 active labeled records carry NCBI's `UNVERIFIED` annotation flag (including all 34 records from a longitudinal China PV3 patient series), which reflects sequence or annotation verification status at deposition and does not establish an incorrect sequence or epidemiological label, so no extra exclusion is applied.

### S1.2 Replicate Deduplication and Lineage Accounting
Within each input table, confirmed technical re-sequencing twins sharing a curated `specimen_replicate_group` identifier (`REP-*` and `TECH-*` groups collapsed directly; `ISO-*` records compared against retained representatives within ≤2 nt) are deduplicated deterministically (`utils/R/validation.R::deduplicate_technical_replicates`). Representative priority is determined by (i) sequence scope (`complete_genome` ahead of partial scopes), (ii) higher unambiguous VP1 base count (`vp1_acgt_nt`), and (iii) lexicographically first accession; collection date plays no role in tie-breaking. No repeated replicate key spans distinct lineage–class units in Release 5.5.0.

Corpus totals for Release 5.5.0:
- **Labeled training corpus:** 1,967 records meeting the ≥95% VP1 coverage criterion minus 53 technical duplicates yield **1,914 active labeled isolates** (`cVDPV` and `cVDPV-n` coded $y_i = 1$; `iVDPV` coded $y_i = 0$):
  - PV1: 262 cVDPV across 10 lineages; 55 iVDPV across 8 lineages.
  - PV2: 1,377 cVDPV across 59 lineages (including 25 nOPV2-derived `cVDPV-n` isolates across 4 lineages); 96 iVDPV across 15 lineages.
  - PV3: 53 cVDPV across 4 lineages; 71 iVDPV across 8 lineages.
- **Lineage holdout units vs. weighting units:** The 1,914 active isolates span **103 distinct curated lineages** and **104 lineage–class units**. The unit count exceeds the lineage count by one because the Minnesota 2005 mixed-label lineage (`PV1-USA-2005-1`; Alexander et al. 2009) contains both cVDPV (4 isolates) and iVDPV (13 isolates) records, including an identical VP1 pair carrying opposite labels (`EF682343` and `EF682352`). Each distinct lineage serves as the cross-validation holdout unit (so both classes of `PV1-USA-2005-1` are held out together), whereas each lineage–class subset serves as a weighting unit in fitting and episode-level evaluation.
- **External `Sabin-like` control set:** 3,394 records meeting the ≥95% coverage criterion (3,382 with $d_{\text{syn}} \le 5.5$ in the early-trajectory diagnostic).
- **Historically unclassified `VDPV` / `VDPV-n` corpus:** 375 records (373 `VDPV`, 2 `VDPV-n`) minus 14 technical duplicates and 1 upstream unresolved record (`KX162715`) yield **360 active isolates across 213 curated lineages** (24 lineages / 25 isolates excluded by the intra-VP1 recombinant screen; 189 lineages / 335 isolates scored).

---

## Text S2. Codon Divergence, Ambiguity Conventions, VP1 Partition, and Intra-VP1 Recombinant Screen *(← Main §2.2)*

### S2.1 Codon-Level Differences, Internal Gaps, and IUPAC Ambiguity Handling
Throughout this supplement, *differences* refer to cross-sectional counts relative to the homotypic Sabin reference and *substitutions* refer to the evolutionary process. Let $j \in \{1, \dots, L_s\}$ index codons along the Sabin reference of serotype $s \in \{\text{PV1}, \text{PV2}, \text{PV3}\}$ ($L_{\text{PV1}} = 302$, $L_{\text{PV2}} = 301$, $L_{\text{PV3}} = 300$), $r_j \in \{\text{A,C,G,T}\}^3$ be the reference codon with amino acid $\text{aa}_j = \text{AA}(r_j)$, and $q_j$ be the aligned query codon (`utils/R/common.R::codon_divergence_stats`).

Leading and trailing gap runs outside the query's covered span $[s_{\text{start}}, s_{\text{end}}]$ represent missing coverage and are excluded from all denominators. Any codon touched by an internal gap within $[s_{\text{start}}, s_{\text{end}}]$ is counted as an in-frame deletion codon ($Y_j = 1$ nonsynonymous difference, zero synonymous weight, and +1 nucleotide difference under the threshold counting convention) and retained in both assessable denominators; zero misphased gaps occurred in Release 5.5.0.

Ambiguous consensus bases—such as mixed-base calls in uncloned Sanger consensus sequences from prolonged infections—often still resolve amino-acid identity relative to Sabin even when nucleotide identity is unresolved. Dropping every IUPAC-bearing codon reduces assessable exposures unnecessarily. We therefore keep exact integer nonsynonymous counts ($Y_j \in \{0, 1\}$) while resolving non-gap IUPAC codons via their compatible codon set $\mathcal{A}_j \subseteq \{\text{A,C,G,T}\}^3$ and translated amino-acid set $\mathcal{AA}_j = \{\text{AA}(c) : c \in \mathcal{A}_j\}$:

1. **Unambiguous A/C/G/T codon ($|\mathcal{A}_j| = 1$):** Assessable in both denominators, with $Y_j = \mathbb{I}(\text{AA}(q_j) \ne \text{aa}_j)$, synonymous weight $s_j = \mathbb{I}(q_j \ne r_j \land Y_j = 0)$, and nucleotide difference count $n_j = \sum_{p=1}^3 \mathbb{I}(q_{j,p} \ne r_{j,p})$.
2. **Unambiguously matching Sabin in amino acid ($\mathcal{AA}_j = \{\text{aa}_j\}$):** Retained in the nonsynonymous assessable denominator with integer $Y_j = 0$:
   - *Strictly synonymous difference* ($r_j \notin \mathcal{A}_j$, e.g., `CTA` vs. `CTY`): retained in the synonymous denominator with $s_j = 1.0$ and guaranteed nucleotide difference $n^{\text{guar}}_j = \sum_{p=1}^3 \mathbb{I}(r_{j,p} \notin \text{IUPAC}(q_{j,p})) \ge 1$.
   - *Non-`N` reference-or-synonymous ambiguity* ($r_j \in \mathcal{A}_j$ with no `N`, e.g., `TTT` vs. `TTY`): retained in the synonymous denominator with uniform convention $s_j = \frac{1}{|\mathcal{A}_j|}\sum_{c \in \mathcal{A}_j} \mathbb{I}(c \ne r_j)$ (0.5 for two-base `R/Y/S/W/K/M`, 2/3 for three-base `B/D/H/V`) and $n^{\text{guar}}_j = 0$. Uniform averaging is an explicit mathematical convention over compatible codons; consensus calls do not determine underlying allele frequencies.
   - *Four-fold `N` ambiguity* ($r_j \in \mathcal{A}_j$ containing `N`, e.g., `GCA` vs. `GCN`): retained in the nonsynonymous denominator ($Y_j = 0$) and omitted from the synonymous denominator (`syn_assessable_codons`).
3. **Unambiguously different in amino acid from Sabin ($\text{aa}_j \notin \mathcal{AA}_j$, e.g., `GCT` vs. `ACY` or `ACN`):** Retained in both denominators with integer $Y_j = 1$, $s_j = 0$, and $n^{\text{guar}}_j \ge 1$ (which holds whenever $\text{aa}_j \notin \mathcal{AA}_j$, since $r_j \notin \mathcal{A}_j$).
4. **Amino-acid ambiguous ($\text{aa}_j \in \mathcal{AA}_j$ and $|\mathcal{AA}_j| > 1$, e.g., `GCT` vs. `RCT`):** Omitted from both nonsynonymous and synonymous denominators.

Let $A_{\text{syn}}$ denote `syn_assessable_codons`, $A_{\text{ch}}$ denote nonsynonymous assessable codons in compartment $\text{ch} \in \{\text{GK}, \text{N-Ag}, \text{Core}, \text{bg}\}$ of length $L_{s,\text{ch}}$, and $Y_{\text{ch}} = \sum_{j \in \text{ch}} Y_j$. We define coverage-adjusted synonymous divergence $d_{\text{syn}}$ (denoted `d_s` in output tables; neither elapsed time nor a substitution-model $dN/dS$ ratio), compartment exposures, and exposure-adjusted nonsynonymous counts (used by discriminative comparators and Text S7) for positive exposures as:

$$
d_{\text{syn}} = \left(\sum_{j=1}^{L_s} s_j\right)\frac{L_s}{A_{\text{syn}}}, \qquad E_{\text{ch}} = \frac{A_{\text{ch}}}{L_{s,\text{ch}}}, \qquad d_n^{\text{ch}} = \frac{Y_{\text{ch}}}{E_{\text{ch}}},
$$

with background exposure `bg_exposure` $= A_{\text{bg}} / L_{s,\text{bg}} = (A_{\text{core}} + A_{\text{nag}}) / (L_{s,\text{core}} + L_{s,\text{nag}})$. Resolving amino-acid-unambiguous IUPAC codons raises `bg_exposure` from 0.880–0.893 to 0.980–0.993 on three Sanger-sequenced PV2 chronic-shedder records (`PV2-IRN-2017-1`, carrying 25, 29, and 32 literal 3rd-position `R`/`Y` calls), eliminating all three labeled low-exposure QC failures.

### S2.2 Three-Way Disjoint VP1 Compartment Partition
Across the cross-serotype `POLIO_unified` alignment (306 codon columns; `data/reference/vp1_msa_codon_map.csv`), each serotype's VP1 codons are partitioned operationally into three disjoint compartments with primary literature-anchored Sabin attenuation gatekeepers (`GK`; `data/reference/vp1_gatekeeper_sites.csv`) stripped first—taking precedence over both neutralizing antigenic loops (`N-Ag`) and the residual set (`Core`):

| Compartment | PV1 (302 codons; PV1 numbering) | PV2 (301 codons; PV2 numbering) | PV3 (300 codons; PV3 numbering) | Role in Two-Channel Model |
|---|---|---|---|---|
| **Primary gatekeepers (`GK`)** | 4 codons: non-antigenic 88 (`A→T`); `N-Ag1` 90 (`I→M`), 99 (`K→T/E/N`), 106 (`T→A`) | 1 codon: non-antigenic 143 (`I→T/V/N/S`) | 2 codons: non-antigenic 6 (`T→I`), 54 (`A→V/T`) | Excluded *a priori* from scored nonsynonymous counts ($Y_{\text{core}}, Y_{\text{nag}}$); enters training only via nucleotide truncation (`gk_nt_diffs`) and synonymous changes in $d_{\text{syn}}$ |
| **Neutralizing antigenic loops (`N-Ag`, non-GK)** | 28 codons (`N-Ag1` 89, 91–98, 100–105; `N-Ag2` 221–226; `N-Ag3a` 286–292) | 30 codons (`N-Ag1` 89–106; `N-Ag2` 221–226; `N-Ag3a` 286–291) | 31 codons (`N-Ag1` 87–104; `N-Ag2` 219–225; `N-Ag3a` 285–290) | Scored integer count $Y_{\text{nag}}$ with exposure $E_{\text{nag}}$ |
| **Residual VP1 Core (`Core`, non-GK)** | 270 codons | 270 codons | 267 codons | Scored integer count $Y_{\text{core}}$ with exposure $E_{\text{core}}$ |

By construction, $L_{s,\text{gk}} + L_{s,\text{nag}} + L_{s,\text{core}} = L_s$ and $Y_{\text{bg}} = Y_{\text{core}} + Y_{\text{nag}}$. `Core` is defined operationally as the residual VP1 codon set outside primary gatekeepers and canonical antigenic loops (`N-Ag1`/`N-Ag2`/`N-Ag3a`; Hogle et al. 1985, Minor et al. 1986, Page et al. 1988). Stripping primary attenuating sites (`PV1`: 88, 90, 99, 106; `PV2`: 143; `PV3`: 6, 54; Bouchard et al. 1995, Ren et al. 1991, Macadam et al. 1993, Tatem et al. 1992, Minor et al. 1989, Famulare et al. 2016, Stern et al. 2017) is an *a priori* mechanistic modeling choice separating rapid positive-selection reversions from background nonsynonymous evolution; secondary Sabin-vs-parental codons (`PV1`: 36, 95, 134; `PV2`: 280; `PV3`: 286) remain in `Core` or `N-Ag` under the primary tier.

### S2.3 Exact $O(N)$ Intra-VP1 Intertypic Recombinant Screen
Prior to clock scoring, each query $q$ of serotype $s$ is mapped onto `POLIO_unified` nucleotide coordinates ($N = 918$) and compared against each heterotypic Sabin reference $o \in \{\text{PV1}, \text{PV2}, \text{PV3}\} \setminus \{s\}$ (`utils/R/common.R::detect_vp1_intertypic_recombinant_table`). Let $v^{(o)}_m = \mathbb{I}(q_m, r^{(s)}_m, r^{(o)}_m \in \{\text{A,C,G,T}\})$ mark comparable positions, and define:

$$
g^{(o)}_m = v^{(o)}_m \left[\mathbb{I}\!\left(q_m \ne r^{(s)}_m\right) - \mathbb{I}\!\left(q_m \ne r^{(o)}_m\right)\right] \in \{-1, 0, +1\}.
$$

The contiguous tract $[a^*, b^*]$ maximizing $G^{(o)} = \sum_{m=a}^{b} g^{(o)}_m$ is found by Kadane's exact $O(N)$ maximum-subarray algorithm (Bentley 1984), breaking ties by first strict improvement across both positions and partner iteration order. For the maximizing partner $o^*$ with $G = \max_o G^{(o)}$, compute comparable-site mismatches inside $[a^*, b^*]$:

$$
M_{\text{own}} = \sum_{m=a^*}^{b^*} v^{(o^*)}_m \, \mathbb{I}\!\left(q_m \ne r^{(s)}_m\right), \qquad M_{\text{other}} = \sum_{m=a^*}^{b^*} v^{(o^*)}_m \, \mathbb{I}\!\left(q_m \ne r^{(o^*)}_m\right).
$$

A query is flagged as a candidate intra-VP1 intertypic recombinant (`qc_fail_vp1_capsid_recombinant`) and withheld from clock scoring if and only if:

$$
G \ge 6 \;\text{nt}, \qquad M_{\text{other}} \le 2 \;\text{nt}, \qquad \frac{M_{\text{other}}}{M_{\text{own}}} \le 0.25.
$$

In Release 5.5.0, this rule flags 24 unclassified lineages (23 of 38 PV3 lineages with 3'-VP1 `S3/S2` candidate tracts spanning combined alignment codons 259–305 across variable breakpoints, plus one PV2 `S2/S3` lineage `PV2-CHN-1997-1`) and 0 of 1,967 labeled or 3,394 `Sabin-like` records (zero flagged controls describes this reference corpus and does not by itself establish sensitivity).

---

## Text S3. Two-Channel Evolutionary Model, Observation Truncation, Weighting, and Inference *(← Main §2.3)*

### S3.1 Saturating Immigration–Purging Mean Trajectories (`two_channel_core_nag`)
Conditioned on serotype $s$, synonymous divergence $d_{\text{syn}} \ge 0$, and compartment exposures $(E_{\text{core}}, E_{\text{nag}})$, define buffered clock divergence $t_{\text{syn}} = d_{\text{syn}} + \Delta_{\text{syn}}$ with $\Delta_{\text{syn}} = 0.5$ synonymous codons. Motivated by the deleterious-mutation accumulation and purifying-selection mechanism of Wong, Gauld, & Famulare (2023), we introduce a two-channel deterministic mean trajectory in $d_{\text{syn}}$ units as this study's parametric approximation. Each compartment's accumulating component satisfies $\frac{dm}{dt} = \omega_0 - \kappa m$ with $m(0) = 0$, giving $m(t_{\text{syn}}) = \omega_0\,\phi(\kappa, t_{\text{syn}})$ where:

$$
\phi(\kappa, t_{\text{syn}}) = \frac{1 - e^{-\kappa t_{\text{syn}}}}{\kappa},
$$

with asymptotic limit $M = \omega_0 / \kappa$ for that component (and linear limit $\phi(\kappa, t_{\text{syn}}) \to t_{\text{syn}}$ as $\kappa \to 0$). *(Computational note: for $\kappa t_{\text{syn}} < 10^{-4}$, $\phi(\kappa, t_{\text{syn}})$ is evaluated via the 3rd-order Taylor approximation $\phi(\kappa, t_{\text{syn}}) \approx t_{\text{syn}}(1 - \tfrac{1}{2}\kappa t_{\text{syn}} + \tfrac{1}{6}(\kappa t_{\text{syn}})^2)$ to avoid catastrophic cancellation.)*

With shared early ramp $r(t_{\text{syn}}) = 1 - e^{-t_{\text{syn}} / \tau_{\text{rev}}}$, expected counts for regime $k \in \{I, C\}$ are:

1. **VP1 Core channel** (stronger purging in $C$ imposed by $\Delta\kappa^{\text{core}} > 0$, so $\mu^{\text{core}}_{C,s}(t_{\text{syn}}) < \mu^{\text{core}}_{I,s}(t_{\text{syn}})$ for all $t_{\text{syn}} > 0$):

$$
\mu^{\text{core}}_{k,s}(t_{\text{syn}}) = E_{\text{core}}\left[\alpha^{\text{core}}_s\, r(t_{\text{syn}}) + \omega^{\text{core}}_0\, \phi\!\left(\kappa^{\text{core}}_{k,s}, t_{\text{syn}}\right)\right], \qquad k \in \{I, C\}.
$$

Each serotype's intrahost Core component ceiling is bounded by compartment length $L_{s,\text{core}}$:

$$
p^{\text{perm}}_{I,s} = \text{logit}^{-1}\!\left(-u^{\text{core}}_{I,s}\right) \in (0, 1), \qquad M^{\text{core}}_{I,s} = L_{s,\text{core}}\, p^{\text{perm}}_{I,s}, \qquad \kappa^{\text{core}}_{I,s} = \frac{\omega^{\text{core}}_0}{M^{\text{core}}_{I,s}},
$$

and $\kappa^{\text{core}}_{C,s} = \kappa^{\text{core}}_{I,s} + \Delta\kappa^{\text{core}}$. Note two structural distinctions: (i) the shared additive burst $\alpha^{\text{core}}_s r(t_{\text{syn}})$ cancels in the difference of means $\mu^{\text{core}}_{I,s} - \mu^{\text{core}}_{C,s}$, though it remains inside the logarithms of the Negative Binomial likelihood ratio; and (ii) $M^{\text{core}}_{C,s}$ (`2.20–2.30`) is the asymptote of the accumulating component alone, whereas the **total full-exposure circulating Core mean** tends to $\alpha^{\text{core}}_s + M^{\text{core}}_{C,s}$ (fitted limits 3.07, 3.25, and 3.82 amino-acid differences for PV1, PV2, and PV3). The codon-length bound restricts the mean parameter $M^{\text{core}}_{I,s}$, while the Negative Binomial count distribution itself has no hard upper bound.

2. **Neutralizing antigenic loop (`N-Ag`) channel** (fitted in aggregate across `N-Ag1`/`N-Ag2`/`N-Ag3a`; does not localize an effect to a single loop by itself):

$$
\mu^{\text{nag}}_{I,s}(t_{\text{syn}}) = E_{\text{nag}}\left[\alpha^{\text{nag}}_{I,s}\, r(t_{\text{syn}}) + \omega^{\text{nag}}_0\, \phi\!\left(\kappa^{\text{nag}}_I, t_{\text{syn}}\right)\right],
$$

$$
\mu^{\text{nag}}_{C,s}(t_{\text{syn}}) = E_{\text{nag}}\left[\alpha^{\text{nag}}_{I,s}\, r(t_{\text{syn}})\, \exp\!\left(\delta^{\text{nag}}_s\, g(d_{\text{syn}})\right) + \omega^{\text{nag}}_0\, \phi\!\left(\kappa^{\text{nag}}_C, t_{\text{syn}}\right)\right],
$$

where the smooth gate $g(d_{\text{syn}}) = 1 - e^{-d_{\text{syn}} / \tau_{\text{rev}}}$ equals 0 at $d_{\text{syn}} = 0$ and reaches ~0.98 by $d_{\text{syn}} = 3$ at the fitted timescale $\tau_{\text{rev}} = 0.80$ (so $e^{\delta^{\text{nag}}_s}$ is the limiting fold change of the early `N-Ag` burst in $C$ relative to $I$). Intrahost `N-Ag` saturation is shared across serotypes via $M^{\text{nag}}_I = \bar{L}_{\text{nag}}\,\text{logit}^{-1}(-u^{\text{nag}}_I)$ ($\bar{L}_{\text{nag}} = 29.67$ codons), $\kappa^{\text{nag}}_I = \omega^{\text{nag}}_0 / M^{\text{nag}}_I$, and $\kappa^{\text{nag}}_C = \kappa^{\text{nag}}_I + \Delta\kappa^{\text{nag}}$. Because $t_{\text{syn}} = 0.5$ at $d_{\text{syn}} = 0$ while $\kappa_C > \kappa_I$, the combined model is **near-neutral** (rather than identically 0.5) at the Sabin origin, giving balanced scores of `0.50064` at $d_{\text{syn}} = 0$.

### S3.2 Negative Binomial Count Likelihood
Conditional on $(d_{\text{syn},i}, s_i, k_i, E_{i,\text{core}}, E_{i,\text{nag}})$ and **prior to** conditioning on the VDPV nucleotide threshold below, the two observed integer counts are modeled as independent Negative Binomial draws with class-shared inverse-dispersion parameters $\theta_{\text{core}}, \theta_{\text{nag}} > 0$ ($\text{Var}(Y) = \mu + \mu^2/\theta$):

$$
Y_{i,\text{core}} \sim \text{NB}\!\left(\mu^{\text{core}}_{k_i, s_i}(t_{\text{syn},i}),\, \theta_{\text{core}}\right), \qquad Y_{i,\text{nag}} \sim \text{NB}\!\left(\mu^{\text{nag}}_{k_i, s_i}(t_{\text{syn},i}),\, \theta_{\text{nag}}\right).
$$

Sharing $\theta_{\text{ch}}$ across classes causes all $\log\Gamma(Y + \theta)$ terms to cancel identically in the log-likelihood ratio (`Text S3.6`). Together with $\mu^{\text{core}}_{C,s} < \mu^{\text{core}}_{I,s}$, this guarantees that $\text{LLR}_{\text{core}}$ is strictly decreasing in $Y_{\text{core}}$ at any fixed positive exposure and $d_{\text{syn}}$.

### S3.3 Retrospective Working Observation Model for the GPEI Nucleotide Threshold (Training Only)
Under current GPEI definitions, complete-VP1 VDPV ascertainment requires $\ge 10$ nucleotide differences for PV1 and PV3 and $\ge 6$ for PV2 (the PV2 cutoff shifted from 10 to 6 nt in 2010; 29 of 415 active PV2 records collected before 2010 carry 6–9 differences under our counting rule). Because collection year alone does not establish the historical ascertainment pathway applied to each deposited isolate, we apply a common retrospective working observation model during training (`utils/R/validation.R::prepare_vp1_feature_table`):

Let $n^{\text{tot}}_i = n^{\text{syn}}_i + n^{\text{gk}}_i + n^{\text{bg}}_i$ be the isolate's guaranteed VP1 nucleotide difference count, $T_{s_i} \in \{10, 6, 10\}$ be the working cutoff, and $n^{\text{bg,extra}}_i = \max(n^{\text{bg}}_i - Y_{i,\text{core}} - Y_{i,\text{nag}}, 0)$ be extra within-codon nucleotide differences (held fixed in this approximation):
- **20 labeled isolates below $T_{s_i}$** ($n^{\text{tot}}_i < T_{s_i}$): retained in Release 5.5.0 based on record or curation provenance (12 Angolan cVDPV2 records with explicit depositor attestation overriding a `Sabin-like` call, and 8 curated classifications comprising 6 cVDPV [one `cVDPV-n`] and 2 iVDPV records belonging to known patient series). These enter the training likelihood **untruncated** ($y_{\min,\text{bg},i} = 0$).
- **1,721 isolates clearing $T_{s_i}$ with zero background floor** ($y_{\min,\text{bg},i} = 0$): synonymous, gatekeeper, and extra within-codon nucleotide differences alone reach $T_{s_i}$, so they enter untruncated.
- **173 isolates treated as threshold-selected** ($y_{\min,\text{bg},i} > 0$), where:

$$
y_{\min,\text{bg},i} = \max\!\left(0,\, T_{s_i} - n^{\text{syn}}_i - n^{\text{gk}}_i - n^{\text{bg,extra}}_i\right).
$$

For these 173 rows, the training log-likelihood subtracts $\log P(Y_{\text{core}} + Y_{\text{nag}} \ge y_{\min,\text{bg},i})$, computed via the exact positive discrete convolution for independent pre-selection Negative Binomial counts (`utils/R/generative_models.R::log_prob_nb_sum_ge`):

$$
P(Y_{\text{core}} + Y_{\text{nag}} \ge m) = P(Y_{\text{core}} \ge m) + \sum_{u=0}^{m-1} P(Y_{\text{core}} = u)\, P(Y_{\text{nag}} \ge m - u),
$$

evaluated in log-space by log-sum-exp. **At prediction time, scoring always uses the untruncated generative log-likelihood ratio**, allowing continuous evaluation below, at, and above $T_s$ (including `Sabin-like` controls).

### S3.4 Epoch-Nested Cluster-Balanced Weights and Parameter Uncertainty Scope
Public GenBank deposits are concentrated in heavily sampled outbreaks and longitudinal patients: for example, lineage `PV2-NGA-2005-8` contributes 374 active records (370 from Nigeria; Burns et al. 2013), and one PV3 chronic-shedding patient contributes 34 active records sampled across 14 dates (33 published variants in Guo et al. 2023 plus same-day record `OQ466584.1` assigned to the lineage in the release ledger). Under unweighted fitting, dense early sampling inside a multi-year lineage dominates both the mean trajectory and the late observations that inform saturation curvature.

We therefore construct two-stage composite likelihood weights (`utils/R/validation.R::compute_balanced_cluster_weights`):
1. **Epoch-nested within-unit weights (`w_cluster_epoch`):** Bin $d_{\text{syn}}$ into 5-codon epochs $e(i) = \lfloor \max(d_{\text{syn},i}, 0) / 5 \rfloor$. Within each lineage–class unit $g$ spanning $E_g$ populated epochs with $n_{g,e}$ active isolates in epoch $e$, set $w^{\text{raw}}_i = 1 / (E_g n_{g,e})$ so every unit sums to 1.0 without allowing an early sequencing burst to erase that lineage's later epochs.
2. **Within-serotype class balancing and objective scaling:** Within each serotype $s$ containing $U_s$ active lineage–class units, rescale $w^{\text{raw}}_i$ so total cVDPV weight equals total iVDPV weight ($U_s / 2$ each), and normalize globally so $\sum_i w_i = N_{\text{units}}$ (104 in the full fit, 103 in an ordinary LOCO fold, 102 when holding out the mixed-label Minnesota lineage, and 48 in the chronological training split).

Normalizing weights to $N_{\text{units}}$ fixes the scale of the composite log-likelihood relative to the prior penalties rather than letting 1,914 correlated isolates overwhelm the priors. It **does not** create 104 independent observations or guarantee nominal 95% frequentist coverage. Instead, the inverse-Hessian Delta-method bands below represent **approximate model-based parameter uncertainty intervals under the weighted composite objective**, whose abstention behavior is assessed empirically via grouped cross-validation (`Text S5`).

*Note on lineage-level random effects:* In Release 5.5.0, 24 of 103 curated lineages are singletons and 40 of 103 have at most three active isolates, making variance decomposition between within-lineage and between-lineage overdispersion weakly identified. Moreover, when predicting a newly detected lineage with no prior observations, marginalizing a general Negative Binomial random-intercept model need not retain a closed-form Negative Binomial marginal distribution. We therefore adopt the weighted composite Negative Binomial approximation with freely estimated dispersion parameters $(\theta_{\text{core}}, \theta_{\text{nag}})$.

### S3.5 Optimization, Covariance Approximation, and Parameter Tables
All 20 unconstrained parameters $\boldsymbol{\psi} \in \mathbb{R}^{20}$ are estimated by minimizing the penalized negative weighted composite log-likelihood $\mathcal{L}(\boldsymbol{\psi}) = -\sum_i w_i \ell_i(\boldsymbol{\psi}) + \Pi(\boldsymbol{\psi})$ via BFGS (`stats::optim(..., method = "BFGS", hessian = TRUE, control = list(maxit = 600, reltol = 1e-8))`). Approximate parameter covariance is obtained by inverting the symmetrized Hessian $\mathbf{H} = \frac{1}{2}(\hat{\mathbf{H}} + \hat{\mathbf{H}}^\top)$ with eigenvalues floored at $10^{-4}$, and standard errors on each isolate's predicted LLR follow from the central finite-difference Delta method ($\varepsilon = 10^{-4}$): $\text{SE}(\widehat{\text{LLR}}_i) = \sqrt{\mathbf{J}_i^\top \hat{\boldsymbol{\Sigma}} \mathbf{J}_i}$.

#### Table S1A. Parameter Definitions, Units, and Prior Penalties (`two_channel_core_nag`)

| # | Unconstrained → Natural Parameter | Interpretation | Natural-Scale Units | Prior Penalty $\Pi(\boldsymbol{\psi})$ | Prior Hyperparameter Units |
|---:|---|---|---|---|---|
| 1–3 | $\log \alpha^{\text{core}}_s \to \alpha^{\text{core}}_s$ | Shared early Core burst amplitude (PV1, PV2, PV3) | Expected Core AA differences | $\frac{(\overline{\log \alpha^{\text{core}}} - \log 1.0)^2}{2(1.5)^2} + \frac{\sum_s (\log \alpha^{\text{core}}_s - \overline{\log \alpha^{\text{core}}})^2}{2(0.75)^2}$ | Mean: log(AA diff); SDs: log-units |
| 4 | $\log \tau_{\text{rev}} \to \tau_{\text{rev}}$ | Shared early-reversion and N-Ag gate timescale | Synonymous VP1 codons | $\frac{(\log \tau_{\text{rev}} - \log 2.5)^2}{2(1.0)^2}$ | Mean: log(syn codons); SD: log-units |
| 5 | $\log \omega^{\text{core}}_0 \to \omega^{\text{core}}_0$ | Shared initial Core accumulation rate ($t_{\text{syn}} \to 0$) | Core AA differences / syn codon | $\frac{(\log \omega^{\text{core}}_0 - \log 0.18)^2}{2(1.2)^2}$ | Mean: log(AA / syn); SD: log-units |
| 6–8 | $u^{\text{core}}_{I,s} \to M^{\text{core}}_{I,s},\, \kappa^{\text{core}}_{I,s}$ | Intrahost Core component ceiling $M^{\text{core}}_{I,s} = L_{s,\text{core}}\,\text{logit}^{-1}(-u^{\text{core}}_{I,s})$ (PV1, PV2, PV3) | $M$: Core AA diff (component asymptote); $\kappa$: (syn codon)$^{-1}$ | $\frac{\sum_s (\log \kappa^{\text{core}}_{I,s} - \overline{\log \kappa^{\text{core}}_I})^2}{2(1.25)^2} + \frac{(\overline{\kappa^{\text{core}}_I})^2}{2(0.10)^2} + 10^{-3}\sum_s (u^{\text{core}}_{I,s})^2$ | Hierarchy SD: log-units; $\kappa$ scale: (syn codon)$^{-1}$; stabilizer: logit$^{-2}$ |
| 9 | $\log \Delta\kappa^{\text{core}} \to \Delta\kappa^{\text{core}}$ | Shared cVDPV Core purging increment ($\kappa_C = \kappa_I + \Delta\kappa$) | (Synonymous codon)$^{-1}$ | $\frac{(\log \Delta\kappa^{\text{core}} - \log 0.05)^2}{2(1.5)^2}$ | Mean: log(syn$^{-1}$); SD: log-units |
| 10 | $\log \theta_{\text{core}} \to \theta_{\text{core}}$ | Class-shared Core NB inverse dispersion ($\text{Var} = \mu + \mu^2/\theta$) | Dimensionless | $\frac{(\log \theta_{\text{core}} - \log 8.0)^2}{2(1.2)^2}$ | Mean: log(dimensionless); SD: log-units |
| 11–13 | $\log \alpha^{\text{nag}}_{I,s} \to \alpha^{\text{nag}}_{I,s}$ | Baseline ($I$) early N-Ag burst amplitude (PV1, PV2, PV3) | Expected N-Ag AA differences | $\frac{(\overline{\log \alpha^{\text{nag}}_I} - \log 0.4)^2}{2(1.5)^2} + \frac{\sum_s (\log \alpha^{\text{nag}}_{I,s} - \overline{\log \alpha^{\text{nag}}_I})^2}{2(0.75)^2}$ | Mean: log(AA diff); SDs: log-units |
| 14–16 | $\delta^{\text{nag}}_s$ | Serotype $C$-vs-$I$ early N-Ag limiting log fold-change (PV1, PV2, PV3) | Log fold-change ($e^{\delta}$ = ratio) | $\frac{\sum_s (\delta^{\text{nag}}_s)^2}{2(0.75)^2}$ | SD: log fold-change |
| 17 | $\log \omega^{\text{nag}}_0 \to \omega^{\text{nag}}_0$ | Shared initial N-Ag accumulation rate | N-Ag AA differences / syn codon | $\frac{(\log \omega^{\text{nag}}_0 - \log 0.05)^2}{2(1.2)^2}$ | Mean: log(AA / syn); SD: log-units |
| 18 | $u^{\text{nag}}_I \to M^{\text{nag}}_I,\, \kappa^{\text{nag}}_I$ | Shared intrahost N-Ag component ceiling $M^{\text{nag}}_I = \bar{L}_{\text{nag}}\,\text{logit}^{-1}(-u^{\text{nag}}_I)$ | $M$: N-Ag AA diff; $\kappa$: (syn codon)$^{-1}$ | $\frac{(\kappa^{\text{nag}}_I)^2}{2(0.15)^2} + 10^{-3}(u^{\text{nag}}_I)^2$ | $\kappa$ scale: (syn codon)$^{-1}$; stabilizer: logit$^{-2}$ |
| 19 | $\log \Delta\kappa^{\text{nag}} \to \Delta\kappa^{\text{nag}}$ | Shared cVDPV N-Ag purging increment | (Synonymous codon)$^{-1}$ | $\frac{(\log \Delta\kappa^{\text{nag}} - \log 0.05)^2}{2(1.5)^2}$ | Mean: log(syn$^{-1}$); SD: log-units |
| 20 | $\log \theta_{\text{nag}} \to \theta_{\text{nag}}$ | Class-shared N-Ag NB inverse dispersion | Dimensionless | $\frac{(\log \theta_{\text{nag}} - \log 5.0)^2}{2(1.2)^2}$ | Mean: log(dimensionless); SD: log-units |

#### Table S1B. Fitted Mode Estimates and Transformations (Release 5.5.0, Full Fit $N_{\text{units}} = 104$)

| # | Parameter | Unconstrained Mode ± Approx. SE | Transformation of Fitted Mode (Natural Scale) | Notes |
|---:|---|---|---|---|
| 1–3 | $\alpha^{\text{core}}_{\text{PV1, PV2, PV3}}$ | −0.14 ± 0.49, −0.06 ± 0.31, +0.44 ± 0.38 | 0.87, 0.94, 1.55 AA diff | Shared early Core burst |
| 4 | $\tau_{\text{rev}}$ | −0.22 ± 0.55 | 0.80 syn codons | Gate reaches ~0.98 at $d_{\text{syn}} = 3$ |
| 5 | $\omega^{\text{core}}_0$ | −1.71 ± 0.20 | 0.180 AA / syn | Shared initial Core slope |
| 6–8 | $u^{\text{core}}_{I,\text{PV1, PV2, PV3}}$ | +2.04 ± 2.70, +0.71 ± 2.57, +1.32 ± 2.98 | $M^{\text{core}}_I$: 31.1 (11.5%), 89.0 (33.0%), 56.2 (21.1%) AA | Intrahost ceilings weakly identified on transformed scale |
| 9 | $\Delta\kappa^{\text{core}}$ | −2.57 ± 0.42 | 0.0763 syn$^{-1}$; $M^{\text{core}}_C$: 2.20, 2.30, 2.27 AA | Total full-exposure circulating Core limit $\alpha^{\text{core}}_s + M^{\text{core}}_{C,s}$: 3.07, 3.25, 3.82 AA |
| 10 | $\theta_{\text{core}}$ | +3.23 ± 0.77 | 25.37 | Shared Core NB dispersion |
| 11–13 | $\alpha^{\text{nag}}_{I,\text{PV1, PV2, PV3}}$ | −0.18 ± 0.50, −1.66 ± 0.57, −0.61 ± 0.46 | 0.83, 0.19, 0.54 AA diff | Baseline ($I$) N-Ag burst |
| 14–16 | $\delta^{\text{nag}}_{\text{PV1, PV2, PV3}}$ | −0.11 ± 0.54, −0.32 ± 0.62, +1.10 ± 0.50 | 0.89×, 0.72×, 3.01× limiting fold change | PV1/PV2 shrink near/below 0; PV3 accommodates early N-Ag excess |
| 17 | $\omega^{\text{nag}}_0$ | −2.84 ± 0.17 | 0.0585 AA / syn | Shared initial N-Ag slope |
| 18 | $u^{\text{nag}}_I$ | −3.31 ± 10.71 | $M^{\text{nag}}_I$: 28.6 AA (96.5% of 29.7); $\kappa^{\text{nag}}_I$: 0.0020 syn$^{-1}$ | Weakly identified (nearly linear intrahost N-Ag trajectory over observed $d_{\text{syn}}$) |
| 19 | $\Delta\kappa^{\text{nag}}$ | −2.05 ± 0.71 | 0.1285 syn$^{-1}$; $M^{\text{nag}}_C$: 0.45 AA | Circulating N-Ag accumulation ceiling |
| 20 | $\theta_{\text{nag}}$ | +2.71 ± 0.78 | 15.09 | Shared N-Ag NB dispersion |

*(Fixed model constants: $\Delta_{\text{syn}} = 0.5$ syn codons; $L_{s,\text{core}} = (270, 270, 267)$ codons; $\bar{L}_{\text{nag}} = 29.67$ codons. Visual display tables/figures convert $d_{\text{syn}}$ to approximate years using the authors' display convention of 8 synonymous VP1 codon differences per year—consistent in order of magnitude with ~0.010 synonymous substitutions per P1 site per year in wild type 1 [~9 synonymous nt/yr across ~900 nt, where multiple nt changes can share a codon; Jorba et al. 2008, Table 3]. All inference operates strictly in divergence units without year conversion.)*

### S3.6 Untruncated Likelihood Ratio, Conditioning Assumptions, and Support Rules
For a sequence with observed counts $Y = (Y_{\text{core}}, Y_{\text{nag}})$ and conditioning covariates $X = (s, d_{\text{syn}}, E_{\text{core}}, E_{\text{nag}})$, the closed-form untruncated channel log-likelihood ratios are:

$$
\text{LLR}_{\text{ch}} = Y_{\text{ch}}\, \log\!\left(\frac{\mu^{\text{ch}}_{C,s}(\theta_{\text{ch}} + \mu^{\text{ch}}_{I,s})}{\mu^{\text{ch}}_{I,s}(\theta_{\text{ch}} + \mu^{\text{ch}}_{C,s})}\right) + \theta_{\text{ch}}\, \log\!\left(\frac{\theta_{\text{ch}} + \mu^{\text{ch}}_{I,s}}{\theta_{\text{ch}} + \mu^{\text{ch}}_{C,s}}\right), \qquad \text{LLR} = \text{LLR}_{\text{core}} + \text{LLR}_{\text{nag}}.
$$

At export (`utils/R/generative_models.R::predict_two_channel_nb_model`), total and channel LLRs are clipped separately to $[-25, +25]$ (so on two extreme full-fit records, clipped `llr` differs from the sum of clipped `llr_core` and `llr_nag`). We define `cVDPVness` as the **balanced sequence score under equal prior odds**, $p_{0.5} = \text{logit}^{-1}(\text{LLR}) \in (0, 1)$, with approximate model-based interval $\text{logit}^{-1}(\text{LLR} \pm 1.96\,\text{SE})$.

To combine sequence evidence with epidemiological context $Z$ in a population restricted to classes $C$ and $I$, Bayes' rule gives:

$$
\operatorname{logit} P(C \mid Y, X, Z) = \log\frac{p(Y \mid C, X, Z)}{p(Y \mid I, X, Z)} + \operatorname{logit} P(C \mid X, Z).
$$

Substituting the fitted log-likelihood ratio $\text{LLR}(Y \mid X)$ and a context-based scenario prior $\pi_C = P(C \mid Z)$ into $\text{logit}^{-1}(\text{LLR} + \text{logit}\,\pi_C)$ invokes two explicit assumptions: (i) the class-conditional sequence distribution $p(Y \mid k, X)$ transfers to setting $Z$, and (ii) any additional class prevalence information carried by $X$ (especially $d_{\text{syn}}$) is either ignored or already folded into the supplied prior. Case-control odds-ratio invariance (Prentice & Pyke 1979) justifies separating odds ratios from sampling ratios under fixed covariates, but does not by itself guarantee calibrated probabilities in arbitrary surveillance settings. Accordingly, the 2016–mid-2024 ratios in `analyses/genbank-classifier/gpei_prior_scenarios.csv` (PV1: `12/(12+21) = 36.4%`; PV2: `98/(98+16) = 86.0%`; PV3: `4/(4+30) = 11.8%`; constructed from counts reported by Bigouette et al. 2023, Namageyo-Funa et al. 2024, Peak et al. 2024, and Estívariz et al. 2024, whose reporting windows and detection processes differ) serve strictly as **illustrative scenarios**, not published surveillance priors.

Isolate-level **support flags** (`classify_support_flag`, with `out_of_scope_wild` and `qc_fail_vp1_capsid_recombinant` assigned at export in `score_vp1_reference_table`):
- `qc_fail`: frameshift, `bg_exposure < 0.90`, missing/non-finite inputs, or `qc_fail_vp1_capsid_recombinant`.
- `early_indeterminate`: QC pass with $d_{\text{syn}} < 5$.
- `indeterminate`: QC pass and $d_{\text{syn}} \ge 5$, but $|\text{LLR}| < \log 2$ (likelihood ratio below 2:1) or the approximate 95% interval straddles 0.
- `moderate_cVDPV` / `moderate_iVDPV`: supported call with $\log 2 \le |\text{LLR}| < \log 10$ (2:1 to 10:1).
- `strong_cVDPV` / `strong_iVDPV`: supported call with $|\text{LLR}| \ge \log 10$ (≥10:1).
- Every non-QC-fail PV3 call appends `|pv3_limited_support` (4 cVDPV3 and 8 iVDPV3 lineages).

---

## Text S4. Empirical Lineage-Weighted Per-Codon Alignment Frequencies *(← Main §2.4)*

We model compartment totals (`Core` and `N-Ag`) rather than individual codon indicators because non-antigenic amino-acid differences in PV1 and PV2 are distributed diffusely across dozens of low-frequency Core sites (64 polymorphic Core positions in PV1 and 117 in PV2 in Release 5.5.0). To inspect which individual VP1 residues contribute to compartment contrasts directly from the alignments without introducing a second statistical model, we tabulate empirical lineage-weighted nonsynonymous difference frequencies across `POLIO_unified` MSA coordinates (`utils/R/common.R::summarize_vp1_codon_frequencies`, exported to `analyses/genbank-classifier/vp1_codon_frequencies.csv` and plotted in Fig 2 / Fig S1).

Using the same amino-acid indicator $Z_{i,j} \in \{0, 1, \text{NA}\}$ from Text S2.1 and epoch-nested cluster weights $w^{\text{epoch}}_i$, within each serotype $s$ and class $k \in \{C, I\}$:

$$
\bar{f}_{k,s,j} = \frac{\sum_{i \in (k,s),\, Z_{i,j} \ne \text{NA}} w^{\text{epoch}}_i \, Z_{i,j}}{\sum_{i \in (k,s),\, Z_{i,j} \ne \text{NA}} w^{\text{epoch}}_i}, \qquad \Delta f_{s,j} = \bar{f}_{C,s,j} - \bar{f}_{I,s,j}.
$$

We also report the raw count of distinct lineages carrying at least one observed change at codon $j$ over all lineages in that class (`n_c_lin_mut / n_c_lin_tot` and `n_i_lin_mut / n_i_lin_tot`). Note that $\bar{f}_{k,s,j}$ conditions on assessable observations whereas lineage fractions divide by all lineages in the class, and neither summary adjusts the two classes to the same distribution of $d_{\text{syn}}$; marginal prevalence differences therefore should not be interpreted as age-adjusted substitution rates. In PV3, empirical lineage counts directly highlight `N-Ag3a` residues `D290` (4/4 cVDPV3 vs. 0/8 iVDPV3), `N287` (3/4 vs. 0/8), and `N288` (3/4 vs. 1/8), alongside Core residue `M105` (observed in 4/4 cVDPV3 and 4/8 iVDPV3 lineages, with higher epoch-weighted prevalence in cVDPV3).

---

## Text S5. Internal Grouped Validation, Unclassified Lineage Protocol, and Model Comparisons *(← Main §2.5)*

### S5.1 Internal Leave-One-Lineage-Out and Chronological Validation Definitions
Because model structure evolved iteratively on overlapping data documented in `docs/modeling-plan.md`, the cross-validation and chronological splits below represent **internal grouped validation of the selected specifications** rather than a single pre-registered prospective test. Holding out entire curated lineages (`utils/R/validation.R::run_loco_cv`; Roberts et al. 2017) prevents any isolate from the held-out lineage from informing that fold's parameter estimates. In each of 103 folds, all active isolates from the held-out lineage—including both classes of the mixed-label Minnesota 2005 lineage—are removed before recomputing balanced training weights (summing to 103 in ordinary folds and 102 in the Minnesota fold) and refitting every model from scratch.

Primary operational readouts (Main Table 2):
- **Supported-call coverage:** fraction of all eligible held-out isolates receiving a `moderate_*` or `strong_*` support flag (734/1,914 = 38.3%, spanning 46 of 103 lineages). In the 0–5 synonymous-difference bin, the single supported call sits at exactly $d_{\text{syn}} = 5.0$, which satisfies the $d_{\text{syn}} \ge 5$ age rule.
- **Conditional agreement among supported calls:** fraction of supported calls whose direction matches the curated class label (673/734 = 91.7%).

Secondary summary metrics evaluated across all held-out predictions (`utils/R/validation.R::evaluate_cv_predictions`), where an **episode** denotes a lineage–class unit:
- **Discrimination:** Episode AUC evaluates all pairwise comparisons of held-out isolate scores weighted by inverse full episode size (`w_cluster_flat`, with half credit for ties; no per-lineage mean or median is taken). Earliest-isolate AUC evaluates the single earliest active isolate per episode (normalizing partial dates `YYYY` → `YYYY-07-01` and `YYYY-MM` → `YYYY-MM-15`, breaking ties or missing dates by smallest $d_{\text{syn}}$ then accession). Isolate AUC weights all 1,914 isolates equally.
- **Proper scoring rules and calibration:** Episode balanced log-loss, Brier score, and logistic calibration slope weight each isolate by `w_cluster_flat` rescaled to equalize total class weight within each evaluation subset, clipping predicted probabilities to $[10^{-6}, 1 - 10^{-6}]$.

**Chronological split (`cutoff_year = 2016`):** Lineages are assigned using earliest and latest available collection years (`utils/R/validation.R::run_chronological_holdout`). Training retains 47 lineages (48 lineage–class units; 801 active isolates, including 81 undated isolates belonging to 11 partially dated lineages) whose latest observed year is $\le 2016$. Ten wholly undated lineages (55 isolates) are excluded. Testing evaluates all 46 lineages whose earliest observed year is $> 2016$ (39 cVDPV, 7 iVDPV; 1,058 dated isolates). No observed lineage crosses the 2016 boundary.

### S5.2 Four-Model Comparator Specifications and Results
All four models share the exact same 103 leave-one-lineage-out folds, chronological split, and epoch-nested balanced training weights (`w_cluster_epoch`), though their input parameterizations and regularization structures differ:
1. **`two_channel_core_nag` (Primary):** Two-channel saturating NB model (`Core` + `N-Ag`) using integer counts and separate exposures, with GPEI left-truncation (`Text S3`).
2. **`single_channel_bg_saturating`:** Identical saturating NB ODE with serotype-pooled $M_{I,s}$ and GPEI left-truncation, applied to unpartitioned background counts ($Y_{\text{bg}} = Y_{\text{core}} + Y_{\text{nag}}$) to test the effect of separating `N-Ag` from `Core` (priors and class structure also differ from the two-channel model).
3. **`logistic_two_channel`:** Weighted `stats::glm(..., family = quasibinomial())` on exposure-adjusted counts $y \sim d_n^{\text{core}} + d_n^{\text{nag}} \times \text{serotype} + \log(1 + d_{\text{syn}}) + \text{serotype}$ (adjusted counts differ from raw integer counts on 282 active observations with exposure $< 1$).
4. **`hgam_reml_two_channel`:** Regularized hierarchical REML GAM (`mgcv::gam(..., family = quasibinomial(), method = "REML", gamma = 1.5, select = TRUE)`; Pedersen et al. 2019) on the same exposure-adjusted features: shared low-rank smooths (`k = 5`) on $d_n^{\text{core}}$, $d_n^{\text{nag}}$, and $\log(1 + d_{\text{syn}})$ plus serotype intercept and zero-sum constrained factor-smooth serotype departures (`bs = "sz", k = 4`) on `Core` and `N-Ag`.

#### Table S2A. Pooled Leave-One-Lineage-Out (103 Lineages; 1,914 Isolates) and Post-2016 Chronological Holdout (46 Lineages; 1,058 Isolates)
*(Best value in each column is bolded; closer to 1.0 is best for calibration slope.)*

| Model | LOCO Episode AUC | LOCO Episode Log-Loss | LOCO Episode Brier | LOCO Calibration Slope | LOCO Earliest-Isolate AUC | LOCO Isolate AUC | Post-2016 Episode AUC | Post-2016 Episode Log-Loss | Post-2016 Isolate AUC |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `two_channel_core_nag` (Primary) | **0.806** | **0.536** | **0.184** | 1.62 | **0.810** | **0.879** | 0.688 | 0.637 | **0.780** |
| `single_channel_bg_saturating` | 0.734 | 0.570 | 0.201 | **1.19** | 0.724 | 0.800 | 0.691 | **0.636** | 0.713 |
| `logistic_two_channel` (GLM) | 0.781 | 0.559 | 0.185 | 0.69 | 0.791 | 0.828 | **0.714** | 0.666 | 0.664 |
| `hgam_reml_two_channel` (REML GAM) | 0.746 | 0.683 | 0.205 | 0.37 | 0.755 | 0.814 | **0.714** | 1.385 | 0.667 |

#### Table S2B. Per-Serotype Leave-One-Lineage-Out Performance (PV1: 10c/8i; PV2: 59c/15i; PV3: 4c/8i)
*(Best value in each column is bolded; closer to 1.0 is best for calibration slope.)*

| Model | PV1 Episode AUC | PV1 Episode Log-Loss | PV2 Episode AUC | PV2 Episode Log-Loss | PV3 Episode AUC | PV3 Episode Log-Loss | PV3 Calibration Slope |
|---|---:|---:|---:|---:|---:|---:|---:|
| `two_channel_core_nag` (Primary) | 0.829 | 0.509 | **0.784** | 0.534 | 0.617 | **0.632** | **1.06** |
| `single_channel_bg_saturating` | **0.833** | **0.504** | 0.783 | **0.529** | 0.224 | 0.865 | −2.68 |
| `logistic_two_channel` (GLM) | 0.787 | 0.606 | 0.740 | 0.561 | 0.746 | 0.890 | 0.28 |
| `hgam_reml_two_channel` (REML GAM) | 0.765 | 0.750 | 0.667 | 0.763 | **0.795** | 0.809 | 0.32 |

**Comparator interpretation:** Separating `N-Ag` from `Core` lifts PV3 Episode AUC from 0.224 (`single_channel_bg_saturating`, inverted slope −2.68) to 0.617 (`two_channel_core_nag`, slope 1.06) and improves pooled Episode AUC (0.734 → 0.806) and log-loss (0.570 → 0.536). Because PV3 includes only 4 cVDPV3 lineages and only 7 of 124 held-out PV3 isolates (2 lineages) receive supported calls, PV3 evidence remains provisional. Both discriminative comparators achieve higher PV3 ranking AUC (0.746 GLM, 0.795 GAM) and slightly higher post-2016 Episode AUC (0.714 vs. 0.688). However, for a surveillance risk score where probability calibration and temporal stability govern false-alarm risk, `two_channel_core_nag` is preferred: it attains the best pooled Episode AUC (0.806), earliest-isolate AUC (0.810), and pooled log-loss (0.536), whereas the discriminative models lose PV1/PV2 discrimination (PV2 AUC 0.667–0.740), produce severely overconfident PV3 probabilities (calibration slopes 0.28–0.32; PV3 log-loss 0.809–0.890), and the flexible GAM degrades sharply in temporal generalization (post-2016 log-loss 1.385, worse than even-odds 0.693). Conversely, `two_channel_core_nag`'s pooled calibration slope of 1.62 indicates modestly conservative (under-dispersed) log-odds overall—consistent with its deliberate abstention behavior at low divergence.

### S5.3 Unclassified `VDPV` / `VDPV-n` Lineage Attribution Protocol
Unclassified lineages (`analyses/vdpv-classification/classify_unclassified_vdpvs.R`, `utils/R/vdpv_classification.R`) are summarized at the lineage level after removing 14 technical duplicates and withholding `KX162715`:
1. **Lineage-level QC exclusion:** If *any* active isolate in a curated unclassified lineage triggers the intra-VP1 intertypic recombinant screen (`Text S2.3`), the entire lineage is assigned `Excluded: VP1 capsid recombinant (QC)` (24 lineages / 25 active isolates). Unscreened counterfactual scores are computed solely to document what an unscreened clock model would have produced; because true epidemiological classes are unknown, no false-positive rate is estimated.
2. **Median point-estimate tiers:** For the remaining 189 lineages (335 active isolates), attribution tiers (`Strong` ≥10:1, `Moderate` 2:1–10:1, `Uncertain / Too early` <2:1) summarize the **median balanced point score** across active isolates. Unlike Main Table 2, these descriptive lineage tiers do **not** apply the strict isolate support rule (requiring $d_{\text{syn}} \ge 5$ and an interval excluding 50%). Among the 21 lineages reaching 2:1 on the median point score, 7 have median lower and upper isolate interval endpoints spanning 50% (which do not constitute a formal lineage confidence interval). The 91.7% conditional agreement observed among supported labeled isolates therefore cannot be transferred to these 21 unclassified lineages.

*(Note on external `Sabin-like` diagnostics: the current early-trajectory check in `analyses/genbank-classifier/sabin_like_early_validation.png` bins the 3,382 `Sabin-like` controls with $d_{\text{syn}} \le 5.5$ and overlays fitted circulating means; the planned right-truncated conditional continuity analysis is tracked separately in `docs/manuscript-outline-jid.md` Punch List #2.)*

---

## Text S6. Simplified Operational / Spreadsheet Field Risk Score *(← Main §2.6 — Pending Pre-Drafting Punch List #1)*

*[Placeholder — to be completed under Punch List #1 before drafting: derive a transparent cross-serotype operational risk formula implementable in a spreadsheet (primary gatekeepers stripped, simple VP1 Core-vs-$d_{\text{syn}}$ rule, PV3 `N-Ag3a` indicator, and mandatory intra-VP1 recombinant QC pass). Because ordinary AIC is not valid across a weighted penalized count likelihood and a shortcut approximating its score, parity with `two_channel_core_nag` will be evaluated separately by (i) score correlation and tier agreement against the full model and (ii) out-of-lineage 103-lineage LOCO-CV discrimination, log-loss, supported-call coverage, and conditional agreement against the reference labels.]*

---

## Text S7. Excess VP1 Core Differences, Illustrative Extrapolation from Wong et al. (2023), and Minnesota 2005 *(Supplement Methods + Results → Main Discussion Block 2)*

### S7.1 Supplementary Methods: Model-Referenced Excess Core Differences and Illustrative Extrapolation
To connect the VP1 Core channel to a within-host / transmission fitness hypothesis without conflating sequence residuals with measured transmission rates, we separate the **model-referenced excess Core count** from an **illustrative extrapolation from Wong, Gauld, & Famulare (2023)** (`utils/R/scoring_export.R::compute_core_deleterious_load_proxy`, plotted in `analyses/genbank-classifier/core_deleterious_load_proxy.png`):

1. **Model-referenced excess VP1 Core amino-acid differences ($\Delta d_n^{\text{core}}$):** For each eligible non-wild, non-recombinant isolate, we subtract the fitted circulating Core expectation at full exposure for the isolate's serotype and $d_{\text{syn}}$ from the isolate's exposure-adjusted Core amino-acid difference count and truncate negative residuals at zero:

$$
\Delta d^{\text{core}}_{n,i} = \max\!\left(d^{\text{core}}_{n,i} - \mu^{\text{core}}_{C,s_i}(d_{\text{syn},i}),\, 0\right).
$$

This quantity depends on the fitted circulating mean $\mu^{\text{core}}_{C,s}(d_{\text{syn}})$: a value of zero means that the isolate lies at or below the fitted circulating reference, not that it has the same infectivity as a reference strain. VP1 sequence data alone do not establish how many of these excess Core differences, if any, are deleterious or how many deleterious mutations occurred outside VP1.

2. **Illustrative extrapolation from Wong, Gauld, & Famulare (2023):** Wong et al. (2023, *Virus Evolution* 9(2):vead044, Main Eqs. 7–8, Supplement Eqs. S1 and S6, Supplemental Table 5; released code `weswong/cVDPV2-evo-epi`, `PopSim/Assets/config.py` and `Infection.py`) modeled Sabin-2 strain infectivity via a beta-Poisson dose-scale parameter $\beta_g$ whose effective infectivity ($1/\beta_g$, proportional to infection probability in the low-dose regime $\text{dose} \ll \beta_g$) scales multiplicatively as $(1 + s_{\text{inf,nonsyn}_{\text{del}}})^{n_{\text{nonsyn}_{\text{del}}}} = 0.95^{n_{\text{nonsyn}_{\text{del}}}}$ per modeled genome-wide deleterious nonsynonymous mutation ($s_{\text{inf,nonsyn}_{\text{del}}} = -0.05$ in Supplemental Table 5; `-0.04918589` in `config.py`, calibrated as a point estimate without a published uncertainty interval against a reverted Sabin-2 steady state carrying $n_{\text{nonsyn}_{\text{del}}} = 9$ genome-wide deleterious mutations matching $\beta_{\text{wpv}} = 2.30$ vs. $\beta_{\text{S2}} = 8.00$), while neutral nonsynonymous mutations carry zero cost ($s = 0$) and shedding duration is unaffected ($s_{\text{dur,nonsyn}_{\text{del}}} = 0$). Separately, Wong et al. projected modeled total genome-wide mutations (synonymous plus nonsynonymous) onto VP1 via the length fraction `903/7,440` in `Infection.py` (`903/7,400` printed in Eq. S1).

The reciprocal of that length fraction is an arithmetic identity, not an inference from Wong et al.'s observation model about excess VP1 Core differences. Mapping $\Delta d_n^{\text{core}}$ onto a relative infectivity scale is therefore an **illustrative extrapolation introduced by this study**, conditional on three explicit assumptions that VP1 data alone cannot verify: (i) that $\Delta d_n^{\text{core}}$ represents weakly deleterious rather than neutral nonsynonymous substitutions; (ii) that excess deleterious density is uniform across the full `7,440`-nt genome ($\gamma_s = 7{,}440 / L_{\text{VP1},s}$: `8.21` for PV1, `8.24` for PV2, `8.27` for PV3); and (iii) that Wong et al.'s Sabin-2 point estimate $s_{\text{inf,nonsyn}_{\text{del}}} = -0.05$ applies comparably across PV1, PV2, and PV3. Under those stated assumptions:

$$
\text{proxy}_i = (1 + s_{\text{inf,nonsyn}_{\text{del}}})^{(7{,}440 / L_{\text{VP1},s_i})\,\Delta d^{\text{core}}_{n,i}} = 0.95^{(7{,}440 / L_{\text{VP1},s_i})\,\Delta d^{\text{core}}_{n,i}},
$$

which declines by ~`10`-fold per `5.4` excess VP1 Core amino-acid differences. The VP1 data cannot establish the magnitude or direction of error in these extrapolated values. Because every isolate with $d_n^{\text{core}} \le \mu^{\text{core}}_{C,s}$ maps to `1` and positive excess maps monotonically below `1` by construction, the transformed curve provides no independent validation of transmission; the empirical content lies in the distribution of $\Delta d_n^{\text{core}}$ across classes and lineages.

### S7.2 Supplementary Results: Distributions Across Regimes and the Minnesota 2005 Channel Disagreement
Across the **1,914 active deduplicated labeled isolates** (`core_deleterious_load_proxy.png`, Panels A–B; Panel A also displays `350` non-recombinant unclassified `VDPV`/`VDPV-n` records—comprising `335` active grouped isolates, `14` technical replicates, and `1` unresolved record—alongside `Sabin-like` and `nOPV` controls):
- **Circulating outbreaks (`cVDPV` and `cVDPV-n`):** Median $\Delta d_n^{\text{core}} = 0.0$ across all three serotypes (90th percentiles: 1.9 AA in PV1, 1.4 AA in PV2, 1.1 AA in PV3; pooled `cVDPV` 90th pct 1.4 AA; maxima 5.2, 4.0, and 2.3 AA). Under the illustrative extrapolation from Wong et al. (`core_deleterious_load_proxy`), `cVDPV` medians are `1.00` across all serotypes, means are `0.85` (PV1), `0.88` (PV2), and `0.90` (PV3), and the pooled 10th percentile is `0.56` (`0.44`, `0.56`, and `0.63` for PV1, PV2, PV3).
- **Immunodeficiency-associated shedders (`iVDPV`):** Median $\Delta d_n^{\text{core}}$ is 1.5 AA in PV1 (90th pct 8.0, max 11.9), 0.4 AA in PV2 (90th pct 13.3, max 17.8), and 0.8 AA in PV3 (90th pct 1.7, max 5.1). In the illustrative extrapolation from Wong et al. (`Panel B`, where the line depicts the Sabin-2 `7,440/903` reference scaling and landmark vertical positions follow directly from the assumed formula), the PV1 `iVDPV` 90th percentile (`8.0` AA) maps to `0.035` and the PV2 `iVDPV` 90th percentile (`13.3` AA) maps to `0.0037` (isolate-level 10th pct `0.0038`). At the extreme of prolonged intrahost evolution, the UK type 2 patient followed by Dunn et al. (2015; estimated ~28 years of excretion, represented by 12 curated isolates in `PV2-GBR-1995-1` spanning 1995–2013) reaches a median of 14.8 and maximum of 17.8 excess VP1 Core amino-acid differences, mapping under the assumed scaling to `0.0020` (median) and `0.00055` (minimum).
- **Unclassified prolonged environmental series (kept strictly separate from confirmed PID patients):** Among the `335` active grouped non-recombinant unclassified isolates, two prolonged European sewage lineages reach excess Core burdens overlapping the upper `iVDPV2` range, though each represents a single lineage lacking confirmed PID host documentation: Slovakia (`PV2-SVK-2003-1`, 107 active isolates) has median $\Delta d_n^{\text{core}} = 8.75$ AA (range `4.75–13.75`; illustrative extrapolation median `0.025`, minimum `0.0030`), and Estonia (`PV2-EST-2008-1`, 4 active isolates) has median $\Delta d_n^{\text{core}} = 12.75$ AA (range `10.75–15.75`; illustrative extrapolation median `0.0050`, minimum `0.0013`).

**Minnesota 2005 mixed-label lineage (`PV1-USA-2005-1`) — an instructive Core-vs-N-Ag disagreement:** In the 2005 Minnesota outbreak (Alexander et al. 2009), community transmission occurred in an undervaccinated Amish population, the epidemiological source was never identified, and investigators inferred circulation prior to detection in the 7-month-old index infant with SCID. Across all 17 active isolates in `PV1-USA-2005-1` (4 labeled cVDPV, 13 labeled iVDPV; $d_{\text{syn}} = 12\text{--}18$), the two channels point in **opposite directions**:
- **Core favors cVDPV in all 17/17 held-out isolates:** Core amino-acid counts are 1–2 in 16 isolates and 3 in the latest isolate (`EF682359` at $d_{\text{syn}} = 18$), yielding positive held-out $\text{LLR}_{\text{core}}$ (`+0.15` to `+0.67`) in every isolate. In the full fit, 16 of 17 isolates sit at or below the fitted circulating PV1 expectation (`2.28–2.59`), giving $\Delta d_n^{\text{core}} = 0$ (`proxy = 1.00`); the seventeenth isolate (`EF682359`) lies slightly above the fitted mean ($\Delta d_n^{\text{core}} = 0.41$ AA) even though its held-out Core likelihood ratio (`+0.15`) still favors circulation—illustrating the distinction between a residual above the mean and a class likelihood ratio.
- **N-Ag favors iVDPV in all 17/17 held-out isolates:** Elevated antigenic-loop divergence (4–5 N-Ag AA differences) produces negative held-out $\text{LLR}_{\text{nag}}$ (`−1.25` to `−1.87`), outweighing Core to give a held-out median balanced score of **25.0%** (range 18.2%–31.2%; full-fit median 33.5%).
- **Formal support abstains on all 17/17 isolates, and identical VP1s carry opposite labels:** Every held-out isolate in `PV1-USA-2005-1` is classified `indeterminate` because its approximate 95% interval straddles even odds. At the sequence level, `EF682343` (labeled cVDPV) and `EF682352` (labeled iVDPV) share an identical VP1 sequence and therefore receive the exact same held-out score (`31.0%`, `indeterminate`).

Minnesota 2005 therefore does **not** exhibit an intermediate Core deleterious burden and does not supply evidence for an intermediate transmissibility phenotype along an iVDPV trajectory. Instead, letting the Core-vs-N-Ag disagreement stand illustrates two core limits of VP1-only sequence scoring: (i) point estimates (25%) must be interpreted together with channel decomposition and formal abstention (`indeterminate`), and (ii) a deterministic VP1 score cannot distinguish epidemiological labels or transmission direction when identical VP1 sequences occur across both host and community contexts.

---

## Reproducibility Note
All tables, numbers, and diagnostic figures in this supplement correspond to repository `iVDPV-vs-cVDPV` (v2.2) pinned to `enterovirus-genbank-curated` Release 5.5.0 (`04d159b`), rebuilt cleanly via `Rscript analyses/genbank-classifier/run_classifier_pipeline.R`, `Rscript analyses/vdpv-classification/classify_unclassified_vdpvs.R`, and `Rscript analyses/paper-figures/make_paper_figures_and_tables.R`, and verified by `tests/test_classifier_pipeline.R` and `tests/test_mechanistic_model.R`.
