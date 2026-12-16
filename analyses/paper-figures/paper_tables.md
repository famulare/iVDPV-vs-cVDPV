# Main paper tables

The v2.1 analysis uses `enterovirus-genbank-curated` Release 5.5.0. Counts below precede the subsets in each table. Dashes mark inapplicable counts.

| Dataset | Records | Technical duplicates | Held unresolved | Active isolates | Distinct lineages | QC exclusions (isolates) | QC exclusions (lineages) |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Labeled | 1967 | 53 | 0 | 1914 | 103 | 3 | — |
| Unclassified |  375 | 14 | 1 |  360 | 213 | 25 | 24 |
| Sabin-like | 3394 | — | — | 3394 | — | — | — |

Training retained 20 epidemiologically linked isolates below the VDPV threshold. Labeled QC failures remain in held-out denominators and cannot receive supported calls. Unclassified QC exclusions apply to whole lineages. The unresolved record `KX162715` contributes to neither attribution nor validation.

Figure 3 includes all 3,394 held-out Sabin-like scores. The early trajectory diagnostic restricts this set to 3,382 records with ≤5.5 synonymous changes. The Sabin-like set has no cVDPV or iVDPV labels.

## Table 1. Dataset and VP1 divergence

| Virus Group | Role in Study | Isolates (n) | Distinct Lineages | Countries | Synonymous Changes, Median (IQR) | Approx. Age | Gatekeeper AA (Med) | Core AA, Median (IQR) | N-Ag Loop AA, Median (IQR) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Type 1 (PV1) cVDPV | Training and held-out validation |  262 | 10 |  5 | 23 (17–32) | ~2.9 yr | 3 | 2 (2–3) | 1 (1–2) |
| Type 1 (PV1) iVDPV | Training and held-out validation |   55 | 8 |  4 | 16 (13–56) | ~2.0 yr | 3 | 4 (2–9) | 3 (2–4) |
| Type 2 (PV2) cVDPV | Training and held-out validation | 1377 | 59 | 28 | 13 (7–31) | ~1.6 yr | 1 | 2 (1–3) | 0 (0–1) |
| Type 2 (PV2) iVDPV | Training and held-out validation |   96 | 15 |  9 | 10 (5–41) | ~1.3 yr | 1 | 3 (1–6) | 1 (1–3) |
| Type 3 (PV3) cVDPV | Training and held-out validation |   53 | 4 |  4 | 6 (5–8) | ~0.8 yr | 2 | 2 (1–3) | 3 (1–3) |
| Type 3 (PV3) iVDPV | Training and held-out validation |   71 | 8 |  5 | 10 (7–14) | ~1.2 yr | 2 | 3 (3–4) | 1 (0–2) |
| Sabin-like | External score distribution | 3394 | — | 42 | 0 (0–1) | — | 1 | 0 (0–1) | 0 (0–0) |
| Unclassified VDPV / VDPV-n | All active isolates including QC exclusions |  360 | 213 | 29 | 10 (5–98) | — | 1 | 3 (2–11) | 1 (0–4) |
| Unclassified subset, >40 synonymous changes | Descriptive comparison after QC |  135 | 11 |  7 | 100 (97–103) | ~12.5 yr | 1 | 12 (10–13) | 5 (4–6) |

Medians and interquartile ranges (IQR) describe isolates throughout. The last row is a subset of the preceding row. The six labeled rows count 104 lineage–class pairs in 103 distinct lineages. USA 2005 (`PV1-USA-2005-1`) contributes to both PV1 classes and was held out as one group.

Approximate ages assume eight synonymous VP1 codon changes per year (Kew et al. 2005, Jorba et al. 2008). We omit age for the Sabin-like group with zero median divergence and for the group that includes QC exclusions. Countries use isolate metadata. AA counts include in-frame deletions. Gatekeepers are reported separately from the N-Ag loops and the remaining structural Core.

## Table 2. Held-out coverage, accuracy among supported calls and discrimination

| Stratum | Isolates | Lineages | ≥2:1 incl. QC (lineages) | QC failures | <2:1 after QC | ≥2:1 indeterminate after QC | Supported / all | Lineages with support | Correct / supported | Episode AUC |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0–5 syn. |  209 |  32 | 21 (3) | 0 | 188 | 20 | 1/209 (0.5%) | 1 | 1/1 | 0.6907 |
| >5 to 10 syn. |  556 |  62 | 60 (13) | 0 | 496 | 31 | 29/556 (5.2%) | 10 | 25/29 (86.2%) | 0.7653 |
| >10 to 20 syn. |  395 |  58 | 204 (36) | 2 | 190 | 31 | 172/395 (43.5%) | 33 | 167/172 (97.1%) | 0.7936 |
| >20 to 40 syn. |  607 |  22 | 472 (18) | 1 | 135 | 59 | 412/607 (67.9%) | 17 | 364/412 (88.3%) | 0.9754 |
| >40 syn. |  147 |  11 | 144 (11) | 0 | 3 | 3 | 141/147 (95.9%) | 11 | 141/141 (100.0%) | 0.9999 |
| PV1 |  317 |  17 | 172 (9) | 0 | 145 | 35 | 137/317 (43.2%) | 8 | 131/137 (95.6%) | 0.8269 |
| PV2 | 1473 |  74 | 667 (38) | 3 | 805 | 54 | 611/1473 (41.5%) | 38 | 560/611 (91.7%) | 0.7917 |
| PV3 |  124 |  12 | 62 (7) | 0 | 62 | 55 | 7/124 (5.6%) | 2 | 7/7 (100.0%) | 0.6139 |
| All serotypes | 1914 | 103 | 901 (54) | 3 | 1012 | 144 | 755/1914 (39.4%) | 48 | 698/755 (92.5%) | 0.8094 |
| First observed after 2016 | 1058 |  46 | — | — | — | — | — | — | — | 0.7002 |

The first nine rows use leave-one-lineage-out validation. Synonymous change counts can be fractional after adjustment for coverage. Parentheses in the ≥2:1 column count contributing lineages before QC. The four mutually exclusive isolate outcomes are QC failure, below 2:1, indeterminate despite ≥2:1 and supported.

Supported calls have a moderate or strong `loco_support_flag`. This requires a QC pass, at least five synonymous changes, sequence odds of at least 2:1 and a 95% interval excluding even odds. PV3 flags retain `pv3_limited_support` (4 cVDPV and 8 iVDPV lineages). Of 901 scores at ≥2:1, 144 were indeterminate and 2 failed QC.

At 0–5 changes, PV3 accounted for 21 of 21 scores reaching 2:1, including 17 from one lineage. The support criteria retained 1 call. This bin provides too little evidence to estimate accuracy among supported calls reliably. At >20 to 40 changes, 37 of 48 errors among supported calls came from `PV2-NIE-JIS-1`.

Coverage and conditional accuracy count isolates. Episode AUC uses all held-out scores, weighting each isolate by the inverse of its full lineage–class size, including within bins. A lineage can contribute to several bins. The last row reports the separate chronological holdout, which has no tabulated call counts.

## Table 3. Combining sequence evidence with epidemiological context

| Sequence Signal Tier | Sequence Odds | Concrete VP1 Example (Type 2) | Balanced (50%) | PV2 GPEI (86%) | PV1 GPEI (36%) | PV3 GPEI (12%) | Suggested Surveillance Action |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Strong cVDPV signal | >= 10:1 cVDPV | <= 2 Core AA changes at ~4 yr (30 syn, 0 N-Ag) | 91% | 98% | 85% | 57% | Strongly consistent with circulation; prioritize outbreak response |
| Moderate cVDPV signal | 3:1 cVDPV | 3–5 Core AA changes at ~4 yr (30 syn, 0 N-Ag) | 75% | 95% | 63% | 29% | Leans toward circulation; integrate with field epi & coverage |
| Uncertain / Too early | 1:1 (neutral) | 6–7 Core AA at ~4 yr, or most isolates <1.5 yr | 50% | 86% | 36% | 12% | Sequence uninformative alone; rely on field investigation & repeat sampling |
| Moderate iVDPV signal | 3:1 iVDPV | 8–9 Core AA changes at ~4 yr (30 syn, 0 N-Ag) | 25% | 67% | 16% | 4% | Leans toward chronic shedding; initiate PID search alongside standard response |
| Strong iVDPV signal | >= 10:1 iVDPV | >= 10 Core AA changes at ~4 yr (30 syn, 0 N-Ag) | 9% | 38% | 5% | 1% | Strong intrahost signature; investigate chronic PID shedder (keep surveillance alert) |

The baseline scenarios use 2016–mid-2024 GPEI emergence counts (Bigouette et al. 2023, Namageyo-Funa et al. 2024, Peak et al. 2024) and the WHO Global iVDPV Registry (Estívariz et al. 2024). The cVDPV fractions are 98/114 for PV2, 12/33 for PV1 and 4/34 for PV3. Local epidemiology and sampling may differ.

## Table 4. Descriptive sequence evidence in unclassified lineages

| Median score tier or QC exclusion | PV1 | PV2 | PV3 | Total | Share |
| --- | --- | --- | --- | --- | --- |
| Strong cVDPV-like (≥10:1) |  0 |   1 |  0 |   1 | 0.5% |
| Moderate cVDPV-like (2:1–10:1) |  0 |   6 |  2 |   8 | 3.8% |
| Uncertain / Too early (<2:1) | 12 | 146 |  8 | 166 | 77.9% |
| Moderate iVDPV-like (2:1–10:1) |  0 |   5 |  3 |   8 | 3.8% |
| Strong iVDPV-like (≥10:1) |  0 |   4 |  2 |   6 | 2.8% |
| Excluded: VP1 capsid recombinant (QC) |  0 |   1 | 23 |  24 | 11.3% |

Of 189 scored lineages, 23 reached 2:1 in either direction on the median balanced score. Tiers summarize point estimates and do not apply the isolate support rule in Table 2 of the paper. For 8 of those 23 lineages, the median lower and upper endpoints of the isolate 95% intervals span 50%. These endpoints do not form a lineage confidence interval.

QC excluded 24 lineages. Without screening, 17 would have reached 2:1 in the cVDPV direction. Their true classes are unknown. See the [lineage report](../vdpv-classification/vdpv_classification_summary.md) for the individual scores.

**Figure 3B.** The raw diagnostic (`ood_env_vdpv_audit.csv`, ≥40 synonymous changes) counts 138 records. Removing 3 technical duplicates leaves 135 active isolates, all with >40 changes. Of these, 107 came from a single Slovakian lineage. At 2:1, 128/135 isolates favored iVDPV. Using one median per lineage gives 7/11 iVDPV-like, 2/11 cVDPV-like and 2/11 below 2:1. These are descriptive comparisons without reference labels.
