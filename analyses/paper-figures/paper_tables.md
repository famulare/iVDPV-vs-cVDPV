# Main Paper Tables (Plain-Language Epidemiological & Virological Edition)

All tables summarize the promoted v2.1 two-channel VP1 classifier (`enterovirus-genbank-curated` Release 5.5.0; 1,914 active training isolates across 103 curated outbreaks/patients, plus 213 canonical unclassified VDPV/VDPV-n lineages) without statistical modeling jargon.

## Table 1. Global Curated Poliovirus VP1 Dataset and Observed Amino-Acid Divergence by Capsid Region

| Virus Group | Role in Study | Isolates (n) | Independent Lineages | Countries | Synonymous Changes, Median (IQR) | Approx. Age | Gatekeeper AA (Med) | Core AA, Median (IQR) | N-Ag Loop AA, Median (IQR) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Type 1 (PV1) — Outbreak (cVDPV) | Training & out-of-lineage CV |  262 | 10 |  5 | 23 (17–32) | ~2.9 yr | 3 | 2 (2–3) | 1 (1–2) |
| Type 1 (PV1) — Chronic shedder (iVDPV) | Training & out-of-lineage CV |   55 | 8 |  4 | 16 (13–56) | ~2.0 yr | 3 | 4 (2–9) | 3 (2–4) |
| Type 2 (PV2) — Outbreak (cVDPV) | Training & out-of-lineage CV | 1377 | 59 | 28 | 13 (7–31) | ~1.6 yr | 1 | 2 (1–3) | 0 (0–1) |
| Type 2 (PV2) — Chronic shedder (iVDPV) | Training & out-of-lineage CV |   96 | 15 |  9 | 10 (5–41) | ~1.3 yr | 1 | 3 (1–6) | 1 (1–3) |
| Type 3 (PV3) — Outbreak (cVDPV) | Training & out-of-lineage CV |   53 | 4 |  4 | 6 (5–8) | ~0.8 yr | 2 | 2 (1–3) | 3 (1–3) |
| Type 3 (PV3) — Chronic shedder (iVDPV) | Training & out-of-lineage CV |   71 | 8 |  5 | 10 (7–14) | ~1.2 yr | 2 | 3 (3–4) | 1 (0–2) |
| Sabin-like (all 3 types, <VDPV cutoff) | External early-divergence check | 3394 | — | 42 | 0 (0–1) | <0.3 yr | 1 | 0 (0–1) | 0 (0–0) |
| Unlinked long-term VDPVs (PV2/PV3, >40 syn, non-recomb) | External chronic-shedder check |  138 | 11 |  7 | 100 (97–103) | ~12.5 yr | 1 | 12 (10–13) | 5 (4–6) |
| All curated unclassified VDPV / VDPV-n (incl. 24 capsid recombs) | Unclassified lineage attribution |  360 | 213 | 32 | 5 (4–10) | ~0.6 yr | 1 | 2 (1–3) | 1 (0–1) |

*Notes: Approximate age assumes ~8 synonymous VP1 codon changes per year (~1% VP1 nucleotide divergence/year; Kew et al. 2005, Jorba et al. 2008). Gatekeepers are literature-anchored Sabin attenuation/suppressor codons (PV1: 88, 90, 99, 106; PV2: 143; PV3: 6, 54). Surface N-Ag loops are aligned across serotypes via `POLIO_unified` (N-Ag1, N-Ag2, N-Ag3a minus gatekeepers; ~28–31 codons); Structural Core is all remaining VP1 codons (~267–270 codons). Training isolates exclude 53 confirmed same-isolate/re-sequencing technical replicates (`REP-*`, `TECH-*`, and `ISO-*` twins within ≤2 nt). Unclassified VDPV/VDPV-n totals exclude 14 technical replicates and 1 upstream unresolved deposit-swap anomaly (`KX162715`).*

## Table 2. Out-of-Sample Triage Performance on Unseen Outbreaks and Chronic-Shedder Patients

| Section | Stratum | Isolates | Lineages | Clear Call (>=2:1) | Accuracy When Called | Flagged Uncertain | Episode AUC |
| --- | --- | --- | --- | --- | --- | --- | --- |
| By evolutionary age | Very early (0–5 syn; <9 mo) |  209 | 32 | 10% | 100% | 90% | 0.69 |
| By evolutionary age | Early (6–10 syn; 9–16 mo) |  556 | 62 | 10.8% | 93.3% | 89.2% | 0.77 |
| By evolutionary age | Intermediate (11–20 syn; 1.5–2.5 yr) |  395 | 58 | 51.6% | 95.1% | 48.4% | 0.79 |
| By evolutionary age | Established (21–40 syn; 2.5–5 yr) |  607 | 22 | 77.8% | 79% | 22.2% | 0.98 |
| By evolutionary age | Long-term (>40 syn; >5 yr) |  147 | 11 | 98% | 99.3% | 2% | 1.00 |
| By serotype | Type 1 (PV1) |  317 | 17 | 54.3% | 91.9% | 45.7% | 0.83 |
| By serotype | Type 2 (PV2) | 1473 | 74 | 45.3% | 85.2% | 54.7% | 0.79 |
| By serotype | Type 3 (PV3)* |  124 | 12 | 50% | 98.4% | 50% | 0.61 |
| By serotype | All serotypes combined | 1914 | 103 | 47.1% | 87.3% | 52.9% | 0.81 |
| External & forward checks | Forward time split (new lineages > 2016) | 1058 | 46 | — | — | — | 0.70 |
| External & forward checks | Unlinked long-term VDPVs (>5 yr, non-recomb) |  138 | 11 | 97.1% | 96.3% | 2.9% | 95% iVDPV-like |

*Notes: Evaluated strictly via leave-one-lineage-out cross-validation across all 103 curated training lineages (each held-out outbreak or patient is completely unseen during training). A 'Clear Call' requires at least 2:1 sequence odds (≤33% or ≥67% balanced score); isolates inside 33–67% are explicitly flagged 'Uncertain' so field teams are not overconfident on young detections. \*Type 3 includes only 4 independent curated cVDPV3 outbreaks and 8 iVDPV3 patients and is explicitly annotated as limited reference support. In the 21–40 synonymous bin, 73% of incorrect calls stem from a single unusually substituted West African cVDPV2 lineage (`PV2-NIE-JIS-1`), which still remains cVDPV-favored once combined with the Type 2 GPEI baseline prior (86%).*

## Table 3. Practical Surveillance Triage Reference: Combining VP1 Sequence Signal with Epidemiological Context

| Sequence Signal Tier | Sequence Odds | Concrete VP1 Example (Type 2) | Balanced (50%) | PV2 GPEI (86%) | PV1 GPEI (36%) | PV3 GPEI (12%) | Suggested Surveillance Action |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Strong cVDPV signal | >= 10:1 cVDPV | <= 2 Core AA changes at ~4 yr (30 syn, 0 N-Ag) | 91% | 98% | 85% | 57% | Strongly consistent with circulation; prioritize outbreak response |
| Moderate cVDPV signal | 3:1 cVDPV | 3–5 Core AA changes at ~4 yr (30 syn, 0 N-Ag) | 75% | 95% | 63% | 29% | Leans toward circulation; integrate with field epi & coverage |
| Uncertain / Too early | 1:1 (neutral) | 6–7 Core AA at ~4 yr, or most isolates <1.5 yr | 50% | 86% | 36% | 12% | Sequence uninformative alone; rely on field investigation & repeat sampling |
| Moderate iVDPV signal | 3:1 iVDPV | 8–9 Core AA changes at ~4 yr (30 syn, 0 N-Ag) | 25% | 67% | 16% | 4% | Leans toward chronic shedding; initiate PID search alongside standard response |
| Strong iVDPV signal | >= 10:1 iVDPV | >= 10 Core AA changes at ~4 yr (30 syn, 0 N-Ag) | 9% | 38% | 5% | 1% | Strong intrahost signature; investigate chronic PID shedder (keep surveillance alert) |

*Notes: Baseline setting priors are derived from published 2016–mid-2024 GPEI cVDPV emergence counts (Bigouette et al. MMWR 2023; Namageyo-Funa et al. MMWR 2024; Peak et al. Vaccines 2024) and the WHO Global iVDPV Registry (Estívariz et al. Pathogens 2024): PV2 98/114 (86%), PV1 12/33 (36%), PV3 4/34 (12%). The sequence score is strictly directional evidence conditional on synonymous divergence and should be integrated with field epidemiology, vaccination coverage, and surveillance context rather than used as a standalone trigger to stand down outbreak response.*

## Table 4. Lineage-Level Classification of Historically Unclassified VDPV / VDPV-n Detections (n = 213 Lineages)

| Attribution Tier (Lineage Median) | PV1 | PV2 | PV3 | Total | Share |
| --- | --- | --- | --- | --- | --- |
| Strong cVDPV-like (≥10:1) |  0 |   1 |  0 |   1 | 0.5% |
| Moderate cVDPV-like (2:1–10:1) |  0 |   6 |  2 |   8 | 3.8% |
| Uncertain / Too early (<2:1) | 12 | 146 |  8 | 166 | 77.9% |
| Moderate iVDPV-like (2:1–10:1) |  0 |   5 |  3 |   8 | 3.8% |
| Strong iVDPV-like (≥10:1) |  0 |   4 |  2 |   6 | 2.8% |
| Excluded: VP1 capsid recombinant (QC) |  0 |   1 | 23 |  24 | 11.3% |

*Notes: Summarizes all 213 canonical curated unclassified `VDPV` / `VDPV-n` lineages (`360` active complete-VP1 isolates after deduplicating 14 technical replicates; excludes 1 upstream unresolved anomaly `KX162715`). Twenty-four lineages (23/38 PV3 = `S3/S2` 3'-VP1 crossovers + 1 PV2 `S2/S3` penta-recombinant `PV2-CHN-1997-1`) are gated out by our sequence-level intertypic capsid recombination QC screen (`qc_fail_vp1_capsid_recombinant`), preventing 17 false `cVDPV` alarms on predominantly Sabin-like recombinants. Among non-recombinant lineages (`n = 189`), all 6 classic European/Israeli long-term chronic sewage shedders score Strong `iVDPV`-like (0–9%), while the documented Russian orphanage transmission cluster (`PV3-RUS-2014-1`) and Peru 1983 (`PV2-PER-1983-1`) score `cVDPV`-like (79% and 97%). Full lineage-by-lineage details appear in `analyses/vdpv-classification/vdpv_classification_summary.md`.*
