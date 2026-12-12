# Unclassified VDPV / VDPV-n Lineage Classification Report (v2.1)

**Data lock:** `enterovirus-genbank-curated` Release `5.5.0` (`main`, canonical `vdpv_lineage_group` on `main`).  
**Model:** Promoted v2.1 two-channel Core + N-Ag `vead044` saturating Negative Binomial classifier (`103` training lineages, `1,914` active training isolates).

## 1. Exact Denominator & QC Accounting

- **Complete-VP1 curated `VDPV` / `VDPV-n` isolates:** `375` total (`373` `VDPV` + `2` `VDPV-n`).
- **Upstream unresolved anomaly (held out explicitly):** `1` isolate (`KX162715`, deposit-swap / unresolved lineage in upstream curation).
- **Confirmed same-isolate / re-sequencing technical duplicates deduplicated:** `14` isolates (`TECH-*` / `ISO-*` twins within ≤2 nt) → **`360` active isolates across `213` canonical curated lineages** (`PV1`: 12, `PV2 VDPV`: 161, `PV2 VDPV-n`: 2, `PV3`: 38).
- **Intra-VP1 intertypic capsid recombinants gated out by QC (`qc_fail_vp1_capsid_recombinant`):** **`24` lineages (`25` active isolates)** — `23 / 38` (**60.5%**) of all unclassified `PV3` lineages (`S3/S2` 3'-VP1 crossovers) plus `1` `PV2` penta-recombinant (`PV2-CHN-1997-1`, `S2/S3`).
- **Clock-evolved, non-recombinant lineages scored:** **`189` canonical lineages (`335` active isolates)**.

## 2. Lineage Attribution Summary by Serotype & Surveillance Stream

| Attribution Tier (Lineage Median) | PV1 | PV2 | PV3 | Total | Share |
| --- | --- | --- | --- | --- | --- |
| Strong cVDPV-like (≥10:1) |  0 |   1 |  0 |   1 | 0.5% |
| Moderate cVDPV-like (2:1–10:1) |  0 |   6 |  2 |   8 | 3.8% |
| Uncertain / Too early (<2:1) | 12 | 146 |  8 | 166 | 77.9% |
| Moderate iVDPV-like (2:1–10:1) |  0 |   5 |  3 |   8 | 3.8% |
| Strong iVDPV-like (≥10:1) |  0 |   4 |  2 |   6 | 2.8% |
| Excluded: VP1 capsid recombinant (QC) |  0 |   1 | 23 |  24 | 11.3% |

### Non-recombinant lineages (`n = 189`) by surveillance stream

| Surveillance Stream | Uncertain (<2:1) | cVDPV-like (≥2:1) | iVDPV-like (≥2:1) | Total |
| --- | --- | --- | --- | --- |
| Environmental / sewage | 91 | 2 | 10 | 103 |
| Unspecified | 54 | 6 |  2 |  62 |
| AFP / clinical | 16 | 1 |  2 |  19 |
| Healthy / community |  5 | 0 |  0 |   5 |

Key headline takeaways:
- **Honest abstention on young detections:** `166 / 189` (**87.8%**) of non-recombinant unclassified lineages sit in `Uncertain / Too early (<2:1)` (median `d_s = 5.0` synonymous codons, ~0.6 yr) — avoiding false certainty on newly emerged VDPVs where single-VP1 signal is fundamentally limited.
- **Two `VDPV-n` singletons (`PV2-ETH-2023-1`, `PV2-NGA-2022-2`):** both are early detections (`d_s = 2–3`) and are cleanly flagged `Uncertain / Too early (<2:1)` (`p_balanced = 55–57%`).
- **All 6 classic European/Israeli long-term chronic sewage shedders** (`PV2-EST-2008-1`, `PV2-SVK-2003-1`, `PV3-FIN-2009-1`, `PV2-ISR-1998-1`, `PV2-FIN-2008-1`, `PV3-EST-2002-1`) score cleanly as **Strong iVDPV-like (≥10:1)** (`p_balanced = 0.0%–8.9%`).

## 3. Critical Operational Finding: The Intertypic VP1 Capsid Recombinant Trap

Our parameter-free Kadane MSA intertypic recombination screen flags **`24` of `213` canonical unclassified VDPV lineages (`25` isolates)** with **100% concordance against upstream literature curation and 0% false positives across all 1,967 training isolates and all Sabin-like sequences**.

Without this QC screen, **`17 / 24` of these recombinant lineages would have falsely scored as ≥2:1 `cVDPV`-like** (up to `87.3%`!), even though **`23 / 24` have `< 10` true non-recombinant mutations** (evolutionarily Sabin-like, e.g., healthy Norwegian tOPV vaccinee `PV3-NOR-2001-1` with only `6` residual nt mutations). This happens because an `S3/S2` 3'-VP1 crossover instantaneously imports `6–48` Sabin-2 nucleotides — including all four `N-Ag3a` amino-acid substitutions (`R286K/N287D/N288G/D290T`) — spoofing a multi-year `cVDPV3` with early antigenic-loop adaptation.

| Lineage | Type | Country | n (active) | Recombination Tract | Apparent d_s / Core / N-Ag | Unscreened Clock Call | Label |
| --- | --- | --- | --- | --- | --- | --- | --- |
| PV2-CHN-1997-1 | PV2 | China | 1 | PV2/PV3 c297–305 (+7 nt; resid 10 nt) | 15 / 1 / 0 | 78.5% cVDPV-like | China 1997 VDPV2 singleton (CHN1025) |
| PV3-CHN-2002-4 | PV3 | China | 1 | PV3/PV2 c259–305 (+48 nt; resid 5 nt) | 32 / 5 / 4 | 47.7% cVDPV-like | China 2002 VDPV3 singleton (CHN6218/GS/CHN/2002) |
| PV3-CHN-2007-1 | PV3 | China | 1 | PV3/PV2 c259–305 (+47 nt; resid 2 nt) | 29 / 4 / 4 | 60.5% cVDPV-like | China 2007 VDPV3 singleton (CHN11144/HeN/CHN/2007) |
| PV3-CHN-2002-5 | PV3 | China | 1 | PV3/PV2 c260–305 (+47 nt; resid 2 nt) | 28 / 4 / 5 | 59.2% cVDPV-like | China 2002 VDPV3 singleton (CHN6356/GZ/CHN/2002) |
| PV3-CHN-2007-2 | PV3 | China | 1 | PV3/PV2 c259–305 (+46 nt; resid 3 nt) | 31 / 3 / 4 | 74.0% cVDPV-like | China 2007 VDPV3 singleton (CHN11185h/XZ/CHN/2007) |
| PV3-CHN-2008-1 | PV3 | China | 1 | PV3/PV2 c259–305 (+46 nt; resid 3 nt) | 30 / 3 / 4 | 73.3% cVDPV-like | China 2008 VDPV3 singleton (CHN12092/HuB/CHN/2008) |
| PV3-CHN-2002-3 | PV3 | China | 1 | PV3/PV2 c261–305 (+45 nt; resid 1 nt) | 28 / 3 / 4 | 71.8% cVDPV-like | China 2002 VDPV3 singleton (CHN6213/GD/CHN/2002) |
| PV3-GEO-1999-1 | PV3 | Georgia | 1 | PV3/PV2 c266–305 (+42 nt; resid 5 nt) | 30 / 3 / 4 | 73.3% cVDPV-like | Georgia 1999 VDPV3 singleton (10664) |
| PV3-BRA-2015-1 | PV3 | Brazil | 2 | PV3/PV2 c266–305 (+42 nt; resid 4 nt) | 30 / 2 / 4 | 82.4% cVDPV-like | Brazil S3/S2 recombinant VDPV3 isolate 45507 |
| PV3-CHN-2008-2 | PV3 | China | 1 | PV3/PV2 c267–305 (+41 nt; resid 2 nt) | 27 / 2 / 4 | 80.5% cVDPV-like | China 2008 VDPV3 singleton (CHN12121/HeB/CHN/2008) |
| PV3-RUS-2002-1 | PV3 | Russia | 1 | PV3/PV2 c268–305 (+40 nt; resid 1 nt) | 25 / 2 / 4 | 79.1% cVDPV-like | Russia 2002 VDPV3 singleton (19017) |
| PV3-CHN-2002-2 | PV3 | China | 1 | PV3/PV2 c268–305 (+38 nt; resid 6 nt) | 28 / 2 / 5 | 80.7% cVDPV-like | China 2002 VDPV3 singleton (CHN6060/YN/CHN/2002) |
| PV3-GRC-2002-1 | PV3 | Greece | 1 | PV3/PV2 c271–305 (+36 nt; resid 7 nt) | 28 / 2 / 4 | 81.2% cVDPV-like | Greece 2002 VDPV3 singleton (K/2002) |
| PV3-LVA-2003-1 | PV3 | Latvia | 1 | PV3/PV2 c270–305 (+36 nt; resid 4 nt) | 27 / 1 / 4 | 87.3% cVDPV-like | Latvia 2003 S3/S2 recombinant VDPV3 LVA/03/985 |
| PV3-NOR-2001-1 | PV3 | Norway | 1 | PV3/PV2 c275–305 (+35 nt; resid 6 nt) | 25 / 3 / 4 | 70.2% cVDPV-like | Norway 2001 VDPV3 singleton (PV3/NOR/01/8) |
| PV3-GEO-2007-1 | PV3 | Georgia | 1 | PV3/PV2 c275–305 (+35 nt; resid 9 nt) | 24 / 4 / 5 | 60.6% cVDPV-like | Georgia 2007 S3/S2 recombinant VDPV3 GEO/07/E2088 |
| PV3-EGY-2005-1 | PV3 | Egypt | 1 | PV3/PV2 c275–305 (+35 nt; resid 3 nt) | 22 / 3 / 4 | 69.3% cVDPV-like | Egypt 2005 S3/S2 recombinant VDPV3 EGY/05/E5/K274 |
| PV3-CHN-2009-1 | PV3 | China | 1 | PV3/PV2 c278–305 (+32 nt; resid 3 nt) | 20 / 2 / 4 | 76.8% cVDPV-like | China 2009 VDPV3 singleton (P3/Jinan/1/09) |
| PV3-EGY-2007-2 | PV3 | Egypt | 1 | PV3/PV2 c287–305 (+24 nt; resid 4 nt) | 15 / 1 / 4 | 81.5% cVDPV-like | Egypt 2007 S3/S2 recombinant VDPV3 EGY/07/E95/VRD1 |
| PV3-CHN-2001-1 | PV3 | China | 1 | PV3/PV2 c287–305 (+24 nt; resid 3 nt) | 12 / 2 / 4 | 78.5% cVDPV-like | China 2001 VDPV3 singleton (CHN5275/JX/CHN/2001) |
| PV3-CHN-2002-1 | PV3 | China | 1 | PV3/PV2 c287–305 (+22 nt; resid 5 nt) | 14 / 1 / 4 | 81.6% cVDPV-like | China 2002 VDPV3 singleton (CHN6053/HeN/CHN/2002) |
| PV3-EGY-2007-1 | PV3 | Egypt | 1 | PV3/PV2 c297–305 (+10 nt; resid 3 nt) | 10 / 1 / 0 | 41.3% cVDPV-like | Egypt 2007 S3/S2 recombinant VDPV3 EGY/07/E87/V1 |
| PV3-RUS-2000-1 | PV3 | Russia | 1 | PV3/PV2 c299–305 (+7 nt; resid 6 nt) | 10 / 1 / 1 | 53.3% cVDPV-like | Russia 2000 VDPV3 singleton (11948) |
| PV3-RUS-2002-2 | PV3 | Russia | 1 | PV3/PV2 c300–305 (+6 nt; resid 4 nt) | 8 / 0 / 0 | 39.6% cVDPV-like | Russia 2002 VDPV3 singleton (18963) |

## 4. High-Confidence & Moderate `iVDPV`-like Unclassified Lineages

| Lineage | Type | Country | Years | Stream | n (active) | d_s (approx yr) | Core / N-Ag AA | cVDPVness (95% CI) | GPEI Post. | Tier | Label |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| PV2-EST-2008-1 | PV2 | Estonia | 2008–2010 | Environmental / sewage |   4 | 101.0 (~12.6 yr) | 16.0 / 5.0 | 0.0% (0.0–0.0%) | 0.0% | Strong iVDPV-like (≥10:1) | Estonia Tallinn prolonged sewage aVDPV2 (2008-2010) |
| PV2-SVK-2003-1 | PV2 | Slovakia | — | Environmental / sewage | 107 | 101.0 (~12.6 yr) | 12.0 / 5.0 | 0.0% (0.0–0.8%) | 0.0% | Strong iVDPV-like (≥10:1) | Slovakia Bratislava prolonged sewage aVDPV2 (2003-2005) |
| PV3-FIN-2009-1 | PV3 | Finland | — | Environmental / sewage |   1 | 96.0 (~12.0 yr) | 13.0 / 7.0 | 0.0% (0.0–3.9%) | 0.0% | Strong iVDPV-like (≥10:1) | Finland 2009 VDPV3 singleton (Env09_E3008) |
| PV2-ISR-1998-1 | PV2 | Israel | 1998–2006 | Environmental / sewage |  12 | 93.0 (~11.6 yr) | 14.0 / 3.0 | 0.1% (0.0–4.2%) | 0.3% | Strong iVDPV-like (≥10:1) | Israel central sewage aVDPV2 Group 1 (1998-2007) |
| PV2-FIN-2008-1 | PV2 | Finland | — | Environmental / sewage |   1 | 97.0 (~12.1 yr) | 8.0 / 4.0 | 2.0% (0.0–50.1%) | 11.1% | Strong iVDPV-like (≥10:1) | Finland 2008 VDPV2 singleton (Env08_E2849) |
| PV3-EST-2002-1 | PV3 | Estonia | 2008 | Environmental / sewage |   2 | 106.0 (~13.2 yr) | 10.0 / 4.5 | 8.9% (0.1–89.4%) | 1.3% | Strong iVDPV-like (≥10:1) | Estonia Tallinn prolonged sewage aVDPV3 (2002-2008) |
| PV2-KAZ-2002-1 | PV2 | Kazakhstan | 2002 | AFP / clinical |   2 | 16.5 (~2.1 yr) | 2.5 / 3.0 | 21.1% (5.3–56.1%) | 61.8% | Moderate iVDPV-like (2:1–10:1) | Kazakhstan 2002 VDPV2 cluster (19288/19890) |
| PV2-ISR-2006-2 | PV2 | Israel | 2006 | Environmental / sewage |   1 | 58.0 (~7.2 yr) | 5.0 / 3.0 | 26.3% (3.1–80.2%) | 68.6% | Moderate iVDPV-like (2:1–10:1) | Israel 2006 VDPV2 singleton (PV2_6669-1_ISR06) |
| PV3-BLR-2001-1 | PV3 | Belarus | 2001 | AFP / clinical |   1 | 3.0 (~0.4 yr) | 4.0 / 0.0 | 27.1% (12.2–49.8%) | 4.7% | Moderate iVDPV-like (2:1–10:1) | Belarus 2001 VDPV3 singleton (15269) |
| PV3-RUS-2003-1 | PV3 | Russia | 2003 | Unspecified |   1 | 4.0 (~0.5 yr) | 3.0 / 0.0 | 27.5% (12.2–50.8%) | 4.8% | Moderate iVDPV-like (2:1–10:1) | Russia 2003 VDPV3 singleton (19824) |
| PV3-CHN-2017-1 | PV3 | China | 2017 | Unspecified |   1 | 6.0 (~0.8 yr) | 2.0 / 0.0 | 30.4% (13.7–54.5%) | 5.5% | Moderate iVDPV-like (2:1–10:1) | China 2017 VDPV3 singleton (CHN21006-3) |
| PV2-EGY-2021-50 | PV2 | Egypt | 2021 | Environmental / sewage |   1 | 3.0 (~0.4 yr) | 3.0 / 3.0 | 30.8% (10.1–63.7%) | 73.2% | Moderate iVDPV-like (2:1–10:1) | Egypt 2021 VDPV2 singleton (a58VDPV2-10ntd) |
| PV2-EGY-2021-60 | PV2 | Egypt | 2021 | Environmental / sewage |   1 | 3.0 (~0.4 yr) | 2.0 / 3.0 | 32.0% (10.7–64.9%) | 74.2% | Moderate iVDPV-like (2:1–10:1) | Egypt 2021 VDPV2 singleton (a68VDPV2-9ntd) |
| PV2-EGY-2021-54 | PV2 | Egypt | 2021 | Environmental / sewage |   1 | 6.1 (~0.8 yr) | 6.1 / 1.0 | 33.0% (23.2–44.5%) | 75.1% | Moderate iVDPV-like (2:1–10:1) | Egypt 2021 VDPV2 singleton (a62VDPV2-13ntd) |

## 5. High-Confidence & Moderate `cVDPV`-like Unclassified Lineages

*Notable independent real-world validations:*
- **`PV3-RUS-2014-1` (`MT645947–51`, Russia 2014 orphanage cluster, `n = 5`)**: a documented localized transmission cluster (index case + 3 community contacts) that carries **zero capsid recombination** and scores **79.1% `cVDPV`-like** specifically via genuine point mutations in `N-Ag3a` (`N288D; D290N`) + `M105T` — independently validating our PV3 `N-Ag3a` discovery on unseen unclassified data!
- **`PV3-CHN-2018-2` (`OQ417779`, Guangdong 2018 sewage singleton)**: non-recombinant `VDPV3` carrying `I88V` (`N-Ag1`), `N220D` (`N-Ag2`), and `D290A` (`N-Ag3a`) — scores **76.1% `cVDPV`-like** on balanced sequence evidence (and drops to **29.8%** under the PV3 GPEI prior of 12%).
- **`PV2-PER-1983-1` (Peru 1983, `d_s = 46`, ~6 yr)**: scores **96.7% `cVDPV`-like** (`Core = 4, N-Ag = 0`), consistent with long-term cryptic circulating `cVDPV2` before formal GPEI classification.
- **`PV2-ISR-2006-1` (Israel prolonged sewage Group 2, `n = 4`, `d_s = 50–58`)**: early Feb-2006 isolates (`d_s = 50–54`, `Core = 5, N-Ag = 1`) score **81–86% `cVDPV`-like**, contrasting sharply with Israel Group 1 (`PV2-ISR-1998-1`, `Core = 14`, **0.1%** = classic chronic shedder) — yet its follow-up Dec-2006 isolate (`HQ703554`, `d_s = 58`, `Core = 6, N-Ag = 2`) shifts down to **38.6%**, demonstrating how even a single longitudinal follow-up sample resolves borderline prolonged sewage lineages!

| Lineage | Type | Country | Years | Stream | n (active) | d_s (approx yr) | Core / N-Ag AA | LLR (Core / N-Ag) | cVDPVness (95% CI) | GPEI Post. | Label |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| PV2-PER-1983-1 | PV2 | Peru | 1983 | Unspecified | 1 | 46.0 (~5.8 yr) | 4.0 / 0.0 | +3.39 (+1.41 / +1.98) | 96.7% (88.9–99.1%) | 99.5% | Peru 1983 VDPV2 isolate per83-7834 |
| PV2-NGA-2008-2 | PV2 | Nigeria | 2008 | Unspecified | 1 | 17.0 (~2.1 yr) | 1.0 / 0.0 | +1.57 (+0.94 / +0.63) | 82.8% (68.6–91.3%) | 96.7% | Nigeria 2008 VDPV2 singleton (SOS08-09) |
| PV2-ISR-2006-1 | PV2 | Israel | 2006 | Environmental / sewage | 4 | 53.5 (~6.7 yr) | 5.0 / 1.0 | +1.56 (+0.85 / +0.71) | 82.5% (58.2–94.1%) | 96.7% | Israel central sewage aVDPV2 Group 2 (2006) |
| PV3-RUS-2014-1 | PV3 | Russia | 2014 | AFP / clinical + contacts | 5 | 4.0 (~0.5 yr) | 2.0 / 3.0 | +1.33 (+0.02 / +1.32) | 79.1% (52.1–93.0%) | 33.6% | Russia 2014 orphanage VDPV3 cluster (MT645947-51) |
| PV2-COD-2005-1 | PV2 | Democratic Republic of the Congo | — | Unspecified | 1 | 15.0 (~1.9 yr) | 1.0 / 0.0 | +1.29 (+0.75 / +0.54) | 78.5% (65.0–87.7%) | 95.7% | DRC Bandundu 2005 aVDPV2 isolate RDC0513200 |
| PV3-CHN-2018-2 | PV3 | China | 2018 | Environmental / sewage | 1 | 5.0 (~0.6 yr) | 3.0 / 3.0 | +1.16 (-0.04 / +1.20) | 76.1% (50.2–90.9%) | 29.8% | China 2018 VDPV3 singleton (Sewage-32-1-1-L_GD_CHN_2018) |
| PV2-UNK-MG212489 | PV2 | Unknown | — | Unspecified | 1 | 28.0 (~3.5 yr) | 3.0 / 1.0 | +0.92 (+0.84 / +0.07) | 71.4% (56.3–82.9%) | 93.9% | Unknown undated VDPV2 singleton (7) |
| PV2-COD-2010-1 | PV2 | Democratic Republic of the Congo | 2010 | Unspecified | 1 | 11.0 (~1.4 yr) | 1.0 / 0.0 | +0.79 (+0.43 / +0.36) | 68.8% (58.4–77.6%) | 93.1% | Democratic Republic of the Congo 2010 VDPV2 singleton (RDC1013230) |
| PV2-TCD-2012-2 | PV2 | Chad | 2012 | Unspecified | 1 | 13.0 (~1.6 yr) | 2.0 / 0.0 | +0.73 (+0.28 / +0.45) | 67.4% (57.5–76.0%) | 92.7% | Chad 2012 VDPV2 singleton (CHA1219346) |

## 6. Longitudinal Multi-Isolate Consistency (`n ≥ 2` Active Isolates)

| Lineage | Type | Country | n (active) | d_s range | Earliest Score | Median Score | Latest Score | Final Tier |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| PV2-SVK-2003-1 | PV2 | Slovakia | 107 | 93 → 107 | 0.0% | 0.0% | 0.9% | Strong iVDPV-like (≥10:1) |
| PV2-ISR-1998-1 | PV2 | Israel |  12 | 58 → 109 | 0.1% | 0.1% | 0.0% | Strong iVDPV-like (≥10:1) |
| PV3-CHN-2018-1 | PV3 | China |   5 | 5 → 9 | 43.8% | 43.7% | 39.9% | Uncertain / Too early (<2:1) |
| PV3-RUS-2014-1 | PV3 | Russia |   5 | 4 → 6 | 77.4% | 79.1% | 79.1% | Moderate cVDPV-like (2:1–10:1) |
| PV2-EST-2008-1 | PV2 | Estonia |   4 | 91 → 108 | 0.0% | 0.0% | 0.0% | Strong iVDPV-like (≥10:1) |
| PV2-ISR-2006-1 | PV2 | Israel |   4 | 50 → 58 | 80.5% | 82.5% | 38.6% | Moderate cVDPV-like (2:1–10:1) |
| PV3-CHN-2024-1 | PV3 | China |   3 | 4 → 4 | 45.9% | 45.9% | 45.9% | Uncertain / Too early (<2:1) |
| PV3-EST-2002-1 | PV3 | Estonia |   2 | 98 → 114 | 5.6% | 8.9% | 12.3% | Strong iVDPV-like (≥10:1) |
| PV2-NGA-2014-1 | PV2 | Nigeria |   2 | 7 → 11 | 59.5% | 64.1% | 68.8% | Uncertain / Too early (<2:1) |
| PV2-CHE-2008-1 | PV2 | Switzerland |   2 | 4 → 8 | 34.2% | 42.5% | 50.9% | Uncertain / Too early (<2:1) |
| PV2-KAZ-2002-1 | PV2 | Kazakhstan |   2 | 15 → 18 | 24.2% | 21.1% | 18.0% | Moderate iVDPV-like (2:1–10:1) |
| PV2-EGY-2005-1 | PV2 | Egypt |   2 | 3 → 5 | 43.6% | 41.8% | 40.0% | Uncertain / Too early (<2:1) |
| PV2-MDG-2011-1 | PV2 | Madagascar |   2 | 21 → 23 | 55.2% | 40.9% | 26.6% | Uncertain / Too early (<2:1) |
| PV2-RUS-2016-1 | PV2 | Russia |   2 | 8 → 9 | 61.6% | 60.4% | 59.1% | Uncertain / Too early (<2:1) |
| PV2-EGY-2021-2 | PV2 | Egypt |   2 | 4 → 5 | 50.7% | 48.8% | 46.8% | Uncertain / Too early (<2:1) |
| PV3-UGA-OR208603 | PV3 | Uganda |   2 | 0 → 1 | 50.0% | 43.4% | 36.7% | Uncertain / Too early (<2:1) |
| PV2-MEX-2010-1 | PV2 | Mexico |   2 | 4 → 5 | 54.3% | 52.2% | 50.0% | Uncertain / Too early (<2:1) |
| PV2-EGY-2021-1 | PV2 | Egypt |   2 | 6 → 6 | 60.7% | 60.7% | 60.7% | Uncertain / Too early (<2:1) |
| PV2-CHN-2009-1 | PV2 | China |   2 | 4 → 4 | 54.3% | 54.3% | 54.3% | Uncertain / Too early (<2:1) |
| PV2-UGA-2014-1 | PV2 | Uganda |   2 | 3 → 3 | 40.9% | 40.9% | 40.9% | Uncertain / Too early (<2:1) |

