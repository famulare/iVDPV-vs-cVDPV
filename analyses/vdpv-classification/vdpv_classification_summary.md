# Sequence evidence in historically unclassified VDPV and VDPV-n lineages

The v2.1 two-channel model summarizes `enterovirus-genbank-curated` Release 5.5.0. The balanced score gives cVDPV and iVDPV equal prior weight. Higher scores favor cVDPV and 50% indicates even odds. All attributions remain provisional.

## 1. Records and exclusions

Of 375 complete-VP1 records (373 VDPV and 2 VDPV-n), 14 were technical duplicates and 1 remained unresolved upstream (KX162715). This leaves 360 active isolates in 213 curated lineages.

The VP1 recombinant screen excluded 24 lineages (25 isolates), including 23 of 38 PV3 lineages and 1 PV2 lineage. The remaining 189 lineages (335 isolates) received scores.

## 2. Median score by serotype and surveillance stream

| Median score tier or QC exclusion | PV1 | PV2 | PV3 | Total | Share |
| --- | --- | --- | --- | --- | --- |
| Strong cVDPV-like (≥10:1) |  0 |   1 |  0 |   1 | 0.5% |
| Moderate cVDPV-like (2:1–10:1) |  0 |   6 |  2 |   8 | 3.8% |
| Uncertain / Too early (<2:1) | 12 | 146 |  8 | 166 | 77.9% |
| Moderate iVDPV-like (2:1–10:1) |  0 |   5 |  3 |   8 | 3.8% |
| Strong iVDPV-like (≥10:1) |  0 |   4 |  2 |   6 | 2.8% |
| Excluded: VP1 capsid recombinant (QC) |  0 |   1 | 23 |  24 | 11.3% |

Of 189 scored lineages, 23 reached 2:1 in either direction on the median balanced score. Tiers summarize point estimates and do not apply the isolate support rule in Table 2 of the paper. For 8 of those 23 lineages, the median lower and upper endpoints of the isolate 95% intervals span 50%. These endpoints do not form a lineage confidence interval.

The 166 lineages below 2:1 had a median of 5.0 synonymous changes. A score near even odds can also occur at greater divergence.

### Scored lineages by inferred surveillance stream

| Surveillance Stream | Uncertain (<2:1) | cVDPV-like (≥2:1) | iVDPV-like (≥2:1) | Total |
| --- | --- | --- | --- | --- |
| Environmental / sewage | 91 | 2 | 10 | 103 |
| Unspecified | 54 | 6 |  2 |  62 |
| AFP / clinical | 16 | 1 |  2 |  19 |
| Healthy / community |  5 | 0 |  0 |   5 |

## 3. QC exclusions

With screening disabled, 17 of 24 excluded lineages would have reached 2:1 in the cVDPV direction. The scores below describe that counterfactual. The true classes are unknown, so this comparison cannot estimate a false-positive rate.

| Lineage | Type | Country | n (active) | Recombination Tract | Apparent d_s / Core / N-Ag | Unscreened balanced score | Label |
| --- | --- | --- | --- | --- | --- | --- | --- |
| PV2-CHN-1997-1 | PV2 | China | 1 | PV2/PV3 c297–305 (+7 nt; resid 10 nt) | 15 / 1 / 0 | 78.5% | China 1997 VDPV2 singleton (CHN1025) |
| PV3-CHN-2002-4 | PV3 | China | 1 | PV3/PV2 c259–305 (+48 nt; resid 5 nt) | 32 / 5 / 4 | 47.7% | China 2002 VDPV3 singleton (CHN6218/GS/CHN/2002) |
| PV3-CHN-2007-1 | PV3 | China | 1 | PV3/PV2 c259–305 (+47 nt; resid 2 nt) | 29 / 4 / 4 | 60.5% | China 2007 VDPV3 singleton (CHN11144/HeN/CHN/2007) |
| PV3-CHN-2002-5 | PV3 | China | 1 | PV3/PV2 c260–305 (+47 nt; resid 2 nt) | 28 / 4 / 5 | 59.2% | China 2002 VDPV3 singleton (CHN6356/GZ/CHN/2002) |
| PV3-CHN-2007-2 | PV3 | China | 1 | PV3/PV2 c259–305 (+46 nt; resid 3 nt) | 31 / 3 / 4 | 74.0% | China 2007 VDPV3 singleton (CHN11185h/XZ/CHN/2007) |
| PV3-CHN-2008-1 | PV3 | China | 1 | PV3/PV2 c259–305 (+46 nt; resid 3 nt) | 30 / 3 / 4 | 73.3% | China 2008 VDPV3 singleton (CHN12092/HuB/CHN/2008) |
| PV3-CHN-2002-3 | PV3 | China | 1 | PV3/PV2 c261–305 (+45 nt; resid 1 nt) | 28 / 3 / 4 | 71.8% | China 2002 VDPV3 singleton (CHN6213/GD/CHN/2002) |
| PV3-GEO-1999-1 | PV3 | Georgia | 1 | PV3/PV2 c266–305 (+42 nt; resid 5 nt) | 30 / 3 / 4 | 73.3% | Georgia 1999 VDPV3 singleton (10664) |
| PV3-BRA-2015-1 | PV3 | Brazil | 2 | PV3/PV2 c266–305 (+42 nt; resid 4 nt) | 30 / 2 / 4 | 82.4% | Brazil S3/S2 recombinant VDPV3 isolate 45507 |
| PV3-CHN-2008-2 | PV3 | China | 1 | PV3/PV2 c267–305 (+41 nt; resid 2 nt) | 27 / 2 / 4 | 80.5% | China 2008 VDPV3 singleton (CHN12121/HeB/CHN/2008) |
| PV3-RUS-2002-1 | PV3 | Russia | 1 | PV3/PV2 c268–305 (+40 nt; resid 1 nt) | 25 / 2 / 4 | 79.1% | Russia 2002 VDPV3 singleton (19017) |
| PV3-CHN-2002-2 | PV3 | China | 1 | PV3/PV2 c268–305 (+38 nt; resid 6 nt) | 28 / 2 / 5 | 80.7% | China 2002 VDPV3 singleton (CHN6060/YN/CHN/2002) |
| PV3-GRC-2002-1 | PV3 | Greece | 1 | PV3/PV2 c271–305 (+36 nt; resid 7 nt) | 28 / 2 / 4 | 81.2% | Greece 2002 VDPV3 singleton (K/2002) |
| PV3-LVA-2003-1 | PV3 | Latvia | 1 | PV3/PV2 c270–305 (+36 nt; resid 4 nt) | 27 / 1 / 4 | 87.3% | Latvia 2003 S3/S2 recombinant VDPV3 LVA/03/985 |
| PV3-NOR-2001-1 | PV3 | Norway | 1 | PV3/PV2 c275–305 (+35 nt; resid 6 nt) | 25 / 3 / 4 | 70.2% | Norway 2001 VDPV3 singleton (PV3/NOR/01/8) |
| PV3-GEO-2007-1 | PV3 | Georgia | 1 | PV3/PV2 c275–305 (+35 nt; resid 9 nt) | 24 / 4 / 5 | 60.6% | Georgia 2007 S3/S2 recombinant VDPV3 GEO/07/E2088 |
| PV3-EGY-2005-1 | PV3 | Egypt | 1 | PV3/PV2 c275–305 (+35 nt; resid 3 nt) | 22 / 3 / 4 | 69.3% | Egypt 2005 S3/S2 recombinant VDPV3 EGY/05/E5/K274 |
| PV3-CHN-2009-1 | PV3 | China | 1 | PV3/PV2 c278–305 (+32 nt; resid 3 nt) | 20 / 2 / 4 | 76.8% | China 2009 VDPV3 singleton (P3/Jinan/1/09) |
| PV3-EGY-2007-2 | PV3 | Egypt | 1 | PV3/PV2 c287–305 (+24 nt; resid 4 nt) | 15 / 1 / 4 | 81.5% | Egypt 2007 S3/S2 recombinant VDPV3 EGY/07/E95/VRD1 |
| PV3-CHN-2001-1 | PV3 | China | 1 | PV3/PV2 c287–305 (+24 nt; resid 3 nt) | 12 / 2 / 4 | 78.5% | China 2001 VDPV3 singleton (CHN5275/JX/CHN/2001) |
| PV3-CHN-2002-1 | PV3 | China | 1 | PV3/PV2 c287–305 (+22 nt; resid 5 nt) | 14 / 1 / 4 | 81.6% | China 2002 VDPV3 singleton (CHN6053/HeN/CHN/2002) |
| PV3-EGY-2007-1 | PV3 | Egypt | 1 | PV3/PV2 c297–305 (+10 nt; resid 3 nt) | 10 / 1 / 0 | 41.3% | Egypt 2007 S3/S2 recombinant VDPV3 EGY/07/E87/V1 |
| PV3-RUS-2000-1 | PV3 | Russia | 1 | PV3/PV2 c299–305 (+7 nt; resid 6 nt) | 10 / 1 / 1 | 53.3% | Russia 2000 VDPV3 singleton (11948) |
| PV3-RUS-2002-2 | PV3 | Russia | 1 | PV3/PV2 c300–305 (+6 nt; resid 4 nt) | 8 / 0 / 0 | 39.6% | Russia 2002 VDPV3 singleton (18963) |

## 4. Lineages with iVDPV-like median scores

Sections 4 and 5 report median scores, log likelihood ratios (LLRs) and divergence counts over active isolates. Years come from available collection dates and may differ from historical labels. Core and N-Ag medians need not sum to the median total LLR. The GPEI scenario applies 2016–2024 serotype priors to each isolate before taking the median. Age estimates assume eight synonymous changes per year.

| Lineage | Type | Country | Years | Stream | n (active) | d_s (approx yr) | Core / N-Ag AA | Median LLR (Core / N-Ag) | Balanced score (median endpoints) | GPEI scenario | Tier | Label |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| PV2-EST-2008-1 | PV2 | Estonia | 2008–2010 | Environmental / sewage |   4 | 101.0 (~12.6 yr) | 16.0 / 5.0 | -16.32 (-10.59 / -5.77) | <0.1% (<0.1% to <0.1%) | <0.1% | Strong iVDPV-like (≥10:1) | Estonia Tallinn prolonged sewage aVDPV2 (2008-2010) |
| PV2-SVK-2003-1 | PV2 | Slovakia | — | Environmental / sewage | 107 | 101.0 (~12.6 yr) | 12.0 / 5.0 | -10.34 (-5.13 / -5.74) | <0.1% (<0.1% to 0.8%) | <0.1% | Strong iVDPV-like (≥10:1) | Slovakia Bratislava prolonged sewage aVDPV2 (2003-2005) |
| PV3-FIN-2009-1 | PV3 | Finland | — | Environmental / sewage |   1 | 96.0 (~12.0 yr) | 13.0 / 7.0 | -8.23 (-5.42 / -2.81) | <0.1% (<0.1% to 3.9%) | <0.1% | Strong iVDPV-like (≥10:1) | Finland 2009 VDPV3 singleton (Env09_E3008) |
| PV2-ISR-1998-1 | PV2 | Israel | 1998–2006 | Environmental / sewage |  12 | 93.0 (~11.6 yr) | 14.0 / 3.0 | -7.67 (-7.97 / -1.83) | <0.1% (<0.1% to 4.2%) | 0.3% | Strong iVDPV-like (≥10:1) | Israel central sewage aVDPV2 Group 1 (1998-2007) |
| PV2-FIN-2008-1 | PV2 | Finland | — | Environmental / sewage |   1 | 97.0 (~12.1 yr) | 8.0 / 4.0 | -3.89 (-0.10 / -3.79) | 2.0% (<0.1% to 50.1%) | 11.1% | Strong iVDPV-like (≥10:1) | Finland 2008 VDPV2 singleton (Env08_E2849) |
| PV3-EST-2002-1 | PV3 | Estonia | 2008 | Environmental / sewage |   2 | 106.0 (~13.2 yr) | 10.0 / 4.5 | -2.40 (-1.71 / -0.69) | 8.9% (0.1% to 89.4%) | 1.3% | Strong iVDPV-like (≥10:1) | Estonia Tallinn prolonged sewage aVDPV3 (2002-2008) |
| PV2-KAZ-2002-1 | PV2 | Kazakhstan | 2002 | AFP / clinical |   2 | 16.5 (~2.1 yr) | 2.5 / 3.0 | -1.33 (+0.30 / -1.63) | 21.1% (5.3% to 56.1%) | 61.8% | Moderate iVDPV-like (2:1–10:1) | Kazakhstan 2002 VDPV2 cluster (19288/19890) |
| PV2-ISR-2006-2 | PV2 | Israel | 2006 | Environmental / sewage |   1 | 58.0 (~7.2 yr) | 5.0 / 3.0 | -1.03 (+1.27 / -2.30) | 26.3% (3.1% to 80.2%) | 68.6% | Moderate iVDPV-like (2:1–10:1) | Israel 2006 VDPV2 singleton (PV2_6669-1_ISR06) |
| PV3-BLR-2001-1 | PV3 | Belarus | 2001 | AFP / clinical |   1 | 3.0 (~0.4 yr) | 4.0 / 0.0 | -0.99 (-0.07 / -0.92) | 27.1% (12.2% to 49.8%) | 4.7% | Moderate iVDPV-like (2:1–10:1) | Belarus 2001 VDPV3 singleton (15269) |
| PV3-RUS-2003-1 | PV3 | Russia | 2003 | Unspecified |   1 | 4.0 (~0.5 yr) | 3.0 / 0.0 | -0.97 (-0.04 / -0.93) | 27.5% (12.2% to 50.8%) | 4.8% | Moderate iVDPV-like (2:1–10:1) | Russia 2003 VDPV3 singleton (19824) |
| PV3-CHN-2017-1 | PV3 | China | 2017 | Unspecified |   1 | 6.0 (~0.8 yr) | 2.0 / 0.0 | -0.83 (+0.06 / -0.88) | 30.4% (13.7% to 54.5%) | 5.5% | Moderate iVDPV-like (2:1–10:1) | China 2017 VDPV3 singleton (CHN21006-3) |
| PV2-EGY-2021-50 | PV2 | Egypt | 2021 | Environmental / sewage |   1 | 3.0 (~0.4 yr) | 3.0 / 3.0 | -0.81 (-0.08 / -0.73) | 30.8% (10.1% to 63.7%) | 73.2% | Moderate iVDPV-like (2:1–10:1) | Egypt 2021 VDPV2 singleton (a58VDPV2-10ntd) |
| PV2-EGY-2021-60 | PV2 | Egypt | 2021 | Environmental / sewage |   1 | 3.0 (~0.4 yr) | 2.0 / 3.0 | -0.75 (-0.03 / -0.73) | 32.0% (10.7% to 64.9%) | 74.2% | Moderate iVDPV-like (2:1–10:1) | Egypt 2021 VDPV2 singleton (a68VDPV2-9ntd) |
| PV2-EGY-2021-54 | PV2 | Egypt | 2021 | Environmental / sewage |   1 | 6.1 (~0.8 yr) | 6.1 / 1.0 | -0.71 (-0.52 / -0.19) | 33.0% (23.2% to 44.5%) | 75.1% | Moderate iVDPV-like (2:1–10:1) | Egypt 2021 VDPV2 singleton (a62VDPV2-13ntd) |

## 5. Lineages with cVDPV-like median scores

The Russian orphanage cluster (`PV3-RUS-2014-1`) has independent epidemiological context (Korotkova et al. 2020). Agreement in that case cannot establish a mechanism or validate performance across PV3. For Peru 1983 (`PV2-PER-1983-1`), a high score alone cannot establish sustained transmission.

| Lineage | Type | Country | Years | Stream | n (active) | d_s (approx yr) | Core / N-Ag AA | Median LLR (Core / N-Ag) | Balanced score (median endpoints) | GPEI scenario | Tier | Label |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| PV2-PER-1983-1 | PV2 | Peru | 1983 | Unspecified | 1 | 46.0 (~5.8 yr) | 4.0 / 0.0 | +3.39 (+1.41 / +1.98) | 96.7% (88.9% to 99.1%) | 99.5% | Strong cVDPV-like (≥10:1) | Peru 1983 VDPV2 isolate per83-7834 |
| PV2-NGA-2008-2 | PV2 | Nigeria | 2008 | Unspecified | 1 | 17.0 (~2.1 yr) | 1.0 / 0.0 | +1.57 (+0.94 / +0.63) | 82.8% (68.6% to 91.3%) | 96.7% | Moderate cVDPV-like (2:1–10:1) | Nigeria 2008 VDPV2 singleton (SOS08-09) |
| PV2-ISR-2006-1 | PV2 | Israel | 2006 | Environmental / sewage | 4 | 53.5 (~6.7 yr) | 5.0 / 1.0 | +1.56 (+0.85 / +0.71) | 82.5% (58.2% to 94.1%) | 96.7% | Moderate cVDPV-like (2:1–10:1) | Israel central sewage aVDPV2 Group 2 (2006) |
| PV3-RUS-2014-1 | PV3 | Russia | 2014 | AFP / clinical + contacts | 5 | 4.0 (~0.5 yr) | 2.0 / 3.0 | +1.33 (+0.02 / +1.32) | 79.1% (52.1% to 93.0%) | 33.6% | Moderate cVDPV-like (2:1–10:1) | Russia 2014 orphanage VDPV3 cluster (MT645947-51) |
| PV2-COD-2005-1 | PV2 | Democratic Republic of the Congo | — | Unspecified | 1 | 15.0 (~1.9 yr) | 1.0 / 0.0 | +1.29 (+0.75 / +0.54) | 78.5% (65.0% to 87.7%) | 95.7% | Moderate cVDPV-like (2:1–10:1) | DRC Bandundu 2005 aVDPV2 isolate RDC0513200 |
| PV3-CHN-2018-2 | PV3 | China | 2018 | Environmental / sewage | 1 | 5.0 (~0.6 yr) | 3.0 / 3.0 | +1.16 (-0.04 / +1.20) | 76.1% (50.2% to 90.9%) | 29.8% | Moderate cVDPV-like (2:1–10:1) | China 2018 VDPV3 singleton (Sewage-32-1-1-L_GD_CHN_2018) |
| PV2-UNK-MG212489 | PV2 | Unknown | — | Unspecified | 1 | 28.0 (~3.5 yr) | 3.0 / 1.0 | +0.92 (+0.84 / +0.07) | 71.4% (56.3% to 82.9%) | 93.9% | Moderate cVDPV-like (2:1–10:1) | Unknown undated VDPV2 singleton (7) |
| PV2-COD-2010-1 | PV2 | Democratic Republic of the Congo | 2010 | Unspecified | 1 | 11.0 (~1.4 yr) | 1.0 / 0.0 | +0.79 (+0.43 / +0.36) | 68.8% (58.4% to 77.6%) | 93.1% | Moderate cVDPV-like (2:1–10:1) | Democratic Republic of the Congo 2010 VDPV2 singleton (RDC1013230) |
| PV2-TCD-2012-2 | PV2 | Chad | 2012 | Unspecified | 1 | 13.0 (~1.6 yr) | 2.0 / 0.0 | +0.73 (+0.28 / +0.45) | 67.4% (57.5% to 76.0%) | 92.7% | Moderate cVDPV-like (2:1–10:1) | Chad 2012 VDPV2 singleton (CHA1219346) |

## 6. Scored lineages with multiple active isolates

First and last follow collection date, with missing dates sorted last. Ties use synonymous divergence and then accession. For undated groups such as Slovakia, this order has no chronological interpretation. The divergence range reports the minimum and maximum, irrespective of date. Differences among isolates do not resolve the source of a lineage.

| Lineage | Type | Country | n (active) | d_s range | First score | Median score | Last score | Median tier |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| PV2-SVK-2003-1 | PV2 | Slovakia | 107 | 93.0–107.0 | <0.1% | <0.1% | 0.9% | Strong iVDPV-like (≥10:1) |
| PV2-ISR-1998-1 | PV2 | Israel |  12 | 58.0–109.0 | <0.1% | <0.1% | <0.1% | Strong iVDPV-like (≥10:1) |
| PV3-CHN-2018-1 | PV3 | China |   5 | 5.0–9.0 | 43.8% | 43.7% | 39.9% | Uncertain / Too early (<2:1) |
| PV3-RUS-2014-1 | PV3 | Russia |   5 | 4.0–6.0 | 77.4% | 79.1% | 79.1% | Moderate cVDPV-like (2:1–10:1) |
| PV2-EST-2008-1 | PV2 | Estonia |   4 | 91.0–108.0 | <0.1% | <0.1% | <0.1% | Strong iVDPV-like (≥10:1) |
| PV2-ISR-2006-1 | PV2 | Israel |   4 | 50.0–58.0 | 80.5% | 82.5% | 38.6% | Moderate cVDPV-like (2:1–10:1) |
| PV3-CHN-2024-1 | PV3 | China |   3 | 4.0–4.0 | 45.9% | 45.9% | 45.9% | Uncertain / Too early (<2:1) |
| PV3-EST-2002-1 | PV3 | Estonia |   2 | 98.0–114.0 | 5.6% | 8.9% | 12.3% | Strong iVDPV-like (≥10:1) |
| PV2-NGA-2014-1 | PV2 | Nigeria |   2 | 7.0–11.0 | 59.5% | 64.1% | 68.8% | Uncertain / Too early (<2:1) |
| PV2-CHE-2008-1 | PV2 | Switzerland |   2 | 4.0–8.0 | 34.2% | 42.5% | 50.9% | Uncertain / Too early (<2:1) |
| PV2-KAZ-2002-1 | PV2 | Kazakhstan |   2 | 15.0–18.0 | 24.2% | 21.1% | 18.0% | Moderate iVDPV-like (2:1–10:1) |
| PV2-EGY-2005-1 | PV2 | Egypt |   2 | 3.0–5.0 | 43.6% | 41.8% | 40.0% | Uncertain / Too early (<2:1) |
| PV2-MDG-2011-1 | PV2 | Madagascar |   2 | 21.0–23.0 | 55.2% | 40.9% | 26.6% | Uncertain / Too early (<2:1) |
| PV2-RUS-2016-1 | PV2 | Russia |   2 | 8.0–9.0 | 61.6% | 60.4% | 59.1% | Uncertain / Too early (<2:1) |
| PV2-EGY-2021-2 | PV2 | Egypt |   2 | 4.1–5.1 | 50.7% | 48.8% | 46.8% | Uncertain / Too early (<2:1) |
| PV3-UGA-OR208603 | PV3 | Uganda |   2 | 0.0–1.0 | 50.0% | 43.4% | 36.7% | Uncertain / Too early (<2:1) |
| PV2-MEX-2010-1 | PV2 | Mexico |   2 | 4.0–5.0 | 54.3% | 52.2% | 50.0% | Uncertain / Too early (<2:1) |
| PV2-EGY-2021-1 | PV2 | Egypt |   2 | 6.1–6.1 | 60.7% | 60.7% | 60.7% | Uncertain / Too early (<2:1) |
| PV2-CHN-2009-1 | PV2 | China |   2 | 4.0–4.0 | 54.3% | 54.3% | 54.3% | Uncertain / Too early (<2:1) |
| PV2-UGA-2014-1 | PV2 | Uganda |   2 | 3.0–3.0 | 40.9% | 40.9% | 40.9% | Uncertain / Too early (<2:1) |

