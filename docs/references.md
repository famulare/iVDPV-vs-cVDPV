# Scoped Reference List & Zotero Pull-and-Skim Checklist

The [bibliography](references.bib) contains 43 peer-reviewed papers, two WHO/GPEI reports, and two data/code repositories (`47` entries total). The Zotero checklist below covers the original 37 papers, followed by subsequent verified additions (§4–5). PubMed-indexed entries were fetch-verified via NCBI E-utilities and cross-checked against the local Zotero library.

---

## 1. Local Zotero Pull-and-Skim Checklist

### Already in local Zotero with PDF on disk (`23 / 37`)
`zhao2017`, `shaw2018`, `kew2005`, `jorba2008`, `burns2014`, `burns2013`, `estivariz2024`, `peak2024`, `bigouette2023`, `cooper2025`, `wong2023`, `stern2017`, `famulare2016`, `bouchard1995`, `ren1991`, `macadam1993`, `tatem1992`, `minor1989`, `korotkova2020`, `alexander2009`, `dunn2015`, `shulman2006`, `hovi2013`.

### In local Zotero metadata only — no PDF attached yet (`1 / 37`)
- **`blomqvist2003`** — Blomqvist et al. (2003) *J Gen Virol* 84(Pt 3):573–580 (`PV3-NOR-2001-1` healthy-vaccinee `S3/S2` 3'-VP1 recombinant). [DOI](https://doi.org/10.1099/vir.0.18708-0) · [PMID:12604808](https://pubmed.ncbi.nlm.nih.gov/12604808/)

### Not found in local Zotero — pull & skim (`13 / 37`)

| Citekey | Citation | Role in paper | Direct link (OA / PMC where free) |
| --- | --- | --- | --- |
| `namageyofuna2024` | Namageyo-Funa et al. (2024) *MMWR* 73(41):909–916 | 2023–mid-2024 cVDPV1/3 counts for GPEI prior | [PMC11486351](https://pmc.ncbi.nlm.nih.gov/articles/PMC11486351/) |
| `gray2023` | Gray et al. (2023) *J Infect Dis* 228(1):80–88 *(optional if citing `cooper2025`)* | Recent JID cVDPV2 emergence risk context | [PMC10304761](https://pmc.ncbi.nlm.nih.gov/articles/PMC10304761/) |
| `hogle1985` | Hogle, Chow, & Filman (1985) *Science* 229:1358–1365 | Classic 2.9 Å poliovirus capsid structure | [DOI](https://doi.org/10.1126/science.2994218) |
| `minor1986` | Minor et al. (1986) *J Gen Virol* 67:1283–1291 | Canonical pan-serotype N-Ag1/2/3a epitope map | [DOI](https://doi.org/10.1099/0022-1317-67-7-1283) |
| `page1988` | Page et al. (1988) *J Virol* 62(5):1781–1794 | 3D mapping of VP1 neutralizing determinants | [PMC253228](https://pmc.ncbi.nlm.nih.gov/articles/PMC253228/) |
| `blomqvist2010` | Blomqvist et al. (2010) *Virus Res* 151(2):246–251 | Recurrent `S3/S2` 3'-VP1 recombination hotspot | [DOI](https://doi.org/10.1016/j.virusres.2010.05.006) |
| `zhang2010plos` | Zhang et al. (2010) *PLoS ONE* 5(12):e15300 | China `S3/S2` 3'-VP1 recombinant series | [PMC3006203](https://pmc.ncbi.nlm.nih.gov/articles/PMC3006203/) |
| `zhang2010jgv` | Zhang et al. (2010) *J Gen Virol* 91(Pt 2):421–429 *(optional)* | `PV2-CHN-1997-1` (`CHN1025`) `S2/S3` penta-recombinant | [DOI](https://doi.org/10.1099/vir.0.014258-0) |
| `alhello2013` | Al-Hello et al. (2013) *J Virol* 87(23):13076–13080 | Estonia/Finland chronic sewage aVDPV2/3 | [PMC3838114](https://pmc.ncbi.nlm.nih.gov/articles/PMC3838114/) |
| `guo2023` | Guo et al. (2023) *Virus Res* 334:199177 *(note: you have Guo's 2023 PIDJ paper, not this genetic paper)* | `PV3-CHN-2013-1` 34-isolate single-patient PV3 series | [PMC10388201](https://pmc.ncbi.nlm.nih.gov/articles/PMC10388201/) |
| `roberts2017` | Roberts et al. (2017) *Ecography* 40(8):913–929 | Blocked/grouped CV for structured biological data | [DOI](https://doi.org/10.1111/ecog.02881) |
| `prentice1979` | Prentice & Pyke (1979) *Biometrika* 66(3):403–411 | Exact LLR / prior-odds decoupling under case-control sampling | [DOI](https://doi.org/10.1093/biomet/66.3.403) |
| `pedersen2019` | Pedersen et al. (2019) *PeerJ* 7:e6876 *(Supplement/VE benchmark)* | Hierarchical GAMs (`mgcv`) benchmark | [PMC6542350](https://pmc.ncbi.nlm.nih.gov/articles/PMC6542350/) |

*(Plus `who2023es`: WHO/GPEI 2023 [Environmental Surveillance Field Guidance](https://polioeradication.org/wp-content/uploads/2023/06/Field-Guidance-for-the-Implementation-of-ES-20230007-ENG.pdf).)*

---

## 2. Direct Predecessor Positioning: `zhao2017` (Verified from `PMC5671402`)

- **What they did:** Type 2 only (`21` iVDPV2 — `12` from one 28-yr UK chronic shedder — vs. `576` cVDPV2 — `409` from Nigeria; `27:1` ungrouped ratio). Purely descriptive sequence-profile heatmaps, pairwise NT-vs-AA identity scatterplots, raw VP1/N-Ag AA-vs-NT histograms, and Ts:Tv ratios (`9.4 ± 1.7` cVDPV2 vs. `4.2 ± 0.6` iVDPV2). Concluded that iVDPV2 carries more nonsynonymous/N-Ag substitutions at high divergence, but overlap at low divergence makes distinction difficult; stopped without building a probabilistic classifier, handling clonal/prior confounding or GPEI left-truncation, validating out-of-lineage, or extending to PV1/PV3/unclassified VDPVs.
- **Draft positioning text:**
  > A prior descriptive analysis of type 2 VP1 sequences (`zhao2017`) showed that iVDPV2 isolates accumulate more nonsynonymous and antigenic-site substitutions per nucleotide change than cVDPV2 isolates, particularly at high divergence, but noted substantial overlap at low divergence and did not construct a calibrated classifier or extend beyond type 2. Building on that observation and mechanistic modeling of Sabin-2 reversion (`wong2023`), we formalize the distinction across all three poliovirus serotypes as a synonymous-clock-conditioned, capsid-structured generative model validated strictly on unseen outbreaks and patients — explicitly quantifying the age-dependent information floor, decoupling sequence evidence from GenBank prevalence, and adding a mandatory QC screen for intra-VP1 intertypic capsid recombinants.

---

## 3. Primary Data & Code Repositories (Cite Directly; No Paper Citation)

- **`enterovirus_genbank_curated`** (Release `5.5.0`, commit `04d159b`): https://github.com/famulare/enterovirus-genbank-curated (portal: https://famulare.github.io/enterovirus-genbank-curated/)
- **`ivdpv_vs_cvdpv_repo`** (v2.1): https://github.com/famulare/iVDPV-vs-cVDPV

## 4. Barcelona wastewater VP1 diversity

**`carcereny2026`** — Carcereny et al. recovered 1,030 VP1 amino-acid haplotypes from one Barcelona wastewater sample linked to a circulating VDPV2 lineage. The dominant haplotype accounted for 66% of reads. We treat the iVDPV2 comparison in Fig. 1N–Q as illustrative because 75 of the 97 structural haplotypes in each panel came from one Slovak sewage episode and six came from wild PV2 comparators. The reported percentages therefore depend heavily on diversity within a single episode. [Paper](https://doi.org/10.1002/imo2.70153) · [Figure data and plotting script](https://github.com/Albertcarce1997/modelling-poliovirus-phenotypic-landscape-/tree/44beaec5add0bc712626f934f6163b28a8eb16f6/Figure1/panelsF-Q)

## 5. Additional Verified *JID*-Outline Citations (Dec 2026)

| Citekey | Citation | Zotero status | Role & verified key facts | Direct link |
| --- | --- | --- | --- | --- |
| `minor2012` | Minor (2012) *J Gen Virol* 93(Pt 3):457–474 | In Zotero | Concise endgame/attenuation review alongside `kew2005` & `burns2014` for Discussion Block 4 (Sabin-3 rapid reversion vs. rare cVDPV3 emergence) | [DOI](https://doi.org/10.1099/vir.0.036988-0) · [PMID:22128250](https://pubmed.ncbi.nlm.nih.gov/22128250/) |
| `cernakova2005` | Cernáková et al. (2005) *Eur J Clin Microbiol Infect Dis* 24(6):438–439 | Not in Zotero | Initial primary isolation report for Slovakia Bratislava sewage `aVDPV2` (`PV2-SVK-2003-1`; pairs with `hovi2013` already in Zotero) | [DOI](https://doi.org/10.1007/s10096-005-1331-9) · [PMID:15931456](https://pubmed.ncbi.nlm.nih.gov/15931456/) |
| `snider2023` | Snider et al. (2023) *Vaccine* 41(Suppl 1):A58–A69 | In Zotero | Philippines 2019–2020 concurrent `iVDPV2`/`cVDPV2` (remotely linked by `11` shared nt; early Philippines isolates had `13` AA substitutions, high vs. nt divergence; PID origin cannot be excluded) | [PMC10546869](https://pmc.ncbi.nlm.nih.gov/articles/PMC10546869/) |
| `macklin2020` | Macklin et al. (2020) *MMWR* 69(28):913–917 | In Zotero | Initial MMWR report noting the Philippines August 2019 `iVDPV2` (5-yr-old with complex immune disorder, `7%` VP1 divergence) sharing similar divergence/possible common origin with the 2019–2020 `cVDPV2` outbreak (also summarized in `estivariz2024`) | [PMC7366852](https://pmc.ncbi.nlm.nih.gov/articles/PMC7366852/) |
| `who2025gcc27` | WHO / GCC (2026) *27th GCC Meeting Summary Report* (Geneva, 26–27 Nov 2025), pp. 20, 23–24 | Official GPEI PDF | Documents Algeria's January 2025 `cVDPV1` AFP case and linked environmental sample genetically linked to an `iVDPV1` spillover from a PID patient (*"first documented instance of a cVDPV1 emergence of presumed iVDPV origin"*) | [PDF](https://polioeradication.org/wp-content/uploads/2026/07/27th-meeting-of-the-Global-Commission-for-the-Certification-of-Eradication-of-Poliomyelitis-26-27-November-2025.pdf) |
| `bentley1984` | Bentley (1984) *Commun ACM* 27(9):865–873 | Methods reference | Canonical publication of Jay Kadane's $O(L)$ maximum-subarray algorithm used for the exact intra-VP1 intertypic recombinant scan | [DOI](https://doi.org/10.1145/358234.381162) |
