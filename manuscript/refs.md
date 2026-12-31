# References: PubMed verification log

Every PMID below came from an NCBI E-utilities lookup (esearch, then esummary) run on 2026-12-03, except the rows under "Added 2026-12-23", which name their own source.
Titles are quoted as PubMed returned them. DOIs are as PubMed returned them unless noted.
Cite in the manuscript as `[PMID:########]`. Authors must still check each row (AGENTS.md: external claims are flagged for check).

## Verified references

| Key | PMID | DOI | Title (as returned by PubMed) | Journal | Year | Status |
|---|---|---|---|---|---|---|
| Kardell2024 | 38015820 | 10.1021/acs.jproteome.3c00473 | "Multicenter Collaborative Study to Optimize Mass Spectrometry Workflows of Clinical Specimens." | J Proteome Res | 2024 | verified (DOI search) |
| Kirkpatrick2023 (ABRF 2019 DIA) | 37435391 | 10.7171/3fc1f5fe.9b78d780 | "2019 Association of Biomolecular Resource Facilities Multi-Laboratory Data-Independent Acquisition Proteomics Study." | J Biomol Tech | 2023 | verified by title search (found via journal search; first author Kirkpatrick J). The outline URL jbt.pubpub.org/pub/sapzl1sc was not fetched, so the match of that URL to this DOI needs author check |
| Kuharev2015 | 25545627 | 10.1002/pmic.201400396 | "In-depth evaluation of software tools for data-independent acquisition based label-free quantification." | Proteomics | 2015 | verified (DOI search) |
| Navarro2016 | 27701404 | 10.1038/nbt.3685 | "A multicenter study benchmarks software tools for label-free proteome quantification." | Nat Biotechnol | 2016 | verified (DOI search) |
| Dowell2021 | 33553868 | 10.1021/acsomega.0c04030 | "Benchmarking Quantitative Performance in Label-Free Proteomics." | ACS Omega | 2021 | verified (DOI search) |
| Baker2024 | 38691771 | 10.1021/acs.jproteome.3c00671 | "Optimizing Spectronaut Search Parameters to Improve Data Quality with Minimal Proteome Coverage Reductions in DIA Analyses of Heterogeneous Samples." | J Proteome Res | 2024 | verified (DOI search) |
| Murfuni2024 | 38791181 | 10.3390/ijms25105141 | "Evaluation of PAC and FASP Performance: DIA-Based Quantitative Proteomic Analysis." | Int J Mol Sci | 2024 | verified (DOI 10.3390/ijms25105141 searched in PubMed; the DOI was taken from the MDPI URL given in the outline: 25(10):5141) |
| VanPuyvelde2022 | 35354825 | 10.1038/s41597-022-01216-6 | "A comprehensive LFQ benchmark dataset on modern day acquisition strategies in proteomics." | Sci Data | 2022 | verified (PMID given in outline exists and the title matches the topic; also returned by author+year search) |
| Jumel2024 (multispecies benchmark) | 38243904 | 10.1021/acs.jproteome.3c00531 | "Multispecies Benchmark Analysis for LC-MS/MS Validation and Performance Evaluation in Bottom-Up Proteomics." | J Proteome Res | 2024 | verified (DOI search). The key uses the first author PubMed returned (Jumel T); the outline gave no author |
| Tian2023 (Quartet) | 37674236 | 10.1186/s13059-023-03048-y | "Quartet protein reference materials and datasets for multi-platform assessment of label-free proteomics." | Genome Biol | 2023 | verified (DOI search) |
| Searle2018 | 30510204 | 10.1038/s41467-018-07454-w | "Chromatogram libraries improve peptide detection and quantification by data independent acquisition mass spectrometry." | Nat Commun | 2018 | verified (DOI search) |
| Searle2020 | 32214105 | 10.1038/s41467-020-15346-1 | "Generating high quality libraries for DIA MS with empirically corrected peptide predictions." | Nat Commun | 2020 | verified (DOI search) |

## Added 2026-12-23

The lookup used the two NCBI sources below first. Every row was then checked with NCBI E-utilities (efetch, 2026-12-23): all PMIDs, titles and DOIs agree. The abstract of every row was read, except 23438204, which has none in PubMed. No record carries a retraction notice. PubMed lists two errata for 12713048.
- **PMC**: article metadata in the NCBI open-data bucket (`https://pmc-oa-opendata.s3.amazonaws.com/<PMCID>.1/<PMCID>.1.json`). The full text was read for the quote in the last column.
- **PubMed**: the page title of `https://pubmed.ncbi.nlm.nih.gov/<PMID>/`, as returned by a web search.

All rows need an author check.

| Key | PMID | DOI | Title (as returned) | Source | Used for, and what was read |
|---|---|---|---|---|---|
| Liu2016 | 27104977 | 10.1016/j.cell.2016.03.014 | "On the Dependency of Cellular Protein Levels on mRNA Abundance" | PubMed | mRNA is an imperfect proxy. "transcript levels by themselves are not sufficient to predict protein levels in many scenarios" |
| EnigmaticProteome2022 | 35654359 | 10.1016/j.mcpro.2022.100254 | "New Views of Old Proteins: Clarifying the Enigmatic Proteome" | PMC9256833 | dynamic range, no amplification: "we cannot amplify proteins and their concentrations cover a large dynamic range"; "RNA abundance ranges over ∼4 orders of magnitude in cells, whereas proteoforms range over ∼7 orders of magnitude and even over 10 in body fluids" |
| Nanopore2025 | 40097683 | 10.1038/s41587-025-02587-y | "Toward single-molecule protein sequencing using nanopores" | PMC12006967 | nanopore techniques: "we analyze the different approaches that have been proposed to measure proteins and peptides using nanopores" |
| PEA96plex | 24755770 | 10.1371/journal.pone.0095192 | "Homogenous 96-plex PEA immunoassay exhibiting high sensitivity, specificity, and excellent scalability" | PubMed | Olink: "a robust 96-plex immunoassay based on the proximity extension assay (PEA)". The abstract does not name Olink |
| SOMAmer2010 | 21165148 | 10.1371/journal.pone.0015004 | "Aptamer-Based Multiplexed Proteomic Technology for Biomarker Discovery" | PMC3000457 | SomaScan: "Our current assay measures 813 proteins" |
| UKBPPP2023 | 37794186 | 10.1038/s41586-023-06592-6 | "Plasma proteomic associations with genetics and health in the UK Biobank." | PubMed, 2026-12-29 | Olink, thousands: "protein quantitative trait locus (pQTL) mapping of 2,923 proteins". The abstract does not name Olink; the abstract of PMID 37794188 does, for the same project |
| Ferkingstad2021 | 34857953 | 10.1038/s41588-021-00978-w | "Large-scale integration of the plasma proteome with genetics and disease." | PubMed, 2026-12-29 | Aptamers, thousands: "plasma protein levels measured with 4,907 aptamers in 35,559 Icelanders". The abstract does not name SomaScan |
| Eldjarn2023 | 37794188 | 10.1038/s41586-023-06563-x | "Large-scale plasma proteomics comparisons through genetics and disease associations." | PubMed, 2026-12-29 | Olink and SomaScan: "High-throughput proteomics platforms measuring thousands of proteins in plasma". PubMed lists an erratum (PMID 38778117), not read |
| Rooney2025 | 40172053 | 10.1093/clinchem/hvaf030 | "Correlations Within and Between Highly Multiplexed Proteomic Assays of Human Plasma." | PubMed, 2026-12-29 | Current versions: "10 778 assays" (SomaScan 11k) and "5420 assays on Olink Explore HT" |
| AntibodyValidation2016 | 27595404 | 10.1038/nmeth.3995 | "A proposal for validation of antibodies" | PMC10335836 | "the quality and consistency of data generated through the use of antibodies vary greatly" |
| Secretome2024 | 39147028 | 10.1016/j.mcpro.2024.100830 | "Secretome Analysis Using Affinity Proteomics and Immunoassays: A Focus on Tumor Biology" | PMC11417252 | FBS interference: "In affinity-based proteomic technologies, cross-reactivity of human protein-targeting reagents with e.g., bovine serum proteins is an additional challenge." |
| BottomUp2013 | 23438204 | 10.1021/cr3003533 | "Protein Analysis by Shotgun/Bottom-up Proteomics" | PMC3751594 | bottom-up review. No abstract in PubMed |
| QuantReview2012 | 22772140 | 10.1007/s00216-012-6203-4 | "Quantitative mass spectrometry in proteomics: critical review update from 2007 to the present" | PubMed | label-free versus labeling. The abstract names no method. **Withdrawn 2026-12-23:** no longer cited; replaced by the 5 papers below (Hogrebe2018 to Ankney2018) |
| TMT2003 | 12713048 | 10.1021/ac0262560 | "Tandem mass tags: a novel quantification strategy for comparative analysis of complex protein mixtures by MS/MS" | PubMed | TMT: "isotopomer labels, referred to as "tandem mass tags" (TMTs)" |
| Dimethyl2003 | 14670044 | 10.1021/ac0348625 | "Stable-isotope dimethyl labeling for quantitative proteomics" | PubMed | dimethyl labeling: uses formaldehyde "to globally label the N-terminus and epsilon-amino group of Lys through reductive amination" |
| BottomUpOverview2024 | 39193565 | 10.1021/acsmeasuresciau.3c00068 | "Comprehensive Overview of Bottom-Up Proteomics Using Mass Spectrometry" | PMC11348894 | DDA, DIA and PRM. "Data acquisition strategies for proteomics fall into one of two groups." It classes PRM as targeted DIA; the Introduction lists PRM as a third mode |
| SWATHTutorial2018 | 30104418 | 10.15252/msb.20178126 | "Data‐independent acquisition‐based SWATH‐MS for quantitative proteomics: a tutorial" | PMC6088389 | DIA review: "SWATH-MS is a specific variant of data-independent acquisition (DIA) methods" |
| sPRG2018 standard | 37657519 | 10.1016/j.mcpro.2023.100639 | "A Multipathway Phosphopeptide Standard for Rapid Phosphoproteomics Assay Development" | PMC10561125 | 2018 sPRG standard; see "2018 standard" below |
| ABRFReview2020 | 31969795 | 10.7171/jbt.20-3101-003 | "A Review of the Scientific Rigor, Reproducibility, and Transparency Studies Conducted by the ABRF Research Groups" | PMC6959150 (web page) | 2016 PRG study: "when identification files provided by the participants were reanalyzed for validation of self-reported values", "significant differences in participant-reported and study-validated values were found". It does not say that reanalysis recovers the variation; 19448641 does |
| HUPO2009 | 19448641 | 10.1038/nmeth.1333 | "A HUPO test sample study reveals common problems in mass spectrometry-based proteomics." | PubMed (efetch) | reanalysis recovers part of the variation: "members of only 7 labs initially reported all 20 proteins correctly"; "Centralized analysis of the raw data, however, revealed that all 20 proteins and most of the 1,250 Da peptides had been detected in all 27 labs." It is a HUPO study of identification, not an ABRF study of quantities |
| Jumel2024 (row above) | 38243904 | see above | see above | PMC10845134 | ratio compression in label-free hybrid proteomes: "prone to significant underestimation of fold changes (ratio compression)", said of the result sets from hybrid instruments with ToF analyzers |
| RatioCompression2013 | 23768245 | 10.1021/pr400098r | "Measuring and managing ratio compression for accurate iTRAQ/TMT quantification" | PubMed | ratio compression in isobaric labeling: cofragmentation leads "to systematic underestimation of quantitative ratios". Cited for the isobaric half of the Results sentence only. The abstract also says "Label-free quantification strategies do not suffer from such an accuracy bias"; 38243904 and 28827567 report compression in label-free data. Marked in the Results for Brian's feedback |
| Ting2011 | 21963607 | 10.1038/nmeth.1714 | "MS3 eliminates ratio distortion in isobaric multiplexed quantitative proteomics." | PubMed (efetch, 2026-12-29) | ratio compression in isobaric labeling: "ratio distortion owing to protein quantification interference is a common effect", shown with "a two-proteome model (mixture of human and yeast proteins)" |
| Collins2017 | 28827567 | 10.1038/s41467-017-00249-5 | "Multi-laboratory assessment of reproducibility, qualitative and quantitative performance of SWATH-mass spectrometry." | PMC5566333 | ratio compression in label-free data: "The mean fold change for expected ratios of ninefold and 27-fold were 7.49 and 19.6, respectively. The ratio compression is partly explained by the high peptide loads". Synthetic peptide dilution series, not a hybrid proteome |
| Hogrebe2018 | 29535314 | 10.1038/s41467-018-03309-6 | "Benchmarking common quantification strategies for large-scale phosphoproteomics." | PMC5849679 | label-free versus labeling (Introduction). LFQ "relies on comparison of peptide MS1 signal intensities between MS runs"; it "requires each sample to be measured individually"; isobaric labels "enable the simultaneous measurement of up to 11 samples". Compares LFQ, SILAC and TMT on phosphopeptides |
| OConnell2018 | 29635916 | 10.1021/acs.jproteome.8b00016 | "Proteome-Wide Evaluation of Two Common Protein Quantification Methods." | PMC5984592 | label-free versus labeling (Introduction). Compares "a tandem mass tagging (TMT) method and a label-free quantitation method (LFQ)"; TMT serves "to combine the 11 trypsin-digested lysates into a single complex peptide mixture" |
| Muntel2019 | 30726097 | 10.1021/acs.jproteome.8b00898 | "Comparison of Protein Quantification in a Complex Background by DIA and TMT Workflows with Fixed Instrument Time." | PubMed (abstract only) | label-free versus labeling (Introduction). "we compared the TMT SPS/MS3 10-plex workflow to a label free single shot data-independent acquisition (DIA) workflow on a controlled sample set" |
| He2025 | 40210101 | 10.1016/j.mcpro.2025.100968 | "TMT-Based Multiplexed (Chemo)Proteomics on the Orbitrap Astral Mass Spectrometer." | PMC12127577 | label-free versus labeling (Introduction). "We compare TMT data-dependent acquisition and label-free data-independent acquisition on the same instrument"; "TMT-labeled peptides from different samples are pooled and analyzed together" |
| Ankney2018 | 29894226 | 10.1146/annurev-anchem-061516-045357 | "Relative and Absolute Quantitation in Mass Spectrometry-Based Proteomics." | PubMed (abstract only) | label-free versus labeling (Introduction). Review of "the most widely used label-free and metabolic-, enzymatic-, and chemical labeling-based proteomic strategies" |
| Doellinger2020 published | 32840101 | see below | see below | PubMed (efetch) | DIA trade-off: "mean coefficient of variations of 4% were obtained even at only 1.5 data points per peak (full width at half-maximum)". The text now cites this paper, not the preprint. Whether it is the published version of the outline's preprint still needs an author check |
| pQTL-MS2024 | 38307861 | 10.1038/s41467-024-45233-y | "Nanoparticle enrichment mass-spectrometry proteomics identifies protein-altering variants for precise pQTL mapping" | PMC10837160 | sequence-level evidence versus binding: affinity technologies "face challenges, such as uncertainty regarding target identity, non-specific binding, and handling of variants that affect epitope affinity binding. Mass spectrometry-based proteomics can overcome some of these challenges." |
| DIANN2020 | 31768060 | 10.1038/s41592-019-0638-x | "DIA-NN: neural networks and interference correction enable deep proteome coverage in high throughput." | PubMed (efetch) | DIA-NN software (Methods) |
| Searle2018 (row above) | 30510204 | see above | see above | PubMed (efetch) | EncyclopeDIA software (Methods): "We also present EncyclopeDIA, a software tool for generating and searching chromatogram libraries" |
| PlasmaBenchmark2025 | 41038884 | 10.1038/s41467-025-64501-z | "Multicenter evaluation of label-free quantification in human plasma on a high dynamic range benchmark set." | PMC12491457 | dynamic range: "spanning four orders of magnitude in the case of each species, except for human plasma proteins identified by DIA which cover six orders of magnitude" |

NIST certificates for the liver materials (read 2026-12-23): RM 8461, https://tsapps.nist.gov/srmext/certificates/8461.pdf: "A unit of RM 8461 consists of a single vial containing approximately 0.5 g of freeze-dried human liver material." SRM 1577c, https://tsapps.nist.gov/srmext/certificates/1577c.pdf: "A unit of the SRM consists of one bottle containing 20 g of freeze-dried liver powder."

ProteoBench has a preprint: "ProteoBench: the community-curated platform for comparing proteomics data analysis workflows", bioRxiv, https://www.biorxiv.org/content/10.64898/2025.12.09.692895v1 (title from a web search; not in the PubMed results). The manuscript text does not cite ProteoBench now.

## Added 2026-12-31

The Introduction cites these two by DOI. Lookup: NCBI E-utilities (esearch by DOI, then esummary), 2026-12-31. The abstracts were not read.

| Key | PMID | DOI | Title (as returned) | Journal | Year | Used for |
|---|---|---|---|---|---|---|
| Gillet2012 | 22261725 | 10.1074/mcp.O111.016717 | "Targeted data extraction of the MS/MS spectra generated by data-independent acquisition: a new concept for consistent and accurate proteome analysis." | Mol Cell Proteomics | 2012 | DIA (Introduction) |
| Rost2014 | 24727770 | 10.1038/nbt.2841 | "OpenSWATH enables automated, targeted analysis of data-independent acquisition MS data." | Nat Biotechnol | 2014 | DIA (Introduction) |

## Not in PubMed, or DOI mismatch

| Key | PMID | DOI / URL | Title | Status |
|---|---|---|---|---|
| Doellinger2020 (bioRxiv) | none | 10.1101/2020.03.02.972570 | "Optimization of data-independent acquisition using predicted libraries for deep and accurate proteome profiling" (bioRxiv API, posted 2020-03-03, authors Doellinger, Blumenscheit, Schneider, Lasch) | not in PubMed (DOI search returned 0 hits; exact-title search returned the paper below instead) |
| Doellinger2020 published version (candidate) | 32840101 | 10.1021/acs.analchem.0c00994 | "Isolation Window Optimization of Data-Independent Acquisition Using Predicted Libraries for Deep and Accurate Proteome Profiling." Anal Chem 2020 Sep 15 | DOI mismatch: the title differs from the preprint title. PubMed returned it for the exact preprint title query. Candidate, needs author check that it is the published version of the preprint. Do not cite the preprint DOI with this PMID without that check |
| VanPuyvelde2026 (bioRxiv) | none | 10.64898/2026.01.29.702266 | "LFQ Benchmark Dataset - Generation Beta: Assessing Modern Proteomics Instruments and Acquisition Workflows with High-Throughput LC Gradients" (bioRxiv API, dated 2026-02-02) | not in PubMed (DOI search 0 hits). Cite by DOI |
| NIST-SRM1947a | none | https://www.nist.gov/news-events/news/2026/04/srm-story-srm-1947a-great-lakes-fish-tissue | "SRM Story: SRM 1947a Great Lakes Fish Tissue" (NIST news, "April 28, 2026") | not in PubMed. Fetched 2026-12-04. Page quotes: "designed as the successor to two widely used but now sold-out standards: SRM 1946 Lake Superior Fish Tissue and SRM 1947 Lake Michigan Fish Tissue"; "twice-cryomilled Lake Ontario trout"; "homogenized frozen fish tissue"; "Released in December 2025"; values assigned "for total mercury and persistent organic pollutants". Technical report: NIST SP 260-260 (https://nvlpubs.nist.gov/nistpubs/SpecialPublications/NIST.SP.260-260.pdf), not read. Product page: https://shop.nist.gov/ccrz__ProductDetails?sku=1947a&cclcl=en_US. Cited as `[REF:NIST-SRM1947a]`. Check: species and form. |
| ProteoBench | none | https://github.com/Proteobench/ProteoBench | n/a | not in PubMed. Searches "ProteoBench", "Proteobench[All Fields]", "ProteoBench[Title/Abstract] OR Proteobench[Title/Abstract]", "Van Puyvelde[Author] AND ProteoBench", and a descriptive-phrase query all returned 0 hits. A bioRxiv preprint exists (see "Added 2026-12-23"). |

## Counts

These counts are for the 2026-12-03 lookup only.

- 15 references requested.
- 12 verified in PubMed (11 by DOI or given PMID; the ABRF 2019 DIA row by title, with its pubpub URL match flagged).
- 3 not in PubMed (Doellinger preprint, Van Puyvelde 2026 preprint, ProteoBench).
- 1 DOI/title mismatch to resolve (Doellinger preprint vs Anal Chem candidate 32840101).

## sPRG prior standards

Searches run on 2026-12-03. All hits are "candidate, needs author check" unless stated.

### 2003 standard (two synthetic peptides)

Search terms: `Proteomics Research Group ABRF standard two synthetic peptides 2003` (0 hits); `ABRF[Title/Abstract] AND synthetic peptides AND 2003[dp]` (1 hit); `ABRF[Title/Abstract] AND Proteomics Research Group[Title/Abstract] AND (phosphopeptide OR peptide standard)` (4 hits).

- PMID 13678151, "ABRF-PRG03: phosphorylation site determination." Arnott D, J Biomol Tech 2003 Sep. Abstract (read via efetch) says the sample was "a tryptic digest of a mixture of two proteins with two synthetic phosphopeptides added". Candidate, needs author check. Note: the abstract says two synthetic phosphopeptides, not "two synthetic peptides" alone.
- Other hits from the 4-hit search, not matching: 26435129 "The 2012/2013 ABRF Proteomic Research Group Study: Assessing Longitudinal Intralaboratory Variability in Routine Peptide Liquid Chromatography Tandem Mass Spectrometry Analyses." (MCP 2015); 23764502 "Interlaboratory study on differential analysis of protein glycosylation by mass spectrometry: the ABRF glycoprotein research multi-institutional study 2012." (MCP 2013); 16030316 "Comparison of different IMAC techniques used for enrichment of phosphorylated peptides." (J Biomol Tech 2005).
- Also seen, not matching: 17513294 "The Association of Biomolecular Resource Facilities Proteomics Research Group 2006 study: relative protein quantitation." (MCP 2007).
- 23319436 "Interlaboratory studies and initiatives developing standards for proteomics." Ivanov AR, Proteomics 2013 (returned by `ABRF sPRG[Title/Abstract]`). Review; candidate background reference only, needs author check.

### 2018 standard (147 synthetic phosphopeptides)

Search terms, all 0 hits: `Association of Biomolecular Resource Facilities phosphopeptides 147 synthetic`; `phosphopeptide standard 147 synthetic phosphopeptides`; `ABRF[Title/Abstract] AND phosphopeptide[Title/Abstract] AND 2018[dp]`; `ABRF[Title/Abstract] AND phosphoproteomics`; `phosphopeptide synthetic standard ABRF Proteomics Research Group 2018`; `synthetic phosphopeptide reference standard phosphoproteomics interlaboratory`; `ABRF sPRG phosphopeptide enrichment study`.

These searches found no candidate. One unrelated hit (10195453, 1999 peptide synthesis paper) was discarded.

Found on 2026-12-23: PMID 37657519 (row "sPRG2018 standard" above). The sPRG wrote it, and WebFetch reports a data link named "sprg2018 multipathway phosphopeptide standard" on its PMC page. PMID 31969795 says "The 2018 sPRG Study delivered a new heavy-labeled phosphopeptide standard". **The count does not match.** The paper says "we performed the synthesis of 150 phosphopeptides" and "a final 131 phosphopeptide standard". 147 is not in its text. The MassIVE record of this study (MSV000097233) also says 147 for the 2018 standard. Decision: use 131 (Lindsay, 2026-12-23).
