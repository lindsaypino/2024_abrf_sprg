<!--
DRAFT NOTES (delete before submission)
- Source: outline RESULTS. Prose paragraphs are kept nearly verbatim; edits are listed in notes.
- Where the outline has only bullets, the bullets are kept as the plan for that subsection, with the repo figure that carries it. No prose is invented there: Ben, Lindsay and Brian write those parts.
- Two views of the data (AGENTS.md): REPORTED = each participant's own analysis; REANALYSIS = organizers' best-practice processing of the raw files.
- Figure numbers follow the repo (Lindsay and Brian): Fig 1 design, Fig 2 single-dataset example, Fig 3 expected vs observed (reported), Fig 4 ratio density, Fig 5 homology, Fig 6 reanalysis. The outline's figure list maps to these in PLAN.md.
- Section layout (combined Results and Discussion vs separate) is still Ben's decision.
-->

# Results

## Design and intended challenges

The new multispecies standard combines human liver (*Homo sapiens*), Michigan Lake trout (*Salvelinus namaycush*), and cow liver (*Bos taurus*) tissue samples at three distinct ratios (Fig. 1). The three species were selected with the intent to address several challenges in addition to the typical peptide/protein detection numbers, quantitative precision, and quantitative accuracy. First, whereas many approaches call for human/yeast/*E. coli* mixtures, these three proteomes have differing complexity; all three proteomes in this proposed mixture are high complexity. Further, to better test protein parsimony approaches, we sought two proteomes that have high sequence homology (human and bovine liver). In particular, the bovine proteome provides a valuable matrix for testing antibody-based proteomics readouts, as cell lines cultured in FBS are a potential problem for Olink/SomaScan approaches. Second, the sample mixtures were selected to provide wide species ratios (1.57 to 15 fold change) and large dynamic range. This new multispecies sample will provide the mass spectrometry instrument and software development community with a standardized sample to assess peptide and protein detection accuracy and quantitative accuracy. The sequence homology between human, cow and trout provide a benchmark for software developers to benchmark protein roll-up methods.
<!-- Edits: "1.56 - 15" -> "1.57 to 15" (1/0.6383 = 1.567; design/expected_ratios.tsv). Species names capitalized. The FBS sentence is also in the Introduction; keep it in one place. "whereas many approaches call for human/yeast/E. coli mixtures, these three proteomes have differing complexity" reads as if "these three" = ours; Ben to reword. -->

The current state-of-the-art mass spectrometers can achieve high depth of coverage with high dynamic range; in a recent multicenter benchmark of label-free quantification, the identified proteins of each species spanned about four orders of magnitude, and human plasma proteins measured by DIA spanned six [PMID:41038884]. While most participants in this study used label-free methods, these hybrid proteome mixtures do not explicitly require label-free approaches. For example, isobaric labeling like TMT or iTRAQ can be used, with a different channel for each of the samples A/B/C and the quantitative ratios determined from the tag ratios.

## Participant approaches

Thirteen laboratories returned data, and twelve laboratories reported 15 sets of species ratios (hereafter, submissions; see Methods). One further laboratory deposited raw data without reported ratios. Most participants applied label-free DIA or DDA methods, though the material could be adapted for stable isotope labeling or isobaric tagging. Platforms spanned Thermo Orbitrap Exploris and Fusion Lumos systems and Bruker timsTOF instruments. Data processing software included EncyclopeDIA, Spectronaut, MaxQuant, and other in-house pipelines. A table summarizing participant methods is provided (Table 1; Supplementary Fig. [[HOLE]] participant breakdown; SDRF in `tables/sPRG2022_participants_sdrf.tsv`).
<!-- Counts (Ben, 2026-12-28): replaces the outline's "14 labs across 7 countries returned data". 14 was the number of Table 1 rows (13 participating laboratories and the organizer data). -->
<!-- Edits: the Drive links were replaced with Table 1 and the demographics supp (paper_figures/supp_participant_demographics.ipynb). This paragraph overlaps Methods "Participant mass spectrometry acquisition methods"; keep one. -->

## Reported results

Outline plan (bullets, verbatim):
- Analysis of reported peptide IDs and quant
  - Expected v observed ratios
- Reanalysis does not make results exponentially better
- descriptions/observations from the Figure
  - Absolute reported intensity different across instruments, softwares
  - Quant accuracy scaling with intensity (except for saturation, such as seen on Site 4)
  - Spread in site 12
  - 10: scaled quant
  - 41: count data

Figures that carry it (repo): Fig. 2 (single-dataset example of what results should look like), Fig. 3 (expected vs observed from each participant's reported peptide quant and species labels), Fig. 4 (ratio density by species), Supplementary Fig. S2 (summary of participant-reported ratios).

Facts available for this subsection (FINDINGS.md):
- Recalculated ratios from reported peptide quant are blind-verified for all 15 curated submissions (01, 02, 03, 04, 06, 07A, 07B, 09, 10A, 10B, 11, 12, 14A, 14B, 41).
- Site 41 reported count data and site 14B reported one significant digit, so their per-peptide medians collapse to fixed values. Site 10 reported scaled values.
- Site 07 human A/C is about 2.6 (expected 15) in both its reported and recalculated values.
- Supplementary Fig. S3 (shared peptide labels; Lindsay's notebook) shows peptides that participants labelled "Human" but are shared with bovine by sequence. Placement in the text is open (paper_figures/README.md).

<!-- [DRAFT PROSE] below, written by the agent from the outline bullets above. Numbers come only from data/justRatios/reported_sample_ratios.tsv (participant-reported, read as typed), data/justRatios/recalculated_ratios.tsv (blind-verified, FINDINGS.md) and design/expected_ratios.tsv. Qualitative statements about Fig. 3A are read from paper_figures/output/FIG03A_expected_vs_observed_facets.png (Lindsay's render, 15 submissions). Written in the interleaved Results-and-Discussion style; the section layout is still Ben's decision. Denominator: all 15 curated submissions (01, 02, 03, 04, 06, 07A, 07B, 09, 10A, 10B, 11, 12, 14A, 14B, 41); the recalculated values are blind-verified for all 15. -->

[DRAFT PROSE] We first evaluated the results as each participant reported them, because the reported ratio is the answer a laboratory would have given a collaborator, and it reflects every choice in that laboratory's workflow from acquisition through species assignment and summarization. For the 15 submissions, the constant trout proteome was reported close to its expected ratio of 1 (A/C 0.98 to 1.16; A/B 0.90 to 1.43; B/C 0.70 to 1.20) [[HOLE: whether this says anything about loading or normalization, given that trout is 50% of every tube; authors]]. The two species that change between samples were a different story: every submission reported the correct direction of change for human and bovine in all three comparisons (15 of 15), but every reported human A/C ratio was below the expected 15 (range 1.12 to 11.65) and every reported bovine A/C ratio was at or above the expected 0.106 (range 0.11 to 0.88), so the A/C errors were not random in direction but compressed toward a ratio of 1 (Supplementary Fig. S2). <!-- NOT IN OUTLINE BULLETS: the "shared cause" reading in the next sentence. Ben to keep or cut. -->
Ratio compression of this kind is well described for label-free and isobaric quantification of hybrid proteome samples [PMID:38243904] [PMID:23768245] [[HOLE: Brian to review this claim. PMID:38243904 supports it for label-free data, but the abstract of PMID:23768245 says "Label-free quantification strategies do not suffer from such an accuracy bias"]], and the consistency of its direction here suggests a shared cause rather than independent laboratory-specific failures, although the reported values alone cannot distinguish between interference from co-eluting peptides, species misassignment, and summarization choices.

To separate the participants' quantitative measurements from their summarization, we recalculated each submission's ratios from its reported peptide quantities as the median of per-peptide ratios, using the participant's own species assignments (Fig. 3B). For 6 of the 15 submissions the recalculated and reported human A/C ratios agree within 1.2-fold (for example, 9.26 reported and 9.26 recalculated for site 12, and 2.59 and 2.60 for site 07), which indicates that the reported ratio follows directly from the reported peptides. For 6 other submissions, however, the reported human A/C ratio is more compressed than the median of the participant's own peptide ratios, by 1.47-fold (site 14A) to 13.8-fold (site 06), and these cases show how much of the final answer can depend on the last step of the analysis. Site 06 reported a human A/C ratio of 1.12, whereas the median of its own peptide ratios is 15.5, close to the expected 15; site 03 reported 2.22 against a peptide median of 14.1. For site 03 the summarization explains the difference: all nine of its reported ratios equal the ratio of the summed peptide quantities in the two samples, a summary dominated by the most intense peptides, whereas a median weights every peptide equally. Site 01 summarized its peptides in the same way (6.70 reported against a peptide median of 10.4). For site 06, whose quantities were on a log2 scale, each reported ratio lies within 3% of the ratio of the mean log2 values, which is consistent with log2 quantities having been divided rather than subtracted. The participant's methods text states that intensities "were divided" between samples and does not mention a log scale, and no summary of the linear quantities that we tested reproduces the reported ratios. Site 10 (two instruments, 10A and 10B) reported human A/C ratios of 4.63 and 6.43, whereas the medians of its own peptide ratios give 13.3 and 14.0. Conversely, the recalculation is not meaningful for every data type: site 41 reported spectral-count-like integers and site 14B reported quantities with one significant digit, so their per-peptide ratios take only a few discrete values and their recalculated medians collapse to fixed numbers (2, 0.5 and 1 for site 41; 20, 0.1 and 1 for site 14B), whereas the ratios these participants reported from the same data (human A/C 9.32 and 11.65) are similar to those of sites 11, 12 and 14A (9.26 to 10.5). For site 02 the recalculated value is lower than the reported one (1.58 against 2.18). We therefore treat the recalculated values as a check on the reported ones, not as a replacement for them.

<!-- NOT IN OUTLINE BULLETS: the site 07 and site 09 paragraph below. Ben to keep or cut. It overlaps Lindsay's shared-labels supp, whose placement is open. -->
Several submissions warrant specific caution. Site 07 reported a human A/C ratio of about 2.6 for both of its workflows (120 and 90 min gradients), far below the expected 15, while its bovine and trout ratios (0.11 to 0.12 and 1.03 to 1.05) were close to expected; because the recalculated value matches, the compression is already present in the peptide quantities the participant reported as human. Site 09 reported strongly compressed ratios for both changing species (human A/C 1.4, bovine A/C 0.6), and its reporting note states that the participant summed "all the peptide intensity" per species and "did not do any filter for peptides", so peptides shared between human and bovine, which by design report a ratio between the two species' ratios, were not excluded from the species totals. We caution against using either submission as an example of instrument performance.

Across submissions, Fig. 3A shows three general features of the per-peptide data. First, the absolute abundance scale differs between submissions (the x-axis ranges in Fig. 3A differ widely between submissions), reflecting differences in instruments, software and reporting conventions, so absolute intensities are not comparable between laboratories even when ratios are. Second, the spread of per-peptide ratios narrows with increasing abundance for most submissions, so quantitative accuracy scales with signal, with the exception of saturation at the highest abundances [[HOLE: "saturation" (site 04, per the outline) needs evidence or clarification; authors]]. Third, the spread at a given abundance differs between submissions, and a narrow spread does not guarantee an accurate ratio. Site 12, which used TMT labeling, showed one of the narrowest distributions of per-peptide ratios, although its median human A/C (9.26) was still below the design value of 15. Site 10 normalized its peptide quantities to a common scale and site 41 reported counts, so their abundance axes are not comparable with the others (shaded in Fig. 3A).

## Reanalysis

<!-- Scope (Ben, 2026-12-28): the reanalysis can use all deposited A/B/C raw data, with or without reported ratios. The site-42 homogeneity and stability runs are excluded. -->

Outline plan: "Reanalysis does not make results exponentially better." Outline figure list: "Main Figure 5: [something about reanalysis?]" (repo Fig. 6).

Status: the EncyclopeDIA reanalysis of the raw files is not run (paper_figures/README.md queue: 52 files, 10 reports). Brian owns the run; outputs go to `data/reanalysis/` (its README lists what is needed). [[HOLE: Brian: results and prose after the run]]

## What makes a proteomics method good

Outline plan (bullets, verbatim):
- The trade-off between sensitivity and quality of measurements
  - DIA example of PPP v detection (is representative of MS1-based LFQ DDA, not SC or TMT)
- How to tune methods beyond "how many IDs can I get" and this std enables this (precision v accuracy; CVs suck :-)
  - ref those early DIA method optimization papers (c2018-2022)
- Tutorial "guide" to reading and interpreting the hybrid proteome figures

<!-- [DRAFT PROSE] below, written by the agent from the outline bullets. Framing only: the PPP-versus-detection example data is not in the repo. -->

[DRAFT PROSE] Method development in quantitative proteomics is often judged by the number of peptides or proteins identified, but the results above show that identification depth and quantitative accuracy are different properties, and that a workflow can excel at one while failing at the other. Every choice that increases sensitivity, such as wider isolation windows, shorter gradients or more permissive library searching, also changes the quality of each measurement, and this trade-off between detection and measurement quality has driven much of the DIA method optimization of the past several years [PMID:30510204] [PMID:32214105] [PMID:38691771] [PMID:32840101]. [[HOLE: DIA example of points per peak versus detection (representative of MS1-based LFQ DDA, not spectral counting or TMT); data and figure from the authors]] Precision, usually summarized as a coefficient of variation across replicates, is the most commonly reported quantitative metric, yet a workflow can be precise and still inaccurate if every replicate is biased in the same way, as the consistent compression of the reported ratios above illustrates. A hybrid proteome standard with known ratios makes accuracy measurable directly, so methods can be tuned against the question they are meant to answer rather than against the length of their identification list. [[HOLE: tutorial guide to reading and interpreting the hybrid proteome figures (Fig. 2 and Fig. 3A), per the outline; authors may want this as a box]]

## Homology challenge

The human and bovine species were particularly chosen in order to demonstrate the challenges of homology when rolling peptides into proteins. First, to demonstrate differences in sequence homology for the three species, an *in silico* digestion of the three proteomes was performed and the resulting peptides were compared. Human and cow sequences had higher sequence overlap than with trout (Supplementary Fig. S4; `paper_figures/supp_homology_overlap.ipynb`). [DRAFT PROSE] Of the unique tryptic peptides predicted from the study FASTA (up to 2 missed cleavages, 6 to 50 residues), 888,100 occur in both human (2,528,038 in total) and bovine (2,527,417), whereas only 147,303 occur in both human and trout and 143,835 in both bovine and trout (trout 2,754,261 in total); 134,334 occur in all three species.
<!-- [DRAFT PROSE] numbers are blind-verified (FINDINGS.md "In-silico homology overlap"). Digest settings follow supp_shared_peptide_labels.ipynb and Fig 5; the original R code used 0 missed cleavages, length 7-40 and RefSeq. Ben to confirm which settings the paper states. -->

Outline plan (bullet, verbatim):
- In silico binning of precursor m/z into DIA window schemes w/ homology counts to show that homology (whether mixed species or some other application?) is the "silent killer" of DIA [[HOLE: Brian's DIA-window binning figure]]

Figures that carry it (repo): Fig. 5 (homology challenge, organizer DIA-NN dataset), Supplementary Fig. S5 (ortholog abundance). Both run from the organizer DIA-NN output in `data/site42/DIANN_out/`.

## Stability and homogeneity

Supplementary Fig. S6 (`paper_figures/supp_stability_homogeneity.ipynb`; organizer test runs, kept as a supp by Ben's decision).

<!-- [DRAFT PROSE] below. Numbers: FINDINGS.md "Site-42 stability and homogeneity" (blind-verified, 45 of 45 cells); ratios are 2^median log2 of species-unique peptides by study-FASTA digest. Condition meanings confirmed by Lindsay (2026-12-22): RT = room temperature, neg20 = −20 °C; duration from the poster. NOT IN OUTLINE BULLETS: the outline has a Methods paragraph on stability but no Results bullet; Ben to keep or move. -->
[DRAFT PROSE] To check that the material itself was consistent, we compared matched A, B and C aliquots from three production batches (01, 06 and 11), stored at room temperature for about 6 months and searched together with EncyclopeDIA. The three batches gave nearly identical species ratios: human A/C 8.13, 7.95 and 7.93, bovine A/C 0.127, 0.124 and 0.122, and trout A/C 1.02, 0.99 and 1.00 (medians of about 4,800 human, 4,700 bovine and 3,200 trout species-unique peptides per batch), so batch-to-batch differences were small compared with the differences between participants described above. The batch 06 set stored at −20 °C differed from the room-temperature batches for bovine and trout (bovine A/C 0.165, trout A/C 1.22), and we cannot tell from these runs alone whether this reflects storage, a separate acquisition batch, or instrument drift [[HOLE: Lindsay]]. Human A/C was well below the expected 15 in all of these EncyclopeDIA results, which the next paragraphs trace largely to the set of peptides included in the median.

<!-- [DRAFT PROSE] below: design value next to the organizer measurements, by dataset and search. Source: FINDINGS.md "Site-42 stability and homogeneity" (blind-verified, incl. the comparison of the two searches, 2026-12-28). DIA-NN row: data/site42/DIANN_out/report.pr_matrix.tsv. Participant medians: data/justRatios/recalculated_ratios.tsv (human A/C: 03 14.1, 06 15.5, 10A 13.3, 10B 14.0, 14A 14.1; 14B is left out because its quantities have one significant digit). Distribution shape: read by eye from SUPP_stability_homogeneity.png, panel D. NOT IN OUTLINE BULLETS: The expected value of 15 is settled (FINDINGS.md, Decisions). Open: keep this passage and table here, or move them to the supplement with Fig. S6. -->
[DRAFT PROSE] Throughout this paper, "expected" means the ratio set by the mixture design, and the organizer measurements are reported next to it rather than in place of it (table below; medians of per-peptide A/C ratios, species-unique peptides).

| Organizer dataset | Search | Human A/C | Bovine A/C | Trout A/C |
|---|---|---|---|---|
| Mixture design (expected) | none | 15 | 0.106 | 1 |
| Batches 01, 06, 11, room temperature | EncyclopeDIA | 8.13, 7.95, 7.93 | 0.127, 0.124, 0.122 | 1.02, 0.99, 1.00 |
| Batch 06, −20 °C | EncyclopeDIA | 7.32 | 0.165 | 1.22 |
| Initial runs | EncyclopeDIA | 7.14 | 0.131 | 1.02 |
| Initial runs (the same three files) | DIA-NN | 14.0 | 0.104 | 1.00 |

The two searches of the initial runs give human A/C ratios of 7.14 and 14.0, so the lower value reflects the processing and not only the mixture. The searches differ mainly in which peptides they quantify: EncyclopeDIA gave a human A/C ratio for 4,810 species-unique peptides and DIA-NN for 1,503, because 3,391 of the 4,894 human peptides that DIA-NN quantified in sample A had no value in sample C, where human is 3% of the mixture. For the peptides that DIA-NN quantified in both samples, the EncyclopeDIA values also lie close to the design (human A/C 13.2 in the initial runs and 14.5 to 14.8 in the three room-temperature batches), whereas the remaining peptides give 4.6 and 5.2 to 5.6. The most common human A/C ratio in the EncyclopeDIA data is also close to the design value (Supplementary Fig. S6, panel D), and the peptide medians of five submissions from four participating sites (03, 06, 10A, 10B and 14A) fall between 13.3 and 15.5. Together these observations agree with the design ratio of 15, but they are not an independent determination of the peptide amounts in the tubes.

## Limitations and challenges not demonstrated by the standard

While the standard captured challenges of background complexity, quantitative scaling, and homologous protein discrimination, certain aspects were not explicitly tested. Post-translational modifications were absent from the design, and sample preparation variability was minimized through centralized digestion and mixing. These remain important sources of error in real-world studies and represent opportunities for future material development.
