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

The current state-of-the-art mass spectrometers can achieve high depth of coverage with high dynamic range [[HOLE: ### orders of magnitude, with citation]]. While most participants in this study used label-free methods, these hybrid proteome mixtures do not explicitly require label-free approaches. For example, isobaric labeling like TMT or iTRAQ can be used, with a different channel for each of the samples A/B/C and the quantitative ratios determined from the tag ratios.

## Participant approaches

A total of 14 labs across 7 countries returned data [[HOLE: define "returned data"; Table 1 has 14 rows including the organizer dataset (not a participant: the organizers were not blinded, so it is in the reanalysis only) and site 05; 15 submissions have reported result files in data/reported/; country count is in the private repo]]. Most participants applied label-free DIA or DDA methods, though the material could be adapted for stable isotope labeling or isobaric tagging. Platforms spanned Thermo Orbitrap Exploris and Fusion Lumos systems and Bruker timsTOF instruments. Data processing software included EncyclopeDIA, Spectronaut, MaxQuant, and other in-house pipelines. A table summarizing participant methods is provided (Table 1; Supplementary Fig. [[HOLE]] participant breakdown; SDRF [[HOLE: validate sPRG2022_participants_sdrf.tsv and add to tables/]]).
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

Figures that carry it (repo): Fig. 2 (single-dataset example of what results should look like), Fig. 3 (expected vs observed from each participant's reported peptide quant and species labels), Fig. 4 (ratio density by species), Supplementary Fig. [[HOLE]] (summary of participant-reported ratios).

Facts available for this subsection (FINDINGS.md):
- Recalculated ratios from reported peptide quant are blind-verified for all 15 curated submissions (01, 02, 03, 04, 06, 07A, 07B, 09, 10A, 10B, 11, 12, 14A, 14B, 41).
- Site 41 reported count data and site 14B reported one significant digit, so their per-peptide medians collapse to fixed values. Site 10 reported scaled values.
- Site 07 human A/C is about 2.6 (expected 15) in both its reported and recalculated values.
- Supplementary Fig. [[HOLE]] (shared peptide labels; Lindsay's notebook) shows peptides that participants labelled "Human" but are shared with bovine by sequence. Placement in the text is open (paper_figures/README.md).

<!-- [DRAFT PROSE] below, written by the agent from the outline bullets above. Numbers come only from data/justRatios/reported_sample_ratios.tsv (participant-reported, read as typed), data/justRatios/recalculated_ratios.tsv (blind-verified, FINDINGS.md) and design/expected_ratios.tsv. Qualitative statements about Fig. 3A are read from paper_figures/output/FIG03A_expected_vs_observed_facets.png (Lindsay's render, 15 submissions). Written in the interleaved Results-and-Discussion style; the section layout is still Ben's decision. Denominator: all 15 curated submissions (01, 02, 03, 04, 06, 07A, 07B, 09, 10A, 10B, 11, 12, 14A, 14B, 41); the recalculated values are blind-verified for all 15. -->

[DRAFT PROSE] We first evaluated the results as each participant reported them, because the reported ratio is the answer a laboratory would have given a collaborator, and it reflects every choice in that laboratory's workflow from acquisition through species assignment and summarization. For the 15 curated submissions, the constant trout proteome was reported close to its expected ratio of 1 (A/C 0.98 to 1.16; A/B 0.90 to 1.43; B/C 0.70 to 1.20) [[HOLE: whether this says anything about loading or normalization, given that trout is 50% of every tube; authors]]. The two species that change between samples were a different story: every submission reported the correct direction of change for human and bovine in all three comparisons (15 of 15), but every reported human A/C ratio was below the expected 15 (range 1.12 to 11.65) and every reported bovine A/C ratio was at or above the expected 0.106 (range 0.11 to 0.88), so the errors were not random in direction but consistently compressed toward a ratio of 1 (Supplementary Fig. [[HOLE]], reported ratios). <!-- NOT IN OUTLINE BULLETS: the "shared cause" reading in the next sentence. Ben to keep or cut. -->
Ratio compression of this kind is well described for label-free and isobaric quantification of hybrid proteome samples [[HOLE: citation for ratio compression in hybrid proteome benchmarks; candidates in refs.md: Navarro2016, Kuharev2015, VanPuyvelde2022]], and the consistency of its direction here suggests a shared cause rather than independent laboratory-specific failures, although the reported values alone cannot distinguish between interference from co-eluting peptides, species misassignment, and summarization choices.

To separate the participants' quantitative measurements from their summarization, we recalculated each submission's ratios from its reported peptide quantities as the median of per-peptide ratios, using the participant's own species assignments (Fig. 3B). For 6 of the 15 submissions the recalculated and reported human A/C ratios agree within 1.2-fold (for example, 9.26 reported and 9.26 recalculated for site 12, and 2.59 and 2.60 for site 07), which indicates that the reported ratio follows directly from the reported peptides. For 6 other submissions, however, the reported human A/C ratio is more compressed than the median of the participant's own peptide ratios, by 1.47-fold (site 14A) to 13.8-fold (site 06), and these cases show how much of the final answer can depend on the last step of the analysis. Site 06 reported a human A/C ratio of 1.12, whereas the median of its own peptide ratios is 15.5, close to the expected 15; site 03 reported 2.22 against a peptide median of 14.1 [[HOLE: why these reported ratios are far below the participants' own peptide medians (summarization method, normalization, or a reporting error); authors]]. Site 10 (two instruments, 10A and 10B) reported human A/C ratios of 4.63 and 6.43, whereas the medians of its own peptide ratios give 13.3 and 14.0 [[HOLE: why site 10's reported ratios are lower than its peptide medians; the reported quantities are scaled (normalised to 300 percent), see data/curation.tsv; authors]]. Conversely, the recalculation is not meaningful for every data type: site 41 reported spectral-count-like integers and site 14B reported quantities with one significant digit, so their per-peptide ratios take only a few discrete values and their recalculated medians collapse to fixed numbers (2, 0.5 and 1 for site 41; 20, 0.1 and 1 for site 14B), whereas the ratios these participants reported from the same data (human A/C 9.32 and 11.65) are similar to those of sites 11, 12 and 14A (9.26 to 10.5). For site 02 the recalculated value is lower than the reported one (1.58 against 2.18). We therefore treat the recalculated values as a check on the reported ones, not as a replacement for them.

<!-- NOT IN OUTLINE BULLETS: the site 07 and site 09 paragraph below. Ben to keep or cut. It overlaps Lindsay's shared-labels supp, whose placement is open. -->
Several submissions warrant specific caution. Site 07 reported a human A/C ratio of about 2.6 for both of its workflows (120 and 90 min gradients), far below the expected 15, while its bovine and trout ratios (0.11 to 0.12 and 1.03 to 1.05) were close to expected; because the recalculated value matches, the compression is already present in the peptide quantities the participant reported as human. Plausible explanations include peptides shared between human and bovine proteins being assigned to human, interference from co-eluting bovine peptides, or the participant's software settings for species-specific quantification [[HOLE: Supplementary Fig. (shared peptide labels) addresses the first; its numbers are not yet blind-verified]]. Site 09 reported the most compressed ratios for both changing species (human A/C 1.4, bovine A/C 0.6), and its reporting note states that the participant summed "all the peptide intensity" per species and "did not do any filter for peptides", so peptides shared between human and bovine, which by design report a ratio between the two species' ratios, were not excluded from the species totals. We caution against using either submission as an example of instrument performance, since in both cases the analysis, not the acquisition, may account for most of the error.

Across submissions, Fig. 3A shows three general features of the per-peptide data. First, the absolute abundance scale differs between submissions (the x-axis ranges in Fig. 3A differ widely between submissions), reflecting differences in instruments, software and reporting conventions, so absolute intensities are not comparable between laboratories even when ratios are. Second, the spread of per-peptide ratios narrows with increasing abundance for most submissions, so quantitative accuracy scales with signal, with the exception of saturation at the highest abundances [[HOLE: site 04, per the outline; site 04 files are now in data/reported/; authors to describe from Fig. 3A]]. Third, the spread at a given abundance differs between submissions, with site 12 showing a visibly broad distribution [[HOLE: a spread metric for site 12 and the others, computed and blind-verified, if the authors want a number here]]. Site 10 normalized its peptide quantities to a common scale and site 41 reported counts, so their abundance axes are not comparable with the others (shaded in Fig. 3A).

## Reanalysis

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

[DRAFT PROSE] Method development in quantitative proteomics is often judged by the number of peptides or proteins identified, but the results above show that identification depth and quantitative accuracy are different properties, and that a workflow can excel at one while failing at the other. Every choice that increases sensitivity, such as wider isolation windows, shorter gradients or more permissive library searching, also changes the quality of each measurement, and this trade-off between detection and measurement quality has driven much of the DIA method optimization of the past several years [PMID:30510204] [PMID:32214105] [PMID:38691771] [[HOLE: Doellinger 2020, check PMID:32840101 against the preprint]]. [[HOLE: DIA example of points per peak versus detection (representative of MS1-based LFQ DDA, not spectral counting or TMT); data and figure from the authors]] Precision, usually summarized as a coefficient of variation across replicates, is the most commonly reported quantitative metric, yet a workflow can be precise and still inaccurate if every replicate is biased in the same way, as the consistent compression of the reported ratios above illustrates. A hybrid proteome standard with known ratios makes accuracy measurable directly, so methods can be tuned against the question they are meant to answer rather than against the length of their identification list. [[HOLE: tutorial guide to reading and interpreting the hybrid proteome figures (Fig. 2 and Fig. 3A), per the outline; authors may want this as a box]]

## Homology challenge

The human and bovine species were particularly chosen in order to demonstrate the challenges of homology when rolling peptides into proteins. First, to demonstrate differences in sequence homology for the three species, an *in silico* digestion of the three proteomes was performed and the resulting peptides were compared. Human and cow sequences had higher sequence overlap than with trout (Supplementary Fig. [[HOLE: homology supp, not yet ported from bin/00_picking_species/]]).

Outline plan (bullet, verbatim):
- In silico binning of precursor m/z into DIA window schemes w/ homology counts to show that homology (whether mixed species or some other application?) is the "silent killer" of DIA [[HOLE: Brian's DIA-window binning figure]]

Figures that carry it (repo): Fig. 5 (homology challenge, organizer DIA-NN dataset), Supplementary Fig. [[HOLE]] (ortholog abundance). Both need the organizer DIA-NN output (`42/DIANN_out/`), which is not in the repo yet.

## Stability and homogeneity

Supplementary Fig. [[HOLE]] (`paper_figures/supp_stability_homogeneity.ipynb`; organizer test runs, kept as a supp by Ben's decision). [[HOLE: one or two sentences; numbers are blind-verified in FINDINGS.md]]

## Limitations and challenges not demonstrated by the standard

While the standard captured challenges of background complexity, quantitative scaling, and homologous protein discrimination, certain aspects were not explicitly tested. Post-translational modifications were absent from the design, and sample preparation variability was minimized through centralized digestion and mixing. These remain important sources of error in real-world studies and represent opportunities for future material development.
