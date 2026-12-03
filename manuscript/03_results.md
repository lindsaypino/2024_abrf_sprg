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

A total of 14 labs across 7 countries returned data [[HOLE: define "returned data"; Table 1 has 14 rows including the organizer site and site 05; 10 submissions have reported result files in data/reported/; country count is in the private repo]]. Most participants applied label-free DIA or DDA methods, though the material could be adapted for stable isotope labeling or isobaric tagging. Platforms spanned Thermo Orbitrap Exploris and Fusion Lumos systems and Bruker timsTOF instruments. Data processing software included EncyclopeDIA, Spectronaut, MaxQuant, and other in-house pipelines. A table summarizing participant methods is provided (Table 1; Supplementary Fig. [[HOLE]] participant breakdown; SDRF [[HOLE: validate sPRG2022_participants_sdrf.tsv and add to tables/]]).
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
- Recalculated ratios from reported peptide quant are blind-verified for 10 submissions (07A, 07B, 09, 10A, 10B, 11, 12, 14A, 14B, 41). Sites 01, 02, 03, 04 and 06 have no reported files in the repo yet. [[HOLE]]
- Site 41 reported count data and site 14B reported one significant digit, so their per-peptide medians collapse to fixed values. Site 10 reported scaled values.
- Site 07 human A/C is about 2.6 (expected 15) in both its reported and recalculated values.
- Supplementary Fig. [[HOLE]] (shared peptide labels; Lindsay's notebook) shows peptides that participants labelled "Human" but are shared with bovine by sequence. Placement in the text is open (paper_figures/README.md).

[[HOLE: prose for this subsection; authors]]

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

[[HOLE: prose; authors. Candidate refs in manuscript/refs.md: Searle2018, Searle2020, Baker2024, Doellinger2020 (check)]]

## Homology challenge

The human and bovine species were particularly chosen in order to demonstrate the challenges of homology when rolling peptides into proteins. First, to demonstrate differences in sequence homology for the three species, an *in silico* digestion of the three proteomes was performed and the resulting peptides were compared. Human and cow sequences had higher sequence overlap than with trout (Supplementary Fig. [[HOLE: homology supp, not yet ported from bin/00_picking_species/]]).

Outline plan (bullet, verbatim):
- In silico binning of precursor m/z into DIA window schemes w/ homology counts to show that homology (whether mixed species or some other application?) is the "silent killer" of DIA [[HOLE: Brian's DIA-window binning figure]]

Figures that carry it (repo): Fig. 5 (homology challenge, organizer DIA-NN dataset), Supplementary Fig. [[HOLE]] (ortholog abundance). Both need the organizer DIA-NN output (`42/DIANN_out/`), which is not in the repo yet.

## Stability and homogeneity

Supplementary Fig. [[HOLE]] (`paper_figures/supp_stability_homogeneity.ipynb`; organizer test runs, kept as a supp by Ben's decision). [[HOLE: one or two sentences; numbers are blind-verified in FINDINGS.md]]

## Limitations and challenges not demonstrated by the standard

While the standard captured challenges of background complexity, quantitative scaling, and homologous protein discrimination, certain aspects were not explicitly tested. Post-translational modifications were absent from the design, and sample preparation variability was minimized through centralized digestion and mixing. These remain important sources of error in real-world studies and represent opportunities for future material development.
