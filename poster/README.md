# ASMS 2024 poster (sPRG multi-species standard)

Source file: `2024-06_ASMS_sPRG_poster.pptx`. It is a copy of `/Users/ben/Downloads/2024-6 ASMS sPRG Material.pptx`.
The pptx has one slide. This README was made by reading the slide XML and each embedded image.
The poster PDF is `2024-06_ASMS_sPRG_poster.pdf` (copy of `/Users/ben/Downloads/2024-6 ASMS sPRG Material.pdf`,
SHA-256 `758f9022b1c8c8fdb0419d845cc709dcbbc29b6e9174787505b80c75d529ff08`, one page). It shows the panels that the pptx lacks.

## Title and authors (as on the poster)

The Association of Biomolecular Resource Facilities (ABRF) Proteomics Standards Research Group (sPRG)
**Multi-Species Standard to Assist Quantitative Proteomics**

Josue Baeza(1), Magnus Palmblad(2), Benjamin A. Neely(3), Lindsay K. Pino(4), Brian C. Searle(5),
Susan E. Abbatiello(6), Christopher Ashwood(7), Susan T. Weintraub(8)

1. GSK, Collegeville, Pennsylvania
2. Leiden University Medical Center, Leiden, The Netherlands
3. National Institute of Standards and Technology, Charleston South Carolina
4. Talus Bio, Seattle, Washington
5. The Ohio State University Medical Center, Columbus, Ohio
6. Waters Corporation, Milford, MA
7. Protea Glycosciences Pty Ltd, Wollongong, NSW, Australia
8. The University of Texas Health Science Center at San Antonio, San Antonio, Texas

## Section summary

### Introduction
- The sPRG made earlier standards: "two synthetic peptides in the 2003 standard" and "147 synthetic phosphopeptides in the 2018 standard".
- The new standard uses a multi-species mixture for benchmarking label-free quantification (ref 1).
- It has "three proteome digests (≥ 10 000 proteins per species)" in different ratios.
- The materials are "freeze-dried human, cow, and fish standards from NIST".
- Use: "evaluating systems and quantification workflows".

### Sample preparation
- Human liver, cow liver and lake trout filet from NIST: "RM 8461, SRM 1577c, and SRM 1947, respectively".
- "8 to 12 mg of each" digested with TPCK-treated Worthington trypsin on S-Trap midi columns (ProtiFi).
- Peptides mixed "at defined amounts across three aliquots (A, B, C)" and dried down.
- The poster prints no mixture percentages. The tube picture (`figures/sample_design.png`) shows relative heights only.

### Quality Control Evaluation
- Stability test: aliquots from one batch stored at room temperature and at -20 °C. Both analysed by LC-MS/MS at the same time, in random order.
- Metrics: number of peptides and proteins, and reproducibility of quantification.
- Across-batch test: first batch, last batch and a middle batch, same metrics.

### Participant study
- Sets given out "in person at ASMS 2022, IMSC 20222, or by mail" (the poster text reads "20222").
- Participants used a method of their choice. Species-specific fasta files were given.
- The poster text box ends in mid-sentence: "Participant's results were returned in a structured format ".
- Second text box: "Samples were distributed to 14 research groups across 7 countries."
- Methods table: see below.

### Data processing workflow
- Acquisition and processing are described in Searle et al. 2018 (ref 2) and Searle et al. 2020 (ref 3).
- Step A: species fasta files concatenated, then a Prosit-predicted library made. Converted to `.dlib` with the EncyclopeDIA converter.
- Step B: Thermo raw files converted to mzML with msconvert.
- Step C: GPF files give a chromatogram library (`.elib`) in EncyclopeDIA. Quant DIA files are extracted with it.
- Step D: non-unique peptides are filtered after processing. "Peptides that are unique to a single species is kept."
- Figures: `figures/encyclopedia_workflow.png`, `figures/venn_workflow_inset.png`, `figures/venn_theoretical_overlap.png`.
  Neither Venn image shows counts. The text label under the second one reads "Theoretical sequence overlap".

### Sample testing: quantification accuracy (LFQbench approach)
- Pairwise peptide log2 fold change versus log2 B abundance, coloured by species.
- "Solid line shows the median log2 fold change for each group and the dashed line is the expected log2 fold change".
- Boxplots show the distribution for each comparison and species.
- Numbers printed on `figures/lfqbench_example.png` (read from the image; label colour = species; legend reads BOVIN, HUMAN, TROUT):

| Panel | Human (orange) | Trout (purple) | Bovine (green) |
|-------|----------------|----------------|----------------|
| A v B | 2.408 (overlapped by the trout label, read from a crop) | 1.021 | 0.176 |
| A v C | 10.741 | 1.044 | 0.109 |
| B v C | 4.233 | 1.015 (overlapped by the bovine label, uncertain) | 0.628 |

  The poster text does not say which dataset or site this is. The values look like fold changes (not log2). The poster does not say so.

### Stability and homogeneity
- Text: "some aliquots were reserved and stored in either room temperature or -20 °C for a period of ~6 months".
- Then analysed on "a Thermo Orbitrap Exploris 480". Raw files processed with the workflow above.
- Plot text: three sample batches, two storage conditions. Log2 fold change (A - C) versus log2 B, coloured by species. The non-log2 median fold change is printed per group.
- Embedded image `figures/stability_batches_log2fc_AC.png` has four panels titled "Batch 01", "Batch 11", "Batch 06", "Batch 06". Printed medians (human / trout / bovine, left to right): 8.283 / 1.019 / 0.127; 8.096 / 0.997 / 0.122; 8.11 / 0.995 / 0.123; 7.453 / 1.23 / 0.165.
  The image has no temperature label. The poster text boxes "Room Temperature" and "-20 °C" are separate. Which panel is which condition is not in the pptx. The PDF answers it: the label "Room Temperature" spans the panels "Batch 01", "Batch 11", "Batch 06", and the label "-20 °C" is over the fourth panel, "Batch 06" (read from the PDF rendered at 100 dpi).
- Sample Correlation: "Log2 peptide abundances were normalized by equalizing the medians." Pairwise Spearman correlation across batches and temperatures.
- Poster text box "Mixed peptide ratios" labels the stability plot area.

### Sample mixture results
- "Each participant's self reported results were gathered, cleaned and merged into one data table."
- "The species mixed ratio was calculated for each pairwise comparison."
- "The left panel shows the species ratio using the original, self-reported data. The right panel shows the species ratio after filtering for species-unique peptides."
- Panel labels A, B, C (A v B, B v C, A v C) and species Bovin, Human, Trout. Axis: Log2 Ratio.

### References
1. Navarro, P., Kuharev, J., Gillet, L. et al. A multicenter study benchmarks software tools for label-free proteome quantification. Nat Biotechnol 34, 1130–1136 (2016). https://doi.org/10.1038/nbt.3685
2. Searle, B.C., Pino, L.K., Egertson, J.D. et al. Chromatogram libraries improve peptide detection and quantification by data independent acquisition mass spectrometry. Nat Commun 9, 5128 (2018). https://doi.org/10.1038/s41467-018-07454-w
3. Searle, B.C., Swearingen, K.E., Barnes, C.A. et al. Generating high quality libraries for DIA MS with empirically corrected peptide predictions. Nat Commun 11, 1548 (2020). https://doi.org/10.1038/s41467-020-15346-1

These are quoted from the poster. Not checked against PubMed. Flag for check.

Acknowledgements: "This research was supported in part by the Association of Biomolecular Research Facilities (ABRF)." A NIST disclaimer follows. "Images created with Biorender.com".

## Participant methods table (as on the poster)

| User | MS System | Acquisition method | Quant | Data processing software |
|------|-----------|--------------------|-------|--------------------------|
| 1 | timsTOF HT | DIA | LFQ | Spectronaut v15 |
| 2 | Fusion Lumos | DDA + DIA | LFQ | FragPipe v19, DIANN v1.8 |
| 3 | Fusion | GPF + DIA | LFQ | Walnut v1.12.31 |
| 4 | timsTOF Pro | DDA + DIA | LFQ | FragPipe v19, DIANN v1.8 |
| 6 | Exploris 480 | DIA | LFQ | DIANN v1.8 |
| 7A | QE HF | DDA + DIA | LFQ | Spectronaut Pulsar v16 |
| 7B | QE HF | DDA + DIA (short gradient) | LFQ | Spectronaut Pulsar v16 |
| 9 | QE HF | DDA + DIA | LFQ | DIANN v1.8, MaxQuant |
| 10A | Fusion + FAIMS | DDA | LFQ | Proteome Discoverer v2.5 |
| 10B | QE | DDA | LFQ | Proteome Discoverer v2.5 |
| 11 | QE HF | DDA | LFQ | MetaMorpheus v0.0.320 |
| 12 | Eclipse | DDA | TMT | NA |
| 14A | Fusion Lumos | GPF + DIA | LFQ | EncyclopeDIA |
| 14B | Fusion Lumos | GPF + DIA + Prosit | LFQ | EncyclopeDIA |
| 41 | Exploris 480 | DDA | Spectral Counting | Trans-Proteomic Pipeline v6.1.0 (Comet + PeptideProphet) |

Sites 05 and 42 are not on the poster. Poster table has 15 rows from 12 site numbers.

## Embedded images (`figures/`)

| File | pptx source | What it shows |
|------|-------------|---------------|
| `sample_design.png` | `ppt/media/image3.png` (Picture 14) | Flow chart: human liver, cow liver and whole trout homogenate; denature, reduce, alkylate; frozen lysate storage; trypsin digest; "Combine peptides using defined ratios"; tubes A, B, C. |
| `encyclopedia_workflow.png` | `image5.png` (Picture 31) | Fasta, Prosit library (.dlib), GPF and DIA (.raw to .mzML), EncyclopeDIA, chromatogram library (.elib), filter funnel, peptides. |
| `venn_workflow_inset.png` | `image4.png` (Picture 29) | Venn of Human, Bovin, Trout. Placed in the Data Processing section. No counts. |
| `venn_theoretical_overlap.png` | `image6.png` (Picture 12) | Second Venn of the same three species. Trout circle is larger than in the other Venn. Placed near the bottom left. No counts. |
| `lfqbench_example.png` | `image2.png` (Picture 1763) | LFQbench-style plot, three panels (A v B, A v C, B v C) plus boxplots. |
| `stability_batches_log2fc_AC.png` | `image7.png` (Picture 1760) | Four panels, Batch 01, 11, 06, 06. Log2 fold change (A - C) versus abundance. |
| `logo_abrf.png` | `image1.png` | ABRF logo. It sits in the slide master, not on the slide. The PNG has a transparent background. |

Which Venn is "original" and which is "unique" is not stated in the pptx. Names above follow the placement only.

## What the pptx does not contain as an image

- The Sample Correlation plot (Spearman) is not an embedded image.
- The participant-ratio plots, "Original data" and "Unique peptides" (panels A, B, C), are not embedded images.
- Both appear to be drawn as vector shapes on the slide: the slide XML has 784 "Freeform" shapes and 13 group shapes, with text boxes for axis labels. They cannot be exported as figures from this file. Their data values are not in the pptx.
- The poster PDF (`2024-06_ASMS_sPRG_poster.pdf`) shows both: the Sample Correlation heat map and the "Original data" / "Unique peptides" participant-ratio plots. They are images in the PDF only; no data values come with them.

## Poster to paper figure map

Source: figure index in `paper_figures/README.md`.

| Poster panel | Paper figure or notebook | Note |
|--------------|--------------------------|------|
| Sample design (`sample_design.png`) | Fig 1 "Sample / experiment design" | Index: "schematic (drawn) — no notebook", status "placeholder". |
| Data processing workflow and Venns | No paper equivalent yet | Closest: Fig 6 (EncyclopeDIA reanalysis), "notebook not written yet". Venn: `PLAN.md` lists "Homology supp: port the in-silico overlap from `bin/00_picking_species/`". No notebook yet. |
| LFQbench example (A v B, A v C, B v C, points plus boxplots) | Fig 2, `fig2_single_dataset_example.ipynb` | Same layout in the index text: "faceted by A/B, A/C, B/C" with boxplots. The poster does not name the site. |
| Participant ratios, original data | `supp_reported_sample_ratios.ipynb` (SUPP_reported_ratios) | Index: "the ratios each participant *reported*". |
| Participant ratios, unique peptides | Fig 3, `fig3_expected_vs_observed.ipynb` (FIG03B) | FIG03B is recalculated from `*-pepQuant`. Related: `supp_shared_peptide_labels.ipynb`. |
| Stability and homogeneity plots, sample correlation | No paper equivalent yet | `PLAN.md`: "Stability and homogeneity supp: port `bin/02_Stability_homogeneity/*.R`". Not in the `paper_figures/` index. |
| Participant methods table | Table 1 | See `tables/README.md`. |
| (no poster panel) | Fig 4, Fig 5, Supp ortholog abundance | Not on the poster. |

## Check

Items below come from files. No conclusion is drawn on which side is right.

1. Mixture percentages. `design/mixture_design.tsv` reads: A 50/45/5, B 50/20/30, C 50/3/47 (trout/human/bovine percent). The poster text has no percentages. So no text comparison is possible. Expected ratios from the design: A/C human 45/3 = 15, A/C bovine 5/47, A/B human 45/20. The poster's printed medians (table above) are 10.741 (A v C human), 0.109 (A v C bovine), 2.408 (A v B human), 0.176 (A v B bovine). These are medians, not the design values. Compute design values with `design/expected_ratios.py`, not by hand.
2. Tube colours in `sample_design.png`. Species colours in the same image: human silhouette and box are orange, cow silhouette and box are green, trout silhouette and box are purple. Tube contents, top to bottom:
   - Tube A: small orange band, large green band, purple tip.
   - Tube B: medium orange band, medium green band, purple tip.
   - Tube C: large orange band, small green band, purple tip.
   Read with the species colours, tube A shows more cow than human, and tube C shows more human than cow. The design file has A as 45 human / 5 bovine and C as 3 human / 47 bovine. The two pictures differ in the order of A and C. The task note says the outline asks for the Fig 1 version "with tubes A and C switched". This README does not say which is right. The outline (Google Doc) was not read here.
3. Poster text says "14 research groups across 7 countries". Table 1 has 14 rows. Table 1 has no country column (removed for blinding), so 7 cannot be checked from the files.
4. Poster table has 12 site numbers. Table 1 has 14. Sites 05 and 42 are missing from the poster. See `tables/README.md`.
5. The stability image has two panels titled "Batch 06". The poster text says three batches and two temperatures. Four panels cannot hold 3 x 2 = 6 groups. The PDF shows the same four panels: three batches at room temperature and batch 06 at -20 °C.
6. `PLAN.md` says the pptx lacks the stability panel. The pptx does contain a stability image (`stability_batches_log2fc_AC.png`). The correlation and participant-ratio panels are still missing as images.
7. Poster text typos kept as printed: "IMSC 20222", "Bovin", "Peptides that are unique to a single species is kept".
