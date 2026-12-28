# Reported results: facts to write from

Working list for the authors (2026-12-28). Not manuscript text. Delete when the section is written.
Recomputed from `data/justRatios/` and `design/expected_ratios.tsv`. "Peptide median" = 2^median of
per-peptide log2 ratios, with the participant's own species labels. n = 15 submissions, 12 laboratories.

## 1. What participants reported (Supp. Fig. S2)
- Direction: correct for human and bovine in all three comparisons, 15 of 15.
- Trout (expected 1): A/C 0.98 to 1.16; A/B 0.90 to 1.43; B/C 0.70 to 1.20. Site 01 holds both extremes 1.43 and 0.70.
- Human A/C (expected 15): 1.12 to 11.65, median 4.63. All 15 are low. Five are within 2-fold: 11, 12, 14A, 14B, 41.
- Bovine A/C (expected 0.106): 0.11 to 0.88, median 0.22. All 15 are high. Seven are within 2-fold: 07A, 07B, 10B, 11, 12, 14A, 14B.
- Not every comparison is compressed. Five submissions (01, 07A, 07B, 14A, 14B) go past the expected value for human A/B (2.69 to 2.84; expected 2.25) and bovine B/C (0.49 to 0.62; expected 0.638).

| | 01 | 02 | 03 | 04 | 06 | 07A | 07B | 09 | 10A | 10B | 11 | 12 | 14A | 14B | 41 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Human A/C, reported | 6.70 | 2.18 | 2.22 | 1.48 | 1.12 | 2.59 | 2.60 | 1.40 | 4.63 | 6.43 | 10.5 | 9.26 | 9.63 | 11.65 | 9.32 |
| Human A/C, peptide median | 10.4 | 1.58 | 14.1 | 1.44 | 15.5 | 2.60 | 2.60 | 1.18 | 13.3 | 14.0 | 11.2 | 9.26 | 14.1 | n/a | n/a |
| Human A/C, human-only peptides* | 10.4 | 12.2 | 15.5 | 9.3 | 15.5 | 18.0 | 17.9 | 9.6 | 13.3 | 14.0 | 12.7 | 10.1 | 15.1 | n/a | n/a |

n/a: 14B has one significant digit and 41 has counts, so a peptide median is not valid.

## 2. Why the answers differ
**Cause A: how the peptides were summarized** (good peptide data, low reported ratio)
- Six submissions report a human A/C lower than their own peptide median: 14A (1.5-fold), 01 (1.6), 10B (2.2), 10A (2.9), 03 (6.3), 06 (13.8).
- 01 and 03 divided summed quantities. All nine ratios match. Intense peptides dominate a sum.
- 06: consistent with dividing log2 values instead of subtracting them (each ratio within 3%).
- 10A and 10B: not explained. Their quantities are scaled to 300 percent.

**Cause B: peptides shared by human and bovine were labelled human** (Supp. Fig. S3)
- 02, 04, 07A, 07B and 09. Of their human-labelled peptides with an A/C value, 51 to 74% also occur in bovine.*
- The shared peptides have a median A/C of 1.01 to 1.23 (human+bovine class). They pull the human median to 1.2 to 2.6.
- With human-only peptides the same five give 9.3 to 18.0. The information was in their data.
- 09 wrote that it summed "all the peptide intensity" and "did not do any filter for peptides".

**Together**
- With human-only peptides, all 13 usable submissions give 9.3 to 18.0 (expected 15).* They reported 1.12 to 10.5.

\* Source: stored output of `paper_figures/supp_shared_peptide_labels.ipynb` (Supp. Fig. S3; study-FASTA
digest, rows with an A/C value). The 51 to 74% adds its two classes, "human+bovine" (41 to 44%) and
"all three species" (10 to 30%). `paper_figures/README.md` quotes only the first. A separate recount with
other code, with I and L treated as equal, gives 52 to 75% and 9.5 to 18.0.

## 3. What Fig. 3A shows
- Abundance scales are not comparable between submissions.
- Spread narrows as abundance rises. Trout interquartile range of log2(A/C), lowest to highest fifth: for example 0.73 to 0.16 (14A), 1.07 to 0.22 (07A). In 09 it is nearly flat (0.45 to 0.36).
- Site 12 (TMT): narrow, not broad. The outline lists "spread in site 12"; trout spread is the narrowest of 13. A narrow spread is not an accurate ratio: human A/C is 9.26.
- 10: scaled quantities. 41: counts. Their abundance axes cannot be compared (shaded).
- 02, 04, 07A, 07B and 09 show a second group of human peptides near a ratio of 1 (cause B).

## 4. Check before you write
- The AI draft says that site 09 is the most compressed for both species. Wrong: site 06 is (1.12 and 0.88).
- The AI draft calls the errors "consistently compressed". True for A/C only (section 1).
- Saturation at site 04 (outline): not clear in A/C. The human-only median still rises toward 15 at the highest abundance. Whoever saw it must say where.
- Is ratio compression "well described" for label-free data? Brian. Causes A and B may explain most of it without that claim.
- What counts as "performed well"? Within 2-fold gives 5 of 15 (human) and 7 of 15 (bovine), as an example only.
