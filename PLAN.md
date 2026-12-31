# PLAN

## Status
- **State:** The data and figures are done, except Fig 6 for sites 01 and 04 (timsTOF). The authors
  have what they need to write. The remaining data will change Fig 6, but Ben does not expect it to
  change the message (Ben, 2026-12-28).
- **Next action:** the steps in "Path to done".
- **Commit and push:** Lindsay can commit, push and merge without Ben's OK for each change (Ben agreed;
  Lindsay, 2026-12-31). Run the blinding check before each push (`AGENTS.md`).
- **Identity and authorship:** private repo `neely/sprg-2022-private`, `TRUTH.md`. Ben decides.

## Goal
Write the sPRG 2022 multi-species standard paper. Target journal: Communications Biology.
Draft in Markdown in `manuscript/`. First we finish the text here. When it is good, we move it to Google
Docs to share it with the authors (Ben, 2026-12-31).

## Path to done (Ben, 2026-12-28)
1. [ ] **Site 04 raw files (Ben).** Three files in the public dataset are damaged:
       `raw/04_timspro_dia_{A,B,C}.d/analysis.tdf_bin`. Do not upload again. The intact copies are in the
       sprg account, folder `/2022 Multi-Species Standard Study/04_fix/` (uploaded and checked
       2026-12-28). To do: email massive@ucsd.edu and ask them to replace the three files. Then update
       `REPRODUCE.md`.
2. [ ] **DIA-NN for sites 01 and 04 (Ben).** Use the version, library, FASTA and settings in
       `data/reanalysis_diann/README.md`. 32 GB of memory was not enough.
       Ben has a computer with more than 100 GB. If 1.8.1 fails there too, see FINDINGS → DIA-NN versions.
3. [ ] **Fig 6.** Add both sites to `SITES` in `fig6_reanalysis.ipynb`, remove the note under the
       figure, blind-verify the new ratios. The Results text, the Fig 6 legend and the Methods now say why the
       sites are out. If the sites go in, change that text and the number of submissions.
4. [x] **Methods check (AI, then Ben).** Done 2026-12-28 (`436319f`). The Methods, Table 1 and the
       Results software list agree with the participants' documents and, where possible, the raw files.
       Open: sites 14 and 41 have no methods text; the msconvert version (below).
5. [ ] **Points check (Lindsay).** Make sure that the three points of the paper are clear
       (`manuscript/04_conclusions.md`, notes at the top).
6. [ ] **Writing (authors).** Replace the AI-written text (list below) and fill the holes
       (`grep -o '\[\[HOLE' manuscript/0*.md`).
7. [ ] **Last checks.** Blind-verify every number in the draft. Make the generative AI declaration match
       the text that stays. Replace `README.md` with a README for the paper.

## AI-written text for the authors to replace
It was made as a proposal. The authors write their own text to the same effect (Ben, 2026-12-28).
The `[DRAFT PROSE]` tag does not mark all of it.
- [x] Abstract: the second paragraph (results). Lindsay rewrote it, 2026-12-28.
- [ ] Introduction: the first sentence, and paragraphs 2 to 4 except the marked outline and
      abstract sentences. NOT TAGGED. Lindsay edited the second and the last paragraph, 2026-12-28.
- [ ] Methods: the paragraph on SRM 1947a (moved from the Conclusions),
      "Participants, organizer data and the two parts" (NOT TAGGED; wording agreed with Ben
      in part), "Participant mass spectrometry acquisition methods" from the LC systems on and "Organizer
      mass spectrometry acquisition" (NOT TAGGED; Ben approved the wording), the EncyclopeDIA settings,
      "Analysis of reported results" and "Reanalysis of raw data" (`[FROM REPO]`), and the generative
      AI declaration.
- [ ] Results: Lindsay revised the stability, method quality, reported results and homology text, 2026-12-28
      to 2026-12-31. Left: the authors confirm that no proposal text stays, then delete the old
      `[DRAFT PROSE]` notes. The organizer table is a placeholder in the Results (Ben, 2026-12-28).
- [ ] Results, reported results: keep or cut the text on single sites (between the "LP note" and "end the
      vignettes" comments)? Ben decides.
- [ ] Results, reanalysis (Fig 6): the text and the legend are written. Update them after step 3.
- [ ] Conclusions: Lindsay revised two paragraphs, 2026-12-30. Left: the "take home" summary (`[[TODO`).

## Smaller open work
- [ ] Run `fig5_homology_saav_helper` and diff `output/fig5_saav_candidates.csv`.
- [ ] Blind-verify the Fig 2, Fig 5 and `supp_ortholog_abundance` numbers.
- [ ] fig3 and `supp_reported_sample_ratios` need a newer matplotlib than 3.9.4. Pin Lindsay's version.
- [ ] Resolve the Table 1 gaps in `tables/README.md`.

## Open questions
**Ben or Lindsay**
- Site 03: which ratios did the site report? Its methods docx and the result file that we use disagree,
  and the human A/C ratios have opposite directions (values: FINDINGS → Ben's drive folder). The text
  says that all 15 submissions have the right direction, so settle this before submission.
  Lindsay (2026-12-29): use the result file. It agrees with the peptide quantities that the site sent.
  Ben to confirm.

**Ben**
- Which data sets are in the final Fig 6? It has 02, 03, 06, 07A, 07B, 09, 14A and 42; 01 and 04 are to come.
  Ben assumed all sites. Not in the search queue: DDA sites 10, 11 and 41, TMT site 12, and site 05.
- Results and Discussion: combined (`STYLE.md`) or separate (`JOURNAL_RULES.md`)?
- Do any of the four participant files that are only in the private repo go to `data/reported/`
  (FINDINGS → Drive-only participant files)?
- The Introduction cites PMID 25545627 for a human, yeast and *E. coli* mix. Its abstract says "mouse,
  yeast, Escherichia coli". Move the citation, or change the sentence?
- What is the exact MassIVE snapshot date to pin? Do this after step 1.
- Does the study FASTA fit SRM 1947a? Expected, not confirmed.

**Brian**
- Sites 08 and 13. Site 08 has 33 runs on MassIVE (June 2026), but no results, methods or Table 1 row.
  Site 13 sent nothing. Who acquired the site 08 runs, and is 13 only an unused ID? The manuscript
  does not mention site 08 until this is settled.
- DIA-window binning figure for the homology section: who builds it?
- Add the "intentionally bad" DIA-window and single-GPF-fraction data, or not?
- Is the ratio compression sentence in the Results correct for label-free data (`manuscript/refs.md`, RatioCompression2013, Collins2017)?

**Lindsay**
- Methods hole: the msconvert version (Fig 6).
- Why do the poster's stability medians differ from the repo's (FINDINGS → Site-42 stability)?
- Stability image in the pptx has two panels titled "Batch 06". Which is which?

**All authors**
- A criterion for "performed well" (Conclusions).
- Number of sample sets: not known. The Methods give the number of people who signed up, 39 (Lindsay, 2026-12-29).
- Generative AI use: each author adds their own, or confirms none (Methods).
- Data and document conflicts (site 03 ratios, site 10 A/B order, supplement version): `README.md`.
- Is the Anal Chem paper the published version of the Doellinger preprint (`manuscript/refs.md`)?

## Outline map (the outline sets what is shown, where and how)
Outline "Figures" list → repo. Source: outline Google Doc, read 2026-12-03. Figure order follows the
repo (FINDINGS → Decisions).
| Outline item | Repo | Status |
|---|---|---|
| Fig 1: sample design, experiment design | `fig1_sample_design` | done (Lindsay, 2026-12-31) |
| Supp S1: participant breakdown, demographics | `supp_participant_demographics` | draft; singleton categories may need merging (blinding) |
| Table 1: participant methods | `tables/Table1_participant_methods.tsv` | done; gaps in `tables/README.md` |
| Fig 2: example blowup of what results should look like | `fig2_single_dataset_example` | done; panel A is a cartoon that shows how to read the plots |
| Fig 3: expected versus observed of reported values | `fig3_expected_vs_observed` | reproduces (15 submissions) |
| Fig 4: summary of reported ratios | `supp_reported_sample_ratios` (S2) | covered |
| Fig 5: [something about reanalysis?] | `fig6_reanalysis` (DIA-NN) | sites 01 and 04 missing |
| Fig 6: human vs bovine homology (and trout) | `fig5_homology` | reproduces |
| (not in outline list) | shared labels (S3), homology overlap (S4), ortholog abundance (S5), stability (S6), albumin chromatograms (S7) | done; the Results do not cite S5 yet |

- Supplementary numbers S1 to S7 are provisional (order of first use in the Results).
- Outline Results says "Reanalysis does not make results exponentially better". Report the Fig 6 result
  against that sentence; do not reframe it.
