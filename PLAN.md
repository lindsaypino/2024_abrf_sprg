# PLAN

## Status
- **State:** Lindsay finished the text on 2026-12-31. All figures and legends are done, except Fig 6 for
  sites 01 and 04 (timsTOF). That data will change Fig 6, but Ben does not expect it to change the
  message (Ben, 2026-12-28).
- **Where the text is:** a Google Doc for the author review (made 2026-12-31; ask Lindsay for access), and
  the same text in `manuscript/`. Copy accepted changes back to `manuscript/`.
- **Next action:** the author review and the steps in "Path to done".
- **Commit and push:** Lindsay can commit, push and merge without Ben's OK for each change (Ben agreed;
  Lindsay, 2026-12-31). Run the blinding check before each push (`AGENTS.md`).
- **Identity and authorship:** private repo `neely/sprg-2022-private`, `TRUTH.md`. Ben decides.

## Goal
Write the sPRG 2022 multi-species standard paper. Target journal: Communications Biology.
The text was finished in `manuscript/` first. Now it goes to the authors in Google Docs (plan: Ben,
2026-12-31).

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
5. [ ] **Points check (Ben).** Make sure that the three points of the paper are clear in the finished text
       (`FINDINGS.md` → Decisions).
6. [ ] **Writing (authors).** Lindsay finished the text (2026-12-31). Left: the list below and the holes
       (`grep -o '\[\[HOLE' manuscript/0*.md`).
7. [ ] **Last checks.** The numbers were recomputed from the data with separate code on 2026-12-31
       (`c7ebf4d`). Not in that check: the instrument settings and gradients (read 2026-12-28), and the
       39 sign-ups. Check again each number that changes in the review. Make the generative AI declaration match
       the text that stays. Replace `README.md` with a README for the paper.
8. [ ] **Public deposits, before submission.** Add the stability library `humancowtrout.dlib` to the public
       dataset with a MassIVE update (Ben). Lindsay uploaded the file to the sprg account on 2026-12-31 (full size,
       3,179,237,376 bytes). Add only this file and the site 04 files: the older
       files in the same account folder show 1 KB, but their public copies are full size (checked 2026-12-31). Submit the
       Skyline folder to Panorama Public (Lindsay; the deposit rule in `AGENTS.md` asks for Ben's OK first),
       and add its link to `data/site42/fmo5_skyline/README.md`.

## AI-written text for the authors to replace
It was made as a proposal. The authors write their own text to the same effect (Ben, 2026-12-28).
The draft tags are removed (`FINDINGS.md` → Decisions), so this list is the record. Checked sentence by
sentence against the git history on 2026-12-31. The AI declaration says "to draft and edit parts"
(Lindsay, 2026-12-31), so it is accurate with this text as it is.
- [ ] Abstract: the second paragraph (results). Lindsay rewrote it, 2026-12-28. Two sentences were drafted
      after that by AI ("Most sets were close", "Using only peptides unique"; `83988b5`).
- [ ] Introduction: the first sentence, and paragraphs 2 to 4 except the outline and
      abstract sentences. Lindsay edited the second and the last paragraph, 2026-12-28.
- [x] Methods: the paragraph on SRM 1947a. Lindsay rewrote it, 2026-12-31.
- [ ] Methods: "Participants, organizer data and the two parts" (wording agreed with Ben
      in part), "Participant mass spectrometry acquisition methods" from the LC systems on and "Organizer
      mass spectrometry acquisition" (Ben approved the wording), the EncyclopeDIA settings,
      "Analysis of reported results" and "Reanalysis of raw data", and the generative
      AI declaration.
- [ ] Results: Lindsay revised the stability, method quality, reported results and homology text, 2026-12-28
      to 2026-12-31. Left: most of the numbers text in
      "Stability and homogeneity" and "Reported results", and the first paragraph of "Homology challenge", are
      still close to the proposal. The organizer table is a
      placeholder in the Results (Ben, 2026-12-28).
- [ ] Results, reported results: keep or cut the text on single sites (the two paragraphs
      from "Specifically, site 06" to "Several other submissions")? Ben decides.
- [ ] Results, reanalysis (Fig 6): the text and the legend are written. Update them after step 3.
- [ ] Conclusions: Lindsay revised two paragraphs and wrote the summary, 2026-12-31. Left: the sentences with
      the counts by size of change (`2ab3556`).

## Smaller open work
- [ ] Run `fig5_homology_saav_helper` and diff `output/fig5_saav_candidates.csv`.
- [ ] Blind-verify the Fig 2 and Fig 5 numbers.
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
- What is the exact MassIVE snapshot date to pin? Do this after step 1.
- Does the study FASTA fit SRM 1947a? Expected, not confirmed.
- Results, reported results: keep the "shared cause" reading of the ratio compression, or cut it?
- Results, homology: which digest settings does the paper state for the overlap? It has up to 2 missed
  cleavages and 6 to 50 residues. The first R code had 0 missed cleavages, 7 to 40 residues and RefSeq.
- Results, design: the sentence "these three proteomes have differing complexity" is not clear. Reword it?
- The −80 °C stability set is not in the text, because no run was found. Confirm.

**Brian**
- Sites 08 and 13. Site 08 has 33 runs on MassIVE (June 2026), but no results, methods or Table 1 row.
  Site 13 sent nothing. Who acquired the site 08 runs, and is 13 only an unused ID? The manuscript
  does not mention site 08 until this is settled.
- DIA-window binning figure for the homology section: who builds it?
- Add the "intentionally bad" DIA-window and single-GPF-fraction data, or not?
- Is the ratio compression sentence in the Results correct for label-free data (`manuscript/refs.md`, RatioCompression2013, Collins2017)?

**Lindsay**
- Methods hole: the msconvert version (Fig 6). It is on the reanalysis computer.

**All authors**
- Competing interests, funding and acknowledgements (`manuscript/07_back_matter.md`). Lindsay's are in.
- Number of sample sets: not known. The Methods give the number of people who signed up, 39 (Lindsay, 2026-12-29).
- Generative AI use: each author adds their own, or confirms none (Methods).
- Data and document conflicts (site 03 ratios, site 10 A/B order, supplement version): `README.md`.

## Outline map (the outline sets what is shown, where and how)
Outline "Figures" list → repo. Source: outline Google Doc, read 2026-12-03. Figure order follows the
repo (FINDINGS → Decisions).
| Outline item | Repo | Status |
|---|---|---|
| Fig 1: sample design, experiment design | `fig1_sample_design` | done (Lindsay, 2026-12-31) |
| Supp S1: participant breakdown, demographics | `supp_participant_demographics` | done; Ben to confirm that the small categories are safe for blinding |
| Table 1: participant methods | `tables/Table1_participant_methods.tsv` | done; gaps in `tables/README.md` |
| Fig 2: example blowup of what results should look like | `fig2_single_dataset_example` | done; panel A is a cartoon that shows how to read the plots |
| Fig 3: expected versus observed of reported values | `fig3_expected_vs_observed` | done; reproduces (15 submissions) |
| Fig 4: summary of reported ratios | `supp_reported_sample_ratios` (S2) | done |
| Fig 5: [something about reanalysis?] | `fig6_reanalysis` (DIA-NN) | done, except sites 01 and 04 |
| Fig 6: human vs bovine homology (and trout) | `fig5_homology` | done; reproduces |
| (not in outline list) | shared labels (S3), homology overlap (S4), stability (S5), albumin chromatograms (S6) | done; ortholog abundance is not in the paper (Lindsay, 2026-12-31), its notebook stays |

- Supplementary numbers are S1 to S6 in `manuscript/06_supplementary.md`. The Results cite S5 first. Renumber
  them in the order of first use at the end, if the journal asks for it.
- Outline Results says "Reanalysis does not make results exponentially better". Report the Fig 6 result
  against that sentence; do not reframe it.
