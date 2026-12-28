# PLAN

## Status
- **State:** Work is on `main` (public), except the open pull requests. The 15 submissions are in `data/reported/`;
  justRatios, Figs 2–5 and three supps reproduce Lindsay's outputs. Fig 1 and the supps are done
  as drafts. Fig 6 has a figure and notebook (Lindsay, DIA-NN); sites 01 and 04 are not reanalyzed
  yet (Part A). The terms and counts for participants are settled (FINDINGS → Decisions).
  Most `manuscript/` sections have text, but much of it is AI-written proposal text (Part B, list).
  29 HOLE markers remain (`grep -o '\[\[HOLE' manuscript/0*.md`). `REPRODUCE.md` maps every
  paper input to its location. The README "Manuscript status" section is the working plan.
- **Data:** all inputs are in the repo, the private repo or on MassIVE. The SDRF is in `tables/`.
  `report.tsv.gz` is in `data/site42/DIANN_out/` and its checksums match. The site-42 runs are on
  public MassIVE. Per-site status: `data/site_status.tsv`. No more files go to MassIVE
  (FINDINGS → Decisions).
- **Identity and authorship:** in the private repo `neely/sprg-2022-private`
  (`ignoreSprgData/confidential/TRUTH.md`). Ben decides authorship and the open conflicts there.
- **Next action:** The authors decide on the AI-written text (Part B). Lindsay updates PR #8 to
  the settled expected ratio (15; FINDINGS → Decisions). Brian answers on sites 08 and 13. Then:
  reanalyze sites 01 and 04 (Part A, reminder), run the SAAV helper (Part A), chase the methods of sites 14 and 41, and put
  the site-12 note into the supplement. Settle the README "Unresolved conflicts".
- **Push:** Ben has push access. Push to `main` after the blinding grep.

## Goal
Write the sPRG 2022 multi-species standard paper. Target journal: Communications Biology.
Draft in Markdown in `manuscript/` on `main`. Export to Word or Google Docs
for co-author rounds.

## Part −1: protocol
- [x] `AGENTS.md`, `PLAN.md`, `FINDINGS.md`, `JOURNAL.md`
- [x] `design/mixture_design.tsv` and `design/expected_ratios.py` (tripwire source)

## Part 0: ASMS 2024 poster
- [x] `poster/README.md` and `poster/figures/`
- [x] Get the poster PDF from Ben: `poster/2024-06_ASMS_sPRG_poster.pdf`.

## Part A: data
- [x] MassIVE manifest (path, size): `ignoreSprgData/manifest/`.
- [x] Get the site-42 DIA-NN output `42/DIANN_out/`: Lindsay added the files under 5 MB in
      `data/site42/DIANN_out/` (merged to `main`).
- [x] Get `report.tsv.gz` from Lindsay. Size and SHA-256 match `data/site42/README.md`.
- [ ] Run `fig5_homology_saav_helper` and diff `output/fig5_saav_candidates.csv`.
- [x] Download the study FASTA from MassIVE `search/` (`tools/fetch_fasta.py`, checksum-checked).
- [x] Replace the hard-coded `D:/` paths (`SPRG_DATA_DIR`). Add `requirements.txt`.
- [ ] Verify-regenerate Figs 2–5 and the supps. Figs 2–5 and three supps reproduce Lindsay's outputs (FINDINGS → Notebook verify-regenerate); `fig5_homology_saav_helper` is not run yet.
- [ ] Blind-verify the Fig 2, Fig 5 and `supp_ortholog_abundance` numbers (reproduced with
      Lindsay's code, not yet independently recomputed).
- [x] Fig 6 reanalysis with DIA-NN: `paper_figures/fig6_reanalysis.ipynb`, data in
      `data/reanalysis_diann/`. Ratios blind-verified (FINDINGS → Fig 6 DIA-NN reanalysis).
- [ ] **REMINDER: sites 01 and 04 are not reanalyzed.** They are the two timsTOF submissions. The
      searches needed more memory than the computer had. Run them on a computer with more memory
      (64 GB is an estimate). Use the same DIA-NN version, library and FASTA. For site 04 use intact
      raw files: the copies on MassIVE have damaged blocks (FINDINGS → Fig 6 DIA-NN reanalysis).
      Then add both sites to `SITES` in the notebook and remove the note under the figure. If they
      stay out, the legend and the Methods must say why.
- [ ] Change the Methods text on the reanalysis. It still describes EncyclopeDIA.
- [x] Stability and homogeneity supp: `paper_figures/supp_stability_homogeneity.ipynb`.
- [x] Blind-verify the site-42 stability medians (study-FASTA labels; FINDINGS → Site-42 stability).
- [x] Ask Lindsay: what `neg20` is; is there a −80 °C set? (FINDINGS → Site-42 stability.)
- [x] The "initial" exploris480 runs: made to see how mixing and storage went (Ben, 2026-12-28).
- [x] Ask Lindsay: were PRTC or 7x5 peptides added to the mixes? No (FINDINGS → Participant instructions).
- [x] Homology supp: `paper_figures/supp_homology_overlap.ipynb` (study FASTA; counts blind-verified).
- [x] Table 1 copied to `tables/`.
- [ ] Resolve the Table 1 gaps listed in `tables/README.md`.
- [x] Rebuild justRatios in the repo (`data/`, `scripts/build_just_ratios.py`); blind-verified.
- [x] Add the reported files for sites 01, 02, 03, 04, 06 (Lindsay, PR #3; unredacted questions in the private repo). Rebuilt, blind-verified, counts updated in `manuscript/`.
- [x] Point the participant-file notebooks (fig3, fig4, two supps) at `data/reported/` (`SPRG_DATA_DIR`).
- [x] FASTA path: `tools/fetch_fasta.py` gets the FASTA from public MassIVE and checks the
      SHA-256. `supp_shared_peptide_labels` finds it (`SPRG_FASTA` or fallbacks).
- [x] Re-run `supp_shared_peptide_labels` with the default paths (no symlink folder).
- [ ] fig3 and `supp_reported_sample_ratios` need a newer matplotlib than 3.9.4 (see
      `paper_figures/requirements.txt`). Get Lindsay's version and pin it.
- [x] Deposit the organizer raw files (site-42 A/B/C and stability runs) on MassIVE (update of 2026-12-03; map in `REPRODUCE.md`).
- [x] MassIVE: remove the 7 unredacted identity files listed in `REPRODUCE.md` (FINDINGS → Data provenance).
- [x] Validate the SDRF and add it to `tables/` (from Lindsay's Drive; checks in `tables/README.md`).
- [x] Re-render `supp_participant_demographics.ipynb` for the 13 participating laboratories (stored
      outputs refreshed).

## Part B: manuscript
- [x] `manuscript/STYLE.md` (Ben's style guide)
- [x] `manuscript/JOURNAL_RULES.md` (Communications Biology guidelines, quoted)
- [x] `manuscript/refs.md` (PMIDs with quoted PubMed titles; HOLEs listed in the file)
- [ ] Section layout: STYLE.md wants combined Results and Discussion; Communications Biology
      lists separate sections (see `manuscript/JOURNAL_RULES.md`). Ben decides.
- [ ] Draft sections. Done: Introduction, Methods (outline prose), Results (outline prose + draft prose for Reported results and method quality), Conclusions (draft prose). Open: Reanalysis.
- [ ] AI-written text: use it or not? It was made as a proposal. Ben's intent (2026-12-28): the
      authors write their own text to the same effect. Authors confirm, then replace it. The
      `[DRAFT PROSE]` tag does not mark all of it. The list (from the notes in each file):
      - [ ] Abstract: the second paragraph (results).
      - [ ] Introduction: the first sentence, and paragraphs 2 to 4 except the marked outline and
            abstract sentences. NOT TAGGED.
      - [ ] Methods: "Participants, organizer data and the two parts" (NOT TAGGED; wording agreed
            with Ben in part), the EncyclopeDIA settings, "Analysis of reported results" and
            "Reanalysis of raw data" (`[FROM REPO]`), and the generative AI declaration.
      - [ ] Results, reported results: all five paragraphs. Only the first is tagged.
      - [ ] Results: method quality; homology from the tag on; stability.
      - [ ] Conclusions: all three paragraphs. The second is not tagged.
      - [ ] Then make the generative AI declaration in Methods match what stays.
- [ ] Blind verifier checks every number in the draft
- [x] Holes list by owner (README "To do"; HOLE markers in `manuscript/`)
- [x] Big-picture review of the manuscript against the repo (README "Manuscript status").
- [ ] Final step: clean up the repo and replace `README.md` with a README for the paper
      (what the paper is, data, how to reproduce each figure). Move the working plan out of it.

## Outline map (the outline sets what is shown, where and how)
Outline "Figures" list → repo. Source: outline Google Doc, read 2026-12-03.
| Outline item | Repo | Status |
|---|---|---|
| Fig 1: sample design, experiment design | `fig1_sample_design` | draft; tube A/C order agrees with the design table and the data |
| Supp: participant breakdown, demographics | `supp_participant_demographics` | draft; singleton categories may need merging (blinding) |
| Table 1: participant methods | `tables/Table1_participant_methods.tsv` | done; gaps in `tables/README.md` |
| Fig 2: example blowup of what results should look like | `fig2_single_dataset_example` | reproduces from `data/site42/DIANN_out/` |
| Fig 3: expected versus observed of reported values | `fig3_expected_vs_observed` (participant labels and quant) | reproduces (15 submissions) |
| Fig 4: summary of reported ratios | `supp_reported_sample_ratios` (a supp in the repo) | covered |
| Fig 5: [something about reanalysis?] | `fig6_reanalysis` in repo (DIA-NN) | done without sites 01 and 04; EncyclopeDIA run not done (Brian; slot `data/reanalysis/`) |
| Fig 6: human vs bovine homology (and trout) | `fig5_homology` in repo | reproduces from `data/site42/DIANN_out/` |
| (not in outline list) | `supp_shared_peptide_labels`, `supp_ortholog_abundance`, `supp_stability_homogeneity` | supps; stability kept by Ben's decision |

- Figure order follows the repo (FINDINGS → Decisions). Every outline item exists; Fig 1 and the
  demographics supp are drafts.
- Outline Results says "Reanalysis does not make results exponentially better". The Fig 6
  reanalysis result must be reported against that sentence; do not reframe it.

## Open questions
- **Sites 08 and 13: participant data or only "data"? (Ask Brian.)** Site 08 has 33 runs (June
  2026) on public MassIVE (`REPRODUCE.md`), but no results, no methods and no Table 1 row. No
  figure uses the runs. Site 13 sent nothing. Ask: who acquired the site 08 runs, how many data
  sets are they, and is site 13 only an unused ID? Proposed rule (Ben): a site with no reported
  ratios is not in the participant results. Its runs are only "data". The manuscript does not
  mention site 08 until this is settled.
- Which data sets enter the reanalysis (Fig 6)? The scope is all deposited A/B/C raw data without
  the site-42 homogeneity and stability runs (FINDINGS → Decisions). The site-42 A/B/C runs
  stay in Fig 6. Ben assumed all sites; the final set is to be decided (Ben, 2026-12-28).
  The figure now has 02, 03, 06, 07A, 07B, 09, 14A and 42. Sites 01 and 04 are missing for lack of
  memory. The DDA and TMT data sets and site 05 are not in the search queue
  (`paper_figures/README.md`).
- Site 12: its methods note also names FAIMS. The Methods text says that one participant used it.
  Check. (Ben)
- Methods still owed (table in `README.md`): 14 and 41 (none), 12 (note on Ben's drive, not yet
  in the supplement), 42 organizer acquisition and processing, 05 data analysis and all of 08 if
  those sites stay in.
- Data and document conflicts (site 03 ratios, site 10 A/B order, supplement
  version): listed in `README.md` → Unresolved conflicts.
- Site 03: supplement appendix is full, but Table 1 says "docx = template".
- Site 05: its data-analysis methods are missing. It is a participating laboratory with raw data
  only (FINDINGS → Decisions).
- Site 12: `12_Method.txt` (Ben's drive) names the search software. Table 1 says "not reported".
  Update Table 1 from it? (Ben)
- Four participant files are only in the private repo (copied from Ben's drive; not in this
  repo or on MassIVE): `02-diann-report.auto.pipeline`, `02-LC_separation_methods.csv`,
  `02-speciesRatios.xlsx`, `03_proteinquant_*.tsv`. Add any to `data/reported/`? Ben reads each
  one first (paths, names, serials).
- Does Brian add the "intentionally bad" DIA window data and the single-GPF-fraction data?
- Who builds Brian's DIA-window binning figure for the homology section?
- Stability image in the pptx has two panels titled "Batch 06". Which is which?
- What is the exact MassIVE snapshot date to pin?
- Why do the poster's stability medians differ from the repo's (FINDINGS → Site-42 stability)?
  Lindsay's poster processing would show it.
- Does the study FASTA fit the successor fish material SRM 1947a ("Lake Ontario trout" on the
  NIST page)? The organizers expect so; not confirmed.
- Which paper compares label-free and labeled quantification (Introduction)? Lindsay is choosing one.
- Number of sample sets: many were handed out; the number may not be known (Ben, 2026-12-28).
  It stays a HOLE in the Methods, if a co-author has it.
- Supplementary figure numbers S1 to S6 are provisional: demographics, reported ratios, shared
  labels, homology overlap, ortholog abundance, stability (order of first use in the Results).
  S1 (Results, participant paragraph) and S6 (Methods, stability paragraph) are not in the text
  yet. That pull request is merged, so they can be added.
- Is ratio compression well described for label-free data? The Results say so. One cited abstract
  says that label-free data do not have this bias (`manuscript/refs.md`, RatioCompression2013).
  Marked in the Results for Brian's feedback (Lindsay, 2026-12-23).
- Is the Anal Chem paper the published version of the Doellinger preprint in the outline?
  See `manuscript/refs.md`.
