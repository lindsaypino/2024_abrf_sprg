# PLAN

## Status
- **State:** All work is on `main` (public). All 15 curated submissions are in `data/reported/`;
  justRatios, Figs 2–5 and three supps reproduce Lindsay's outputs. Fig 1 and supp drafts are
  done. `manuscript/` has the outline prose plus `[DRAFT PROSE]` for Reported results, method
  quality, Conclusions and the stability paragraph. 37 HOLE markers remain
  (`grep -o '\[\[HOLE' manuscript/0*.md`). `REPRODUCE.md` maps every paper input to its location.
  The README "Manuscript status" section is the working plan for collaborators and their agents:
  big holes, unblocked writing, blocking decisions.
- **Data:** all inputs are located except the SDRF and the DIA-NN `report.tsv`. Lindsay added
  `data/site42/DIANN_out/` (files under 5 MB). Ben asked her for `report.tsv.gz`; waiting. Ben's drive folder
  `2021 sPRG Material` has neither (FINDINGS → Ben's drive folder). Every file from that drive
  that the project uses is now in this repo, the private repo or on MassIVE; the drive is not
  needed. Per-site status: `data/site_status.tsv`. The site-42 runs are on public MassIVE. No more files
  go to MassIVE (FINDINGS → Decisions).
- **Identity and authorship:** in the private repo `neely/sprg-2022-private`
  (`ignoreSprgData/confidential/TRUTH.md`). Ben decides authorship and the open conflicts there.
- **Next action:** Ben cleans the account folder. Ask
  Lindsay for the SDRF and the site-42
  methods. Ben confirms the expected human A/C (Open questions). When `report.tsv.gz` arrives, check it and run the SAAV helper (Part A). Any agent may start the unblocked writing in the README list. Chase the methods of sites 14 and
  41; put the site-12 note into the supplement. Settle the README "Unresolved conflicts".
  Then: Ben reviews the `[DRAFT PROSE]`; Brian runs
  the Fig 6 reanalysis into `data/reanalysis/`.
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
- [ ] Get `report.tsv.gz` from Lindsay (asked; only `fig5_homology_saav_helper` reads it). Check
      the decompressed size and SHA-256 against `data/site42/README.md`, run the helper and diff
      `output/fig5_saav_candidates.csv`.
- [x] Download the study FASTA from MassIVE `search/` (`tools/fetch_fasta.py`, checksum-checked).
- [x] Replace the hard-coded `D:/` paths (`SPRG_DATA_DIR`). Add `requirements.txt`.
- [ ] Verify-regenerate Figs 2–5 and the supps. Figs 2–5 and three supps reproduce Lindsay's outputs (FINDINGS → Notebook verify-regenerate); `fig5_homology_saav_helper` waits for `report.tsv.gz`.
- [ ] Blind-verify the Fig 2, Fig 5 and `supp_ortholog_abundance` numbers (reproduced with
      Lindsay's code, not yet independently recomputed).
- [ ] EncyclopeDIA run environment: Brian runs the reanalysis (no macOS smoke test needed unless Brian asks).
- [ ] Fig 6 reanalysis (Brian; Lindsay's machine lacked memory): run the 52-file queue; outputs to `data/reanalysis/` (README there). Then write `fig6_reanalysis.ipynb`.
- [x] Stability and homogeneity supp: `paper_figures/supp_stability_homogeneity.ipynb`.
- [x] Blind-verify the site-42 stability medians (study-FASTA labels; FINDINGS → Site-42 stability).
- [x] Ask Lindsay: what `neg20` is; is there a −80 °C set? (FINDINGS → Site-42 stability.)
- [ ] Ask Lindsay: what the "initial" exploris480 runs represent in the stability design.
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
- [ ] Refresh the printed outputs stored in `supp_participant_demographics.ipynb` (they show the
      6-questionnaire run; the figure file is current). Needs Jupyter.

## Part B: manuscript
- [x] `manuscript/STYLE.md` (Ben's style guide)
- [x] `manuscript/JOURNAL_RULES.md` (Communications Biology guidelines, quoted)
- [x] `manuscript/refs.md` (PMIDs with quoted PubMed titles; HOLEs listed in the file)
- [ ] Section layout: STYLE.md wants combined Results and Discussion; Communications Biology
      lists separate sections (see `manuscript/JOURNAL_RULES.md`). Ben decides.
- [ ] Draft sections. Done: Introduction, Methods (outline prose), Results (outline prose + draft prose for Reported results and method quality), Conclusions (draft prose). Open: Reanalysis (Brian), homology prose, stability sentence, Abstract results.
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
| Fig 5: [something about reanalysis?] | Fig 6 reanalysis (EncyclopeDIA) in repo | not run; Brian; slot `data/reanalysis/` |
| Fig 6: human vs bovine homology (and trout) | `fig5_homology` in repo | reproduces from `data/site42/DIANN_out/` |
| (not in outline list) | `supp_shared_peptide_labels`, `supp_ortholog_abundance`, `supp_stability_homogeneity` | supps; stability kept by Ben's decision |

- Figure order follows the repo (FINDINGS → Decisions). Every outline item exists; Fig 1 and the
  demographics supp are drafts.
- Outline Results says "Reanalysis does not make results exponentially better". The Fig 6
  reanalysis result must be reported against that sentence; do not reframe it.

## Open questions
- Site 08: 33 runs (June 2026) are on public MassIVE (`REPRODUCE.md`). Site 08 has no results,
  no methods and no Table 1 row. Its role (participant, organizer data, reanalysis input or
  not used) is open. Ask Brian.
- Site 06: did the participant divide log2 values? The reported ratios look like it (FINDINGS →
  How reported ratios were summarized). Ask the participant before the Results say so. (Ben)
- Site 12: the outline names it as the example of a broad ratio spread. The data do not agree
  (FINDINGS, same section). Name another site or cut the example. (authors)
- Does the Abstract count labs as the 12 reporting sites? The outline says 14 labs in 7 countries. (Ben)
- Site 12: its methods note also names FAIMS. The Methods text says that one participant used it.
  Check. (Ben)
- Methods still owed (table in `README.md`): 14 and 41 (none), 12 (note on Ben's drive, not yet
  in the supplement), 42 organizer acquisition and processing, 05 data analysis and all of 08 if
  those sites stay in.
- Data and document conflicts (site 03 ratios, site 10 A/B order, supplement
  version): listed in `README.md` → Unresolved conflicts.
- Site 03: supplement appendix is full, but Table 1 says "docx = template".
- Site 05: lab unconfirmed. It is out of the reported view (no results; FINDINGS → Ben's drive
  folder). Does it enter the reanalysis? Does Table 1 keep its row? (Ben)
- Site 12: `12_Method.txt` (Ben's drive) names the search software. Table 1 says "not reported".
  Update Table 1 from it? (Ben)
- Four participant files are only in the private repo (copied from Ben's drive; not in this
  repo or on MassIVE): `02-diann-report.auto.pipeline`, `02-LC_separation_methods.csv`,
  `02-speciesRatios.xlsx`, `03_proteinquant_*.tsv`. Add any to `data/reported/`? Ben reads each
  one first (paths, names, serials).
- Does Brian add the "intentionally bad" DIA window data and the single-GPF-fraction data?
- Who builds Brian's DIA-window binning figure for the homology section?
- Stability image in the pptx has two panels titled "Batch 06". Which is which?
- Does 15 stay the expected human A/C, with the organizer medians given next to it? The draft does
  this (`manuscript/03_results.md`, Stability and homogeneity). The mixing records do not give the
  as-mixed amounts (FINDINGS → Mixing records). (Ben)
- What is the exact MassIVE snapshot date to pin?
- Why do the poster's stability medians differ from the repo's (FINDINGS → Site-42 stability)?
  Lindsay's poster processing would show it.
- Does the study FASTA fit the successor fish material SRM 1947a ("Lake Ontario trout" on the
  NIST page)? The organizers expect so; not confirmed.
- Why are site 10's reported ratios lower than the medians of its own peptide ratios? HOLE in
  `manuscript/03_results.md`.
- Which paper compares label-free and labeled quantification (Introduction)? Lindsay is choosing one.
- Number of sample sets: not recorded (FINDINGS → Sample distribution). It stays a HOLE in
  the Methods for a co-author to fill (Lindsay, 2026-12-23).
- Supplementary figure numbers S1 to S6 are provisional: demographics, reported ratios, shared
  labels, homology overlap, ortholog abundance, stability (order of first use in the Results).
  S1 (Results, participant paragraph) and S6 (Methods, stability paragraph) are not in the text
  yet. Add them after the open Methods and SDRF pull request is merged.
- Is ratio compression well described for label-free data? The Results say so. One cited abstract
  says that label-free data do not have this bias (`manuscript/refs.md`, RatioCompression2013).
  Marked in the Results for Brian's feedback (Lindsay, 2026-12-23).
- Is the Anal Chem paper the published version of the Doellinger preprint in the outline?
  See `manuscript/refs.md`.
