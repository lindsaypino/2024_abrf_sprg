# PLAN

## Status
- **State:** Repo data, notebooks, Fig 1 and supp drafts are done. `manuscript/` holds the
  outline prose in section files with HOLE markers. See the outline map below.
- **Identity and authorship:** in the private repo `neely/sprg-2022-private`
  (`ignoreSprgData/confidential/TRUTH.md`). Ben decides authorship and the open conflicts there.
- **Next action:** Lindsay's files (organizer DIA-NN output, sites 01–06), then the Fig 6
  reanalysis. Authors write the bullet-only Results subsections.
- **Push:** Ben has push access. Work is squashed onto branch `sprg-paper` (from `main`).
  Run the blinding grep before every push. The first push of `manuscript/` needs Ben's OK.

## Goal
Write the sPRG 2022 multi-species standard paper. Target journal: Communications Biology.
Draft in Markdown in `manuscript/` on branch `sprg-paper`. Export to Word or Google Docs
for co-author rounds.

## Part −1: protocol
- [x] `AGENTS.md`, `PLAN.md`, `FINDINGS.md`, `JOURNAL.md`
- [x] `design/mixture_design.tsv` and `design/expected_ratios.py` (tripwire source)

## Part 0: ASMS 2024 poster
- [x] `poster/README.md` and `poster/figures/`
- [ ] Get the poster PDF from Ben. In the pptx, the sample-correlation and participant-ratio
      panels are vector shapes, not images. See `poster/README.md`.

## Part A: data
- [x] MassIVE manifest (path, size): `ignoreSprgData/manifest/`.
- [ ] Get the site-42 DIA-NN output `42/DIANN_out/` (Figs 2, 5 and two supps read it). It is
      not on MassIVE or in the account folder. Lindsay's `D:/` copy, or re-run DIA-NN.
- [ ] Download the FASTA files from MassIVE `search/` (0.11 GB).
- [ ] Replace the hard-coded `D:/` paths with `DATA_ROOT`. Add `requirements.txt`.
- [ ] Verify-regenerate Figs 2–5 and the supps. Compare printed numbers to the recorded ones.
- [ ] EncyclopeDIA one-file smoke test on macOS (Thermo `.raw` and Bruker `.d`).
- [ ] Fig 6 reanalysis (Brian; Lindsay's machine lacked memory): run the 52-file queue; outputs to `data/reanalysis/` (README there). Then write `fig6_reanalysis.ipynb`.
- [x] Stability and homogeneity supp: `paper_figures/supp_stability_homogeneity.ipynb`.
- [x] Blind-verify the site-42 stability medians (study-FASTA labels): 45 of 45 match.
- [ ] Ask Lindsay: what `neg20` and the "initial" exploris480 runs are; is there a −80 °C set?
- [ ] Ask Lindsay: were PRTC or 7x5 peptides added to the mixes? (Planned in the 2021 notes; not
      in the participant instructions or the FASTA.)
- [ ] Homology supp: port the in-silico overlap from `bin/00_picking_species/`.
- [x] Table 1 copied to `tables/`.
- [ ] Resolve the Table 1 gaps listed in `tables/README.md`.
- [x] Rebuild justRatios in the repo (`data/`, `scripts/build_just_ratios.py`); blind-verified.
- [ ] Add the reported files for sites 01, 02, 03, 04, 06 to `data/reported/`.
- [x] Point the participant-file notebooks (fig3, fig4, two supps) at `data/reported/` (`SPRG_DATA_DIR`).
- [x] FASTA path: `tools/fetch_fasta.py` gets the FASTA from public MassIVE and checks the
      SHA-256. `supp_shared_peptide_labels` finds it (`SPRG_FASTA` or fallbacks).
- [x] Re-run `supp_shared_peptide_labels` with the default paths (no symlink folder).
- [ ] fig3 and `supp_reported_sample_ratios` need a newer matplotlib than 3.9.4 (see
      `paper_figures/requirements.txt`). Get Lindsay's version and pin it.
- [ ] Validate the SDRF (on Drive) and add it to `tables/`.

## Part B: manuscript
- [x] `manuscript/STYLE.md` (Ben's style guide)
- [x] `manuscript/JOURNAL_RULES.md` (Communications Biology guidelines, quoted)
- [x] `manuscript/refs.md` (PMIDs with quoted PubMed titles; HOLEs listed in the file)
- [ ] Section layout: STYLE.md wants combined Results and Discussion; Communications Biology
      lists separate sections (see `manuscript/JOURNAL_RULES.md`). Ben decides.
- [ ] Draft sections: Introduction, Results and Discussion, Methods, Conclusion
- [ ] Blind verifier checks every number in the draft
- [ ] Holes list by owner

## Outline map (the outline sets what is shown, where and how)
Outline "Figures" list → repo. Source: outline Google Doc, read 2026-12-03.
| Outline item | Repo | Status |
|---|---|---|
| Fig 1: sample design, experiment design | none | **missing** |
| Supp: participant breakdown, demographics | none | **missing** (source: `generalQuestion` files; blinding applies) |
| Table 1: participant methods | `tables/Table1_participant_methods.tsv` | done; gaps in `tables/README.md` |
| Fig 2: example blowup of what results should look like | `fig2_single_dataset_example` | needs site-42 `DIANN_out` |
| Fig 3: expected versus observed of reported values | `fig3_expected_vs_observed` (participant labels and quant) | runs for 10 submissions |
| Fig 4: summary of reported ratios | `supp_reported_sample_ratios` (a supp in the repo) | covered |
| Fig 5: [something about reanalysis?] | Fig 6 reanalysis (EncyclopeDIA) in repo | not run |
| Fig 6: human vs bovine homology (and trout) | `fig5_homology` in repo | needs site-42 `DIANN_out` |
| (not in outline list) | `supp_shared_peptide_labels`, `supp_ortholog_abundance`, `supp_stability_homogeneity` | supps; stability kept by Ben's decision |

- **Resolved (Ben):** keep the repo figures and order (Lindsay and Brian's work is newer than
  the outline). Every outline item must also exist, as a main or supp figure. Still missing:
  Fig 1 (sample and experiment design) and the participant demographics supp.
- Outline Results says "Reanalysis does not make results exponentially better". The Fig 6
  reanalysis result must be reported against that sentence; do not reframe it.

## Open questions
- Results for sites 01–06 are not in the sprg account folder. Ben's work-drive justRatios copy
  or Lindsay's `D:/` copy may have them. Ben's copy can also serve as a tripwire for the rebuild.
- Methods still owed: site 14 ("Coming" in the supplement), site 41 (no Data Analysis section),
  site 12 (supplement says "Coming"; punch list says done).
- Site 05: lab unconfirmed; supplement has no Data Analysis section.
- Site 03: supplement appendix is full, but Table 1 says "docx = template".
- Site 05: Table 1 lists it, but the notebooks exclude it as a fake site. Which is correct?
- Participant identities and affiliations are not in committed files (blinding rule in `AGENTS.md`).
  Table 1 has no Institution or Country column.
- Does Brian add the "intentionally bad" DIA window data and the single-GPF-fraction data?
- Who builds Brian's DIA-window binning figure for the homology section?
- A co-author says Fig 1 must use the version with tubes A and C switched. The poster tube picture
  and `design/mixture_design.tsv` differ in A/C order (see `poster/README.md`). Confirm the
  design table is correct and only the picture needs the swap.
- Site 14 software: poster says EncyclopeDIA, Table 1 says Scaffold DIA v3.3.1.
- Site 10 A/B order: poster 10A = Fusion; `fig3` curated map 10A = QEx.
- Stability image in the pptx has two panels titled "Batch 06". Which is which?
- What is the exact MassIVE snapshot date to pin?
- Site 42 data (A/B/C and stability/homogeneity runs) is not on MassIVE. Should it be deposited?
- References with no PMID: ProteoBench paper, the 2018 sPRG phosphopeptide standard, and the
  Doellinger preprint (published version unconfirmed). See `manuscript/refs.md`.
