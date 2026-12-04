# 2024_abrf_sprg
ABRF sPRG project to produce a hybrid proteome standard for LC-MS quantitative benchmarking.

The ABRF Proteomics Standards Research Group (sPRG) 2022 study sent three mixtures (A, B, C) of
human liver, cow liver and lake trout muscle digests to participating laboratories. Each
laboratory measured the species ratios with its own methods. This repository holds the design,
the participants' reported results, the figure code and the draft paper.

## Where things are
| Folder | What it holds |
|---|---|
| `design/` | Mixture design and expected ratios (the only source for expected values); FASTA checksums |
| `data/reported/` | Participant result files (site IDs only), with `MANIFEST.tsv` checksums |
| `data/justRatios/` | Reported and recalculated ratios, rebuilt by `scripts/build_just_ratios.py` |
| `data/site42/` | Organizer stability and homogeneity search output |
| `data/reanalysis/` | Slot for the organizers' reanalysis (Fig 6); empty until the run |
| `paper_figures/` | Figure notebooks and outputs (index in `paper_figures/README.md`) |
| `tables/` | Table 1, participant methods |
| `poster/` | ASMS 2024 poster summary and panels |
| `manuscript/` | Draft paper in Markdown, style guide, journal rules, verified references |
| `tools/` | MassIVE listing and download helpers, FASTA download with checksum check |

Raw data: MassIVE MSV000097233 / ProteomeXchange PXD061455. Where every input is: `REPRODUCE.md`. Participants are named by site ID
only. Authorship and identity records are kept outside this repository.

## Reproduce
```bash
python3 tools/fetch_fasta.py                 # study FASTA from public MassIVE, checksum-checked
python3 scripts/build_just_ratios.py         # data/justRatios/ from data/reported/
pip install -r paper_figures/requirements.txt
```
Run the notebooks from `paper_figures/`. They read `data/reported/` by default; set
`SPRG_DATA_DIR` to use another data folder.

## To do (details and status in `PLAN.md`)
**Lindsay**
- Organizer DIA-NN output (`42/DIANN_out/`): Figs 2 and 5 and two supps need it.
- Methods details: trypsin and digestion protocol, PRTC/7x5 spike-ins (added or not), the
  stability runs (neg20, "initial", any −80 °C set), DIA-NN version and settings.

**Brian**
- Fig 6 EncyclopeDIA reanalysis: outputs go to `data/reanalysis/` (its README says what is needed).
- DIA-window binning figure for the homology section.
- Confirm the EncyclopeDIA reanalysis settings in `paper_figures/README.md`.
- Include the "intentionally bad" DIA-window and single-GPF-fraction data or not.

**Ben**
- Review the `[DRAFT PROSE]` in `manuscript/` and keep or cut the passages marked
  "NOT IN OUTLINE BULLETS".
- Explain why six reported human A/C ratios sit far below the participants' own peptide data
  (HOLE in `manuscript/03_results.md`; with Lindsay and Brian).
- Authorship decisions.
- Results and Discussion combined or separate.
- Fig 1 tube A/C order; Abstract claim about the 2003 standard.
- Send the MassIVE request to remove the 7 unredacted identity files (list in `REPRODUCE.md`).
- Decide the role of sites 05 and 08 (in the paper or not); each one changes the methods owed below.

**Methods needed to publish (by site; details in `FINDINGS.md` → Ben's drive folder)**
Full per-site status (raw data, questionnaire, results, figures, Table 1, methods):
`data/site_status.tsv`, made by `tools/site_status.py`. Internal working table, not for the paper.
Every site that appears in the paper needs a methods text, organizers included.

| Site | Methods text | Missing |
|---|---|---|
| 01–04, 06, 07, 09–11 | Supplemental methods appendix | Nothing |
| 05 | Appendix has LC-MS/MS only | Data analysis; needed only if 05 stays in (no results sent) |
| 12 | Appendix says "Coming"; a separate methods note exists (private repo) | Put the note in the appendix |
| 14 | None (no appendix; methods docx is the blank template) | All; also the software conflict |
| 41 | None (appendix says "coming"; methods docx is the blank template) | All |
| 42 (organizers) | None for the A/B/C and stability acquisitions | LC-MS/MS, DIA-NN and EncyclopeDIA settings (Lindsay) |
| 08 | None; no results, no questionnaire, not in Table 1 | All, if 08 is in the paper |
| SDRF | Not found | The participant SDRF (Lindsay) |

**Unresolved conflicts (two sources disagree; do not pick one without the owner)**
- Site 03 ratios: the ratio table in the site 03 methods document differs from
  `data/reported/03/03-sampleRatios_completed.tsv` (values in `FINDINGS.md`). Which did site 03
  report? (Ben or Lindsay)
- Site 14 software: the poster says EncyclopeDIA; Table 1 says Scaffold DIA v3.3.1.
- Site 10 A/B order: the poster has 10A = Fusion; the `fig3` curated map has 10A = QEx.
- Participant methods supplement: the copy from Ben's drive (2025-02-27) has no Appendix 14;
  the Google Doc version read earlier has "Appendix 14 / Coming". Which version is current?

**Writing**
- `manuscript/` has the outline prose in section files with `[[HOLE: ...]]` markers. Draft
  prose (tagged `[DRAFT PROSE]`) covers reported results, method quality and conclusions.
  Still needed: the reanalysis (after Brian's run), homology prose and
  the Abstract's results.
