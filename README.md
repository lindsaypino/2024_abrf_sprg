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
| `data/site42/` | Organizer search output: stability and homogeneity (EncyclopeDIA); samples A, B, C (DIA-NN) |
| `data/reanalysis_diann/` | DIA-NN reanalysis output (Fig 6), without sites 01 and 04 |
| `data/reanalysis/` | Empty slot for an EncyclopeDIA reanalysis; not used by the paper |
| `data/curation.tsv`, `data/site_status.tsv` | Which participant files are used; per-site status |
| `bin/` | Older analysis code, kept as a record; `paper_figures/` replaces it |
| `scripts/` | Rebuilds `data/justRatios/` |
| `paper_figures/` | Figure notebooks and outputs (index in `paper_figures/README.md`) |
| `tables/` | Table 1 (participant methods) and the participant SDRF |
| `poster/` | ASMS 2024 poster summary and panels |
| `manuscript/` | The paper in Markdown (version of 2026-12-31), style guide, journal rules, verified references |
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

## Manuscript status (2026-12-31)
While the paper is drafted, this README is the entry point for people and their AI agents.
Agents: read `AGENTS.md` first. At the end, this README is replaced by a README for the paper.

**The text is written, and all figures and legends are in.** The authors now review it in a Google Doc
(ask Lindsay for access). `manuscript/` holds the same text. One data step is left: the DIA-NN reanalysis
of sites 01 and 04. It will update Fig 6, and we do not expect it to change the message.

**The plan** (details, owners and open questions in `PLAN.md`)
1. Ben: ask MassIVE to replace the three damaged site 04 files (the intact copies are uploaded), and run
   DIA-NN on sites 01 and 04. Then update Fig 6.
2. Done: the Methods and Table 1 were checked against the participants' methods and the raw files.
3. Done: Lindsay finished the text (2026-12-31). The three points of the paper are in `FINDINGS.md` → Decisions.
4. Ben, Brian and the other authors: answer the open questions in `PLAN.md`, and fill the
   `[[HOLE: ...]]` markers that are left.
5. Done: the text, figures and legends are in a Google Doc (2026-12-31). Next: Ben and Brian review it, then
   all authors.
6. Last checks of the changes, then submit. The numbers were recomputed on 2026-12-31; check again each
   number that changes after that.

| Part | Figures | Text |
|---|---|---|
| Design (Fig 1) | done | written |
| Participants | Table 1, Fig. S1 | written; site 08 open (Brian) |
| Reported results (Figs 3 and 4, Figs. S2 and S3) | done | written; Ben decides if the text on single sites stays |
| Reanalysis (Fig 6) | done, except sites 01 and 04 | written; update after sites 01 and 04 |
| What makes a method good | Fig 2 | written |
| Homology (Fig 5, Figs. S4 and S6) | done; Brian's DIA-window figure is open | written |
| Stability (Fig. S5) | done | written; the organizer ratio table is a placeholder |
| Abstract, Conclusions | n/a | written |
| Back matter | n/a | author contributions written; competing interests, funding and acknowledgements of the other authors are open |

The expected human A/C ratio is 15 (`FINDINGS.md` → Decisions, locked).

**Methods needed to publish (by site; details in `FINDINGS.md` → Ben's drive folder)**
Full per-site status (raw data, questionnaire, results, figures, Table 1, methods):
`data/site_status.tsv`, made by `tools/site_status.py`. Internal working table, not for the paper.
Every site that appears in the paper needs a methods text, organizers included.

| Site | Methods text | Missing |
|---|---|---|
| 01–04, 06, 07, 09–11 | Supplemental methods appendix | Nothing |
| 05 | Appendix has LC-MS/MS only | Data analysis; needed only if 05 stays in (no results sent) |
| 12 | Appendix says "Coming"; a separate methods note exists (private repo) | Put the note in the appendix |
| 14 | None (no appendix; methods docx is the blank template) | All; the raw file headers give the LC and MS settings |
| 41 | None (appendix says "coming"; methods docx is the blank template) | All; the raw file headers give the LC and MS settings |
| 42 (organizers) | In `manuscript/02_methods.md`: LC-MS/MS, DIA-NN and the stability search | Nothing |
| 08 | None; no results, no questionnaire, not in Table 1 | All, if 08 is in the paper |
| SDRF | Found: `tables/sPRG2022_participants_sdrf.tsv` | Check the data-file names against MassIVE |

**Unresolved conflicts (two sources disagree; do not pick one without the owner)**
- Site 03 ratios: the ratio table in the site 03 methods document differs from
  `data/reported/03/03-sampleRatios_completed.tsv` (values in `FINDINGS.md`). Which did site 03
  report? Lindsay chose the result file (2026-12-29), because it agrees with the peptide quantities that
  the site sent. Ben to confirm.
- Site 10 A/B order: the poster has 10A = Fusion; the `fig3` curated map has 10A = QEx.
- Participant methods supplement: the copy from Ben's drive (2025-02-27) has no Appendix 14;
  the Google Doc version read earlier has "Appendix 14 / Coming". Which version is current?
