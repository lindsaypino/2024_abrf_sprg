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

## Manuscript status: the big picture (review of 2026-12-04)
While the paper is drafted, this README is the working plan for people and their AI agents.
Agents: read `AGENTS.md` first. At the end, the repo is cleaned up and this README is replaced
by a README for the paper (`PLAN.md`, final step).

| Part | Figures | Prose | State |
|---|---|---|---|
| Design (Fig 1) | drawn; tube A/C order unconfirmed | outline text | nearly done |
| Participant approaches | Table 1, demographics supp | one paragraph | counts settled (13 laboratories; 12 reported 15 result sets); site 08 open |
| Reported results (Figs 3, 4, supp) | reproduce from `data/reported/` (15 submissions; numbers blind-verified) | draft prose | strongest part |
| Fig 2 (single-dataset example) | reproduces from `data/site42/DIANN_out/` | none | figure only |
| Reanalysis (Fig 6) | none | none | **empty** |
| What makes a method good | none (the points-per-peak example data is not in the repo) | framing only | **no evidence yet** |
| Homology (Fig 5, supps) | Fig 5 and ortholog supp reproduce from `data/site42/DIANN_out/`; in-silico supp done | one verified paragraph | partial; Brian's DIA-window figure missing |
| Stability (supp) | done, blind-verified | draft | nearly done; condition meanings (Lindsay) |
| Abstract, Conclusions | n/a | Abstract 110 words, no results; Conclusions bullets | wait for the parts above |

**Big holes (these change what the paper says)**
1. **No reanalysis.** The study has two views: reported and reanalysis. Only the reported view
   exists. The outline claim "Reanalysis does not make results exponentially better" cannot be
   tested until Brian's run. The Abstract and Conclusions need it.
2. **Is the expected human A/C of 15 what is in the tubes?** The organizers' own stability data
   gives human A/C of about 8 in all batches (`FINDINGS.md`, Site-42 stability). Three
   participants' own peptide medians reach 13 to 15.5. The draft calls low reported values
   "compression". If the delivered mix is not 15:1, the main finding changes. Mixing used TIC
   normalisation of preliminary runs. Ask Lindsay for the mixing records before more Results text
   uses the word "underestimated". This is a question, not a new analysis.
3. **Outline and data disagree.** The outline concludes "most labs performed well". The data:
   every submission has the right direction; every human A/C is low. "Performed well" needs a
   criterion (authors).
4. **"What makes a method good"** promises a points-per-peak versus detection example. No such
   data is in the repo. Supply it, or the section becomes discussion only.
5. **Methods texts owed** (table below): sites 14, 41, 12 and the organizer runs (42).

**Writing that is unblocked now (no new data needed)**
- Introduction: the reference lookups are done (`manuscript/refs.md`). Authors check each row, and
  settle the ratio-compression sentence in the Results (marked for Brian). Lindsay is choosing the label-free versus
  labeling reference.
- Methods: participant-methods paragraph (Table 1 and the nine full appendices); sample
  preparation versus the participant instructions.
- Results: Fig 3A observations (site 04 saturation, site 12 spread) from the rendered figure;
  a Fig 5 description (Fig 5 now reproduces from the repo; its numbers are Lindsay's, not yet blind-verified).
- Conclusions, "How do you get the standard?": the NIST successor fish SRM (SRM 1947a) is now
  available (`manuscript/04_conclusions.md`).

**Decisions that block writing (Ben)**
- The role of site 08 (ask Brian; `PLAN.md`). The other counts are settled: `FINDINGS.md` → Decisions (Participants and data).
- Results and Discussion combined or separate.
- The criterion for "performed well".
- Keep or cut the `[DRAFT PROSE]` passages marked "NOT IN OUTLINE BULLETS".

## To do (details and status in `PLAN.md`)
**Lindsay**
- Mixing records: is the delivered human A/C 15? (Big hole 2.)
- Methods details: trypsin and digestion protocol, PRTC/7x5 spike-ins (added or not), the
  stability runs (neg20, "initial", any −80 °C set), DIA-NN version and settings.

**Brian**
- Fig 6 EncyclopeDIA reanalysis: outputs go to `data/reanalysis/` (its README says what is needed).
- Feedback on the ratio-compression claim (HOLE in `manuscript/03_results.md`).
- DIA-window binning figure for the homology section.
- Confirm the EncyclopeDIA reanalysis settings in `paper_figures/README.md`.
- Include the "intentionally bad" DIA-window and single-GPF-fraction data or not.

**Ben**
- Decide on the AI-written text in `manuscript/` (list in `PLAN.md`, Part B), and keep or cut the passages marked
  "NOT IN OUTLINE BULLETS".
- Explain the reported human A/C ratios of site 10, which sit far below the participant's
  own peptide data (HOLE in `manuscript/03_results.md`; with Lindsay and Brian).
- Authorship decisions.
- Results and Discussion combined or separate.
- Abstract claim about the 2003 standard.
- Ask Brian about site 08 (participant data or only "data"); the answer changes the methods owed below.

**All authors**
- Add your own generative AI use (tool and purpose) to the declaration at the end of
  `manuscript/02_methods.md`, or confirm that you used none.

**Methods needed to publish (by site; details in `FINDINGS.md` → Ben's drive folder)**
Full per-site status (raw data, questionnaire, results, figures, Table 1, methods):
`data/site_status.tsv`, made by `tools/site_status.py`. Internal working table, not for the paper.
Every site that appears in the paper needs a methods text, organizers included.

| Site | Methods text | Missing |
|---|---|---|
| 01–04, 06, 07, 09–11 | Supplemental methods appendix | Nothing |
| 05 | Appendix has LC-MS/MS only | Data analysis; needed only if 05 stays in (no results sent) |
| 12 | Appendix says "Coming"; a separate methods note exists (private repo) | Put the note in the appendix |
| 14 | None (no appendix; methods docx is the blank template) | All |
| 41 | None (appendix says "coming"; methods docx is the blank template) | All |
| 42 (organizers) | DIA-NN settings from the run logs (`data/site42/DIANN_out/`); none for LC-MS/MS or the stability search | LC-MS/MS and EncyclopeDIA settings (Lindsay) |
| 08 | None; no results, no questionnaire, not in Table 1 | All, if 08 is in the paper |
| SDRF | Found: `tables/sPRG2022_participants_sdrf.tsv` | Check the data-file names against MassIVE |

**Unresolved conflicts (two sources disagree; do not pick one without the owner)**
- Site 03 ratios: the ratio table in the site 03 methods document differs from
  `data/reported/03/03-sampleRatios_completed.tsv` (values in `FINDINGS.md`). Which did site 03
  report? (Ben or Lindsay)
- Site 10 A/B order: the poster has 10A = Fusion; the `fig3` curated map has 10A = QEx.
- Participant methods supplement: the copy from Ben's drive (2025-02-27) has no Appendix 14;
  the Google Doc version read earlier has "Appendix 14 / Coming". Which version is current?

**Writing**
- `manuscript/` has the outline prose in section files with `[[HOLE: ...]]` markers. Draft
  prose covers most sections. It is AI-written proposal text, for the authors to replace with
  their own. `[DRAFT PROSE]` marks only part of it; the full list is in `PLAN.md`, Part B.
  What is unblocked now: see "Writing that is unblocked now" above.
