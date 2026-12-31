# EncyclopeDIA reanalysis: empty slot, not used by the paper

**Status (2026-12-31).** Fig 6 uses DIA-NN 1.8.1 (`FINDINGS.md` → Decisions). Its output is in
`data/reanalysis_diann/`. An EncyclopeDIA run was planned first and was not run for Fig 6. The text below is the
old plan. It applies only if someone does that run.

This folder is empty on purpose. It holds the organizers' reanalysis of the participant raw
files: the "reanalysis" view in `AGENTS.md`. The organizer dataset (42) is included here; it
has no reported result, because the organizers were not blinded. The file list for the run is
`paper_figures/encyclopedia_queue.csv`.

## What goes here
One folder per submission group. There are 10 groups; reports are made
per submission, never across submissions:

`01  02  03  04  06  07A  07B  09  14  42`

For each group:
- the EncyclopeDIA quant report(s) (peptide and protein level, as written by EncyclopeDIA)
- nothing else is required; raw files stay on MassIVE

For the whole run, at the top of this folder:
- the `.encxml` driver file (the exact settings)
- `RUN.md`: EncyclopeDIA version, FASTA used (it must be the study FASTA; check the SHA-256
  against `design/fasta_sha256.txt`), instrument setting per batch (Orbi or ToF), NCE, date,
  machine, and any file that failed or was left out

## What reads it
Nothing now. `paper_figures/fig6_reanalysis.ipynb` reads `data/reanalysis_diann/`.

## Size
Commit the reports if each is under about 50 MB. If larger, put them on MassIVE (or Zenodo) and
list the paths and SHA-256 sums here instead.
