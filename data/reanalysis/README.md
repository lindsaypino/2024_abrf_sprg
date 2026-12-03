# Reanalysis output (Fig 6): slot for Brian

This folder is empty on purpose. It holds the organizers' reanalysis of the participant raw
files: the "reanalysis" view in `AGENTS.md`. The organizer dataset (42) is included here; it
has no reported result, because the organizers were not blinded. The plan for the run is in
`paper_figures/README.md` ("TODO: run the Fig 6 reanalysis search"). Brian owns this run.

## What goes here
One folder per submission group. `paper_figures/README.md` lists 10 groups; reports are made
per submission, never across submissions:

`01  02  03  04  06  07A  07B  09  14  42`

For each group:
- the EncyclopeDIA quant report(s) (peptide and protein level, as written by EncyclopeDIA)
- nothing else is required; raw files stay on MassIVE

For the whole run, at the top of this folder:
- the `.encxml` driver file (the exact settings; `paper_figures/README.md` asks for it)
- `RUN.md`: EncyclopeDIA version, FASTA used (it must be the study FASTA; check the SHA-256
  against `design/fasta_sha256.txt`), instrument setting per batch (Orbi or ToF), NCE, date,
  machine, and any file that failed or was left out

## What reads it
`paper_figures/fig6_reanalysis.ipynb` (not written yet). Methods "Reanalysis of raw data" and
Results "Reanalysis" in `manuscript/` have HOLE markers that this run fills.

## Size
Commit the reports if each is under about 50 MB. If larger, put them on MassIVE (or Zenodo) and
list the paths and SHA-256 sums here instead.
