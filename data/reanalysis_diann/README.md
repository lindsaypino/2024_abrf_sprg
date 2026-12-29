# DIA-NN reanalysis (Fig 6)

DIA-NN 1.8.1 output for the Orbitrap DIA submissions, one folder per submission. Each submission
was searched on its own. This is separate from `data/reanalysis/`, the empty slot for an EncyclopeDIA
run, which Fig 6 does not use.

- Read by `paper_figures/fig6_reanalysis.ipynb`.
- Settings: `run_<site>.bat` in each folder. They are the settings of `data/site42/DIANN_out/run_diann.bat`;
  only inputs, paths and the thread count differ. Log: `report.log.txt`. Conversion and exceptions: `RUN_NOTES.md`.
- FASTA: the study FASTA (SHA-256 in `design/fasta_sha256.txt`).
- Library: predicted from that FASTA, 8,443,247 precursors, as in the July site-42 run. It covers 400-1000 m/z.
- mzML: msconvert, vendor centroiding. Sites 03, 06, 07, 14 and 42 have overlapping windows and were
  demultiplexed (overlap_only).
- Matrices are gzipped (`gzip -9n`). `SHA256SUMS` lists every file as stored here.
- Check: the repeat of site 42 gives 22011, 23552 and 20053 precursors (A, B, C; `report.stats.tsv`),
  against 21882, 23511 and 20123 in `data/site42/DIANN_out/`.
- Not here: sites 01 and 04 (timsTOF). Their searches ran out of memory on a 32 GB computer.
- The Fig 6 ratios made from these files are blind-verified (`FINDINGS.md`, Fig 6 DIA-NN reanalysis).
