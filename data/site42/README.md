# data/site42

Quant report from one submission, site 42. Site ID only. No identity is recorded here.

## File

`sPRG_stability_homogeneity_QuantReport.elib.peptides.txt`

- sha256: `0dd0c5d21ebeeb9c8fdd60b4a9a74bdd2a2b0df7158682dcfa878fc94e431763`
- size: 4383128 bytes
- lines: 23475 (header plus 23474 peptide rows)

## Source

- Source path on the sprg FTP account: `/2022 Multi-Species Standard Study/42/EncyclopeDIA/`.
- The same file (same SHA-256) is on public MassIVE MSV000097233, in
  `updates/2026-12-03_sprg_6e5e58e1/search/`.
- It was produced by EncyclopeDIA (quant report, peptide level).
- Columns: `Peptide`, `Protein`, `numFragments`, then one intensity column per mzML file.

## Files that the columns name

The column names give the file names. The sample letter (A, B, C) is the last letter of the name.

| Columns | Meaning |
|---|---|
| `230109_RT_01A/B/C` | Homogeneity set, batch 01, samples A, B, C |
| `230109_RT_06A/B/C` | Homogeneity set, batch 06, samples A, B, C |
| `230109_RT_11A/B/C` | Homogeneity set, batch 11, samples A, B, C |
| `230109_neg20_06A/B/C` | Stability set, batch 06, name contains `neg20` (R annotation code: condition `neg20`, experiment `Stability`) |
| `42_exploris480_DIA_A/B/C` | Initial run on the Exploris 480 (R annotation code: condition `initial`, experiment `Stability`) |

The R code `bin/02_Stability_homogeneity/02_stability_homogeneity.R` sets the experiment and condition
labels from these names. The names are the only source for the table above.
The ASMS 2024 poster PDF (`poster/2024-06_ASMS_sPRG_poster.pdf`) labels the four stability panels
"Room Temperature" (Batch 01, Batch 11, Batch 06) and "-20 °C" (Batch 06). Its text says aliquots were
"stored in either room temperature or -20 °C for a period of ~6 months". The match of these labels to the
file names `RT` and `neg20` is from the names and the panel order; the poster does not print file names.
Check the real storage conditions with the data owner before the paper states them.

Used by `paper_figures/supp_stability_homogeneity.ipynb`.
