# data/site42

Organizer data (site 42, not a participant submission): the EncyclopeDIA quant report of the stability and
homogeneity runs, the DIA-NN output of samples A, B and C (`DIANN_out/`), and two Skyline chromatogram exports
(`fmo5_skyline/`, `supp_shared_peptides_skyline/`). Site ID only. No identity is recorded here.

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
The organizers confirmed the storage conditions (2026-12-22): the `RT` sets were at room temperature and the
`neg20` set was at −20 °C (`FINDINGS.md`).

Used by `paper_figures/supp_stability_homogeneity.ipynb`.

## DIANN_out/

Organizer DIA-NN output for the three site-42 Exploris 480 runs (`42_exploris480_DIA_A/B/C`).
Read by `fig2_single_dataset_example`, `fig5_homology`, `fig5_homology_saav_helper` and
`supp_ortholog_abundance`, which is not in the paper (as `DIANN_out/report.pr_matrix.tsv`; `fig5_homology`, for the ID times in
Fig 5 panel A, and `fig5_homology_saav_helper` also read `report.tsv`, stored here as `report.tsv.gz`
and read as is by pandas). `supp_albumin_chromatograms` reads only `report.tsv.gz`.

### Source and run

- Source: a local copy of `/2022 Multi-Species Standard Study/42/DIANN_out/`. The run logs
  give the run date as 2026-07-07 (validation run) and 2026-07-08 (full run).
- DIA-NN 1.8.1. Inputs: the mzML files in `/2022 Multi-Species Standard Study/42/EncyclopeDIA/`.
  FASTA: `LakeTrout-Human-Cow-Contaminants-sPRG2022.fasta`.
- Two steps. (1) Validation run (`validation_report.*`, `validation_log.txt`): file A only, with
  `--fasta-search --predictor --met-excision` (command on line 7 of `validation_report.log.txt`).
  It makes the predicted library `report-lib.predicted.speclib`. (2) Full run (`report.*`, `report-first-pass.*`,
  `full_run_log.txt`): uses that library, with MBR (`--reanalyse`). The full command is in
  `run_diann.bat` and on line 7 of `report.log.txt`.
- Full-run settings (from `run_diann.bat`): `--qvalue 0.01`, `--cut K*,R*`, `--missed-cleavages 1`,
  peptide length 7–30, precursor 400–1000 m/z, charge 2–4, fragment 200–1800 m/z, `--unimod4`,
  `--var-mods 1 --var-mod UniMod:35,15.994915,M`, `--reanalyse --relaxed-prot-inf --smart-profiling
  --peak-center --no-ifs-removal`.

### Files

Copied without change. Git stores the files with LF line endings (the source files have CRLF), so
the SHA-256 and size below are for the file as stored in the repo.

| File | Bytes | Lines | SHA-256 |
|---|---|---|---|
| `full_run_log.txt` | 11682 | 192 | `504294d801be38dd030803c64e5ebc575b8a8419c3cdee7ad61703ac982177da` |
| `report-first-pass.gg_matrix.tsv` | 84453 | 2815 | `e36f924a500f61ac3a3a1c09669168793e05c3c4d4df5d7ec8ad432115ca2b88` |
| `report-first-pass.pg_matrix.tsv` | 395237 | 3681 | `e0c7a01a52636787db38d16bbc092895e4f421ac0f191178d92b0e0c8ccd1d79` |
| `report-first-pass.pr_matrix.tsv` | 4006298 | 25263 | `80aa704fae4439c78105e824a3068453d0ab287cf9bfc5a105ae219ac4d34845` |
| `report-first-pass.stats.tsv` | 995 | 4 | `9fd9c79454814e5b9a3376dd268fbd570637ad6abe088960a94146157c68d222` |
| `report-first-pass.unique_genes_matrix.tsv` | 68725 | 2439 | `b4a1e7bcc6a67484ddbfca0846d22e4ecfb2b01b9c6456f34332e57d299fc244` |
| `report.gg_matrix.tsv` | 89033 | 2813 | `cfa14505541c189572f34a73c7e8d1db86f0e0b49730faa7b517da08b52ffba7` |
| `report.log.txt` | 12577 | 194 | `cb88b391b66730b6e0f433f96cbb8c89a92d59de0937352c6b18508d7c44d12d` |
| `report.pg_matrix.tsv` | 402815 | 3678 | `cf2bfff65e40d00df3967468c60de1d4e079e4cabf4cd01a66101c6fd4b0d383` |
| `report.pr_matrix.tsv` | 4080560 | 25230 | `221eb72e32ac176afc3af2345c574514a9558320bce04b582b458b159883554a` |
| `report.stats.tsv` | 1000 | 4 | `8fa4d18a95b09dcc874554814fdeef62f0627e2a28ae16b78993705990b904d6` |
| `report.unique_genes_matrix.tsv` | 73303 | 2436 | `408cc2125f04d05b31b1f0bbb1e6048d7b3c0cecfa3e041d7dc2ec870ac0be18` |
| `run_diann.bat` | 1639 | 45 | `e09d62c00b75768413ef16d94ec412463d9157363cd3a78c17f2ad817e244e57` |
| `validation_log.txt` | 6550 | 104 | `732aa7bdb7ff53b9ade43d24fc7e554d8f954fee171d21281e7562cf4eeffe44` |
| `validation_report.gg_matrix.tsv` | 39063 | 2362 | `0adb431e1a93ac8572b5141b0664573df41267e37725a45ec1fbdd072c639599` |
| `validation_report.log.txt` | 7093 | 101 | `f0107aa746c867b69a06670dac30dc91c59e74d5f9e65404b9b72c807ed22ab7` |
| `validation_report.pg_matrix.tsv` | 268711 | 2710 | `f4fc7be4f158abac36cc30a9b7c4f08ea59751b3cdeecbfdd412fe0606a61459` |
| `validation_report.pr_matrix.tsv` | 2839581 | 18631 | `085b371e91ce1a9080dc0adec358d767d8b14bc551c0e0fc5410d660f2753b63` |
| `validation_report.stats.tsv` | 564 | 2 | `2d8a8ed9c7428fca588db3fc0b8680a95103f222a97c237f77ccaf4d7afcb1c0` |
| `validation_report.unique_genes_matrix.tsv` | 30914 | 2027 | `6a874cb18e4f343eec254dbd420e708c522790c12b91058b34997e2440eece5b` |

### `report.tsv` (gzipped)

`report.tsv` is stored as `report.tsv.gz` (gzip level 9, Python `gzip`). The .gz holds the source
bytes without change (CRLF line endings). Decompress it to get the original file.

| File | Bytes | SHA-256 |
|---|---|---|
| `report.tsv` (source, before gzip) | 51680673 | `472c7d83a666bbfc1f92eccdcc70cff4e711730a79d4ef4e697c494224007e25` |
| `report.tsv.gz` (as stored in the repo) | 13578258 | `0d97d6b7128bd0f2577ceb6ea92ee5b9ffefb72e1928ffa5b02bc7a333fd6621` |

The .gz was checked: it decompresses to the source SHA-256 above.

### Not here (5 MB or larger)

Source sizes in bytes: `report-first-pass.tsv` 44460128,
`validation_report.tsv` 15775135, `report-lib.tsv` 70660939, `report-lib.tsv.speclib` 6738149,
`report-empirical-lib.tsv` 93577559, `report-empirical-lib.tsv.speclib` 8795858,
`report-lib.predicted.speclib` 2407739337. They stay on the local copy.
