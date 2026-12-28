# tables/

## Table1_participant_methods.tsv

- Content: methods, one row per site: 13 participating laboratories and the organizer data (site 42). 14 rows and 13 columns (tab separated).
- Source: Ben's Downloads copy of the Drive file "Table1_participant_methods_HEADER_VERIFIED.tsv" (`/Users/ben/Downloads/Table1_participant_methods_HEADER_VERIFIED.tsv`).
- The repo copy is NOT byte-identical to that file. The Institution, Country and Serial columns were removed for participant blinding (a country plus an instrument can identify a lab). Tokens inside "Acquisition method file (header)" cells that held a surname, a lab name or a person's initials are replaced by "[redacted]". Other cells are unchanged, except the cells corrected on 2026-12-28 (next line). The full original, with Institution, Country and Serial and without the redactions, is kept locally at `ignoreSprgData/confidential/Table1_participant_methods_FULL.tsv` (git-ignored).
- Corrected 2026-12-28 from the raw file headers and the participants' methods documents: gradient and run time are now separate (sites 02, 03, 04, 05, 09, 10, 11, 12, 41); FAIMS, SPS-MS3 and software for site 12; Detail source for 03, 05, 09 and 12; DDA and MaxQuant removed for site 09 (questionnaire only, no DDA files deposited).
- Drive file ID or link: not known here. Not checked.
- Columns: Site, Instrument (header), Acq software (header), Acq date (header), Acquisition mode, Quant strategy, Gradient / LC (header .meth or LC method), RT span (header), Fragmentation, Data-processing software, Acquisition method file (header), Detail source, Data role.
- `Data role` (added 2026-12-28): 12 rows are "participant, reported ratios", site 05 is "participant, raw data only" and site 42 is "organizer data". The terms are defined in `FINDINGS.md` → Decisions (Participants and data).

Compared against: the poster methods table (`poster/README.md`) and `paper_figures/README.md` and the header of `paper_figures/fig3_expected_vs_observed.ipynb`.

## Gaps and conflicts

### Cells that say "not reported"

The Institution, Country and Serial columns are removed from the repo copy (blinding). Among the remaining columns:

| Site | Data-processing software |
|------|--------------------------|
| 05 | "not reported" |
| 12 | (filled: "Proteome Discoverer 3.0"; the methods file says "Thermo Discoverer 3.0") |
| 41 | (filled: "Trans-Proteomic Pipeline v6.1.0") |
| 42 | (filled: "EncyclopeDIA + DIA-NN + Skyline") |

- Site 42 has "Detail source" = "Headers only (questionnaire + docx blank)".
- Poster row for site 12 has software "NA". Table 1 has "Proteome Discoverer 3.0".
- Site 05 is the only row with "not reported" in software.

### Site 05

- Table 1 has a full row: instrument "Bruker timsTOF Pro AND Thermo Q Exactive".
- `paper_figures/README.md` said "site 05 | fake site" (corrected 2026-12-28).
- `fig3_expected_vs_observed.ipynb` header: "EXCLUDED: 05, 42, 14/Templates (placeholder 'FAKEPEPTIDE' data)."
- Resolved (Ben, 2026-12-28): site 05 is a real laboratory that sent raw data and no ratios. Only its result files are placeholders. Table 1 keeps the row. The poster has no site 05.
- Site 42 is organizer data. Table 1 keeps the row. Figs 3 and 4 do not use it; Figs 2 and 5 do.

### Site 41

- Poster row for 41: "Exploris 480", "DDA", "Spectral Counting". Table 1 says "Thermo Orbitrap Exploris 480", "DDA, triplicate", "Label-free DDA". Quant strategy differs: "Spectral Counting" (poster) versus "Label-free DDA" (Table 1). The Fig 3 header says "counts {41} : spectral-count-like integers".

### Splits on the poster, single rows in Table 1

| Site | Poster rows | Table 1 (one row) |
|------|-------------|-------------------|
| 07 | 7A "DDA + DIA"; 7B "DDA + DIA (short gradient)" | Gradient: "120 min gradient / 180 min total; short-grad variant 90 min / 150 min". RT span: "DIA 180 min; short-grad 150 min" |
| 10 | 10A "Fusion + FAIMS"; 10B "QE" | Instrument: "Thermo Q Exactive (Classic) AND Orbitrap Fusion (FAIMS)". Poster order is Fusion = 10A, QE = 10B. The Fig 3 CURATED map has 10A = "10-QEx_pepQuant.tsv" and 10B = "10-Fusion_pepQuant.tsv", and its header says "10A/10B (QE/Fusion+FAIMS)". Poster and notebook assign A and B in opposite order. |
| 14 | 14A "GPF + DIA"; 14B "GPF + DIA + Prosit" | Acquisition mode: "DIA, 8 m/z staggered (390-1010) + GPF library + Prosit library". Software: "Scaffold DIA v3.3.1" |

Table 1 has no A/B key column. Add A/B rows or an A/B note before the paper uses Table 1.

### Software and instrument differences, poster versus Table 1

| Site | Poster | Table 1 |
|------|--------|---------|
| 01 | "Spectronaut v15" | "Spectronaut v15 (directDIA)" |
| 02 | "FragPipe v19, DIANN v1.8" | "FragPipe v19 + DIA-NN 1.8.2b11" |
| 03 | "Walnut v1.12.31" | "EncyclopeDIA/Walnut v1.12.31 + Skyline 22.2" |
| 04 | "FragPipe v19, DIANN v1.8"; "timsTOF Pro" | "FragPipe v19 + DIA-NN 1.8.1"; "Bruker timsTOF Pro 2" |
| 06 | "DIANN v1.8" | "DIA-NN v1.8" |
| 09 | "DIANN v1.8, MaxQuant" | "DIA-NN 1.8.1" |
| 14 | "EncyclopeDIA" (14A and 14B) | "Scaffold DIA v3.3.1" |
| 41 | "Trans-Proteomic Pipeline v6.1.0 (Comet + PeptideProphet)" | "Trans-Proteomic Pipeline v6.1.0" |

- Same on both: site 07 "Spectronaut Pulsar v16"; site 10 "Proteome Discoverer v2.5"; site 11 "MetaMorpheus v0.0.320".
- Site 02, 04: poster says DIANN v1.8. Table 1 gives patch versions (1.8.2b11, 1.8.1). Site 04 and 02 share the poster text but differ in Table 1.
- Site 14: the poster says EncyclopeDIA. Table 1 says Scaffold DIA. The participant's own questionnaire (`data/reported/14/14-generalQuestion.txt`) says "Scaffold DIA v3.3.1", so Table 1 is right.

### Acquisition method wording

| Site | Poster | Table 1 |
|------|--------|---------|
| 03 | "GPF + DIA" | "DIA, 20 m/z windows + GPF chromatogram library" |
| 06 | "DIA" | "DIA, 8 m/z staggered + 6 GPF chrom. library" |
| 07 | "DDA + DIA" | "DIA, 50 overlapping windows + DDA hybrid library" |
| 09 | "DDA + DIA" | "DIA, variable isolation windows"; quant: "Label-free DIA" |

### Other gaps

- Poster has 12 site numbers. Table 1 has 14. Missing from the poster: 05, 42. The poster says "14 research groups".
- Site 42: "Acq date (header)" = "2022 (header clock)". Not a full date.
- Site 14: "Gradient / LC" = "120 min gradient (3-42% B in 120 min; 180 min total method)". "RT span (header)" = "148 min". The gradient agrees with the file header (2026-12-28).
- Site 05: the gradients come from the docx only. The header says timsTOF Pro; the docx says Pro 2 and SCP. Two instruments in one row.
- The EncyclopeDIA queue in `paper_figures/README.md` lists "sites 02, 03, 06, 07, 09, 14, 42" for Orbitrap and "sites 01, 04" for ToF. Table 1 lists site 42 as an "Exploris 480" and site 01 as "Bruker timsTOF HT". These agree.

## sPRG2022_participants_sdrf.tsv

- Content: SDRF-Proteomics file for the participant runs. 161 rows (runs or TMT channels) and 28 columns.
- Source: Lindsay's Google Drive file "sPRG2022_participants_sdrf.tsv" (Drive id `1OjVVf8cBITmCtk-M1Rj_jM6pLDdoJmMn`, modified 2026-07-07; the outline links to it). Copied without change.
- SHA-256: `473c9e6441673b708b7a438f2821731d017f0d39d82d976f1d03427c0d19e5bc`.
- Blinding: grep for every term in `blinding_terms.txt` and for email and ORCID patterns gives no hits. Labs are named `Lab01` to `Lab42` (site IDs).
- Checks (2026-12-22): `parse_sdrf validate-sdrf` (sdrf-pipelines 2.0.0, structural only, no ontology check) passes with two warnings (no `comment[sdrf version]` and `comment[sdrf template]` columns). The proportion columns for A, B and C equal `design/mixture_design.tsv`. 14 labs (01-07, 09-12, 14, 41, 42). Lab42 has only the three `42_exploris480_DIA` runs (no stability runs). Lab12 rows give high-pH reversed-phase fractionation.
- Not checked: that every `comment[data file]` exists on MassIVE.
