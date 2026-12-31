# FINDINGS

## Established

### Tripwires
- **Expected species ratios.** Source: `design/expected_ratios.tsv`, made by
  `design/expected_ratios.py` from `design/mixture_design.tsv`. Do not copy the values here.
  Trout is 1 in all comparisons, by design.
- **Recorded figure numbers (reproduced here; not blind-verified).** Source:
  `paper_figures/README.md` (Lindsay Pino), notebook descriptions for
  `fig5_homology.ipynb`, `supp_shared_peptide_labels.ipynb` and `supp_ortholog_abundance.ipynb`.
  A verify-regenerate must reproduce them before the manuscript uses them. Done for all three
  (Notebook verify-regenerate).

### Rebuilt justRatios (verified, 15 submissions)
- `data/justRatios/recalculated_ratios.tsv` (from `scripts/build_just_ratios.py`) covers all 15
  curated submissions: 01, 02, 03, 04, 06, 07A, 07B, 09, 10A, 10B, 11, 12, 14A, 14B, 41.
  Blind verifiers recomputed every cell from `data/reported/` without the build script:
  first 90 of 90 cells (10 labels), then 45 of 45 cells for 01, 02, 03, 04, 06 (maximum
  relative difference 3.7e-6, the verifier's 6-digit rounding; all peptide counts equal).
  Adding 01–06 left the 90 earlier rows unchanged (2026-12-03).
- Convention: ratio = 2^median of per-peptide log2 ratios; peptides as reported by each
  participant (site 07 rows are precursor IDs); species as labelled by the participant.
- Limitation: the per-peptide median is not valid for count data (41 gives exactly 2, 0.5, 1)
  or for values with one significant digit (14B gives exactly 20, 0.1, 1).
- Site 07 human A/C is about 2.6 in both the reported and the recalculated values. The bovine
  and trout values are near expected.

### Sample distribution (searched 2026-12-23, updated 2026-12-29)
- The study sign-up form has 40 entries from June 2022 to January 2023. One person is there twice, so
  39 people signed up. Organizers are among them. The Methods use this number (Lindsay, 2026-12-29).
- This is a count of people, not of sample sets. No file in this repo or the private repo gives the
  number of sets handed out.
- The planning document says that dried sets are "handed to anyone who wants them" at a conference,
  and that the participant ID comes later by email. It plans "300 to 400 total sets".
- The contact list in the private repo has 41 people. It is a list of contacts, not of sets: two
  people share site 05, and organizers are on it.
- 16 of the 41 people have a participant number: 01 to 14 (two people for 05) and 41. Folders 15 to
  40 are blank templates made in advance. So the folder count is not the number of sets.
- The planning document also says, for the stability set, "Only have drawer (above) and -20C". So the
  planned −80 °C set was not available for the January 2023 runs.

### How reported ratios were summarized
- Convention for this section: all pepQuant rows with a mapped species; zero counts as a value.
  Blind-verified 2026-12-23 from `data/reported/` (a verifier recomputed them without the docs).
- Sites 01 and 03: all 9 reported ratios equal the ratio of summed quantities, after rounding.
- Sites 02 and 04: the same sum over rows with a value in both samples is close (within 3.3 %)
  but not equal.
- Site 06 (log2 quantities): each reported ratio is within 3 % of the ratio of mean log2 values.
  Only 1 of 9 is equal after rounding. So this is an indication, not proof. Every summary of linear
  quantities that was tried (sum, mean, median, geometric mean) is wrong by more than 4-fold for at
  least one ratio. The methods text says that intensities "were divided" and names no log scale.
  The Results say "consistent with". Do not ask the participant (Ben, 2026-12-28).
- Interquartile range of log2(A/C), 13 submissions (no 14B, no 41): site 12 is 1.24 (human, rank
  3 from narrowest), 0.80 (bovine, rank 3) and 0.19 (trout, rank 1). Site 12 is not a broad one.
  Rows are not the same unit in all submissions (07 is precursors).

### Notebook verify-regenerate (repo data, 15 submissions)
- fig3, fig4, `supp_reported_sample_ratios` and `supp_shared_peptide_labels` run from
  `data/reported/` with default paths and reproduce the outputs recorded in Lindsay's committed
  notebooks exactly: fig3 137,056 peptide points; fig4 137,595 rows; supp_reported 135 points;
  supp_shared all 8 sequence-class counts and all 30 summary rows (label x species: n,
  fractions, ratios at 3 decimals). So `paper_figures/output/` is reproducible from this repo.
- Fig 2, `fig5_homology` and `supp_ortholog_abundance` run from `data/site42/DIANN_out/` (Lindsay's
  files, merged 2026-12-15) with default paths. Their printed text output equals the output
  stored in Lindsay's committed notebooks (only temp paths and path slashes differ), and the
  `paper_figures/README.md` ortholog numbers match. The PNGs differ in pixels (other OS and
  renderer) but look the same side by side. Run: matplotlib 3.9.4, pandas 2.3.3, numpy 2.0.2.
  The committed renders were kept. These are reproductions, not blind verifications.
- The README ranges are now checked: human+bovine shared fraction of "Human" peptides is
  40.8–44.2 % in 09, 04, 02, 07A, 07B; their unique-human A/C is 9.30–17.97.

### Site-42 stability and homogeneity (EncyclopeDIA report)
- Input: `data/site42/sPRG_stability_homogeneity_QuantReport.elib.peptides.txt` (sha256 in
  `data/site42/README.md`). 23,474 peptides (carbamidomethyl stripped), 15 files. Notebook:
  `paper_figures/supp_stability_homogeneity.ipynb` (commit 03b331b).
- Medians are blind-verified (2026-12-03). A verifier recomputed all 45 cells (5 conditions x 3
  species x 3 comparisons) from the raw report and the R script, without the notebook. All 45
  medians (3 decimals) and all peptide counts are equal. Convention: median-normalised log2
  abundance (R script lines 69-76), peptide base sequence, species-unique by study-FASTA digest
  (1 missed cleavage, minimum length 6, from `01_digest_combined_proteomes.R`), non-zero on both
  sides. Table: `paper_figures/data/supp_stability_homogeneity_medians.csv` (git-ignored; made by the notebook).
- Human A/C (expected 15) is 8.13 (01), 7.95 (06), 7.93 (11), 7.32 (neg20), 7.13 (initial).
  A different label rule (Protein-column `_HUMAN`, condition 01) gives 8.8. The shortfall does
  not depend on the label rule.
- With 0 missed cleavages the medians move by 0.06 log2 or less.
- The `neg20` condition differs from 01, 06 and 11 for bovine and trout A/C (notebook medians).
  The ASMS 2024 poster PDF labels the four stability panels "Room Temperature" (Batch 01, 11,
  06) and "-20 °C" (Batch 06), after storage "for a period of ~6 months". The match to the file
  names `RT` and `neg20` comes from the names and the panel order (`data/site42/README.md`).
  Lindsay confirmed it (2026-12-22): `RT_01/06/11` are room-temperature batches and `neg20_06` is
  the −20 °C set. No −80 °C run is in the deposit; Lindsay is not sure one existed. The "initial"
  runs are the files `42_exploris480_DIA_A/B/C` (same names as the DIA-NN input); they
  were made to see how mixing and storage went (Ben, 2026-12-28).
- Search settings (metadata table of `230109_RT_01B.mzML.elib`, Lindsay's Drive folder
  "stability"; SHA-256 `323fac76...792c4c`): EncyclopeDIA 1.12.31, library `humancowtrout.dlib`,
  ptol/ftol/lftol 10 ppm, trypsin, CID, 5 quantitative peaks (minimum 3), Percolator 3.01 at 0.01,
  quantify across samples true. One of 15 per-run files was read.
- The library file is not deposited. The only `.dlib` in MSV000097233 (full anonymous FTPS
  listing, 1,088 files, 2026-12-26) is `updates/2026-12-03_sprg_6e5e58e1/search/
  sPRG_combined_library.dlib`, 3,186,954,240 bytes. Drive `humancowtrout.dlib` is 3,179,237,376
  bytes. No file in the dataset has that size. Contents not compared.
- The poster prints different human A/C medians than this repo: 8.283 (Batch 01), 8.096 (11),
  8.11 (06), 7.453 (-20 °C), against 8.13, 7.93, 7.95 and 7.32 here. The cause is the species labels: the
  poster's R code used the deposited `Combined_proteomes.fasta` (NCBI trout), not the study FASTA (UniProt
  trout). With that file, all 12 poster medians reproduce to 3 decimals (checked 2026-12-28).
- Site 42 searched a database with NCBI RefSeq (`XP_`, `YP_`) trout entries. 3,179 of 23,474
  peptides are not in the study FASTA digest. So trout-unique counts from the study FASTA
  undercount trout for site 42.
- **The search sets the site-42 human A/C (blind-verified, 2026-12-28).** A verifier recomputed these
  values from the raw reports without the docs or the first code. Convention: stripped peptide
  sequence, species-unique by study-FASTA digest (up to 2 missed cleavages, minimum length 6), a
  value in both A and C, 2^median log2. EncyclopeDIA values are median-normalised.
  - The same three "initial" files give 7.13 with EncyclopeDIA (4,810 human peptides) and 14.00
    with DIA-NN (1,503; `data/site42/DIANN_out/report.pr_matrix.tsv`).
  - EncyclopeDIA on the peptides that have A and C values in DIA-NN: 13.16 (initial), 14.77 (01),
    14.68 (06), 14.53 (11), 16.59 (neg20). On the other peptides: 4.63, 5.59, 5.23, 5.39, 5.12.
  - DIA-NN has no C value for 3,391 of the 4,894 human peptides that have an A value.
  - Limit: this does not show the cause. Background signal in C is a possible cause, not tested.
- The R script's correlation and heatmap block does not run (it uses undefined `col_groups`
  and `mat`). It was not ported.

### Participant instructions (primary source for the sample and the study rules)
Source: `sPRG 2022 Multi-species LFQ Study - Information for Participants_20221108.docx`
(public MassIVE `methods/`; local copy `ignoreSprgData/sprg_account/`). It holds the FTP login:
do not copy it. It says:
- Each tube A, B, C holds "25 μg dried down peptides".
- Tissues: human liver, cow liver, "lake trout muscle" (NIST RM 8461, SRM 1577c, SRM 1947).
- Digestion: "S-Trap midi protocol long" (version 4.1); 2.5 mg/mL lysate; DTT, IAA, phosphoric
  acid; "digested for one hour at 47 °C with bulk grade trypsin".
- "Peptide concentrations were normalized based on total ion current of preliminary LC-MS/MS
  runs. The digests were mixed in prescribed ratios, aliquoted into tubes, and dried down."
- No spike-in (PRTC or 7x5) is mentioned. The study FASTA has no PRTC or 7x5 entries.
  Lindsay confirmed (2026-12-22) that none were added.
- Digestion: Worthington TPCK-treated trypsin; all protein prep followed the S-Trap protocol
  (Lindsay, 2026-12-22). Protocol version, 47 °C and 1 h come from the instructions.
- 24 h total instrument time limit. Proteotypic peptides are recommended for quantification.
- Co-authorship "is dependent on depositing data and providing these detailed manuscript-ready methods."

### Design history (planning notes, not a record of what was done)
Source: Drive doc "OLDE sPRG 2021 Whole-Proteome mix" (`19yhV1nyiISPInwjCMnTCywsIGZ0yJB6s7dYoheUQsTU`).
- Its final design lines equal `design/mixture_design.tsv` (50/45/5, 50/20/30, 50/3/47) and its
  ratio lines equal `design/expected_ratios.tsv` (human 3/45, 3/20, 20/45; cow 5/47, 5/30, 30/47;
  "Min ratio 1:1.5, max ratio 1:15").
- It plans "+ PRTCs/7by5s (or equivalents)" in each mix. The participant instructions do not
  mention them. Lindsay confirmed (2026-12-22, project thread) that no spike-ins were added.

### Participant-reported ratios (read from file, 15 submissions)
- Source: `data/justRatios/reported_sample_ratios.tsv` (values as the participants typed them).
- Trout ranges: A/C 0.98–1.16, A/B 0.90–1.43, B/C 0.70–1.20 (expected 1).
- Direction of change is correct for human and bovine in all three comparisons: 15 of 15.
- Human A/C 1.12–11.65 (expected 15): 15 of 15 below expected. Bovine A/C 0.11–0.88 (expected
  0.106): 15 of 15 at or above expected.
- Human A/C, reported vs recalculated (peptide median): within 1.2-fold for 6 (04, 07A, 07B,
  09, 11, 12). Reported more compressed than the peptide median for 6 (14A 1.47-fold, 01 1.55,
  10B 2.18, 10A 2.87, 03 6.34, 06 13.8). Recalculated lower for 02 (0.72-fold). Not comparable
  for 14B and 41 (data types).
- Site 09's note says it summed "all the peptide intensity" and "did not do any filter for
  peptides" (`data/justRatios/reported_notes.tsv`).

### Fig 6 DIA-NN reanalysis (Orbitrap sites)
- Input: `data/reanalysis_diann/` (DIA-NN 1.8.1; settings, versions and checksums in its README).
  Notebook: `paper_figures/fig6_reanalysis.ipynb`. Submissions 02, 03, 06, 07A, 07B, 09, 14A, and
  organizer data 42.
- Blind-verified (2026-12-28): a verifier recomputed all 144 ratios and peptide counts from the
  DIA-NN matrices and the study FASTA, without the notebook. All are equal. The verifier had seen the
  overall human A/C ranges before, but no value for a single set.
- Convention: stripped sequence, precursors summed, replicate runs averaged, median of per-peptide
  ratios, a value in both samples. Species-unique = in the digest of one proteome only (Fig 5 settings).
- Human A/C (expected 15), 7 submissions: reported 1.12-9.63 (median 2.22). Reanalysis with
  species-unique peptides 9.51-14.90 (median 14.28). The same search with DIA-NN's own species labels
  (`Protein.Names`) 1.22-1.51 (median 1.34).
- Bovine A/C (expected 0.106): reported 0.11-0.88; species-unique 0.103-0.145; DIA-NN labels
  0.136-0.228. Trout A/C is 0.97-1.05 in the reanalysis.
- So the new search alone does not bring the human ratio near 15. The choice of species-unique
  peptides does. The participants' own species-unique peptides give 9.56-17.97 for the same seven
  submissions (`supp_shared_peptide_labels`, stored output).
- Sites 01 and 04 (timsTOF) did not finish on a computer with 32 GB of memory, also with 4 threads and
  15 ppm fixed mass accuracy.
- The site 04 files `analysis.tdf_bin` on MassIVE have zero-filled blocks (33, 24 and 20 frames in
  A, B and C, of about 56,944 each; checked 2026-12-24). DIA-NN prints "cannot read frame". The
  organizer copies are intact.

### Methods check against the raw files (2026-12-28)
- Method: the first 3 MB of 21 Thermo `.raw` files and 4 Bruker `analysis.tdf` files on MassIVE (`raw/` and
  the update folder) hold the instrument method as text. 1 to 4 files per site were read, not every run.
  All 13 participating laboratories and the organizer runs are covered. Not blind-verified.
- FAIMS: two sites, 10 (Fusion) and 12 (Eclipse; TMTpro SPS-MS3). The set voltages are also in the scan
  records at the end of the files (1 file for site 10, 2 for site 12). A site 02 file has none (control).
- Gradients and run times: `tables/Table1_participant_methods.tsv`. The site 05 gradients come from its
  docx only. The older range of 35 to 180 min mixed gradients with run times.
- DDA and DIA files were both deposited by 02, 04, 05 and 07. Sites 02, 04 and 07 used the DDA for a
  library. Site 09 deposited DIA only; its MaxQuant and DDA answers have no files.
- Organizer runs (site 42, room temperature and -20 °C): one method on all files read.
- Raw files cannot confirm search software. Those names come from the participants.
- DIA-NN quantity: `report.pr_matrix.tsv` (site 42) equals `Precursor.Normalised` in `report.tsv.gz`
  for all 63,814 values (precursor and run).

### DIA-NN versions (read 2026-12-28)
- The licence file of 1.8.1 names no type of user. The Academia licence of 2.x says "solely for the
  purpose of academic research or education". It does not name government users. It allows cloud
  computers, and computers "not in your immediate possession", only for collaborative use.
- Newest versions found: 2.7.0 Academia and 2.8.0 Enterprise (GitHub `vdemichev/DiaNN`).
- No source gives the memory need for timsTOF files, for any version.
- One version must be used for the whole of Fig 6. A newer version means a new search of all DIA
  submissions and of site 42 (Figs 2, 5 and 6), and a decision by Ben and Lindsay.

### In-silico homology overlap (study FASTA)
- `paper_figures/supp_homology_overlap.ipynb`: unique tryptic peptides from the three species
  FASTA files (cleave after K/R, not before P; up to 2 missed cleavages; length 6–50; I and L
  distinct; settings from `supp_shared_peptide_labels.ipynb`). The original R code
  (`bin/00_picking_species/sequence_overlap.R`) used RefSeq, 0 missed cleavages, length 7–40.
- Counts (recomputed with separate code, 2026-12-03; all equal): human 2,528,038; bovine
  2,527,417; trout 2,754,261. Shared human & bovine 888,100; human & trout 147,303; bovine &
  trout 143,835; all three 134,334. Exclusive: human+bovine 753,766, human+trout 12,969,
  bovine+trout 9,501.

### Data provenance
- `data/reported/MANIFEST.tsv` sha256 and size are for the bytes stored in git. Text files
  added from Windows are stored with LF line endings, so sums taken on a CRLF working copy do
  not match (found and fixed for sites 01–06, commit f41da6e). Compute sums from the repo copy.
- The site 01–06 files came from the organizers' study folder (Lindsay, PR #3). Their
  unredacted `generalQuestion` files are in the private repo (`sources/generalQuestion/`).
  `02-speciesRatios.xlsx` was not added: its file metadata names its creator; no code reads it.
- MassIVE dataset page (fetched 2026-12-03) shows "MassIVE MSV000097233", "Partial Public
  PXD061455", licence "CC0 1.0 Universal". The page does not show the file count, size or FTP link.
- Public MassIVE content (anonymous FTPS listing, 2026-12-03, `ftp://massive-ftp.ucsd.edu/v09/MSV000097233/`;
  manifest and commands in `ignoreSprgData/manifest/`): 953 files, 236,556,008,665 bytes.
  Folders: `raw/` (939 files), `search/` (12: five FASTA files and participant parameter
  files), `methods/` (participant instructions docx), `ccms_parameters/`. The `ccms_peak`
  symlink is access-denied.
- The deposit is public: anonymous FTPS lists all of it. (The page label "Partial Public"
  does not mean hidden files.) Top level: `ccms_peak`, `methods`, `raw`, `ccms_parameters`,
  `search`. There is no `result` or `other` folder.
- The original deposit has **no participant result files**: no file name contains "pepQuant" or
  "sampleRatios", and there is no DIA-NN `report.tsv` or `report.pr_matrix.tsv`.
- MassIVE update (anonymous FTPS listing, 2026-12-03, later the same day): the folder
  `updates/2026-12-03_sprg_6e5e58e1/` adds 142 files (about 207 GB). No earlier file was removed.
  It holds the 15 site-42 raw files (twice: `raw/` and `search/42/`), the stability library,
  FASTA and quant report (SHA-256 equal to `data/site42/`), `abrf_ratio.sky.zip`, the 33 site-08
  runs, the site 07–11 and 14 result files (SHA-256 equal to `data/reported/`) and a failed
  DIA-NN run. All 93 account-folder files that were missing from MassIVE now match an update
  file by byte size. File-by-file map: `REPRODUCE.md`.
- The same update made public the unredacted questionnaires of sites 07 (two), 09, 10, 11 and 14
  and the site 07 methods docx. They contain names and emails next to site IDs. They are now
  removed: none of the seven paths is in the anonymous MassIVE listing of 2026-12-04 (`ignoreSprgData/manifest/massive_manifest_20261204b.tsv`, 1,089 rows). The questionnaire files still public
  (`other/08-generalQuestion.tsv`, `raw/08/08-generalQuestion.tsv`, `search/42/generalQuestion.tsv`)
  are 679-byte blank templates. The originals are in the private repo.
- File accounting (2026-12-03): the dataset page says "Number of Files: 1,065", "Total Size:
  291.54 GB". The FTPS listing has 953 files outside `ccms_peak`. The files page filtered to
  collection `ccms_peak` says "Hits 1 ~ 30 out of 112" (MassIVE-made mzML). 953 + 112 = 1,065,
  so every file in the deposit is accounted for. Collections listed: ccms_parameters,
  ccms_peak, methods, raw, search.
- The original `raw/` has no site 42 files (no 42 A/B/C runs, no stability or homogeneity runs); the 2026-12-03 update adds them. Raw prefixes present: 01, 02, 03, 04, 05, 006, 007,
  09, 010, 011, 12, 14, 041.
- The sprg account FTP folder `/2022 Multi-Species Standard Study/` (listed 2026-12-03 by Ben
  with `tools/ftp_manifest.py`; listing in `ignoreSprgData/manifest/sprg_account_study.tsv`)
  has per-site folders 07–42, `fasta/` and the participant instructions. It has **no folders
  01–06**.
- Participant result files with data (pepQuant above 106 bytes) are present for sites 07 (two
  gradients), 09, 10 (Fusion, QEx), 11, 12, 14 (two libraries) and 41. Sites 08, 13 and 42 have
  only blank templates (pepQuant 106 bytes, sampleRatios 81 bytes). Folders 15–40 are blank
  templates.
- `08/` has 33 raw files dated 20260626 (Astral 2x and 3x GPF-DIA, Orbitrap 6x GPF-DIA; about
  172 GB). Table 1 has no site 08. Since 2026-12-03 these runs are on public MassIVE.
- `42/` has the A/B/C runs, the stability runs (`230109_RT_01/06/11`, `230109_neg20_06`), an
  EncyclopeDIA folder, an R folder and `abrf_ratio.sky.zip`.
- FASTA files are pinned by SHA-256 in `design/fasta_sha256.txt`. Entry counts (`grep -c '^>'`):
  cow 23,844, human 20,607, lake trout 35,813, contaminants 71; the concatenated FASTA has
  80,335, the exact sum. The participant instructions give cow 23,849, human 20,619, lake trout
  35,815 and a total of 80,354. The files are self-consistent; the instruction numbers do not
  match the files. Use the counted values in Methods.
- Method docx in the account folder (size in bytes; 20,393 = blank template): filled for 07
  (19,685), 09 (21,311), 10 (24,754), 11 (16,820). Blank for 08, 12, 13, 14 (`Templates/`), 41, 42.
- Account-folder `sampleRatios` files for 08, 13 and 42 are the template with the row
  "cow 0.5 2.22 1.11 *this is fake data". The other sampleRatios files hold reported values.

### Ben's drive folder `2021 sPRG Material` (checked 2026-12-04)
- Source: Ben's external drive, folder `2021 sPRG Material` (269 GB, 1,409 files). Inventory:
  `tools/drive_inventory.py`; output `ignoreSprgData/manifest/drive_2021_sPRG_Material.tsv`
  (path, size, SHA-256 for files under 200 MB, SHA-256 without CR bytes, local match, MassIVE size
  match). MassIVE listing used: `ignoreSprgData/manifest/massive_manifest_now.tsv` (anonymous
  FTPS, 2026-12-04, 1,096 rows).
- **No `DIANN_out` and no SDRF.** A search of the whole folder for `*sdrf*`, `*pr_matrix*`,
  `report*.tsv`, `*.parquet`, `*.speclib` and `*diann*` finds only `02-diann-report.auto.pipeline`
  and `04-diann-report.auto.pipeline`. The folder `otherFiles/2022-6-3 DIA Test/2022-6-6 DIA-NN/`
  is empty.
- Already held: the site 01–06 result files and the original questionnaires equal the repo and
  private-repo copies after CR removal. The files of sites 07–14 and 41, the five FASTA files
  and the stability report have the same SHA-256 as the repo or `ignoreSprgData/fasta/` copies.
  All raw files and all `.d` bundle files of the participant sites and site 42 have a byte-size
  match on public MassIVE.
- Blank templates only: `otherFiles/42Folders/` (01–42), `otherFiles/chatgpt/`,
  `otherFiles/user files/` and `02/02-sampleRatios.tsv` ("FAKEPEPTIDE" or "this is fake data").
- Methods documents not held before (copied to the private repo,
  `sources/drive_2021_sPRG_Material/`, with SHA-256 in `notes/drive_2021_sPRG_Material_copies.tsv`):
  01, 02, 03, 04, 06; two versions for 05 (16,114 and 16,605 bytes); `12/12_Method.txt`. The site
  14 and 41 methods docx on the drive are the blank template (20,393 bytes).
- `manu/Supplemental File - Participant Methods.docx` (drive copy, 51,315 bytes, 2025-02-27; in
  the private repo): appendices 1, 2, 3, 4, 5, 6, 7, 9, 10, 11, 12 and 41. Appendix 12 says
  "Coming" and Appendix 41 says "coming". Appendix 5 has no Data Analysis section. There is no
  Appendix 8, 13, 14 or 42.
- Site 08 holdings (all sources checked): 33 raw files on public MassIVE, blank templates in the
  account folder and on the drive. No results, no questionnaire, no methods, no Table 1 row.
- The site 05 methods docx has LC-MS/MS sections for QE and timsTOF Pro2, and no data-analysis
  section. A site-05 note in the folder states that site 05 sent no results. Its raw files are
  on public MassIVE.
- `12/12_Method.txt` (dated 2025-03-03) gives TMT labelling, high-pH fractionation, an Orbitrap
  Eclipse with FAIMS Pro, Real-Time Search, and "Thermo Discoverer 3.0" for the search.
- The site 03 methods docx has a table of median ratios (cow A/B 0.22, B/C 0.62, A/C 0.14;
  human 3.12, 0.66, 0.29; trout 1.33, 0.87, 1.19). `data/reported/03/03-sampleRatios_completed.tsv`
  has other values (cow 0.89, 0.99, 0.88; human 1.43, 1.55, 2.22; trout 0.95, 1.11, 1.05).
- Participant settings files: `01_Spectronaut_directDIA_Parameter_Settings.prop`,
  `02-fragger.params`, `04-fragger.params` and `04-diann-report.auto.pipeline` are byte-identical
  to the MassIVE `search/` copies (downloaded and compared 2026-12-04). Not on MassIVE and not in
  the repo: `02-diann-report.auto.pipeline`, `02-LC_separation_methods.csv`,
  `03_proteinquant_{AoverB,AoverC,BoverC}.tsv`. These and `02-speciesRatios.xlsx` are copied
  byte-identical to the private repo (`sources/drive_2021_sPRG_Material/`).
- Other files not held before: the 2021 study proposal, a 2022-10-27 draft of the participant
  instructions, a 2023-11 participant summary (xlsx, in the private repo), talks (2019, 2021,
  2022), `HumanCowTrout_RefSeq.fasta` (2022 DIA test; not the study FASTA), and 2021-11 and
  2022-06 preliminary single-species raw files. The study proposal and the instructions draft do
  not contain "PRTC", "7x5" or "-20".

### Reference
- Outline Google Doc: `18QJtDgi5L8HefKBkEs1rrhlIS3402VlTWjUlQeZ_ISM`.
- Manuscript skeleton Google Doc (nearly empty, not used): `1Cqa1VRWfY8wvQ7yaz6_2uurxziA-ytzOK-OMtN_Uqe0`.
  The review copy of 2026-12-31 is a different Doc; Lindsay owns it.
- Punch list Google Doc: `1rpDNRXkgJLuFEBLToHFUWksX3UH1Bed3f8rF2QelIoQ`.
- Figure placeholder deck (older renders; `paper_figures/output/` is current): `1EmCl5VZGhjlGGun6zTMh0unkcnsr2JbpljRb0r77QSE`.

## Decisions
- **Manuscript format:** the text was written in Markdown in `manuscript/`. When it was finished, it went to a
  new Google Doc for the author review (Ben and Lindsay, 2026-12-31). `manuscript/` keeps the version with
  history. Rejected: write directly in the Google Doc from the start.
- **Outline stays in Google Docs** as the human-checkable source. Agents do not edit it.
- **Citations:** `[PMID:########]` in brackets for now. Rejected: a `.bib` file. Reason: Ben
  wants each reference easy to check by hand.
- **2018 sPRG standard:** use 131 phosphopeptides, the final count in the published paper
  (PMID 37657519) (Lindsay, 2026-12-23). Rejected: 147, from the outline and the MassIVE record.
- **Figure order:** repo order (4 density, 5 homology, 6 reanalysis). Rejected: the outline order
  (4 reported summary, 5 reanalysis, 6 homology). Reason: the repo figures are Lindsay and
  Brian's newer work. Every outline figure item must still exist (main or supp); see the
  outline map in `PLAN.md`.
- **Target journal:** Communications Biology. Rejected: JBT, J Proteome Res, Scientific Reports.
- **Participant blinding:** committed files use site IDs only; identities and authorship
  live in the private repo `neely/sprg-2022-private`. Rejected: keep them only in an ignored
  local folder (no backup, no history, collaborators cannot see it).
- **Protein inference and the species ratios (Lindsay, 2026-12-29).** Figs 2, 5, 6 and the ortholog
  and stability supplements assign species from the study FASTA, not from protein groups. The
  exception is the Fig 6 comparison that uses `Protein.Names`. Fig 3B, Fig 4 and the shared-label
  supplement use the participants' labels. `report.pr_matrix.tsv` keeps only precursors with
  `Lib.PG.Q.Value` below 0.01 (checked in the site 42 `report.tsv.gz`), so protein inference can
  still change which peptides are used. The effect on the ratios is not tested.
- **Species labels for site-42 data:** from the study FASTA
  (`LakeTrout-Human-Cow-Contaminants-sPRG2022.fasta`, the FASTA every participant got), by
  in-silico digest. Rejected: labels from site 42's own search database (it adds RefSeq trout).
  Reason: one label rule for every submission. Consequence: trout peptides that exist only in
  RefSeq are "not in digest" and are not counted as trout.
- **Stability and homogeneity:** keep as a supplementary figure
  (`paper_figures/supp_stability_homogeneity.ipynb`). It supports the Methods paragraph on
  stability and homogeneity. These are organizer test runs, not a participant submission.
  Rejected: leave it out of the paper (the outline figure list has no stability figure).
- **Recalculated ratios (FIG03B, `data/justRatios/`) use the participant's own species labels.**
  They belong to the "reported" view: what each participant's analysis gives. The
  best-practice answer comes from the organizers' reanalysis of the raw files. Rejected: a
  sequence-unique version of FIG03B (proposed by the agent, withdrawn; not in the outline).
- **Data location:** public MassIVE holds the raw files and the search FASTA. Everything else the
  paper needs is committed here with source and SHA-256; files over about 50 MB go to a public
  deposit. Identities never go here. The organizer raw files were deposited on MassIVE
  (update of 2026-12-03). No more files go to MassIVE (Ben, 2026-12-03), with one exception: intact
  copies of the damaged site 04 raw files (Ben, 2026-12-28). Lindsay also asks to add the stability library
  `humancowtrout.dlib` (2026-12-31); Ben decides (`PLAN.md`).
  Rejected: keep paper inputs only on personal drives.
- **DIA-NN `report.tsv` (51.7 MB):** commit it gzipped as `data/site42/DIANN_out/report.tsv.gz`,
  with the SHA-256 of the original (Ben, 2026-12-15). Do not deposit the libraries. Rejected:
  a Zenodo deposit; a column-subset extract; leaving it out.
- **MassIVE identity files:** ask MassIVE to remove the 7 unredacted files of the 2026-12-03
  update; send no replacement (the redacted copies are in `data/reported/`, the originals in the
  private repo). Rejected: upload redacted copies to MassIVE (no more files go to MassIVE).
  Done: removed by 2026-12-04 (Data provenance).
- **History:** the first push was squashed into six commits from `main`, authored as
  benjamin.neely@nist.gov; old local branches with names in their history were deleted, never
  pushed. Rejected: push the 40-commit working history.
- **Agent-written prose:** the draft tags (`[DRAFT PROSE]`, `[FROM REPO]`, `[OUTLINE TEXT]`) and the draft
  notes came out of `manuscript/` on 2026-12-31, when Lindsay finished the text. Git history keeps them
  (last version: `898f9c2`). `PLAN.md` lists the text that still comes from the proposal. The text was made as a proposal, for the authors to replace
  with their own (Ben, 2026-12-28).
- **The expected human A/C ratio is 15 (locked, 2026-12-28).**
  - "Expected" means the ratio that the mixture design sets: 45 % / 3 % = 15
    (`design/mixture_design.tsv`). It does not mean a measured value. All expected ratios come from
    `design/expected_ratios.py`.
  - The measurements agree with it. The organizer A/B/C runs with DIA-NN
    (`data/site42/DIANN_out/report.pr_matrix.tsv`; stripped, species-unique peptides with a value in
    A and C; median) give human 14.0, bovine 0.104 and trout 1.00. The design is 15, 0.106 and 1.
    The peptide medians of submissions 03, 06, 10A, 10B and 14A are 13.3 to 15.5
    (`data/justRatios/recalculated_ratios.tsv`).
  - The organizer values of 7.1 to 8.1 come from the EncyclopeDIA search. The same three "initial"
    files give 7.13 there and 14.0 with DIA-NN. So they are not evidence of a different mix.
  - Lindsay mixed the samples (Ben, 2026-12-28). Do not ask her for proof of the mix.
  - Rejected: a measured
    organizer value as the expected ratio, because it changes with the search.
- **Theoretical and empirical ratios differ: a discussion point, not a bug (Ben, 2026-12-28).** We know
  how the mix was made. The paper discusses the difference as part of "how do you make truth".
- **The three points that the paper must make (Ben, 2026-12-28).**
  1. A harder mixture on purpose. Three-species mixtures were common before this study and there are more
     now. Nearly all are human, yeast and *E. coli*, at fairly tight differences. This one has more
     homology (human and bovine), a background of similar complexity (trout) and more extreme ratios (up
     to 15). It is closer to the real world, and it stress tests instruments and computation.
  2. How do you make a mixture, and what is "truth"? We digested each species, ran the peptides, and used
     the TIC to approximate how much to mix. Other ways: a colorimetric assay at the protein or peptide
     level, or a better protein estimate of the raw material (fat, DNA and metabolites confuse it).
  3. There is still a homology problem. Discuss the big issues and the smaller nuances (an L to I change
     shifts the RT), and how software could improve.
- **Fig 6 uses DIA-NN (Ben, 2026-12-28).** Sites 01 and 04 will be searched the same way. Rejected: wait
  for the EncyclopeDIA run.
- **Organizer ratio table:** a placeholder in the Results, not in the Discussion (Ben, 2026-12-28).
- **Fig 6 layout (Lindsay, 2026-12-28):** ratios grouped by analysis (reported; reanalysis with DIA-NN
  labels; reanalysis with species-unique peptides), one point per submission. Rejected: one row per
  site with the three values joined; peptide density per site (repeats Fig 5).
- **Fig 6 without sites 01 and 04 for now (Lindsay, 2026-12-24 and 2026-12-28):** the figure carries a
  note that says why. Rejected: a smaller library for these two sites, because they would not be
  searched like the others.
- **Participants' reported ratios are observations (Ben, 2026-12-28).** We report what they sent. It
  is not our job to explain why a site got its numbers. Rejected: guesses at the cause (sites 07, 10).
- **Participants and data (Ben, 2026-12-28).** Use these terms and counts everywhere:
  - Participating laboratory: returned raw data or results. 13.
  - Reported result set (= submission): one set of species ratios with its peptide table. 15, from
    12 laboratories. Sites 07, 10 and 14 sent two each. Site 05 sent raw data only.
  - Organizer data: site 42. Not a participant.
  - The paper has two parts. Part 1 uses the reported ratios and peptide quantities. Part 2 is the
    organizers' own analysis of all deposited A/B/C raw data. It leaves out the site-42 homogeneity
    and stability runs. The site-42 A/B/C runs stay in Fig 6.
  Rejected: "14 labs across 7 countries returned data". 14 is the number of Table 1 rows, which
  include site 42. The poster says that samples were distributed to 14 groups in 7 countries.
- **Organizer data (site 42):** site 42 is an organizer site. Its role was to contribute data,
  not to report ratios, so its reported files are the blank templates and only participants are
  in the reported view. Its runs may be included in the reanalysis, and they already feed
  Figs 2 and 5 and the stability supp (Ben, 2026-12-03). It stays excluded in `data/curation.tsv`.
  Rejected: count the organizer dataset as a participant submission.
- **NIST materials are not used for certified values.** The study relies on their homogeneity
  and availability (Ben, 2026-12-04). The fish material is described as SRM 1947a is
  ("homogenized frozen fish tissue"), because SRM 1947a replaced SRM 1947 and no SRM 1947
  certificate can be found. Rejected: keep the outline word "freeze-dried" for the fish. The
  study FASTA is expected to fit SRM 1947a; this is not confirmed (open in `PLAN.md`).
  RM 8461 and SRM 1577c are still available from NIST (Ben, 2026-12-04).
- **Provenance of the trout material (not for the paper).** The SRM 1947 lake trout used in
  the study was surplus stock in a freezer in Charleston that was going to be discarded. Ben
  took it for the study (Ben, 2026-12-04).
- **Drive-only participant files** (02 pipeline, LC methods and speciesRatios; 03 protein
  quant) go to the private repo, not to `data/reported/`, until Ben reads each one. Rejected:
  add them to the public repo now. Reason: settings files can hold names, paths or serials that
  `blinding_terms.txt` does not list; no figure reads them.
- **Per-site status table** is public (`data/site_status.tsv`, site IDs only); the authorship
  column is only in the private copy. Rejected: keep the whole table private. Reason: it is a
  working table for the three organizers, and site-to-author links break blinding.
- **Protocol docs at the repo root** (not in `_dev_neely/`), so Lindsay and Brian see them.
