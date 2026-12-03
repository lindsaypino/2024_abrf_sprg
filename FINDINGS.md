# FINDINGS

## Established

### Tripwires
- **Expected species ratios.** Source: `design/expected_ratios.tsv`, made by
  `design/expected_ratios.py` from `design/mixture_design.tsv`. Do not copy the values here.
  Trout is 1 in all comparisons, by design.
- **Recorded figure numbers (recorded, not re-verified on this machine).** Source:
  `paper_figures/README.md` (Lindsay Pino), notebook descriptions for
  `fig5_homology.ipynb`, `supp_shared_peptide_labels.ipynb` and `supp_ortholog_abundance.ipynb`.
  A verify-regenerate must reproduce them before the manuscript uses them.

### Rebuilt justRatios (verified)
- `data/justRatios/recalculated_ratios.tsv` (from `scripts/build_just_ratios.py`, commit 51ed994)
  covers 07A, 07B, 09, 10A, 10B, 11, 12, 14A, 14B, 41. A blind verifier recomputed all 90 cells
  (label x species x comparison) from `data/reported/` without the build script: 90 of 90
  match, maximum relative difference 4e-10, all peptide counts equal (2026-12-03).
- Convention: ratio = 2^median of per-peptide log2 ratios; peptides as reported by each
  participant (site 07 rows are precursor IDs); species as labelled by the participant.
- Limitation: the per-peptide median is not valid for count data (41 gives exactly 2, 0.5, 1)
  or for values with one significant digit (14B gives exactly 20, 0.1, 1).
- Site 07 human A/C is about 2.6 in both the reported and the recalculated values. The bovine
  and trout values are near expected.

### Notebook verify-regenerate (repo data, 10 submissions)
- fig3, fig4, `supp_reported_sample_ratios` and `supp_shared_peptide_labels` run from
  `data/reported/` (commit 1227492). Sites 01, 02, 03, 04, 06 are skipped (no input files).
- fig3 recalculated ratios equal `data/justRatios/recalculated_ratios.tsv`: 90 of 90 keys,
  maximum relative difference 4.2e-10 (checked twice, separately).
- Versus the outputs recorded in the committed notebooks (15 submissions): fig4 and
  `supp_shared_peptide_labels` have 34,902 fewer rows. This equals the recorded kept rows of
  sites 01, 02, 03, 04 and 06. The per-label rows of the 10 present labels in
  `supp_shared_peptide_labels` are identical to the recorded ones. The fig3 difference (34,653
  peptide points) is not checked per label.
- `supp_shared_peptide_labels` runs with default paths (FASTA from `tools/fetch_fasta.py`).
  "Not in FASTA digest" is 997, the same as the run with the symlink folder.
- Not re-verified: the README ranges "41–44 % shared" and "unique human 9.3–18" (they need sites 02 and 04).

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
- Human A/C (expected 15) is 8.13 (01), 7.95 (06), 7.93 (11), 7.32 (neg20), 7.14 (initial).
  A different label rule (Protein-column `_HUMAN`, condition 01) gives 8.8. The shortfall does
  not depend on the label rule.
- With 0 missed cleavages the medians move by 0.06 log2 or less.
- The `neg20` condition differs from 01, 06 and 11 for bovine and trout A/C (notebook medians).
  The meaning of `neg20` comes from the file name only.
- Site 42 searched a database with NCBI RefSeq (`XP_`, `YP_`) trout entries. 3,179 of 23,474
  peptides are not in the study FASTA digest. So trout-unique counts from the study FASTA
  undercount trout for site 42.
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
- 24 h total instrument time limit. Proteotypic peptides are recommended for quantification.
- Co-authorship "is dependent on depositing data and providing these detailed manuscript-ready methods."

### Design history (planning notes, not a record of what was done)
Source: Drive doc "OLDE sPRG 2021 Whole-Proteome mix" (`19yhV1nyiISPInwjCMnTCywsIGZ0yJB6s7dYoheUQsTU`).
- Its final design lines equal `design/mixture_design.tsv` (50/45/5, 50/20/30, 50/3/47) and its
  ratio lines equal `design/expected_ratios.tsv` (human 3/45, 3/20, 20/45; cow 5/47, 5/30, 30/47;
  "Min ratio 1:1.5, max ratio 1:15").
- It plans "+ PRTCs/7by5s (or equivalents)" in each mix. The participant instructions do not
  mention them. Whether they were added is open (ask Lindsay).

### Participant-reported ratios (read from file, 10 submissions)
- Source: `data/justRatios/reported_sample_ratios.tsv` (values as the participants typed them).
  Submissions: 07A, 07B, 09, 10A, 10B, 11, 12, 14A, 14B, 41. Sites 01–06 are not in the repo.
- Trout ranges: A/C 0.98–1.10, A/B 0.90–1.23, B/C 0.84–1.20 (expected 1).
- Human A/C 1.4–11.65 (expected 15): all 10 below expected. Bovine A/C 0.11–0.60 (expected
  0.106): all 10 at or above expected.
- Lindsay's committed render of all 15 (`paper_figures/output/SUPP_reported_ratios.png`, visual
  read only) shows no human A/C at or above 15 and no bovine A/C below 0.106.
- Human A/C, recalculated vs reported, differs by more than 1.5-fold for 10A, 10B (reported is
  lower than the peptide medians), 14B and 41 (recalculation not valid for their data types).
  14A differs by 1.47-fold.
- Site 09's note says it summed "all the peptide intensity" and "did not do any filter for
  peptides" (`data/justRatios/reported_notes.tsv`).

### Repository branches
- `origin/participant-ratio-figures` (Lindsay) is fully contained in `main` (0 commits ahead,
  checked 2026-12-03). It holds nothing that is not already used.

### Data provenance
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
- The deposit has **no participant result files**: no file name contains "pepQuant" or
  "sampleRatios", and there is no DIA-NN `report.tsv` or `report.pr_matrix.tsv`.
- File accounting (2026-12-03): the dataset page says "Number of Files: 1,065", "Total Size:
  291.54 GB". The FTPS listing has 953 files outside `ccms_peak`. The files page filtered to
  collection `ccms_peak` says "Hits 1 ~ 30 out of 112" (MassIVE-made mzML). 953 + 112 = 1,065,
  so every file in the deposit is accounted for. Collections listed: ccms_parameters,
  ccms_peak, methods, raw, search.
- `raw/` has no site 42 files (no 42 A/B/C runs, no stability or homogeneity runs). Raw prefixes present: 01, 02, 03, 04, 05, 006, 007,
  09, 010, 011, 12, 14, 041.
- The sprg account FTP folder `/2022 Multi-Species Standard Study/` (listed 2026-12-03 by Ben
  with `tools/ftp_manifest.py`; listing in `ignoreSprgData/manifest/sprg_account_study.tsv`)
  has per-site folders 07–42, `fasta/` and the participant instructions. It has **no folders
  01–06**.
- Participant result files with data (pepQuant above 106 bytes) are present for sites 07 (two
  gradients), 09, 10 (Fusion, QEx), 11, 12, 14 (two libraries) and 41. Sites 08, 13 and 42 have
  only blank templates (pepQuant 106 bytes, sampleRatios 81 bytes). Folders 15–40 are blank
  templates.
- `42/DIANN_20260210/report.tsv` is 781 bytes and `report.pr_matrix.tsv` is 325 bytes, so this
  DIA-NN run has no results. Its log (`report.log.txt`, DIA-NN 1.8.1) says "ERROR: DIA-NN tried
  but failed to load the following files" for `230109_RT_01A/B/C.raw`, and "0 precursors saved".
- Figs 2 and 5, `fig5_homology_saav_helper` and `supp_ortholog_abundance` read
  `42/DIANN_out/report.pr_matrix.tsv` (path in the notebooks). No `DIANN_out` path is in the
  sprg account listing or the public MassIVE manifest (grep count 0, 2026-12-03).
- `08/` has 33 raw files dated 20260626 (Astral 2x and 3x GPF-DIA, Orbitrap 6x GPF-DIA; about
  172 GB). Table 1 has no site 08.
- `42/` has the A/B/C runs, the stability runs (`230109_RT_01/06/11`, `230109_neg20_06`), an
  EncyclopeDIA folder, an R folder and `abrf_ratio.sky.zip`.
- Download set 1 (86 files, about 200 MB) from the sprg account folder: every file matches its
  listed size (check script run 2026-12-03). Local copy: `ignoreSprgData/sprg_account/`.
- FASTA files are pinned by SHA-256 in `design/fasta_sha256.txt`. Entry counts (`grep -c '^>'`):
  cow 23,844, human 20,607, lake trout 35,813, contaminants 71; the concatenated FASTA has
  80,335, the exact sum. The participant instructions give cow 23,849, human 20,619, lake trout
  35,815 and a total of 80,354. The files are self-consistent; the instruction numbers do not
  match the files. Use the counted values in Methods.
- Method docx in the account folder (size in bytes; 20,393 = blank template): filled for 07
  (19,685), 09 (21,311), 10 (24,754), 11 (16,820). Blank for 08, 12, 13, 14 (`Templates/`), 41, 42.
- Account-folder `sampleRatios` files for 08, 13 and 42 are the template with the row
  "cow 0.5 2.22 1.11 *this is fake data". The other sampleRatios files hold reported values.
- The notebooks read from `D:/2022 Multi-Species Standard Study/`. This path is on Lindsay's
  Windows machine. It does not exist on Ben's Mac.

### Repository
- `gh api repos/lindsaypino/2024_abrf_sprg` (2026-12-03): visibility "public"; Ben's
  permissions: pull true, push false.

### Reference
- Outline Google Doc: `18QJtDgi5L8HefKBkEs1rrhlIS3402VlTWjUlQeZ_ISM`.
- Manuscript skeleton Google Doc: `1Cqa1VRWfY8wvQ7yaz6_2uurxziA-ytzOK-OMtN_Uqe0`.
- Punch list Google Doc: `1rpDNRXkgJLuFEBLToHFUWksX3UH1Bed3f8rF2QelIoQ`.
- Figure placeholder deck: `1EmCl5VZGhjlGGun6zTMh0unkcnsr2JbpljRb0r77QSE`.

## Decisions
- **Manuscript format:** Markdown on branch `manuscript-draft`. Rejected: write directly in the
  Google Doc. Reason: the Drive connector cannot make targeted edits, and a full replace breaks
  comment anchors.
- **Outline stays in Google Docs** as the human-checkable source. Agents do not edit it.
- **Citations:** `[PMID:########]` in brackets for now. Rejected: a `.bib` file. Reason: Ben
  wants each reference easy to check by hand.
- **Figure order:** repo order (4 density, 5 homology, 6 reanalysis). Rejected: the outline order
  (4 reported summary, 5 reanalysis, 6 homology). Reason: the repo figures are Lindsay and
  Brian's newer work. Every outline figure item must still exist (main or supp); see the
  outline map in `PLAN.md`.
- **Target journal:** Communications Biology. Rejected: JBT, J Proteome Res, Scientific Reports.
- **Data location:** pull MassIVE to this Mac (`ignoreSprgData/`). Rejected: Lindsay runs all
  reprocessing on her Windows machine.
- **Participant blinding:** committed files use site IDs only; identities and authorship
  live in the private repo `neely/sprg-2022-private`. Rejected: keep them only in an ignored
  local folder (no backup, no history, collaborators cannot see it).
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
  deposit. Identities never go here. The organizer raw files must be deposited on MassIVE.
  Rejected: keep paper inputs only on personal drives.
- **History:** the first push was squashed into six commits from `main`, authored as
  benjamin.neely@nist.gov; old local branches with names in their history were deleted, never
  pushed. Rejected: push the 40-commit working history.
- **Agent-written prose** in `manuscript/` is tagged `[DRAFT PROSE]`; passages beyond the
  outline bullets are marked "NOT IN OUTLINE BULLETS" for Ben to keep or cut. Rejected: untagged
  prose mixed with the outline text.
- **Organizer data (site 42):** the organizers had no blinded result, so only participants are
  in the reported view. Organizer runs may be included in the reanalysis (Ben, 2026-12-03).
  Site 42's reported files are placeholders and stay excluded in `data/curation.tsv`.
  Rejected: count the organizer dataset as a participant submission.
- **Protocol docs at the repo root** (not in `_dev_neely/`), so Lindsay and Brian see them.
