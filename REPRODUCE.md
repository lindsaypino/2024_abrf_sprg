# REPRODUCE

Where every input of the paper is, how to get it, and what uses it.
Facts come from listings and checksums made on 2026-12-03 (commands at the end), unless a row gives another
date. Table last updated 2026-12-31.

## Locations

| Code | Location | Access |
|---|---|---|
| MV | Public MassIVE MSV000097233 (ProteomeXchange PXD061455), `ftp://massive-ftp.ucsd.edu/v09/MSV000097233/` | Anonymous FTPS (TLS required) |
| MV-U | The MassIVE update folder `updates/2026-12-03_sprg_6e5e58e1/` inside MV | Anonymous FTPS |
| GH | This repository | Public |
| PRIV | Private repo `neely/sprg-2022-private` (identities, authorship) | Organizers only |
| DRV | Ben's external drive, folder `2021 sPRG Material` (inventory: `tools/drive_inventory.py`, output in `ignoreSprgData/manifest/`) | Ben only |

## Inputs by figure and section

| Used by | Input | Location and path | Check |
|---|---|---|---|
| Fig 1 | Mixture design, expected ratios | GH `design/mixture_design.tsv`, `design/expected_ratios.py` | Pinned in git |
| Fig 3, Fig 4, `supp_reported_sample_ratios`, `supp_shared_peptide_labels` | Participant results (pepQuant, sampleRatios), 15 submissions | GH `data/reported/<site>/` | SHA-256 in `data/reported/MANIFEST.tsv` |
| Fig 3B, Results text | Reported and recalculated ratios | GH `data/justRatios/`, rebuilt by `scripts/build_just_ratios.py` | Rebuild and compare |
| `supp_shared_peptide_labels`, Fig 2, Fig 5 | Study search FASTA `LakeTrout-Human-Cow-Contaminants-sPRG2022.fasta` | MV `search/` | SHA-256 in `design/fasta_sha256.txt`; `tools/fetch_fasta.py` checks it |
| `supp_homology_overlap` | Human, cow and lake trout UniProt FASTA (2022_04) | MV `search/` | SHA-256 in `design/fasta_sha256.txt` (`tools/fetch_fasta.py --all`) |
| `supp_stability_homogeneity`, stability text | EncyclopeDIA quant report of the site-42 runs | GH `data/site42/sPRG_stability_homogeneity_QuantReport.elib.peptides.txt`; same file at MV-U `search/` | SHA-256 `0dd0c5d2…` matches in both places |
| `supp_participant_demographics`, Table 1 | Participant methods table; redacted questionnaires | GH `tables/Table1_participant_methods.tsv`; GH `data/reported/<site>/*generalQuestion*` | MANIFEST (questionnaires) |
| Supplementary Fig. S6 (`supp_albumin_chromatograms`) | Skyline chromatogram export of the albumin peptides; ID times from `report.tsv.gz` | GH `data/site42/supp_shared_peptides_skyline/`, GH `data/site42/DIANN_out/` | SHA-256 in the folder's `README.md` |
| Fig 5, panel A | Skyline chromatogram export of the FMO5 peptide pair | GH `data/site42/fmo5_skyline/` (source document and commands in its `README.md`) | SHA-256 in its `README.md` |
| Fig 2, Fig 5, `fig5_homology_saav_helper`, `supp_ortholog_abundance` (not in the paper) | Organizer DIA-NN output `42/DIANN_out/report.pr_matrix.tsv` | GH `data/site42/DIANN_out/` (files under 5 MB; SHA-256 in `data/site42/README.md`). Not in MV, MV-U, the account folder or DRV (2026-12-04). `report.tsv` (for `fig5_homology_saav_helper`) is there as `report.tsv.gz` | Lindsay |
| Fig 6 (reanalysis) | Raw files of all submissions and site 42 | MV `raw/` (participants); MV-U `raw/` (site 42). The site 04 `analysis.tdf_bin` files on MV have damaged blocks (FINDINGS → Fig 6 DIA-NN reanalysis); intact copies are uploaded to the account, and MassIVE must still replace the damaged files (`PLAN.md`, step 1) | Byte size vs account listing |
| Fig 6 (reanalysis) | DIA-NN reanalysis output (Orbitrap sites and site 42) | GH `data/reanalysis_diann/` | `SHA256SUMS` in the folder |
| Methods (SDRF) | `sPRG2022_participants_sdrf.tsv` | GH `tables/sPRG2022_participants_sdrf.tsv` (source and checks: `tables/README.md`) | Lindsay |
| Methods (instructions) | Participant instructions docx | MV `methods/` | Holds the FTP login; do not copy it |
| Methods (participant search settings) | Parameter files (sites 01, 02, 04, 11) | MV `search/`; site 11 also MV-U `search/` | — |
| Authorship, identities | Site key, author list, original questionnaires and methods docx | PRIV `sources/`; methods for 01–06 and 12 from DRV in PRIV `sources/drive_2021_sPRG_Material/` | PRIV `TRUTH.md`; SHA-256 in PRIV `notes/drive_2021_sPRG_Material_copies.tsv` |
| Participant files not in GH or MV (Ben decides if they go to GH) | `02-diann-report.auto.pipeline`, `02-LC_separation_methods.csv`, `02-speciesRatios.xlsx`, `03_proteinquant_*.tsv` | PRIV `sources/drive_2021_sPRG_Material/02/` and `03/` (copied from DRV) | SHA-256 in PRIV `notes/drive_2021_sPRG_Material_copies.tsv` |

## Contents of MV-U (added 2026-12-03, 142 files, about 207 GB)

| Path in MV-U | What it is | Used by the paper |
|---|---|---|
| `raw/230109_RT_{01,06,11}{A,B,C}.raw`, `raw/230109_neg20_06{A,B,C}.raw`, `raw/42_exploris480_DIA_{A,B,C}.raw` | Site-42 runs (15) | Stability supp; reanalysis |
| `search/42/*.raw` | A second copy of the same 15 runs | Duplicate |
| `search/sPRG_combined_library.dlib`, `search/Combined_proteomes.fasta` | EncyclopeDIA library and FASTA deposited with the stability runs. The stability search used `humancowtrout.dlib` (per-run elib metadata; FINDINGS → Site-42 stability); it is not the same file: MassIVE `sPRG_combined_library.dlib` is 3,186,954,240 bytes, Drive `humancowtrout.dlib` 3,179,237,376 bytes (FTPS listing, 2026-12-26). `humancowtrout.dlib` is not public yet (`PLAN.md`, step 8) | Stability supp inputs |
| `search/sPRG_stability_homogeneity_QuantReport.elib.peptides.txt` | Stability quant report | Same as GH `data/site42/` |
| `search/abrf_ratio.sky.zip` (7.85 GB) | Skyline document, for early ratio checks (Lindsay, 2026-12-28) | No |
| `search/42/R/` | R code and in-silico digest table | Not compared with GH `bin/` |
| `search/report*`, `search/report-lib*` | DIA-NN 1.8.1 run that failed (log: "cannot load the file"; 0 identifications) | Not used; it is not `DIANN_out` |
| `raw/20260626_no10_tne_abrf_3{a,b,c}_*.raw` | Site-08 runs (33), June 2026 | Not used by any notebook; not in Table 1; role open (`PLAN.md`) |
| `other/07–11*pepQuant*`, `other/*sampleRatios*`, `search/14*` | Participant results | Byte-identical to GH `data/reported/` |
| `raw/08/`, `search/42/` questionnaire, method template, pepQuant, sampleRatios | Blank templates ("this is fake data") | Not used |
| `other/*generalQuestion*`, `search/14-generalQuestion.txt`, `other/007_sPRG Method Template.docx` | Unredacted questionnaires and one methods docx | **Removed** from MassIVE (absent from the 2026-12-04 listing); originals in PRIV |
| `other/09-*`, `other/10-*`, `other/11-*` methods docx | Participant methods | Methods text source |

## Commands

```bash
python3 tools/ftp_manifest.py /v09/MSV000097233 massive_listing.tsv   # anonymous listing, downloads nothing
python3 tools/fetch_fasta.py --all                                     # FASTA files, checksum-checked
python3 scripts/build_just_ratios.py                                   # data/justRatios/
pip install -r paper_figures/requirements.txt
```
Run the notebooks from `paper_figures/`. They read `data/reported/` by default (`SPRG_DATA_DIR`
changes it). Notebooks that read `DIANN_out` read `data/site42/DIANN_out/` by default (`SPRG_DATA42`
changes it) and the FASTA from `ignoreSprgData/fasta/` (`SPRG_FASTA` changes it).

## How the checks were made (2026-12-03)
- MV and MV-U listing: `tools/ftp_manifest.py`, anonymous. 1,095 rows (1,094 files and the `ccms_peak` symlink).
- Account-folder files were matched to MV and MV-U by byte size. All 93 files that were missing
  in the morning listing now have a size match in MV-U.
- Small MV-U files (under 2 MB) and the stability report were downloaded and compared by SHA-256
  with GH and PRIV copies.
