# Outline prose: fact check

The outline Google Doc (`18QJtDgi5L8HefKBkEs1rrhlIS3402VlTWjUlQeZ_ISM`, read 2026-12-03) holds draft
prose under several headings. The manuscript Google Doc is nearly blank, so the outline prose is
the working draft. Each section file in `manuscript/` starts from this prose. This file lists each
checkable claim in the prose and what the repo says.

Status: **match** (a repo file agrees), **conflict** (a repo file disagrees), **unchecked** (no
repo file covers it; needs a source or an author).

| Section | Claim in outline prose | Status | Repo source / note |
|---|---|---|---|
| Abstract | 2003 standard had "two synthetic peptides" | conflict | `manuscript/refs.md`: candidate PMID 13678151 abstract says "two synthetic phosphopeptides" added to a two-protein digest. Author check. |
| Abstract | 2018 standard had "147 synthetic phosphopeptides" | conflict, resolved | The published paper (PMID 37657519) gives 131 in the final standard. Use 131 (Lindsay, 2026-12-23). |
| Abstract | "≥ 10 000 proteins per species" | unchecked | Count from the species FASTA files is possible (`ignoreSprgData/fasta/`, pinned in `design/fasta_sha256.txt`). |
| Abstract | Materials are "freeze-dried human, cow, and fish standards from NIST" | edited | Fish now "homogenized frozen fish tissue", as SRM 1947a is described (Ben, 2026-12-04; no SRM 1947 certificate found). Human and cow: NIST certificates say freeze-dried (`manuscript/refs.md`). |
| Methods | Human liver NIST RM 8461, bovine liver SRM 1577c, Lake Michigan trout fillet SRM 1947 | match | Participant instructions name the same three NIST materials and call the trout "lake trout muscle". |
| Methods | Mix A 50/45/5, B 50/20/30, C 50/3/47 (trout/human/cow) | match | `design/mixture_design.tsv` |
| Methods | Concatenated FASTA has "80,354 entries" | conflict, explained | The files have 80,335 (23,844 + 20,607 + 35,813 + 71). 80,354 is the sum of the per-species counts in the participant instructions, which do not match the files. Use 80,335 (`FINDINGS.md`). |
| Methods | 24 h total instrument time limit | match | Participant instructions (`FINDINGS.md`). |
| Methods | Instruments: QE, QE HF, Fusion, Fusion Lumos, Eclipse, Exploris 480; timsTOF Pro, Pro 2, HT | match (partial) | `tables/Table1_participant_methods.tsv` lists all of these. |
| Methods | Evosep One (30 SPD); LC systems listed | match | Not a column in public Table 1. Checked against the participants' methods texts (private repo). The list is not complete, so the text says "including". |
| Methods | Gradients "from 35 to 180 min" | unchecked | `paper_figures/README.md` states the same range; not re-derived from raw headers. |
| Methods | "10 of 14" labs used DIA | match, with a caveat | Table 1 has 14 rows (01–07, 09–12, 14, 41, 42). Rows with any DIA: 01, 02, 03, 04, 05, 06, 07, 09, 14, 42 = 10. The 14 includes 42 (organizer) and 05 (excluded from analysis). |
| Methods | "two labs collecting both DDA and DIA" | conflict | Table 1: 05 (DDA and DIA), 02 (DDA library), 04 (DDA library), 09 ("DDA also collected"). Count depends on the definition. |
| Methods | One TMT lab with offline high-pH fractionation on an Eclipse | match (partial) | Table 1 row 12: TMT, 9 fractions, Eclipse. "high-pH" not in Table 1. |
| Methods | One lab used FAIMS | match | Table 1 row 10. |
| Methods | Stability/homogeneity: early, middle, late batches; RT, −20 °C, −80 °C | resolved in part: RT and −20 °C confirmed; −80 °C not found (Lindsay, 2026-12-22) | Site-42 run names show RT_01/06/11 and neg20_06 only (`bin/02_Stability_homogeneity/02_stability_homogeneity.R`). No −80 °C run name seen. |
| Methods | Data availability paragraph | **do not copy** | It gives the private FTP account login. Cite the public deposit MSV000097233 / PXD061455 instead (`AGENTS.md`). |
| Results | Fold changes span "1.56 - 15" | conflict (rounding) | `design/expected_ratios.tsv`: smallest is bovine B/C 0.6383 (1/0.6383 = 1.567, i.e. 1.57); largest is human A/C 15. |
| Results | "14 labs across 7 countries returned data" | unchecked | Country is in the private repo only. 14 = Table 1 rows; 10 submissions have reported files in `data/reported/`. Define "returned data". |
| Results | Software list (EncyclopeDIA, Spectronaut, MaxQuant, ...) | unchecked | Table 1 column "Data-processing software"; site 14 software conflict is open in `PLAN.md`. |
| Results | Human and cow share more tryptic peptides than either does with trout | unchecked | Homology supp not yet ported (`PLAN.md`). |
| Methods | ~25 µg aliquots per vial | match | Participant instructions: "25 μg dried down peptides" per tube. The 2022 planning doc's 20 µg/vial was not used. |
| Methods | Peptides mixed at the peptide level | match, add detail | Instructions: concentrations "normalized based on total ion current of preliminary LC-MS/MS runs", then mixed. Methods should say TIC-based, not gravimetric. |
| Methods | Digestion details | resolved: Worthington trypsin, S-Trap protocol (Lindsay, 2026-12-22) | Instructions: S-Trap midi protocol long v4.1, 1 h at 47 °C, bulk grade trypsin. The outline says TPCK-treated Worthington trypsin "following manufacturer guidance". Lindsay to reconcile. |
| Methods | Spike-ins | resolved: none (Lindsay, 2026-12-22) | 2021 planning notes plan PRTC/7x5 in each mix; the instructions and FASTA have none. Ask Lindsay. |
