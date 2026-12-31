# Outline prose: fact check

The outline Google Doc (`18QJtDgi5L8HefKBkEs1rrhlIS3402VlTWjUlQeZ_ISM`, read 2026-12-03) holds draft
prose under several headings. Each section file in `manuscript/` started from this prose. This file lists each
checkable claim in the prose and what the repo says. It is a record: Lindsay revised the text until
2026-12-31, and the text in `manuscript/` is current. Rows updated 2026-12-31.

Status: **match** (a repo file agrees), **conflict** (a repo file disagrees), **unchecked** (no
repo file covers it; needs a source or an author).

| Section | Claim in outline prose | Status | Repo source / note |
|---|---|---|---|
| Abstract | 2003 standard had "two synthetic peptides" | resolved | The text says "two synthetic phosphopeptides", as the abstract of PMID 13678151 does (Lindsay, 2026-12-29). |
| Abstract | 2018 standard had "147 synthetic phosphopeptides" | conflict, resolved | The published paper (PMID 37657519) gives 131 in the final standard. Use 131 (Lindsay, 2026-12-23). |
| Abstract | "≥ 10 000 proteins per species" | not in the text now | Count from the species FASTA files is possible (`ignoreSprgData/fasta/`, pinned in `design/fasta_sha256.txt`). |
| Abstract | Materials are "freeze-dried human, cow, and fish standards from NIST" | edited | Fish now "homogenized frozen fish tissue", as SRM 1947a is described (Ben, 2026-12-04; no SRM 1947 certificate found). Human and cow: NIST certificates say freeze-dried (`manuscript/refs.md`). |
| Methods | Human liver NIST RM 8461, bovine liver SRM 1577c, Lake Michigan trout fillet SRM 1947 | match | Participant instructions name the same three NIST materials and call the trout "lake trout muscle". |
| Methods | Mix A 50/45/5, B 50/20/30, C 50/3/47 (trout/human/cow) | match | `design/mixture_design.tsv` |
| Methods | Concatenated FASTA has "80,354 entries" | conflict, explained | The files have 80,335 (23,844 + 20,607 + 35,813 + 71). 80,354 is the sum of the per-species counts in the participant instructions, which do not match the files. Use 80,335 (`FINDINGS.md`). |
| Methods | 24 h total instrument time limit | match | Participant instructions (`FINDINGS.md`). |
| Methods | Instruments: QE, QE HF, Fusion, Fusion Lumos, Eclipse, Exploris 480; timsTOF Pro, Pro 2, HT | match (partial) | `tables/Table1_participant_methods.tsv` lists all of these. |
| Methods | Evosep One (30 SPD); LC systems listed | match | Not a column in public Table 1. Checked against the participants' methods texts (private repo). The text now has the full list (2026-12-28). |
| Methods | Gradients "from 35 to 180 min" | corrected (2026-12-28) | The old range mixed gradients and run times. Now about 25 to 150 min, from the raw headers and, for site 05, its docx (Table 1). |
| Methods | "10 of 14" labs used DIA | resolved: now "9 of 13" (Ben, 2026-12-28) | Participating laboratories only, without the organizer row 42. Rows with any DIA: 01, 02, 03, 04, 05, 06, 07, 09, 14 = 9. |
| Methods | "two labs collecting both DDA and DIA" | corrected (2026-12-28) | Four deposited both: 02, 04, 05 and 07. Three of them (02, 04, 07) used the DDA for a library. |
| Methods | One TMT lab with offline high-pH fractionation on an Eclipse | match (partial) | Table 1 row 12: TMT, 9 fractions, Eclipse. "high-pH" not in Table 1. |
| Methods | One lab used FAIMS | corrected (2026-12-28) | Two: sites 10 and 12 (raw files). |
| Methods | Stability/homogeneity: early, middle, late batches; RT, −20 °C, −80 °C | resolved in part: RT and −20 °C confirmed; −80 °C not found (Lindsay, 2026-12-22) | Site-42 run names show RT_01/06/11 and neg20_06 only (`bin/02_Stability_homogeneity/02_stability_homogeneity.R`). No −80 °C run name seen. |
| Methods | Data availability paragraph | **do not copy** | It gives the private FTP account login. Cite the public deposit MSV000097233 / PXD061455 instead (`AGENTS.md`). |
| Results | Fold changes span "1.56 - 15" | corrected: the text says 1.57 to 15 | `design/expected_ratios.tsv`: smallest is bovine B/C 0.6383 (1/0.6383 = 1.567, i.e. 1.57); largest is human A/C 15. |
| Results | "14 labs across 7 countries returned data" | replaced (Ben, 2026-12-28) | 14 was the number of Table 1 rows. The text now says 13 laboratories returned data and 12 reported 15 sets of ratios. No country count is given. |
| Results | Software list (EncyclopeDIA, Spectronaut, MaxQuant, ...) | corrected (2026-12-28) | MaxQuant removed: only the site 09 questionnaire names it. Source: Table 1, "Data-processing software". |
| Results | Human and cow share more tryptic peptides than either does with trout | match | `supp_homology_overlap.ipynb` (Supplementary Fig. S4): 888,100 shared by human and bovine; 147,303 human and trout; 143,835 bovine and trout. |
| Methods | ~25 µg aliquots per vial | match | Participant instructions: "25 μg dried down peptides" per tube. The 2022 planning doc's 20 µg/vial was not used. |
| Methods | Peptides mixed at the peptide level | match, add detail | Instructions: concentrations "normalized based on total ion current of preliminary LC-MS/MS runs", then mixed. Methods should say TIC-based, not gravimetric. |
| Methods | Digestion details | resolved: Worthington trypsin, S-Trap protocol (Lindsay, 2026-12-22) | Instructions: S-Trap midi protocol long v4.1, 1 h at 47 °C, bulk grade trypsin. The outline says TPCK-treated Worthington trypsin "following manufacturer guidance". The text gives both. |
| Methods | Spike-ins | resolved: none (Lindsay, 2026-12-22) | 2021 planning notes plan PRTC/7x5 in each mix; the instructions and FASTA have none. |
