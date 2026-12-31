# Albumin and CPS1 chromatograms, site 42 (supplement)

These files hold the Skyline chromatograms and peak boundaries of six liver peptides. Four have
the same sequence in human and bovine. Two are an albumin pair that differs by one residue (V or L).
Supplementary Fig. S6 (`paper_figures/supp_albumin_chromatograms.ipynb`) shows the four albumin peptides. It does
not show the two CPS1 peptides.

| Peptide | Protein | Class | FASTA entries with this tryptic peptide |
|---|---|---|---|
| YLYEIAR | albumin | Human+Bovine | P02768 (human); P02769, A0A140T897 (bovine) |
| VPQVSTPTLVEVSR | albumin | Human+Bovine | P02768 (human); P02769, A0A140T897 (bovine) |
| ATGYPLAFIAAK | CPS1 | Human+Bovine | P31327 (human); F1ML89 (bovine) |
| IALGIPLPEIK | CPS1 | Human+Bovine | P31327 (human); F1ML89 (bovine) |
| LVNEVTEFAK | albumin | Human only | P02768 |
| LVNELTEFAK | albumin | Bovine only | P02769, A0A140T897 |

The class comes from `LakeTrout-Human-Cow-Contaminants-sPRG2022.fasta` (SHA-256 in
`design/fasta_sha256.txt`), with the digest rules of `paper_figures/fig5_homology.ipynb`. No trout
entry and no contaminant (`Cont_`) entry contains any of these sequences.

`LVNEVTEFAK` and `LVNELTEFAK` have different masses. Skyline extracts a separate signal for each.

## Not in the Skyline document

These peptides were checked too. The document does not contain them, so there is no export.

| Peptide | Protein | Class | FASTA entries with this tryptic peptide |
|---|---|---|---|
| QVFLSTR | FMO5 | Human+Bovine | P49326 (human); A6QLN7 (bovine) |
| KVPQVSTPTLVEVSR | albumin | Human+Bovine | P02768 (human); P02769, A0A140T897 (bovine) |
| AMLSTGFKIPQK | CPS1 | Human only | P31327 |
| AMLSTGFKLPQK | CPS1 | Bovine only | F1ML89 |

The last three have a missed cleavage. The document has the shorter form of the albumin peptide,
`VPQVSTPTLVEVSR`, which is exported here. It also has `AMLSTGFK`, which is not exported.

## Source

- Document: `42_exploris480_DIA.sky`, saved 2026-07-08 with Skyline-daily 26.1.1.159. The
  document is not in this repository.
  SHA-256: `dd9fe220f076930fbd53d1395828d07d62593c3e8e809de7c2e8100c7bcab274`
  For the copy on Panorama, see `../fmo5_skyline/README.md`.
- Chromatogram cache: `42_exploris480_DIA.skyd`.
  SHA-256: `2ad47be88a0d018404e8a2fd91064ea19d8afc7854c896155eb025efd01b1c64`
- Raw files in the document: `42_exploris480_DIA_A.raw`, `_B.raw` and `_C.raw`.
- Export: `SkylineCmd` 26.1.1.159, on 2026-12-28.

## Commands

Run them in a folder with copies of the original `.skyd` and `.blib` files. The first command
makes a copy of the document that keeps only these peptides. It does not import data and does
not pick peaks again.

```
awk -f trim_sky.awk <original>/42_exploris480_DIA.sky > 42_exploris480_DIA.sky
SkylineCmd --in=42_exploris480_DIA.sky --chromatogram-file=supp_shared_site42_chromatograms.tsv --chromatogram-precursors --chromatogram-products
SkylineCmd --in=42_exploris480_DIA.sky --report-add=supp_shared_peaks.skyr --report-conflict-resolution=overwrite --report-name=supp_shared_peaks --report-format=tsv --report-invariant --report-file=supp_shared_site42_peaks.tsv
```

## Repeated rows

The document lists a peptide once under each protein that contains it. The export repeats its
rows: YLYEIAR and VPQVSTPTLVEVSR three times; ATGYPLAFIAAK, IALGIPLPEIK and LVNELTEFAK two times. The repeats in the
chromatogram file are identical. In the peaks file they differ only in `ProteinName`. Drop the
repeats before you plot or add areas. 162 of the 351 rows in each file remain.

## Transitions

The document has only the 2+ precursor of each peptide. Each precursor also has three isotope
traces (M, M+1, M+2). Product ions are 1+ unless marked.

| Peptide | Precursor | Product ions |
|---|---|---|
| YLYEIAR | 2+ (464.250) | y6, y5, y4, y3, y5 (2+), b3 |
| VPQVSTPTLVEVSR | 2+ (756.425) | y12, y11, y10, y9, y8, y13 (2+) |
| ATGYPLAFIAAK | 2+ (611.845) | y10, y8, y6, y8 (2+), b3, b4 |
| IALGIPLPEIK | 2+ (582.374) | y9, y8, y7, y6, y4, b4 |
| LVNEVTEFAK | 2+ (575.311) | y9, y8, y7, y6, y5, y3 |
| LVNELTEFAK | 2+ (582.319) | y9, y8, y6, y3, b3, b4 |

## Peak boundaries

Skyline picked these boundaries (minutes).

| Peptide | A | B | C |
|---|---|---|---|
| YLYEIAR | 27.81-28.17 | 27.76-28.12 | 27.46-27.83 |
| VPQVSTPTLVEVSR | 30.34-30.70 | 30.30-30.66 | 30.24-30.60 |
| ATGYPLAFIAAK | 37.02-37.40 | 37.05-37.37 | 36.88-37.19 |
| IALGIPLPEIK | 40.24-40.61 | 40.16-40.53 | 40.35-40.73 |
| LVNEVTEFAK | 28.19-28.56 | 28.10-28.48 | 27.81-28.18 |
| LVNELTEFAK | 32.71-33.07 | 32.67-33.03 | 32.43-32.79 |

## Files

| File | Bytes | SHA-256 |
|---|---|---|
| `supp_shared_site42_chromatograms.tsv` | 713499 | `0b9f8232ce46ae065d91c0ca6c83c0958d472ee4bfd1e15ac3ee6c9219dc64a7` |
| `supp_shared_site42_peaks.tsv` | 117386 | `3ccf9dc473ed2f0fb142e3a7afa0a9819ed97f1c3e871a8c2683342c57350d83` |
| `supp_shared_peaks.skyr` | 1378 | `846e83202b202441828e38ea87c62843b58f465cbd0c8cd4a554809ff7b2a3fa` |
| `trim_sky.awk` | 605 | `b2f8a2e6e0718ad88d011391524a3ba7de9cc7a4ae2d0c655e224c983d5a73ef` |

The TSV files have CRLF line ends, as Skyline wrote them. `.gitattributes` keeps the bytes.
