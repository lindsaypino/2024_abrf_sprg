# FMO5 chromatograms, site 42 (Fig 5, panel A)

These files hold the Skyline chromatograms and peak boundaries of one peptide pair:

- `ALSQHPTLNDDLPNR`: human FMO5 (P49326)
- `ALSQHPTINDDLPNR`: bovine FMO5 (A6QLN7)

The two peptides differ only by L or I, so they have the same mass. Skyline extracts the same
signal for both. Only retention time separates them.

## Source

- Document: `42_exploris480_DIA.sky`, saved 2026-07-08 with Skyline-daily 26.1.1.159. The
  document is not in this repository.
  SHA-256: `dd9fe220f076930fbd53d1395828d07d62593c3e8e809de7c2e8100c7bcab274`
- Chromatogram cache: `42_exploris480_DIA.skyd`.
  SHA-256: `2ad47be88a0d018404e8a2fd91064ea19d8afc7854c896155eb025efd01b1c64`
- Raw files in the document: `42_exploris480_DIA_A.raw`, `_B.raw` and `_C.raw`.
- Panorama: a copy of the document (no audit log) and the three raw files are in a private
  PanoramaWeb folder (2026-12-29). The folder is not submitted to Panorama Public yet. The
  organizers can give access. Add the public link here after the submission.
  The raw files are also on MassIVE (MSV000097233), in `updates/2026-12-03_sprg_6e5e58e1/raw/`.
- Export: `SkylineCmd` 26.1.1.159, on 2026-12-28.

## Commands

Run them in a folder with copies of the original `.skyd` and `.blib` files. The first command
makes a copy of the document that keeps only the two peptides. It does not import data and does
not pick peaks again.

```
awk -f trim_sky.awk <original>/42_exploris480_DIA.sky > 42_exploris480_DIA.sky
SkylineCmd --in=42_exploris480_DIA.sky --chromatogram-file=fmo5_site42_chromatograms.tsv --chromatogram-precursors --chromatogram-products
SkylineCmd --in=42_exploris480_DIA.sky --report-add=fmo5_peaks.skyr --report-conflict-resolution=overwrite --report-name=FMO5_peaks --report-format=tsv --report-invariant --report-file=fmo5_site42_peaks.tsv
```

## Transitions

Each precursor also has three isotope traces (M, M+1, M+2). Product ions are 1+ unless marked.

| Peptide | Precursor | Product ions |
|---|---|---|
| ALSQHPTLNDDLPNR | 2+ (845.929) | y10, y4, y3, y11 (2+), b5, b11 |
| ALSQHPTLNDDLPNR | 3+ (564.288) | y10, y5, y4, y3, y13 (2+), y11 (2+) |
| ALSQHPTINDDLPNR | 2+ (845.929) | y10, y4, y13 (2+), y11 (2+), b5, b11 |
| ALSQHPTINDDLPNR | 3+ (564.288) | y10, y7, y6, y4, y3, y13 (2+) |

## Peak boundaries

Skyline picked these boundaries (minutes). They are the same for the 2+ and 3+ precursors.

| Peptide | A | B | C |
|---|---|---|---|
| ALSQHPTLNDDLPNR | 21.82-22.18 | 21.78-22.14 | 21.47-21.83 |
| ALSQHPTINDDLPNR | 21.75-22.12 | none | 20.98-21.34 |

- In A, Skyline gave both peptides the same peak.
- In B, Skyline picked no peak for the bovine peptide. The traces show a peak near 21.4 min.

## Files

| File | Bytes | SHA-256 |
|---|---|---|
| `fmo5_site42_chromatograms.tsv` | 219136 | `b7ca5e51555d01bc7653ec5bfca7c657ead7e38c52dfac41531eaf14b1018388` |
| `fmo5_site42_peaks.tsv` | 32972 | `39ade9ae701386d8e38098490e95496ef1070e9f78fb4df9552d2c6ab46718a9` |
| `fmo5_peaks.skyr` | 1371 | `bb810336f0c33c7498539c37b6ae8a8fda0651bb51e2d52ded5c497329e68919` |
| `trim_sky.awk` | 533 | `aac7d9c49b11cc68cb4d58ab4048126cc381560e9c2c5bcbccafe03deb3e7ad4` |

The TSV files have CRLF line ends, as Skyline wrote them. `.gitattributes` keeps the bytes.
