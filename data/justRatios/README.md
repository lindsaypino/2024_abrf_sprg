# justRatios

This folder replaces Ben's offline "justRatios" folder. We do not have his copy.
We rebuilt the data from the files that the participants sent.

## Inputs

- `data/reported/<site>/`: the received files, copied without change, except that the author name, institution, email and ORCID answers in the `*generalQuestion*` files are replaced by "[redacted]" (blinding). `data/reported/MANIFEST.tsv` gives size, sha256 and MassIVE source path for each file.
- `data/curation.tsv`: which file to use for each label, the data type, the fixups and the status. Each row names the notebook rule it comes from.
- `design/expected_ratios.tsv`: the expected ratios.

MassIVE source: the sprg account folder "/2022 Multi-Species Standard Study/".

## How to rebuild

Run this command from the repository root:

    python3 scripts/build_just_ratios.py

The script needs pandas and numpy. It prints one sha256 for each output file. Two runs give the same checksums.
Note: `python3 -I` cannot find pandas on the machine where we built this, because `-I` ignores the user site-packages folder. Run the script as shown.

The script skips each row of `curation.tsv` whose status is not `included`. It prints a warning and goes on.
It also warns when a file differs from its sha256 in `MANIFEST.tsv`.

## Output files

| File | Content |
|---|---|
| `reported_sample_ratios.tsv` | The ratios each participant reported. One row per label, species (Human, Bovine, Trout) and comparison (A/B, B/C, A/C). |
| `reported_notes.tsv` | Free-text notes found in sampleRatios files (label 09 has one). |
| `peptide_ratios.tsv.gz` | One row per row of each pepQuant file. Columns: label, datatype, peptide, reported_species, species_original, qA, qB, qC, log2_AB, log2_BC, log2_AC. |
| `recalculated_ratios.tsv` | Per label, species and comparison: n_peptides, the median of the per-peptide ratios, and the expected ratio. |

Notes on the columns:

- `peptide` is the first of these columns that the file has: Peptide, Pepide, Sequence, EG.PrecursorId. Site 07 gives a precursor ID (with charge), not a peptide sequence. Rows are as submitted. The script does not remove duplicates.
- `reported_species` is the species after the SPECIES_MAP of `fig3_expected_vs_observed.ipynb`. It is empty when the text is not in the map (for example "Mixed" in site 14). `species_original` keeps the text as given.
- `qA`, `qB`, `qC` are the quantities after the fixups. Per-replicate columns (site 09) are averaged.
- The log2 columns follow `load_recalculated` of the fig3 notebook. For raw and scaled data: log2(n/d) when both are above 0. For log2 data (site 06): n minus d. For counts (site 41): log2((n+1)/(d+1)). The cell is empty when the value is not valid.
- `recalculated_ratio` is 2 to the power of the median of the log2 values. `recalculated_log2` is the median.
- Numbers use the format `{:.10g}`. Rows are sorted by label and peptide. The gzip file has no timestamp.

## Labels

Included (10): 07A, 07B, 09, 10A, 10B, 11, 12, 14A, 14B, 41.

Missing input (01, 02, 03, 04, 06): the files are not in the sprg account folder yet. `curation.tsv` has the expected file names. Put the files in `data/reported/<site>/`, add them to `MANIFEST.tsv`, change the status to `included`, and rebuild.

Excluded (05, 08, 13, 42): placeholder or template data ("FAKEPEPTIDE", "*this is fake data"). The `14/Templates` copy is also fake and is not used.

## Limits

- The 41 `speciesRatios` file is copied but not read.
- The 14B pepQuant file holds values with one significant digit (for example "4.E+05"). Its medians are round numbers (0.1, 20, 1 for A/C).
- Site 10A and 10B quantities are scaled to 300 percent. Site 41 values are counts.
