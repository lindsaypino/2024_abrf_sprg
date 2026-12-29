# paper_figures/

Canonical, self-contained code for each paper figure. Each analysis figure is one
notebook that reads the raw participant returns directly and writes its own outputs —
no shared parsing step, no `H:/My Drive` paths. Not every figure is code-driven (some
are schematics); those are listed here with their source.

## Figure index

| Figure | Title | Source | Status |
|--------|-------|--------|--------|
| Fig 1 | Sample / experiment design | schematic (drawn) — no notebook | placeholder |
| **Fig 2** | Single-dataset example of the Fig 3 analysis (site 42) | [`fig2_single_dataset_example.ipynb`](fig2_single_dataset_example.ipynb) → **FIG02** | ✅ done (DIA-NN `report.pr_matrix`) |
| **Fig 3** | Expected vs. observed (recalculated from peptide quant) | [`fig3_expected_vs_observed.ipynb`](fig3_expected_vs_observed.ipynb) → **FIG03A** facets + **FIG03B** recalculated box-whisker | ✅ done |
| **Fig 4** | Observed log2(A/C) density by species | [`fig4_ratio_density_by_species.ipynb`](fig4_ratio_density_by_species.ipynb) → **FIG04** | ✅ done |
| **Fig 5** | Human/bovine (vs. trout) homology challenge | [`fig5_homology.ipynb`](fig5_homology.ipynb) → **FIG05** (A: Skyline chromatograms of the FMO5 L/I peptide pair; B: KDE density of log2(A/C) by homology class, DIA-NN). Both panels are drawn entirely by the notebook; nothing is added by hand. | ✅ done (fully programmatic) |
| **Fig 6** | Reanalysis (DIA-NN re-search of the DIA submissions) | [`fig6_reanalysis.ipynb`](fig6_reanalysis.ipynb) → **FIG06** | ✅ Orbitrap sites done; ⬜ **REMINDER: sites 01 and 04 (timsTOF) not reanalyzed, they need a computer with more than 32 GB of memory** (see `PLAN.md`). The EncyclopeDIA queue below was not run |
| **Supp** | Summary of participant-reported sample ratios | [`supp_reported_sample_ratios.ipynb`](supp_reported_sample_ratios.ipynb) → **SUPP_reported_ratios** | ✅ done |
| **Supp** | Shared human/bovine peptides labelled as human (explains the two human groups in FIG03B) | [`supp_shared_peptide_labels.ipynb`](supp_shared_peptide_labels.ipynb) → **SUPP_shared_peptide_labels** | ✅ done (placement in text TBD) |
| **Supp** | Ortholog abundance check: why shared peptides centre near ratio 1 (companion to FIG05) | [`supp_ortholog_abundance.ipynb`](supp_ortholog_abundance.ipynb) → **SUPP_ortholog_abundance** | ✅ done (placement in text TBD) |

Figure numbering is still in flux between the outline and the placeholder deck; names
here are descriptive.

## TODO: run the Fig 6 reanalysis search

Ready to start. This step is manual — it runs in the EncyclopeDIA GUI, not from a
notebook. EncyclopeDIA 6.6.24 is installed at `D:\tools\EncyclopeDIA`.

Queue all 52 files listed in [`encyclopedia_queue.csv`](encyclopedia_queue.csv). Settings
below are B. Searle's (he wrote EncyclopeDIA):

- **Give it a FASTA, not a library.** Use the FASTA that was distributed to participants:
  `D:\2022 Multi-Species Standard Study\fasta\LakeTrout-Human-Cow-Contaminants-sPRG2022.fasta`
- **Set an average NCE of 30.** Good enough for every instrument in the set.
- **Queue in two batches by instrument.** The GUI stores the settings that were active
  when each file was queued, not the settings showing now — so set the instrument, queue
  that whole batch, then change it and queue the next. You do not have to wait for a
  batch to finish before queuing the next one.
  - `Orbi` / `Orbi` (MS1/MS2) — 46 files (sites 02, 03, 06, 07, 09, 14, 42)
  - `ToF` — 6 files (sites 01, 04)
- **Save the queue as an `.encxml` driver file before running.** This is the reproducible
  record of the exact settings for the Methods section, and `encyclopedia.jar -batch`
  can replay it headlessly later.
- **Generate quant reports per submission, never across submissions.** The reports are what
  the figure is built on. Aligning retention times across sites would be meaningless —
  gradients in this set run from 35 to 180 minutes on different instruments. That gives
  **10 reports**, not 9: site 07 returned two submissions on different gradients, so its
  6 long-gradient files (07A, 120 min) and 9 `_ShortGrad` files (07B, 90 min) are grouped
  separately. Every other site is one group.

  `01, 02, 03, 04, 06, 07A, 07B, 09, 14, 42`

EncyclopeDIA reads Thermo `.raw` and Bruker `.d` directly and demultiplexes overlapping
windows itself, so no msconvert step is needed. Bruker works because the FASTA-predicted
library carries Sculptor CCS/IMS predictions.

Note: searching writes a `.demux.dia` next to each input raw (~340 MB for a 455 MB file),
so expect the study folders to grow during the run.

Not in the queue, and why:

| Excluded | Reason |
|----------|--------|
| site 12 | TMT — isobaric, out of scope for this search |
| sites 10, 11, 41 | DDA only; EncyclopeDIA is a DIA search engine |
| site 05 | raw data only, no reported ratios (its result files are placeholders); not in the participant-result figures |
| 14 GPF runs | pooled chromatogram-library runs, not A/B/C samples |
| 12 site-42 runs | stability / homogeneity runs, not the A/B/C submission |
| 8 DDA runs | DDA library runs from otherwise-DIA sites |

Do **not** search against `sPRG_combined_library.dlib`. A trial run took 11 hours for one
file and accepted only 13 protein groups, which is consistent with a mismatch between the
library's protein accessions and the FASTA.

After the search: aggregate per site (never across sites — the gradients differ) and build
the Fig 6 notebook on the resulting peptide quant tables.

## Notebooks

- **`fig2_single_dataset_example.ipynb`** — single-dataset LFQbench-style worked example
  (observed log2 fold-change vs. abundance + per-species boxplots, faceted by A/B, A/C, B/C)
  for the site-42 run → `FIG02_single_dataset_example`. Species are assigned by in-silico
  tryptic digest of `Combined_proteomes.fasta` (unique peptides only; map cached to `data/`).
  Reads the DIA-NN `report.pr_matrix.tsv` (precursor-level, collapsed to peptide by summing
  across charges). `INPUT`/`COLS` at the top parameterize the input if it changes again.
- **`fig3_expected_vs_observed.ipynb`** — from each participant's `*-pepQuant` peptide
  intensities. Produces two figures:
  - `FIG03A_expected_vs_observed_facets` — per-submission observed log2(A/C) vs. abundance.
  - `FIG03B_recalculated_ratios` — A/B, B/C, A/C box-and-whisker by species (median of
    per-peptide ratios, datatype-aware; robust to high-abundance / human-cow-shared
    peptides that bias a ratio-of-summed-intensities).
- **`fig4_ratio_density_by_species.ipynb`** — per-species KDE of observed log2(A/C),
  one curve per submission → `FIG04_ratio_density_by_species`.
- **`fig5_homology.ipynb`** — the human/bovine homology challenge → `FIG05_homology_challenge`.
  KDE density of observed log2(A/C) coloured by peptide homology class. Human-unique peaks at
  +3.9 and bovine-unique at −3.2 (expected), but human+bovine-**shared** peptides sit in a
  broad peak at ≈0 (ratio 1). A shared peptide's A/C = (0.45h + 0.05b)/(0.03h + 0.47b), where
  h and b are the abundances of its human and bovine proteins, so it can fall anywhere between
  the two species ratios and is 1 only when h = b. The peak near 0 is consistent with liver
  orthologs at similar abundance (see `supp_ortholog_abundance.ipynb`). Either way the shared
  peptides can't resolve the two species, biasing protein roll-up. Homology class is sequence-level
  (in-silico tryptic digest of the combined FASTA, cached to `data/`); DIA-NN's `Protein.Names`
  is deliberately **not** used for this (it collapses shared peptides onto one protein group
  and mislabels ~2/3 of them as unique). Panel A draws the FMO5 chromatograms from
  the Skyline export in `data/site42/fmo5_skyline/` (3+ precursor, 9-point Savitzky-Golay smoothing), with the DIA-NN ID times
  from `report.tsv.gz`. The Skyline boundaries follow the DIA-NN ID with the lowest q-value in each run.
- **`fig5_homology_saav_helper.ipynb`** — helper (no figure): lists candidate single-amino-
  acid-variant peptide pairs for the Skyline chromatogram panel. Finds human-unique/
  bovine-unique peptides differing by exactly one residue (position-wildcard index) that
  co-elute within ~30 s (median RT from `report.tsv`), flags pairs where the human peptide's
  A/C is flattened toward 1 (co-eluting-SAAV interference), and writes
  `output/fig5_saav_candidates.csv`. Reimplements the neighbor search in
  `bin/06_homology/peptide_ratios.ipynb`, adding the RT-proximity filter.
- **`supp_reported_sample_ratios.ipynb`** — the ratios each participant *reported* in
  their `*-sampleRatios` file → `SUPP_reported_ratios` (companion to FIG03B).
- **`supp_shared_peptide_labels.ipynb`** — classifies each participant's `*-pepQuant`
  peptides by sequence (same in-silico digest as Fig 5) and compares the class with the
  participant's species label → `SUPP_shared_peptide_labels`. Panel A: sequence class of the
  peptides each submission labelled "Human". Panel B: human A/C from all "Human" peptides
  (= FIG03B) vs. sequence-unique human peptides only. In 09, 04, 02, 07A and 07B, 41–44 % of
  "Human" peptides are human+bovine shared and sit at A/C ≈ 1; their unique human peptides
  give 9.3–18 (expected 15). 41 is low for a different reason (count data, +1 pseudocount).
- **`supp_ortholog_abundance.ipynb`** — companion to Fig 5 → `SUPP_ortholog_abundance`. A
  shared peptide's A/C = (0.45h + 0.05b)/(0.03h + 0.47b), which is 1 only when the human (h)
  and bovine (b) orthologs are equally abundant. For shared peptides that map to one human and
  one bovine protein, h and b are estimated from each protein's *unique* peptides (site 42,
  DIA-NN), and the shared peptide's A/C is predicted from them. With ≥ 2 unique peptides per
  protein (n = 1,316 peptides): median log2(h/b) −0.25 (IQR −0.95 to +0.44), predicted
  log2(A/C) −0.21 vs. observed −0.18. Per-peptide agreement is weak (Spearman ρ = 0.37), so
  this explains the centre, not each peptide.

All carry the per-submission **curation** inline (verified data types; fake-site
exclusions 05/42/Templates; correct file choices for 02/03/14; A/B splits for 07/10/14;
site-10-QEx and site-09 column fixups). See each notebook's header cell.

## Layout

```
paper_figures/
  fig2_single_dataset_example.ipynb      -> output/FIG02_*
  fig3_expected_vs_observed.ipynb        -> output/FIG03A_*, output/FIG03B_*
  fig4_ratio_density_by_species.ipynb    -> output/FIG04_*
  fig5_homology.ipynb                    -> output/FIG05_*
  fig5_homology_saav_helper.ipynb        -> output/fig5_saav_candidates.csv (Skyline picks)
  supp_reported_sample_ratios.ipynb      -> output/SUPP_reported_ratios.*
  supp_shared_peptide_labels.ipynb       -> output/SUPP_shared_peptide_labels.*
  supp_ortholog_abundance.ipynb          -> output/SUPP_ortholog_abundance.*
  output/     # rendered PNG + PDF (committed)
  data/       # tidy long-format CSVs (regenerated by the notebooks; git-ignored)
```

## Running

Data source (machine-specific): `D:/2022 Multi-Species Standard Study/`.
Open a notebook in Jupyter and Run-All, or headless:

```
python -m nbconvert --to notebook --execute --inplace paper_figures/fig3_expected_vs_observed.ipynb
```

Requires: pandas, numpy, matplotlib, scipy, openpyxl.
