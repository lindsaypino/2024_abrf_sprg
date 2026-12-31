# paper_figures/

Canonical, self-contained code for each paper figure. Each analysis figure is one
notebook that reads its inputs from this repository (see [Running](#running)) and writes its
own outputs — no shared parsing step, no `H:/My Drive` paths.

## Figure index

| Figure | Title | Source | Status |
|--------|-------|--------|--------|
| **Fig 1** | Sample / experiment design | [`fig1_sample_design.ipynb`](fig1_sample_design.ipynb) → **FIG01** (A: preparation of samples A, B and C; B: composition and expected ratios) | ✅ done (chosen by Lindsay, 2026-12-31) |
| **Fig 2** | How to read the plots (A: cartoon with simulated points; B: single-dataset example of the Fig 3 analysis, site 42) | [`fig2_single_dataset_example.ipynb`](fig2_single_dataset_example.ipynb) → **FIG02** | ✅ done (DIA-NN `report.pr_matrix`) |
| **Fig 3** | Expected vs. observed (recalculated from peptide quant) | [`fig3_expected_vs_observed.ipynb`](fig3_expected_vs_observed.ipynb) → **FIG03A** facets + **FIG03B** recalculated box-whisker | ✅ done |
| **Fig 4** | Observed A/C ratio density by species (log2 scale) | [`fig4_ratio_density_by_species.ipynb`](fig4_ratio_density_by_species.ipynb) → **FIG04** | ✅ done |
| **Fig 5** | Human/bovine (vs. trout) homology challenge | [`fig5_homology.ipynb`](fig5_homology.ipynb) → **FIG05** (A: Skyline chromatograms of the FMO5 L/I peptide pair; B: KDE density of the A/C ratio, log2 scale, by homology class, DIA-NN). Both panels are drawn entirely by the notebook; nothing is added by hand. | ✅ done (fully programmatic) |
| **Fig 6** | Reanalysis (DIA-NN re-search of the DIA submissions) | [`fig6_reanalysis.ipynb`](fig6_reanalysis.ipynb) → **FIG06** | ✅ Orbitrap sites done; ⬜ **REMINDER: sites 01 and 04 (timsTOF) not reanalyzed, they need a computer with more than 32 GB of memory** (see `PLAN.md`) |
| **Fig S2** | Summary of participant-reported sample ratios | [`supp_reported_sample_ratios.ipynb`](supp_reported_sample_ratios.ipynb) → **SUPP_reported_ratios** | ✅ done |
| **Fig S3** | Shared human/bovine peptides labelled as human (explains the two human groups in FIG03B) | [`supp_shared_peptide_labels.ipynb`](supp_shared_peptide_labels.ipynb) → **SUPP_shared_peptide_labels** | ✅ done |
| **Not in the paper** | Ortholog abundance check: why shared peptides centre near ratio 1 (companion to FIG05) | [`supp_ortholog_abundance.ipynb`](supp_ortholog_abundance.ipynb) → **SUPP_ortholog_abundance** | done; not in the paper (dropped 2026-12-31) |
| **Fig S1** | Participant breakdown (demographics), aggregate counts only | [`supp_participant_demographics.ipynb`](supp_participant_demographics.ipynb) → **SUPP_participant_demographics** | ✅ done (Ben to confirm the small categories, see `PLAN.md`) |
| **Fig S4** | Overlap of in-silico tryptic peptides between human, bovine and trout | [`supp_homology_overlap.ipynb`](supp_homology_overlap.ipynb) → **SUPP_homology_overlap** | ✅ done |
| **Fig S5** | Stability and homogeneity of the samples (site 42) | [`supp_stability_homogeneity.ipynb`](supp_stability_homogeneity.ipynb) → **SUPP_stability_homogeneity** | ✅ done |
| **Fig S6** | Skyline chromatograms of four albumin peptides: human only, bovine only and two shared (companion to FIG05A) | [`supp_albumin_chromatograms.ipynb`](supp_albumin_chromatograms.ipynb) → **SUPP_albumin_chromatograms** | ✅ done |

The main figure order is settled (`FINDINGS.md` → Decisions). The supplementary numbers follow
`manuscript/06_supplementary.md`. The file names stay descriptive. The main figure legends are in
`manuscript/03_results.md`.

## EncyclopeDIA search: not run for Fig 6

Fig 6 uses DIA-NN 1.8.1. The settings, logs and results are in
[`data/reanalysis_diann/`](../data/reanalysis_diann/README.md). An EncyclopeDIA search of the same
files was planned first but was not run for Fig 6. Its file list stays in
[`encyclopedia_queue.csv`](encyclopedia_queue.csv) as a record.

Not in that file list, and why:

| Excluded | Reason |
|----------|--------|
| site 12 | TMT — isobaric, out of scope for this search |
| sites 10, 11, 41 | DDA only; the reanalysis is a DIA search |
| site 05 | raw data only, no reported ratios (its result files are placeholders); not in the participant-result figures |
| 14 GPF runs | pooled chromatogram-library runs, not A/B/C samples |
| 12 site-42 runs | stability / homogeneity runs, not the A/B/C submission |
| 8 DDA runs | DDA library runs from otherwise-DIA sites |

## Notebooks

- **`fig1_sample_design.ipynb`** — preparation of the three samples (A: flow drawing down to tubes
  A, B and C) and the composition and expected ratios (B: tables) → `FIG01_sample_design`. The
  percentages, the tube layers and the ratios are read from `design/`. The species outlines are
  public domain art from NIAID NIH BioArt Source (`assets/fig1/README.md`).
- **`fig2_single_dataset_example.ipynb`** — single-dataset LFQbench-style worked example
  (observed log2 fold-change vs. abundance + per-species boxplots, faceted by A/B, A/C, B/C)
  for the site-42 run → `FIG02_single_dataset_example`. Species are assigned by in-silico
  tryptic digest of the study FASTA,
  `LakeTrout-Human-Cow-Contaminants-sPRG2022.fasta` (unique peptides only; map cached to `data/`).
  Reads the DIA-NN `report.pr_matrix.tsv` (precursor-level, collapsed to peptide by summing
  across charges). `INPUT`/`COLS` at the top parameterize the input if it changes again.
- **`fig3_expected_vs_observed.ipynb`** — from each participant's `*-pepQuant` peptide
  intensities. Produces two figures:
  - `FIG03A_expected_vs_observed_facets` — per-submission observed A/C ratio (log2 scale) vs. log2 abundance in sample B (site 41, counts: log2(B + 1)).
  - `FIG03B_recalculated_ratios` — A/B, B/C, A/C box-and-whisker by species (median of
    per-peptide ratios, datatype-aware; robust to high-abundance / human-cow-shared
    peptides that bias a ratio-of-summed-intensities).
- **`fig4_ratio_density_by_species.ipynb`** — per-species KDE of the observed A/C ratio (log2 scale),
  one curve per submission → `FIG04_ratio_density_by_species`.
- **`fig5_homology.ipynb`** — the human/bovine homology challenge → `FIG05_homology_challenge`.
  KDE density of the observed A/C ratio (log2 scale) coloured by peptide homology class. Human-unique peaks at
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
  The Skyline document is in a private PanoramaWeb folder, not public yet (status in `data/site42/fmo5_skyline/README.md`).
- **`fig5_homology_saav_helper.ipynb`** — helper (no figure): lists candidate single-amino-
  acid-variant peptide pairs for the Skyline chromatogram panel. Finds human-unique/
  bovine-unique peptides differing by exactly one residue (position-wildcard index) that
  co-elute within ~30 s (median RT from `report.tsv`), flags pairs where the human peptide's
  A/C is flattened toward 1 (co-eluting-SAAV interference), and writes
  `output/fig5_saav_candidates.csv`. Reimplements the neighbor search in
  `bin/06_homology/peptide_ratios.ipynb`, adding the RT-proximity filter.
- **`fig6_reanalysis.ipynb`** — the DIA submissions searched again with one DIA-NN recipe →
  `FIG06_reanalysis`. For each species and comparison it shows three groups: the reported ratio, the
  reanalysis with DIA-NN's own species labels, and the reanalysis with species-unique peptides only.
  Each circle is a submission and the diamond is the organizer data (site 42). Reads
  `data/reanalysis_diann/` and `data/justRatios/reported_sample_ratios.tsv`. To add sites 01 and 04,
  add them to `SITES` and remove `NOTE`.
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
- **`supp_participant_demographics.ipynb`** — participant breakdown → `SUPP_participant_demographics`.
  Counts only, with no site IDs: instrument, acquisition and software from
  `tables/Table1_participant_methods.tsv`, and ABRF membership and years of experience from the
  questionnaires in `data/reported/`.
- **`supp_homology_overlap.ipynb`** — in-silico tryptic digest of the three species FASTA files and
  the overlap of their unique peptide sequences → `SUPP_homology_overlap`. Same digest rules as Fig 5.
- **`supp_stability_homogeneity.ipynb`** — the site-42 stability and homogeneity runs, from the
  EncyclopeDIA quant report in `data/site42/` → `SUPP_stability_homogeneity`. Python port of the R
  script in `bin/02_Stability_homogeneity/`.
- **`supp_albumin_chromatograms.ipynb`** — companion to Fig 5A → `SUPP_albumin_chromatograms`.
  Draws the Skyline export in `data/site42/supp_shared_peptides_skyline/` for four albumin peptides
  (columns) in mixes A, B and C (rows), with the DIA-NN ID times and A/C ratios. The y axis is the
  same for the three mixes of a peptide. It does not need the FASTA.

The notebooks that read the participant files (`fig3`, `fig4`, `supp_reported_sample_ratios` and
`supp_shared_peptide_labels`) carry the per-submission **curation** inline (verified data types; fake-site
exclusions 05/42/Templates; correct file choices for 02/03/14; A/B splits for 07/10/14;
site-10-QEx and site-09 column fixups). See each notebook's header cell.

## Layout

```
paper_figures/
  fig1_sample_design.ipynb               -> output/FIG01_*
  fig2_single_dataset_example.ipynb      -> output/FIG02_*
  fig3_expected_vs_observed.ipynb        -> output/FIG03A_*, output/FIG03B_*
  fig4_ratio_density_by_species.ipynb    -> output/FIG04_*
  fig5_homology.ipynb                    -> output/FIG05_*
  fig5_homology_saav_helper.ipynb        -> output/fig5_saav_candidates.csv (Skyline picks)
  fig6_reanalysis.ipynb                  -> output/FIG06_*
  supp_reported_sample_ratios.ipynb      -> output/SUPP_reported_ratios.*
  supp_shared_peptide_labels.ipynb       -> output/SUPP_shared_peptide_labels.*
  supp_ortholog_abundance.ipynb          -> output/SUPP_ortholog_abundance.*
  supp_participant_demographics.ipynb    -> output/SUPP_participant_demographics.*
  supp_homology_overlap.ipynb            -> output/SUPP_homology_overlap.*
  supp_stability_homogeneity.ipynb       -> output/SUPP_stability_homogeneity.*
  supp_albumin_chromatograms.ipynb       -> output/SUPP_albumin_chromatograms.*
  output/     # rendered PNG + PDF (committed)
  data/       # tidy long-format CSVs (regenerated by the notebooks; git-ignored)
```

## Running

The notebooks read `data/`, `design/` and `tables/` in this repository by default. The FASTA files are
not in the repository: get them with `python3 tools/fetch_fasta.py --all`, which puts them in
`ignoreSprgData/fasta/` and checks them. To read another copy, set `SPRG_DATA_DIR`, `SPRG_DATA42` or
`SPRG_FASTA`. `REPRODUCE.md` lists every input.

Open a notebook in Jupyter and Run-All, or headless:

```
python -m nbconvert --to notebook --execute --inplace paper_figures/fig3_expected_vs_observed.ipynb
```

Requires: pandas, numpy, matplotlib, scipy, openpyxl. Versions and a matplotlib warning are in
[`requirements.txt`](requirements.txt).
