# Species outlines for Fig 1

Source: NIAID NIH BioArt Source. Each entry is marked "Public Domain" on its page (read 2026-12-31).
`fig1_sample_design.ipynb` reads the SVG files and fills them with the species colors.

| File | BioArt entry | Source PNG | SHA-256 of the source PNG |
|---|---|---|---|
| `human.svg` | Human Male Outline, https://bioart.niaid.nih.gov/bioart/232 | `HumanMaleOutline-grey.png` | `ffbdcbe53f34847fd0234635d8ba9f7849f13c05774ba9fb9a47053f4a27efb0` |
| `cow.svg` | Dairy Cow Silhouette, https://bioart.niaid.nih.gov/bioart/100 | `DairyCowSilhouette0001-grey.png` | `e6ee15d6069ad017aa0f9829b894cec52313aad2af231519de890e42076cc9ed` |
| `salmon.svg` | Atlantic Salmon, https://bioart.niaid.nih.gov/bioart/554 | `AtlanticSalmon0001.png` | `3944b39ce87d843789e2da6451dca52bb747c41179bdc575d60e2ac74d1cdf76` |

- The SVG files are traces of the outer shape of each PNG (alpha over 50 %, traced with potracer).
  The salmon was a color drawing; only its outline is kept.
- The salmon stands in for the lake trout. BioArt had no trout that we found.
- The human outline has no feet, so the figure draws it behind its box.
