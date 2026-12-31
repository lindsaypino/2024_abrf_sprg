<!--
DRAFT NOTES (delete before submission)
- Source: outline CONCLUSIONS (bullets only). No prose is invented; the authors write it.
-->

# Conclusions

Outline plan (bullets, verbatim):
- Sample to result, most labs performed well
- The community is doing well
- Some types of measurements are harder than others (specifically dealing with homologous proteins)
  - Final frontiers of proteomics
  - Mass spec is uniquely able to answer these questions ("Why do proteomics with mass spec")
- How do you get the standard?
  - Maybe replace this with "How do you make the standard?" (maybe this goes into supplementary materials)

Three points the paper must make (Ben, 2026-12-28; notes for the authors, not manuscript text):
1. **A harder mixture on purpose.** Three-species mixtures were common before this study and there are even more now, especially in the last 4 years. Nearly all are human, yeast and *E. coli*, at fairly tight differences. We made a harder problem: more homology (human and bovine), a background of similar complexity (trout instead of *E. coli*), and more extreme ratios (up to 15), to be closer to the real world and to stress test instruments and computation.
2. **How do you make a mixture, and what is "truth"?** We digested each species, ran the peptides, and used the TIC to approximate how much to mix. Other ways: a colorimetric assay at the protein or the peptide level, with caveats, or a better protein estimate of the raw material, where fat, DNA, metabolites and so on confuse the result. The theoretical and the empirical ratio differ. This is a discussion point, not a bug.
3. **There is still a homology problem.** We like to think that the field is mature. Discuss the big issues and also the smaller nuances (for example, an L to I change shifts the RT), and how software could improve.

Overall, through this challenging standard sample set, we find that the community applies label free quantification in a precise, reproducible manner. Particularly, data independent acquisition (DIA) approaches agree on differential quantitation, and issues with quantitative accuracy do not arise from method parameterization or software selection, but rather from the biological complexity inherent to the samples themselves (see "Homology challenge" in the Results) and, for some submissions, from how peptide quantities were summarized into ratios. Indeed, from a controlled lyophilized sample to quantitative report result, the participating laboratories largely recovered the pattern set by the mixture design. That is, in all 15 curated submissions, the constant trout proteome was reported close to its expected A/C ratio of 1, and every human and bovine ratio was reported in the expected direction. Most submissions were also close to the expected ratio when the change was small: 11 of 15 were within 25% for the 1.6-fold bovine change (B/C), and 8 of 15 for the 2.3-fold human change (A/B). Changes of sixfold or more were the challenge, with at most 3 of 15 submissions within 25% in any comparison, and the 15-fold human change (A/C) was reported at a median of 4.63 (Supplementary Fig. S2). Using only peptides unique to human, however, the median A/C ratio across 13 submissions was 13.3 (Supplementary Fig. S3). In that sense the community is doing well, and the errors we observed were less a matter of individual laboratories failing than of a shared difficulty that appears across instrumentation hardware, acquisition strategies, and software.

Some measurements, however, are intrinsically harder than others, and the hardest shown here involve homologous proteins. Human and bovine liver share many identical tryptic peptides, and a peptide shared between two species cannot report the ratio of either. How a workflow assigns and summarizes such peptides, to one protein (species) or another, can matter as much as how well it measures the peptide itself (Fig. 5; Supplementary Fig. S3). Distinguishing closely related proteoforms, orthologs, and sequence variants remains one of the final frontiers of quantitative bottom-up proteomics, and it is a question that mass spectrometry is uniquely placed to answer, because it observes the peptide sequence itself rather than inferring identity from binding [PMID:38307861], although techniques for middle-out or top-down might be the best suited for such endeavors.

In conclusion, through dissemination of a standard multi-species mixture sample set, we found that laboratories largely agree on direction of change but underestimate large changes. Quantitative accuracy issues occurred due to peptide assignment and summarization, particularly homologous peptides shared between proteins/species. This is not unexpected, as the design of this standard was intentionally challenging, with mixing homologous human and bovine proteomes into a complex trout background, with changes up to 15-fold. By putting large changes and protein homology at the center of the benchmark, this standard tests the current boundaries of whether proteomics workflows can accurately recover the magnitude of change as reliably as the precision.
