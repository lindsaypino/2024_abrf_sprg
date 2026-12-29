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

<!-- [DRAFT PROSE] below, written by the agent from the outline bullets. "Performed well" needs a criterion the authors choose; it is a HOLE, not a verdict. The reanalysis result (Brian) is not in yet. -->

[DRAFT PROSE] From sample to result, the participating laboratories largely recovered the pattern set by the mixture design: in all 15 curated submissions, the constant trout proteome was reported close to its expected A/C ratio of 1, and every human and bovine ratio was reported in the expected direction, while the size of that change was consistently smaller than the expected ratio [[HOLE: criterion for "performed well" (for example within a stated factor of expected) and the count of submissions meeting it; authors]]. In that sense the community is doing well, and the errors we observed were less a matter of individual laboratories failing than of a shared difficulty that appears across instruments, acquisition strategies and software. [[HOLE: what the organizers' reanalysis shows (Brian); the outline expects that reanalysis does not make results "exponentially better"]]

Some measurements are harder than others, and the hardest here involve homologous proteins. Human and bovine liver share many identical tryptic peptides, and a peptide shared between two species cannot report the ratio of either; how a workflow assigns and summarizes such peptides can matter as much as how well it measures them (Fig. 5; Supplementary Fig. S3). Distinguishing closely related proteoforms, orthologs and sequence variants remains one of the final frontiers of quantitative proteomics, and it is a question that mass spectrometry is uniquely placed to answer, because it observes the peptide sequence itself rather than inferring identity from binding [PMID:38307861].

<!-- [DRAFT PROSE] below, written by the agent. Source: NIST news page "SRM Story: SRM 1947a Great Lakes Fish Tissue" (April 28, 2026; refs.md NIST-SRM1947a). Ben asked for this in the text (2026-12-04). The page names the fish only as "Lake Ontario trout". Certified values do not matter here: the study relies on homogeneity and availability, not certified values (Ben, 2026-12-04). -->
[DRAFT PROSE] The lake trout material in this standard, NIST SRM 1947 Lake Michigan Fish Tissue, is now sold out, so the exact mixture distributed to participants cannot be prepared again from the same material [REF:NIST-SRM1947a]. In December 2025, NIST released SRM 1947a Great Lakes Fish Tissue, a homogenized frozen tissue from Lake Ontario trout designed as the successor to SRM 1947, so a closely related standard can again be made from three NIST materials [REF:NIST-SRM1947a] [[HOLE: the organizers expect the study FASTA to work for SRM 1947a, but this is not confirmed (species: the NIST page says only "Lake Ontario trout"); Ben]]. The human liver (RM 8461) and bovine liver (SRM 1577c) materials used in this study both remain available from NIST, so only the fish component of the original mixture has changed.
<!-- Availability of RM 8461 and SRM 1577c: Ben, 2026-12-04 (no web source checked). -->

Peptide amounts can be adjusted either by peptide quantification estimation, or by analyzing TICs of equal amounts of each sample, diluting until the TICs appear roughly equivalent.

[[HOLE: "How do you make the standard?" (outline; maybe supplementary). The participant instructions say the trout SRM "unexpectedly ran out in Summer 2022, but more is in production"]]
