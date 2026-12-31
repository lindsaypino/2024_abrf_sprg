# JOURNAL

Newest entry first.

## 2026-12-31: Lindsay finished the text, and the draft is clean
- Lindsay wrote the last sections, the supplementary legends and the back matter on the branch `paper-edits`.
- Recomputed the numbers of the text from the data files with separate code. Four small corrections (`c7ebf4d`).
- Removed the draft notes, the draft tags and the leftover outline bullets. The open questions that were in
  comments are now in `PLAN.md`. The three points of the paper moved to `FINDINGS.md`.

- Lindsay merged PR 19. The text is now in a Google Doc for the author review. Then every doc in the repo was
  read against the current files, and the stale lines were corrected. The poster medians question is closed
  (`FINDINGS.md` -> Site-42 stability).

### Debrief
1. Least confident: the instrument settings and gradients. They were read from the raw files on 2026-12-28
   and not again today. The 1 µg load comes from memory only.
2. Unstated assumption: the seven submissions in Fig 6 are the final list. Sites 01 and 04 can change it.
3. Biggest thing missed: a part of the Introduction and the Methods still comes from the AI proposal
   (list in `PLAN.md`). The generative AI declaration must fit the text that stays.
4. Could have been better: put open questions in `PLAN.md` from the start, not in comments of the draft.
5. To improve: get the statements of the other authors early (competing interests, funding, AI tools).

## 2026-12-28 (last): Methods check, and the plan to finish
- Merged PRs 8, 12 and 13. Recorded the three points of the paper. Cut the plan down to the last steps.
- Checked the Methods against the participants' documents and the raw files. Ben asked for the raw files.
  They corrected the first list, which had used a run time as a gradient. Corrected the Methods, Table 1,
  the Results software list and the demographics supp. Results: `FINDINGS.md` (Methods check).
- Read the DIA-NN licences, because Ben may use a newer version for the timsTOF sites.

### Debrief
1. Least confident: the site 05 gradients, which only its docx gives. The chromatography files in its
   `.d` folders may prove them right or wrong. Next, "Proteome Discoverer" for site 12, which wrote
   "Thermo Discoverer".
2. Unstated assumption: the 1 to 4 files read for each site stand for all its runs.
3. Biggest thing missed: the site 03 ratio conflict was known, but not its effect on the claim that all
   15 submissions have the right direction.
4. Could have been better: read the raw headers first, before the list went to Ben. One commit and
   push went out before Ben saw it.
5. Suggest: settle site 03 before the Abstract and Conclusions are rewritten.

## 2026-12-28 (later): Fig 6 with DIA-NN
- Searched the Orbitrap DIA submissions with DIA-NN, because the EncyclopeDIA run was stuck. Lindsay
  chose the layout. A blind verifier recomputed the ratios. Results: `FINDINGS.md` (Fig 6 DIA-NN reanalysis).
- The timsTOF searches ran out of memory five times. The reminder is in `PLAN.md` (Part A).

### Debrief
1. Least confident: the msconvert demultiplexing setting (overlap_only) for the overlapping windows.
   The repeat of site 42 agrees with the July run, which supports it.
2. Unstated assumption: one automatic mass accuracy per submission is good enough for all sites.
3. Biggest thing missed: the figure covers Orbitrap data only until sites 01 and 04 are searched.
4. Could have been better: test the memory need of the largest file before the full download.
5. Suggest: get a computer with more memory for the two timsTOF sites.
## 2026-12-28: organizer ratios depend on the search
- Ben asked on the pull request if the organizer human A/C of about 8 is a property of the mix.
  It is not only that. The two searches of the same files disagree. Results: `FINDINGS.md`
  (Site-42 stability). The Results and Conclusions drafts now name the data and the search.

### Debrief
1. Least confident: why the EncyclopeDIA-only peptides have low ratios. Raw signal in sample C at
   those peptides would show it.
2. Unstated assumption: the "initial" files are the same in both searches. File names are equal.
3. Biggest thing missed: the first draft compared one search with the design and did not check the
   DIA-NN output that was already in the repo.
4. Could have been better: check every organizer dataset before a Conclusions claim.
5. Suggest: name the search next to every organizer ratio.

## 2026-12-28: one set of terms, and the open pull requests
- Merged PRs 6, 7, 9 and 10. PR 8 stays open with a question to Lindsay on the organizer ratio.
- Settled the terms and counts for participants (`FINDINGS.md`, Decisions). Re-rendered the
  demographics supp for the 13 laboratories. Its reader had missed one questionnaire.
- Listed the AI-written text by section (`PLAN.md`, Part B). The tags had not marked all of it.

### Debrief
1. Least confident: the list of AI-written text comes from the notes in each file. The authors
   can check it against the outline Google Doc.
2. Unstated assumption: "all the data" for the reanalysis includes the site-42 A/B/C runs. Ben
   then confirmed that they stay in Fig 6.
3. Biggest thing missed: untagged agent prose looked like author text since the first draft.
4. Could have been better: tag every agent paragraph, not only the first of a section.
5. Suggest: settle the use of AI-written text before more prose is edited.

## 2026-12-23 (later): manuscript holes
- Filled the holes that the repo or a public source can answer. Lindsay settled the 2018 standard
  count and withdrew the label-free versus labeling citation.
- Found how sites 01 and 03 summarized their peptides, and a probable log2 error at site 06.
  A blind verifier recomputed the numbers. Results: `FINDINGS.md` (How reported ratios were summarized).
- The site 12 example from the outline does not agree with the data. It is a question in `PLAN.md`.
- Did not touch the holes that the open pull request on the Methods and the SDRF changes.

### Debrief
1. Least confident: the site 06 reading. The participant can prove it right or wrong.
2. Unstated assumption: "laboratories" in the Abstract means the reporting sites.
3. Biggest thing missed: if site 06 is a calculation error, it sets the low end of the reported range.
4. Could have been better: the study FASTA was not reachable, so the shared-label numbers are
   still not blind-verified.
5. Suggest: ask the site 06 participant before the next draft round.

## 2026-12-23: reference lookups
- Filled the reference holes in the Introduction, Results and Conclusions. Sources, quotes and
  open checks: `manuscript/refs.md` (Added 2026-12-23).
- NCBI E-utilities was blocked at first. PubMed page titles and the NCBI PMC open-data bucket
  replaced it. After access was allowed, all rows were checked with efetch.
- Two claims do not fully match their sources. The questions are in `PLAN.md`.

### Debrief
1. Least confident: the 2012 review cited for label-free versus labeling. Its abstract names
   no method. Read the full text to prove it right or wrong.
2. Unstated assumption: a classic paper or a review is the preferred citation for a method.
3. Biggest thing missed: the co-authors may already have preferred references in a library.
4. Could have been better: ask for E-utilities access before the first lookup.
5. Suggest: compare `manuscript/refs.md` with a co-author's reference library.

## 2026-12-15: site-42 DIA-NN output merged
- Lindsay pushed `add-site42-diann-out`: the site-42 `DIANN_out` files under 5 MB. Blinding grep
  clean (organizer names only). Four SHA-256 values match her README. Fast-forward merged to `main`.
- Pointed the four DIA-NN notebooks at `data/site42/` and the fetched FASTA (targeted edits to
  Lindsay's notebooks). Fig 2, Fig 5 and the ortholog supp reproduce her stored output.
- Checked which large DIA-NN files the notebooks need. Ben chose to have Lindsay commit
  `report.tsv` gzipped, and asked her. Results: see `FINDINGS.md` (Data provenance, Decisions).
- Later: audited PLAN, FINDINGS and JOURNAL for role leakage. Moved open questions out of
  FINDINGS, history and numbers out of PLAN, and fixed stale claims (push permission,
  manuscript branch, `D:/` paths).

### Debrief
1. Least confident:
   - The PNG comparison was visual. Pixel diffs were attributed to the renderer, not checked
     cell by cell. The printed numbers are equal, which would catch a data change.
   - `report.tsv.gz` size is not known yet. If it is near 50 MB the rule needs a new decision.
2. Unstated assumptions:
   - Lindsay's local `DIANN_out` is the copy used for her committed renders. The equal printed
     numbers support this.
3. Biggest thing missed: the Fig 5 and ortholog numbers are reproduced, not blind-verified.
   A blind verifier must recompute them before the manuscript uses them.
4. Could have been better: a stored notebook-run environment (lock file) would remove the
   venv setup step.
5. Suggest: add the matplotlib version that reproduces the renders to `requirements.txt`.

## 2026-12-04 (late): MassIVE identity files removed
- Ben had MassIVE remove the seven unredacted identity files. A fresh anonymous listing confirms
  none of the seven paths is public. Updated PLAN, FINDINGS, REPRODUCE, README and the private
  `TRUTH.md`. Results: see `FINDINGS.md` (Data provenance).

## 2026-12-04 (later): manuscript review, NIST SRM 1947a, hand-off
- Reviewed the manuscript against the repo. The status table, the big holes, the unblocked
  writing and the blocking decisions are in the README "Manuscript status" section. The README
  is the working plan until the paper README replaces it (PLAN final step).
- Added draft Conclusions prose on NIST SRM 1947a, the successor fish SRM, with page quotes in
  `manuscript/refs.md`. The Abstract now describes the fish as SRM 1947a is described.
- Recorded (Ben): RM 8461 and SRM 1577c are still available; certified values are not used;
  the SRM 1947 trout provenance (not for the paper).
- Results: see `FINDINGS.md` (Decisions).

### Debrief
1. Least confident:
   - Big hole 2 (is the delivered human A/C 15?). It rests on the organizers' stability medians
     and three participants' peptide medians. Lindsay's mixing records would settle it.
   - The README part-status table is a judgement from reading the drafts. A collaborator who
     owns a part may rate it differently.
   - The SRM 1947a sentences rest on one NIST news page. NIST SP 260-260 was not read.
2. Unstated assumptions:
   - Collaborators' agents read `AGENTS.md` and the README first.
   - "Figure exists" for Figs 2 and 5 means Lindsay's renders are current. They cannot be rebuilt here.
3. Biggest thing missed: no one has yet compared the delivered mixture with the design. The
   main Results claim depends on it.
4. Done differently: the review should have come before the data housekeeping. It shows which
   gaps matter for the paper.
5. Suggestions: send Lindsay one message with the mixing records, `DIANN_out`, the SDRF and the
   site-42 methods. Give the PMID lookups to a cheap subagent first; they are the largest
   unblocked task.

## 2026-12-04: Ben's drive folder, per-site status, conflicts list
- Ben found the folder `2021 sPRG Material` on his drive. Scope was that folder only.
- Wrote `tools/drive_inventory.py` and compared every file with the repo, the private repo and
  a fresh MassIVE listing. The drive has no `DIANN_out` and no SDRF.
- The drive gave the methods documents of sites 01–06, a site-12 methods note, a site-05 note
  (no results sent), the participant-methods supplement and four drive-only participant files
  (sites 02 and 03). All went to the private repo. The four MassIVE parameter files are
  byte-identical to the drive copies.
- Wrote `tools/site_status.py` and `data/site_status.tsv` (per-site working table). The private
  copy adds the proposed authorship column.
- Moved the data conflicts to a README section. Pushed both repos.
- Results: see `FINDINGS.md` (Ben's drive folder; Decisions).

### Debrief
1. Least confident:
   - The site-03 ratio conflict. The methods document and the reported file may be two
     analyses by the participant. Site 03 or Lindsay can say which they submitted.
   - The supplement version. The drive copy and the Google Doc may differ in more than
     Appendix 14. A text diff of the two would show it.
   - `tools/site_status.py` finds filled methods documents by file name and size. A renamed
     or partly filled template would be miscounted. Reading each document would prove it.
   - Raw-run counts use name prefixes. A file with an unusual name would be missed.
2. Unstated assumptions:
   - The "Ben's drive" copy of the supplement is older than the Google Doc.
   - The 2025 site-12 note is the participant's own text, not an organizer summary.
   - A size match on MassIVE means the same raw file (raw files were not hashed).
3. Biggest thing missed: methods, not data. Sites 14, 41 and the organizer runs (42) have no
   methods text, and site 12's questionnaire is blank (no author data). These block
   publication more than `DIANN_out` does.
4. Done differently: read the unified supplement first. It answered most methods questions
   before the file-by-file comparison.
5. Suggestions: run `tools/site_status.py` at the start of each session as a tripwire. Diff the
   drive supplement against the Google Doc. Ask Lindsay for `DIANN_out`, the SDRF and the
   site-42 methods in one message.

## 2026-12-03 (late evening): data locations, MassIVE update, poster PDF
- Recorded site 42's role: organizer data, not reported ratios.
- Ported the homology overlap supp and drafted the stability paragraph. The SDRF link is not
  reachable.
- Ben made a MassIVE update with 142 files. A fresh listing showed that every file missing in
  the morning is now public. It also showed that seven unredacted identity files are public.
  The originals went to the private repo. A removal email to MassIVE is drafted.
- Wrote `REPRODUCE.md`: the location and check of every paper input.
- Checked the sPRG account folder with SHA-256 for small files. No file is unaccounted for.
- Added the ASMS poster PDF. It names the stability storage temperatures. Its medians differ
  from the repo medians.
- Site 08 role stays open (ask Brian).
- Results: see `FINDINGS.md` (Data provenance, Site-42 stability, Decisions).

### Debrief
1. Least confident:
   - The 79 large account files match public files by name and size only. A MassIVE checksum
     (if MassIVE gives one) would prove it.
   - The 121 small leftovers in the account. MassIVE can say what they are.
   - The `RT`/`neg20` to poster-label match. Lindsay can confirm.
   - The cause of the poster-versus-repo median difference. Lindsay's poster processing would
     show it.
2. Unstated assumptions:
   - The blinding-term list is complete. The 09, 10 and 11 methods documents were checked only
     with that list and a keyword scan.
   - The site-13 files are the only blank-template reference.
3. Biggest thing missed:
   - The MassIVE update went public before anyone checked it for identities. A check before
     each deposit would have stopped it.
4. What could have been better:
   - The first size-only match gave 14 wrong pairs. Use SHA-256 from the start.
   - The account listing script hashed another project's files at first. Limit scope first.
5. Suggestions:
   - Add a pre-deposit blinding check (the same grep as before a push) to `AGENTS.md`.
   - Ask MassIVE whether it publishes checksums for deposited files.

## 2026-12-03 (evening): sites 01–06 added
- Lindsay sent the sites 01–06 files as two PRs: data to the public repo, unredacted
  questionnaires to the private repo. Both were checked and merged. The manifest checksums were
  fixed (CRLF vs LF).
- Rebuilt justRatios for 15 submissions. Blind-verified the 45 new values. Figs 3–4 and two
  supps now reproduce Lindsay's recorded outputs exactly.
- Updated the draft to 15 submissions. One draft claim was wrong and was rewritten.
- Results: see `FINDINGS.md`.

### Debrief
1. Least confident: the cause of the six reported ratios far below the participants' own
   peptide medians (06, 03 most). The participants' summarization methods (their methods docx)
   or the authors' knowledge would settle it.
2. Unstated assumption: that the `sampleRatios` file chosen in `data/curation.tsv` for 02 and 03
   is the participant's final answer. Lindsay's curation made that choice; it was not re-checked.
3. Biggest miss: still the reanalysis (Brian) and the organizer DIA-NN output (Lindsay). Four
   figures and the paper's main contrast wait on them.
4. Better: the draft prose was written on 10 of 15 submissions and one claim had to be
   withdrawn. Write data-dependent prose after the inputs are complete.
5. Suggest: when Brian's reanalysis lands, compare it per submission against both the reported
   and the recalculated values in one table before any prose is written.

## 2026-12-03 (late): first push and draft prose
- Squashed the work into six commits and fast-forwarded `main`. Deleted the old branches that
  had names in their history. Pushed the draft prose as a seventh commit.
- Wrote draft prose for Reported results, method quality and Conclusions. Added the
  reanalysis slot for Brian. Wrote the MassIVE-versus-GitHub rule.
- Lindsay replied: sites 01–06 files may be on her home computer; Brian owns the reanalysis.
- Results: see `FINDINGS.md`.

### Debrief
1. Least confident: the draft prose's claims about all 15 submissions. Only 10 are in the repo.
   The sites 01–06 files prove or disprove them. Also the Fig 3A readings (intensity scaling,
   site 12 spread) are visual. A computed and verified spread metric would settle them.
2. Unstated assumption: that Lindsay's committed figure outputs match the data she will send.
   A re-run on her files must reproduce `paper_figures/output/` before the text uses them.
3. Biggest miss: the reanalysis. The paper's main contrast (reported vs best-practice) has no
   data yet. Brian's run is the critical path.
4. Better: the agent wrote analysis proposals before reading the outline closely, and lost
   time. Map every task to an outline line first.
5. Suggest: when Lindsay's files arrive, run one session that adds them, rebuilds, verifies, and
   updates every "10 submissions" count in `manuscript/` together.

## 2026-12-03: data, figures and draft skeleton
- Found the participant files in the sprg account folder. Rebuilt justRatios in the repo.
  Pointed the figure notebooks at repo data. Added the FASTA download with a checksum check.
- Ported the stability supp from R. Drafted Fig 1 and the demographics supp.
- Moved the outline prose into `manuscript/` section files with HOLE markers.
- Set up the private companion repo for identities and authorship.
- Results: see `FINDINGS.md`.

### Debrief
1. Least confident: the Fig 1 tube A/C order, and the trypsin and spike-in details. Lindsay's
   records settle all three.
2. Unstated assumption: the participant instructions describe what was done. Lindsay must
   confirm, because the plan was not always followed.
3. Biggest miss: the reanalysis (Fig 6) and the organizer DIA-NN output. Without them the
   paper has only the reported view.
4. Better: read the outline as the paper from the start. The agent proposed an analysis that
   the outline does not ask for; it was withdrawn.
5. Suggest: get Lindsay's `D:/` files into the repo first. They unblock four figures.

## 2026-12-03: bootstrap session
- Read the outline, manuscript skeleton, punch list and figure deck from Google Drive.
- Added the protocol docs, the pinned mixture design, the poster summary, Table 1, the style
  guide, the journal rules and verified references. Results: see `FINDINGS.md`.
- The MassIVE manifest showed the public deposit has no participant result files. Data work
  stopped there.

### Debrief
1. Least confident: the LFQbench numbers read from the poster image (two labels overlap), and
   the Fig 1 A/C tube order. The poster PDF and a co-author's corrected Fig 1 settle both.
2. Unstated assumption: the plan assumed the processed returns were on MassIVE. They are not
   in the public part.
3. Biggest miss: the notebook inputs exist only on Lindsay's machine (or the private deposit).
   Reproducibility for the paper needs them deposited.
4. Better: list the MassIVE manifest before planning the data steps.
5. Suggest: deposit the participant result files and site-42 data to MassIVE (or Zenodo) and
   pin that snapshot.
