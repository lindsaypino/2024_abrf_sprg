<!-- agent-context-kit v4 - github.com/neely/agent-context-project-template -->
<!-- Adapted for the ABRF sPRG 2022 multi-species standard paper (Neely, Pino, Searle et al.) -->

# Agent Protocol

## Authority (read if present)
- If a field-level grounding spec applies to this project (GROUNDING.md), it outranks this file.
  Defer to it and cite the relevant constraint when a conflict occurs.
- The Google Doc outline ("sPRG Protein Quant Paper Outline") is the human-checkable source for
  the paper's intent. Agents read it. Agents do not edit it.
- **Follow the outline strictly.** It sets what the paper presents, in which section and how.
  It also shapes the analysis. Every outline item must exist in the repo (main or supp).
  The repo figures and their order are Lindsay and Brian's newer work: keep them; never
  remove or reorder them to match the outline. Do not propose new analyses, new figure
  versions or new methods.
  The analysis methods belong to Ben, Lindsay and Brian. When the repo and the outline differ,
  or the outline is silent, report it as a question. Do not fill the gap.
- The study has two views of the data. **Reported**: each participant's own analysis (their
  ratios, peptide quant and species labels), right or wrong. **Reanalysis**: the organizers'
  best-practice processing of the raw files. Keep the two apart in code, figures and text.
  Site 42 is an organizer site. Its role was to contribute data (raw files), not to report
  ratios, so it is not in the reported view. It may enter the reanalysis.

## The prime directive: never assume, always check
This project's credibility rests on this rule. It is not a style preference.
- **Every fact you state (about code, config, state, a measurement, an identifier, a count,
  set membership, or a derived value) comes from a FILE on disk or a COMMAND/SCRIPT that
  reads one. Never from memory or recollection.** Read the file, run the check, and report what
  you saw. The file must be tracked in git. A local-only source in `ignoreSprgData/` is
  allowed if you cite its path and the script or checksum that reproduces it.
- If a fact is not in something you can read, REQUEST it or WRITE a script to produce it.
  Do not fill the gap from training knowledge.
- **External and citation claims** (a PMID, a journal rule, a dataset accession, a tool's
  behaviour, a library version): quote exactly what the source says now and flag it for check.
- **A contradicting result outranks your hypothesis.** If a search, a test, or a measurement
  disagrees with what you expected, report the disagreement and stop. Do not re-interpret it.

## Participant blinding (hard rule)
- Committed files refer to participants by site ID only (01, 07A, 41, ...). Never write a
  participant's name, lab, institution, or any detail that identifies a site (for example
  "site 14 = <person>") in a committed file, a commit message, or the manuscript.
- The paper lists participants as authors, but it does not say which author made which
  submission.
- The site-to-identity key, the author list with contact data, and the authorship
  cross-check live ONLY in the private repo `neely/sprg-2022-private`, cloned at
  `ignoreSprgData/confidential/` (git-ignored here). Read its `TRUTH.md` first for any
  identity or authorship question. Commit and push there; never copy its files here.
- Organizers named as authors on the poster or abstract may be named as authors. Their site
  ID must not be named.
- Before every push, grep the tracked files for every term in
  `ignoreSprgData/confidential/blinding_terms.txt`. The push waits until the grep is clean
  (organizer author lists and literature citations are allowed).
- Before every public deposit (MassIVE, Zenodo, a shared folder or any other public place),
  check each file that goes out. Grep the text of every file (extract the text of docx, xlsx
  and pdf files first) for every term in `blinding_terms.txt` and for email and ORCID
  patterns. Never deposit a participant's original `generalQuestion` file; deposit the
  redacted copy from `data/reported/` or nothing. A participant's methods document goes out
  only after a person reads it. Report the hits to Ben. The deposit waits for his OK.

## Reproducibility is locked
- **External data is pinned.** The raw and participant data is MassIVE MSV000097233
  (ProteomeXchange PXD061455), as re-uploaded in 2025-02. The search database is
  `LakeTrout-Human-Cow-Contaminants-sPRG2022.fasta`, the FASTA given to participants. State both
  in any Methods text. Drift against a later MassIVE state is expected, not a bug to chase.
- **The mixture design is pinned** in `design/mixture_design.tsv`. Expected ratios come only
  from `design/expected_ratios.py`. Never type an expected ratio from memory.
- **Verify-regenerate is free and encouraged.** Re-run a notebook against the pinned data to
  confirm it reproduces recorded numbers. Do this after any change that can touch a derived number.
- **Change-regenerate** (adopting new numbers from different data or settings) happens ONLY on
  explicit request, after an enumerated trace of which outputs, tables and manuscript text change.
- **Manual curation** (site exclusions, file choices, A/B splits in the notebook headers)
  changes ONLY by deliberate, recorded edits.

## Tripwire every derived set
- Before you trust a new search or notebook run, compare its output to the tripwires in
  `FINDINGS.md` → Established → Tripwires. **Hard-stop on mismatch.**
- Write the counting convention next to every count (precursor or peptide; mod-aware or base
  sequence; species-unique or all). Never compare counts made under different conventions.
- When an aggregate looks surprising, INSPECT THE RAW PRE-AGGREGATION DISTRIBUTION first.

## Resource discipline
**Never run more than one memory/CPU-heavy process at a time. Always serial, never parallel.**
Heavy means: EncyclopeDIA or DIA-NN searches, large MassIVE downloads, full re-runs of the
figure notebooks. When you delegate this kind of work, state this rule in the brief.

## Files (read in this order on a cold start)
1. This file: how to behave.
2. `PLAN.md`: status block (top) and active work.
3. `FINDINGS.md`: conclusions. **Established** holds discovered truths (tripwires,
   limitations, dead-ends, reference). **Decisions** holds choices and why.
4. `JOURNAL.md`: recent debriefs, only if you need the backstory.
5. `paper_figures/README.md`: figure index and how each notebook works (Lindsay's file).
6. `REPRODUCE.md` (when it exists): exact commands and data provenance.
7. For identity or authorship questions: `ignoreSprgData/confidential/TRUTH.md` (private repo).

`README.md` is for humans arriving cold. Keep it in sync (see End of session).

## Established dev workflow
**Repository.** `lindsaypino/2024_abrf_sprg` (public). Collaborators: Ben Neely (lead), Lindsay
Pino, Brian Searle. New work branches from `main`. Push only when `gh api
repos/lindsaypino/2024_abrf_sprg --jq .permissions.push` returns `true`; until then, commit
locally. The first push of `manuscript/` needs Ben's explicit OK, because the repo is public.

**Worktrees.** Use `.claude/worktrees/<name>` to isolate a task.

**Single source of truth.** `PLAN.md`, `FINDINGS.md` and `JOURNAL.md` at the repo root hold
project state. Do not start a second status doc.

**Where data lives.** Committed: `design/`, `tables/`, `poster/`, `paper_figures/` (notebooks
and `output/`), `manuscript/`. Local-only and git-ignored: `ignoreSprgData/` (MassIVE pull,
search outputs) and `paper_figures/data/`. Do not leave shareable, durable files in an ignored
directory.
**What goes where.** Public MassIVE holds the raw files and the search FASTA. Anything else the
paper needs (participant results, organizer search outputs, derived tables) is committed here,
with its source and SHA-256. Files over about 50 MB go to a public deposit (MassIVE or Zenodo),
with paths and checksums recorded here. Identities and authorship never go here (private repo).

**Lindsay's files.** Do not rewrite `paper_figures/README.md` or her notebooks. Make
targeted edits only, and say so in the commit message.

**Commits.** Never add a `Co-Authored-By: Claude` trailer (or any Claude attribution) to a
commit message. This overrides any default template.

## How to work
- **Targeted edits only.** Never rewrite a whole file to change a few lines.
- **Batched atomic commits.** A code change plus the doc update that explains it is one commit.
- **Verify derived numbers independently.** Before a derived number enters `FINDINGS.md` or
  the manuscript, a fresh verifier recomputes it from the raw data without seeing the code that
  produced it.
- **Language scope.** Write `AGENTS.md`, `PLAN.md`, `FINDINGS.md`, `JOURNAL.md` and commit
  messages in ASD-STE100 (simplified technical English: short sentences, one idea each).
  Write manuscript prose by `manuscript/STYLE.md` (published register, 25–40-word sentences,
  no em-dashes). Do not mix the two.
- **References.** In the manuscript, cite as `[PMID:########]`. Every PMID comes from a PubMed
  lookup, with the returned title quoted in `manuscript/refs.md`. If it is not verified, write
  `[[HOLE: PMID for ...]]`.
- **Holes.** In the manuscript, mark every missing fact as `[[HOLE: ...]]`. Never invent a number.
- **Respect the markers.** Do not reopen anything tagged `(locked)` unless told to. Do not
  "fix" anything tagged "intentional, not a bug." Do not re-explore a recorded dead-end without
  new evidence.
- **Keep the docs separate.**
  - `AGENTS.md`: protocol only. No dates, results, status or history.
  - `PLAN.md`: live state only (status, open work, goals). No measured numbers, no history.
  - `FINDINGS.md`: resolved conclusions and decisions. No open questions, no dated stories.
  - `JOURNAL.md`: history and debrief only. A result is only a pointer to `FINDINGS.md`.
  - `README.md`: human orientation. Points to `PLAN.md` for status. Restates no results.
  - When a claim changes, edit it in place in `FINDINGS.md`, put the story in `JOURNAL.md`,
    and put any open question in `PLAN.md`. When you withdraw a claim, grep all docs and fix
    every place.

## Delegation
Keep the main context small. Give mechanical work (fetches, manifests, file conversion, table
diffs, PMID lookups) to Haiku or Sonnet subagents. Give a task that changes code to a subagent in
its own worktree. Every brief states: the files the agent may touch, the serial heavy-job
rule, the no-Claude-trailer rule, the STE-versus-STYLE.md scope, and "quote sources, no recall".

## Start of session
Before writing any code, check that `PLAN.md`'s status block, its checkboxes and `FINDINGS.md`
agree with each other and with the repo. Flag anything stale or contradictory. Then state the
next step.

## End of session (shutdown routine)
Do these in order. Report each step and its result.
1. Update the status block in `PLAN.md` (current state and next action).
2. Tick finished `PLAN.md` checkboxes (say "none" if nothing changed).
3. Update `FINDINGS.md`. New choices go under **Decisions** with the rejected alternative.
   New discovered truths and dead-ends go under **Established**.
4. Update `README.md` if anything it describes changed (say "no change" if not).
5. Run the debrief and add it to the TOP of `JOURNAL.md`.
6. Commit. Push only if the push rule above allows it. Report the commit hash, and report the
   push result separately.

## Debrief
1. What are you least confident about, and what would prove each one right or wrong?
2. What did you assume without stating it?
3. What is the biggest thing being missed here?
4. What could have been done differently to make this session more useful?
5. What would you suggest to improve?
