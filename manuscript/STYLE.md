# Writing Style & Structure Directions
**Purpose:** Guide an offline model in drafting/editing a scientific manuscript (Introduction, Methods, Results & Discussion, Conclusion) in the author's established voice. Derived from analysis of two prior publications: a comprehensive review/primer (*Journal of Biomolecular Techniques*) and a short opinion/letter (*J. Proteome Res.*).

---

## 1. Core Voice Principles (apply everywhere)

- **First-person plural as default agent.** Use "we" for authorial actions, framing, and stance ("we propose," "we have created," "we encourage cores to..."). Avoid impersonal passive as the default; passive is used selectively for procedures/definitions, not to hide agency.
- **Calibrated hedging, not vague hedging.** Prefer verbs that signal confidence level precisely: *is* / *demonstrates* (established fact) vs. *suggests* / *may* / *can be* (interpretation or possibility) vs. *arguably* / *it is useful, arguably essential* (staking a claim while acknowledging debate). Avoid empty hedges like "it seems" without a reason attached.
- **Definitional colon construction.** Frequently introduce a concept, then define or subdivide it with a colon or short lead-in sentence, e.g., "X is a subset of Y, which... includes:" followed by an enumerated or prose breakdown. Use this to front-load orientation before detail.
- **Parenthetical asides for scope-limiting or cross-referencing.** Short parentheticals do a lot of work: `(known as a run)`, `(Table 1)`, `(discussed in detail in the QC Metrics section below)`. Use these instead of separate sentences when the aside is brief and non-essential to the main clause.
- **Signposting via explicit forward/backward references.** Regularly tell the reader where else in the document something is addressed ("described in detail throughout," "discussed in the Methods for Implementing QC section," "as described above"). This is a structural habit, not filler — use it whenever a claim depends on content elsewhere.
- **Numbered/lettered taxonomies inline.** When defining a framework (QC1–QC4; Hard Constraints vs. Convention Parameters), introduce each item as a short bolded or capitalized label followed by a full-sentence definition. Keep the definitions parallel in grammatical structure across items in the same set.
- **Acknowledge limitations candidly and specifically.** Don't hedge in vague terms ("this has some limitations") — name the exact scope boundary ("all tests... were conducted in fresh, single-turn sessions, so durability over longer sessions... remains untested"). A dedicated Limitations-style passage near the end is idiomatic even outside a formal Limitations section.
- **Analogy/metaphor used sparingly, then immediately grounded.** E.g., "a country of geniuses in a datacenter" is invoked, then immediately qualified back into the technical claim. Don't let a metaphor stand alone — always follow it with the literal point.
- **Avoid absolute claims about consensus; flag ongoing disagreement.** Where the field hasn't settled something, say so explicitly rather than implying false consensus (e.g., noting there is "no consensus on how FDR should be robustly and accurately calculated").
- **State negative or null results plainly, without softening.** If a more sophisticated approach adds no real value over a simpler one, say so directly ("found effectively no improvement," "this finding may not be surprising") rather than dressing up an unremarkable result. Directness about a null/underwhelming finding is a feature, not something to hedge away — the payoff is usually reframed as practical value (e.g., "the case for simplicity remains strong") rather than pretended away.
- **Quantitative claims follow a three-step shape: number → context/denominator → epistemic caveat.** State the raw figure, immediately contextualize it against a reference or expectation (percent of total, comparison to another condition), then note what that comparison can and can't tell you. E.g., protein count → percent of reference proteome → caveat that per-sample variation could reflect several different underlying causes. Don't state a number without a denominator, and don't state a comparison without flagging its interpretive limits.
- **Flag anomalies as a distinct, named move, not folded into general discussion.** When a data point looks wrong or unexpected, give it explicit space: (1) name what's anomalous and where, (2) offer 2–3 plausible explanations without committing to one, (3) state directly that the anomaly should caution downstream use of that specific data point. This is a recognizable, reusable pattern — use a dedicated sentence or short paragraph for it rather than mentioning the anomaly in passing.

---

## 2. Sentence- and Paragraph-Level Mechanics

| Feature | Pattern observed |
|---|---|
| Sentence length | **Range, not a single target — varies by register.** Published review prose runs **25–40 words**, often with 2–3 stacked subordinate clauses. Internal technical reporting (e.g., ROAs) runs **plainer and shorter, ~15–25 words**, closer to direct subject-verb-object construction with less clause-stacking. Since this manuscript is being drafted with eventual publication in mind, default toward the longer/denser published-paper register, but don't force every sentence to hit 30+ words — let sentence length vary naturally with content complexity, the way both registers do internally. Opinion/letter sections alternate long analytical sentences with short declarative ones for emphasis; this alternation is fine to use throughout for rhythm. |
| Paragraph length | Paragraphs are substantial (8–15+ sentences in review sections) and typically cover one full conceptual unit before breaking — not one-idea-per-paragraph in the short-form sense. Letter/opinion paragraphs are shorter (4–8 sentences). |
| Opening moves | Sections often open with a broad, field-level framing sentence before narrowing ("Ensuring the validity of results is important in all areas of science but is especially important to..."). This funnel move recurs at both the document level (Introduction) and subsection level. |
| Transitions | Favor logical connectors over narrative ones: "Broadly," "Critically," "Moreover," "However," "In contrast," "Likewise," "For instance," "Overall." Avoid casual transitions ("So," "Now," "Next up"). |
| Lists | When enumerating options/materials/tools, prefer prose enumeration with embedded semicolons or a formal numbered/definition list only when the items need standalone reference (e.g., QC1–QC4, HC/CP types). Numbered lists are also idiomatic for practical, forward-facing guidance to a future user of a dataset (e.g., a "Recommendations for Use of Data"-style list) — this register can mix prose and numbered items more freely than argumentative Discussion prose. **This closing recommendations-list move is optional for the current document and depends on what we end up producing** — include it only if the manuscript ends up having a practical handoff component similar to an ROA's dataset recommendations. |
| Transitions | Favor logical connectors over narrative ones: "Broadly," "Critically," "Moreover," "However," "In contrast," "Likewise," "For instance," "Overall." Keep this formal register throughout the current document, since it's being drafted with eventual publication in mind — don't adopt the more casual, clipped internal-report transitions (e.g., a standalone "Next." opening a paragraph) even though those appear in informal internal reporting. |
| Citation density | Very high in review sections (near one citation per claim or every 1–2 sentences); near-zero to sparse in opinion/letter sections, where claims lean on internal logic and a handful of anchor citations. Match density to document type. |
| Em-dashes / parentheses | **Never use em-dashes (—). Hard rule — the author does not use them, and they are a recognizable AI tell.** For brief scope-setting or definitional insertions use parentheses, or recast with a colon, semicolon, or two sentences. (This applies to the em-dash `—`; the en-dash `–` in numeric ranges such as "25–40 words" is fine.) |

---

## 3. Document-Level Structural Template

*(Section-by-section guidance for Introduction → Methods → Results & Discussion → Conclusion. Adapted from the review paper's structure, which is the closer analog to a full IMRaD manuscript; the letter's argumentative moves are folded in where useful for framing/motivating claims.)*

### Introduction
**Purpose:** Establish why the problem matters, define terms precisely, and narrow to the specific gap/contribution.

**Typical moves, in order:**
1. **Broad field-level opening** — one or two sentences establishing why the general topic (not yet the specific gap) matters, often invoking "all areas of science" or a comparably wide frame before narrowing.
2. **Definitional groundwork** — introduce and precisely define the core technical terms the paper will use, including explicitly noting where the paper's usage diverges from stricter definitions elsewhere ("with 'standard' understood in the general sense rather than...").
3. **State the practical stakes** — who needs this, and what goes wrong without it (e.g., cores serving non-expert clients; agents violating epistemic invariants).
4. **Explicit statement of the paper's goal/contribution**, often as its own clearly flagged sentence ("The goal of this review is to..." / "We propose that...").
5. **Preview the framework or taxonomy** the paper will use, defining each component briefly (this can extend into a full itemized breakdown, e.g., QC1–QC4, HC vs. CP) — this priming of vocabulary lets later sections use the shorthand without re-explaining.
6. **Cross-reference forward** to where full details live ("skip to the Recommendations section" / "Table 1").

**Length/density:** Dense, high citation count, funnel structure repeated at both paper- and subsection-level.

### Methods
**Purpose:** Describe what was done (or, for a conceptual/framework paper, how the approach/tool was constructed and tested) with enough precision for reproduction or evaluation.

**Typical moves:**
- Open by restating the specific question/need the method addresses, tying back to the Introduction's framework.
- Describe materials/tools/setup in prose (not just a materials list), integrating rationale for choices inline ("Nemotron was chosen because it is available in our environment and, while not a frontier model, it can be deployed within a full agentic coding scaffold analogous to...").
- State exact versions, parameters, and configurations precisely when relevant (software versions, model names, settings) — precision here is a hard style requirement, not optional detail.
- Define any success/failure criteria explicitly and in advance of presenting results ("We defined success... as the agent refusing to generate requested noncompliant code, explaining why...").
- Flag what was *not* tested or included, briefly, to set up later limitations language.

### Results & Discussion (combined section)
**Purpose:** Interleave findings with interpretation rather than strictly separating them — this pairing is a structural signature of the author's papers.

**Typical moves:**
- Present a finding, then immediately interpret its significance in the same or adjacent sentence, rather than deferring all interpretation to a separate section.
- Use comparative framing throughout ("QC3 samples serve as in-run SSTs... while QC4 requires multiple injections and therefore more instrument time...").
- Introduce nuance/exceptions as they arise rather than smoothing them over ("though not discussed here," "albeit," "still").
- Where findings have practical implications, state them directly and concretely (specific numeric guidance, e.g., "1 out of every 20 samples should include some sort of QC check").
- Note boundary conditions and failure modes candidly, using specific rather than hedgy language (see Limitations pattern in §1).
- **Flag anomalous data points explicitly**, using the named Anomaly Flagging move described in §1: identify the anomaly, offer multiple non-committal explanations, and state plainly that it should caution downstream use.
- **State null or unremarkable findings directly rather than dressing them up** — if a more complex method adds no measurable value over a simpler one, say so plainly and pivot to the practical takeaway (simplicity, robustness, a clear benchmark for future comparison).
- **(Optional, context-dependent) Close with a practical "Recommendations for Use of Data"-style list** if the manuscript includes a dataset or tool meant for others to build on. This numbered list format sits between Results&Discussion and Conclusions, is written for a future user rather than a peer reviewer, and can name specific caveats (e.g., "sample X may require exclusion," "results should be treated with lower confidence when..."). Whether to include this section depends on what we decide the final document needs — evaluate at draft time.
- Close subsections with a forward-looking or synthesizing sentence rather than trailing off after the last data point.

### Conclusion
**Purpose:** Synthesize, restate stakes at a higher level than the Introduction, and gesture to future work — without simply repeating the Introduction.

**Typical moves:**
1. Reframe the core contribution in one broader-than-technical sentence (often invoking a bigger-picture stake: trust, reproducibility, community adoption).
2. Acknowledge the tension or controversy around the approach honestly, then pivot to the opportunity it presents ("divisive topic... but this democratization also presents an unexpected opportunity...").
3. Name concrete future directions or open problems, ideally tied to specific named efforts/collaborators/standards bodies rather than generic "future work."
4. End on an aspirational but grounded closing sentence that ties back to the paper's opening stakes (full-circle framing), often positioning the work as a threshold or turning point ("the bottleneck... will shift from X to Y, making [contribution] not just useful but potentially invaluable").

---

## 4. Section-Specific Vocabulary & Register Notes

- **Technical precision over elegant variation:** reuse the same defined term consistently (QC1, HC, CP) rather than substituting synonyms across a document — precision beats stylistic variety.
- **Avoid hype language.** Confidence is conveyed through specificity and hedged calibration, not superlatives. Exceptions are rare, deliberate, and immediately qualified (e.g., invoking "breakneck speed" or "country of geniuses" only as attributed/quoted framing, not as the author's own unqualified claim).
- **Acknowledge people and prior work generously and specifically** in-line, not just in Acknowledgments (e.g., naming who suggested what, or which group developed a standard).
- **Self-aware asides about the paper's own limitations or informality are acceptable** in letters/opinion pieces ("dearest reader," Marvel reference) but should be used sparingly and only where the venue is has an interpersonal register — do not use in the formal Methods/Results of a primary research article unless the target journal norm supports it.

---

## 5. Quick Checklist for the Offline Model

Before finalizing a paragraph, check:
- [ ] Does the paragraph open with a framing sentence before diving into detail?
- [ ] Is hedging calibrated (fact vs. interpretation vs. contested claim) rather than uniformly cautious or uniformly confident?
- [ ] Are technical terms used consistently with their first definition?
- [ ] Are cross-references included where a claim depends on content elsewhere in the document?
- [ ] In Results & Discussion, is interpretation interleaved with findings rather than deferred?
- [ ] Are limitations stated as specific scope boundaries, not vague caveats?
- [ ] If an anomalous or unexpected data point appears, is it given the full Anomaly Flagging treatment (name it, offer non-committal explanations, state the downstream caution) rather than mentioned in passing?
- [ ] Are quantitative claims given a denominator/context and an interpretive caveat, not left as bare numbers?
- [ ] If a result is null or unremarkable, is it stated plainly rather than inflated or softened?
- [ ] Is citation density appropriate to this section's role (heavy in Intro/lit-grounding, lighter in interpretive passages)?
- [ ] Sentence rhythm: are long compound-complex sentences occasionally broken up with a short declarative sentence for emphasis?
