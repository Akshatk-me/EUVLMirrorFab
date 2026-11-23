# Deliverable 6 — Deck and report

> **Status: empty scaffold.** Headings and questions only. The content comes
> from Deliverables 1–5; this file is about *selection and argument*, which is
> the part that cannot be delegated or generated.

## Before you build any slides: what is the claim?

A deck that reviews a topic and a deck that argues a claim look similar and
score differently. Write the claim here, in one sentence, before making a
single slide.

- What is the one thing an examiner should be able to repeat afterwards?
- Which of your own figures is the evidence for it? (If the answer is "a
  figure from a paper", the claim is not yours yet.)
- What would have to be true for the claim to be wrong?

The spine suggested by `PLAN.md` Phase 6 is: *errors and defects fall into
classes with distinguishable signatures; the class determines whether
prevention, inspection or repair is the right response; and the boundaries
between those responses can be computed rather than asserted.* Adopt it,
sharpen it, or replace it — but decide.

## Slide budget

12–15 slides. That is roughly: 1 claim, 2 context, 3 process/taxonomy, 4
model and sensitivity, 3 defect printability, 2 inspection/repair framework,
1 limitations, 1 next. Adjust, but **write the budget down first** and hold
to it — the usual failure is eleven slides of background and two of results.

Questions:

- Which of your results earns a whole slide, and which is one line on a
  shared slide?
- What goes in the appendix rather than being cut? (Derivations, the
  sensitivity table in full, the audit log.)

## One figure per slide — which one?

For each slide: the figure, its caption, and **its provenance**. Provenance is
one of: *computed here* (name the study script), *measured by you*, or *cited*
(name the source). Mark it on the slide, not just in your notes.

| # | Slide | Figure | Provenance | Caption states conditions? |
|---|---|---|---|---|
| | | | | |

The last column is not bureaucracy: a figure whose stack, wavelength, angle
and interface model you cannot state is not a result. See the figure
discipline note in `studies/README.md`.

## The honesty slide

You have three assumptions that move conclusions (`README.md` lists them) and
one approximation that fails exactly where the interesting defects live
(`PLAN.md` Phase 3). Those are not a weakness to bury in a final slide nobody
reaches.

- Where in the argument does each limitation belong, so that it strengthens
  the claim rather than undercutting it at the end?
- Can you state a bounded conclusion — "X holds for defects wider than Y, and
  here is how I know where Y is" — instead of an unqualified one?

## Licence check before export

Every borrowed figure: source, licence terms, and whether the citation is on
the slide. `lit/INDEX.md` records the terms for the two sources now in `lit/`;
one of them forbids reproducing its figures at all.

| Figure | Source | Terms permit this use? | Citation on slide? |
|---|---|---|---|
| | | | |

Redrawn-as-schematic counts as your own figure, and is usually clearer. Say
"after [source]" when you redraw.

## Division of the talk

If two of you present, the handover is the weak point. Who owns which slides,
and what is the sentence that carries the audience across the seam? Rehearse
that sentence specifically.

## Report, as distinct from the deck

The report is not the deck with more words. What belongs only in the report?

- Full derivations (corrected Bragg, γ optimum, phase tolerance, Δφ anchor).
- The sensitivity table in full.
- Provenance for every number, per `docs/refs/bibliography.md`.
- The limitations section with real content, and "what next".
