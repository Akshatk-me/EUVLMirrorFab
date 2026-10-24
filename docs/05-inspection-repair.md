# Deliverable 4 — Inspection and repair decision framework

> **Status: empty scaffold.** Headings and questions only.

## The framework's axes

Build it on three axes, each of which your own work can populate:

- **Detectability** — can any available tool see it, and at what confidence?
- **Printability** — does it matter? *Your Phase 3 printability map sets
  this boundary.* Use your own numbers.
- **Repairability** — can anything be done after the fact?

## The four quadrants

For each, state the correct response and justify it:

| | Printable | Not printable |
|---|---|---|
| **Detectable** | | |
| **Not detectable** | | |

Questions:

1. Detectable + printable + repairable → ?
2. Detectable + printable + **not** repairable → what are the options short
   of scrap?
3. **Printable + not detectable** — this is the dangerous quadrant. Why does
   it exist? Why does non-actinic inspection systematically mis-rank buried
   phase defects? (Answer precisely: what physical quantity does each tool
   measure, and how does it differ from the quantity that prints?) What is
   the response to this quadrant, given you cannot see the defects in it?
4. Detectable + not printable → the false-alarm quadrant. What does an
   over-tight spec cost? How do you set the boundary, and what is the
   consequence of setting it wrong in each direction?

## Inspection modes

For each: what physical quantity does it actually measure, what sensitivity,
what throughput, and — most important — **what is it blind to**?

| Mode | Measures | Sensitivity | Throughput | Blind to |
|---|---|---|---|---|
| Actinic blank inspection | | | | |
| Actinic patterned-mask imaging | | | | |
| At-wavelength reflectometry | | | | |
| DUV optical inspection | | | | |
| E-beam inspection | | | | |
| AFM | | | | |
| XRR / X-ray metrology | | | | |

Then answer: **why is "actinic" a distinct and necessary category** rather
than just a more expensive option? Make the argument from the physics of what
each wavelength probes.

## Repair and mitigation

Be careful here, and do not assume symmetry between defect classes.

- Absorber-pattern defects: what repair techniques exist, what is their
  resolution, what damage do they cause?
- **Buried multilayer phase defects: what is actually possible?** Investigate
  this properly before writing. If true repair is not possible, say so
  plainly, and then cover what *is* done instead:
  - compensation (modifying something else to cancel the imaging effect) —
    how does this work, and what are its limits?
  - defect avoidance by pattern placement on the blank — what does this
    require of inspection, and what is the yield cost?
  - prevention at the process level.
- For each option: cost, risk, residual error, and whether it scales.

## Prevention vs inspection vs repair: the allocation

The core output. For every defect class in your taxonomy, assign a primary
response and justify it — **with a number from your own Phase 2/3 results
wherever you have one.**

| Defect class | Prevent | Inspect & compensate | Repair | Justification (your result or citation) |
|---|---|---|---|---|
| | | | | |

Then step back and answer the research question's second half directly:
**which defects are best addressed through process prevention, inspection, or
repair — and what determines the boundary?** Is the boundary set by physics,
by detection limits, or by economics? Where does each dominate?

## Decision chart

One page, every branch justified.

## Limits of the framework

What does it assume? Where would it give the wrong answer?
