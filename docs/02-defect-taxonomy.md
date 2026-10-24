# Deliverable 1b — Defect taxonomy

> **Status: empty scaffold.** Headings and questions only.

## How to classify

Before filling the table, decide your classification axes and justify them.
Candidate axes — argue for the ones you keep:

- **Origin**: substrate / deposition / handling / patterning / in-use.
- **Geometry**: bump, pit, particle, scratch, inclusion, void, delamination.
- **Optical class**: *amplitude* defect (local reflectance change) vs *phase*
  defect (local wavefront displacement) vs both. **This is the axis that
  drives everything downstream** — be sure you can state the physical
  difference precisely, and which one your simulations in Phase 3 show
  dominates for a replicated substrate bump.
- **Buried depth**: at the substrate / mid-stack / at the top surface. Connect
  this to the field decay you computed in Phase 0 — why does depth matter?

## Master table

One row per defect class. Add rows; these columns are the minimum.

| Defect | Physical origin | Process step | Typical height × width | Optical class | Replicates to surface? | Detected by | Printable? | Repairable? | Primary response |
|---|---|---|---|---|---|---|---|---|---|
| Substrate bump | | | | | | | | | |
| Substrate pit | | | | | | | | | |
| Particle, pre-deposition | | | | | | | | | |
| Particle, mid-deposition | | | | | | | | | |
| Particle, post-deposition | | | | | | | | | |
| Polishing scratch | | | | | | | | | |
| Interface roughness (HSFR) | | | | | | | | | |
| Interdiffusion / silicide | | | | | | | | | |
| Period error (random) | | | | | | | | | |
| Period error (drift) | | | | | | | | | |
| Lateral period gradient | | | | | | | | | |
| Cap oxidation | | | | | | | | | |
| Carbon contamination | | | | | | | | | |
| Blister / delamination | | | | | | | | | |
| Absorber pattern defect (mask) | | | | | | | | | |

## Questions each row must answer

1. What *mechanism* creates it? Not "contamination" — which step, which
   species, which physics?
2. What is its *size distribution*, with a source?
3. Does it replicate through the stack or get smoothed out? Your Phase 3
   replication-factor curve answers this — put the number in.
4. Is its signature amplitude, phase, or both? How do you know?
5. How is it detected, and what is the detection limit?
6. Does it print? Under what conditions, at what defocus?
7. Can anything be done after the fact?

## The ranking

Rank the classes by (probability of occurrence) × (impact if it occurs).
Justify the ranking. This ranking is what Deliverable 4's framework acts on,
so it needs to be defensible.

## Deliberate omissions

What did you decide *not* to cover, and why?
