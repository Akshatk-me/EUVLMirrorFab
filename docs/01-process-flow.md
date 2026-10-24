# Deliverable 1a — Process flow for Mo/Si multilayer fabrication

> **Status: empty scaffold.** Headings and questions only. Every answer is
> yours to find and cite. Do not leave a question unanswered without saying
> why.

**Scope decision to make first:** mask blank or projection mirror? Record the
choice and the reason here, because it determines every spec below.

---

## 0. Process flow diagram

One page. Boxes = process steps, arrows = material state. Annotate every
arrow with the dominant defect it can introduce (cross-reference
`02-defect-taxonomy.md`).

---

## 1. Substrate

- What material, and what property is it selected for?
- What is the flatness spec, and over what spatial scale?
- Roughness is specified in bands (HSFR / MSFR / LSFR). Where are the band
  boundaries, what is the spec in each, and **what does each band do
  optically**? (One causes reflectance loss, one causes flare, one causes
  figure error — which is which, and why?)
- How is that roughness achieved? What polishing sequence?
- What is the substrate defect density spec, and how is it verified?

## 2. Cleaning and pre-deposition preparation

- What contamination classes matter and why?
- Does the substrate carry a native oxide into the chamber? Does it matter?
- Is there an in-situ pre-clean or ion etch? What does it do to roughness?

## 3. Deposition method

- Which methods are used for production EUV multilayers: DC magnetron
  sputtering, ion-beam sputtering, e-beam evaporation, something else?
- For each candidate: deposition rate, kinetic energy of arriving species,
  working pressure, resulting film density relative to bulk, resulting
  roughness.
- **Why does the production choice win?** Argue it on the physics (adatom
  energy → smoothing → interface width), not just "it is what is used".
- How is thickness controlled: time, quartz crystal monitor, optical
  in-situ, shutter geometry, substrate motion?
- What thickness control is actually achieved, per layer and per period?

## 4. The layer sequence as deposited

- Which material is deposited first on the substrate, and which is on top?
- Is there a seed or buffer layer?
- Are diffusion barriers used in production? Which material, what thickness?
- What is the cap layer, what thickness, and what are its three jobs?
  (Protect against what, specifically? Name each mechanism.)
- How are the interfaces different depending on growth order, and why?

## 5. Uniformity across the substrate

- What is the centre-wavelength uniformity spec across a blank or a mirror?
- How is it achieved — rotation, planetary motion, shaped shields, masks?
- For a curved mirror, the required period *varies* across the surface
  because the local incidence angle varies. How is that handled?
- Convert the spec into a process number: what flux non-uniformity does it
  correspond to? (`errors.lateral_gradient_wavelength_shift` will do the
  conversion once you have the spec.)

## 6. Post-deposition

- Is there an anneal or stabilisation bake? At what temperature, and what
  does it change (compaction? silicide growth? stress?)
- What is the stack's total compaction on anneal, and what wavelength shift
  does that cause?
- Stress and substrate bending: how much, and is it compensated?

## 7. For a mask blank only: absorber and patterning

- Absorber stack materials and thicknesses, and what sets them.
- Patterning sequence, and which steps can damage the multilayer underneath.
- Backside conductive coating — what for?
- Pellicle: present or not, and what does that change about defect handling?

## 8. Metrology at each step

For every row: what quantity, what instrument, what sensitivity, in-line or
off-line, destructive or not.

| Step | Quantity measured | Instrument | Sensitivity | In-line? |
|---|---|---|---|---|
| | | | | |

## 9. Process capability summary

The table your sensitivity analysis in Phase 2 will be compared against.

| Parameter | Spec | Achieved (cite) | Measured how |
|---|---|---|---|
| Period reproducibility | | | |
| Per-layer thickness r.m.s. | | | |
| Centre-wavelength uniformity | | | |
| Peak reflectance | | | |
| Interface width Mo-on-Si | | | |
| Interface width Si-on-Mo | | | |
| Substrate HSFR roughness | | | |
| Blank defect density | | | |

---

## Open questions I could not resolve

List them. An honest unresolved question is worth more than a guess.
