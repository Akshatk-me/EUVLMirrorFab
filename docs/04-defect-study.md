# Deliverable 3 — Simulated defect study

> **Status: scaffold.** Code in `src/euvml/defects.py`; see `AUDIT.md` §D
> for verification and `PLAN.md` Phase 3 for the sequence.

## 1. Growth and smoothing model

- State the smoothing law and derive the exponent for surface diffusion.
- **The calibration of `L_s` is the main assumption of this entire study.**
  What value did you use, from where, and how do your conclusions change at
  0.5× and 2×? Report bounded conclusions, not single numbers.

## 2. Replication through the stack

- The replication-factor curve: attenuation vs lateral period.
- Where is its knee, and what substrate polishing spec does that imply?
- Defect shape comparison at matched height and width. Which shapes survive
  to the surface and which are buried? Explain via their spatial spectra.
- Defect depth: the same defect at the substrate vs mid-stack vs top.

## 3. The two perturbation mechanisms

- Amplitude mechanism: local thickness change de-tunes the local resonance.
- Phase mechanism: the column is displaced, adding propagation phase.
- Run each in isolation. Which dominates for a replicated bump? Was your
  prediction right?

## 4. Near field and aerial image

- Complex r(x): amplitude and phase maps for representative defects.
- Aerial image through a finite-NA pupil. Derive the cutoff frequency.
- **Through-focus series, always.** Why is a wide smooth phase defect
  invisible at best focus? What is the correct way to characterise it
  instead — and what kind of error does it actually cause on the wafer?

## 5. Printability map

- (height × width) map with your CD-change threshold contour.
- State and cite the threshold you chose.
- Draw the validity boundary of the columnar approximation **on the map**.

## 6. Validity and limitations

- At what defect size does the columnar approximation fail, and how did you
  determine that from the model's own behaviour?
- 1-D vs 2-D: what does the 1-D ridge geometry get wrong?
- Coherent vs partially coherent illumination: what changes?
- Name the rigorous alternatives and what each is appropriate for.
