# Project plan — Mo/Si multilayer EUV mirrors: fabrication, defects, repairability

**Research question.** How do deposition-induced thickness and interface errors,
together with substrate defects, affect multilayer reflectivity and defect
visibility — and which defects are best addressed through process prevention,
inspection, or repair?

This plan is organised in **six phases with gates**, not weeks. Map the phases
onto your actual calendar; the gates are what matter. Each phase states what
you should *understand* at the end, not just what you should have produced —
because the optimisation target here is learning.

---

## How to use this plan

Three rules that do most of the work:

1. **Predict, then compute.** Before running any study script, write your
   predicted answer and your reasoning in `studies/predictions.md`. Then run
   it. When you are wrong, the gap is the lesson, and you will remember it.
   When you are right, you have earned the result. Skipping this step turns
   the project into plotting.

2. **Every number gets a provenance.** Densities, roughness values, smoothing
   lengths, printability thresholds — each is either computed here, measured
   by you, or cited. Keep that discipline in `docs/refs/bibliography.md`. A
   report where every number can be traced is worth more than one with more
   figures.

3. **Write the derivation by hand first.** For the three analytic results in
   this project (corrected Bragg condition, the γ optimum, the phase-error
   tolerance), derive them on paper before reading the code. The code is a
   checking tool, not a substitute.

---

## On the ten-day calendar

This plan is gate-based on purpose: a date tells you nothing about whether
Phase 2 is finished. If you need dates to coordinate, map them as Days 1–2 →
Phases 0–1, Days 3–5 → Phase 2, Days 6–8 → Phase 3, Day 9 → Phase 4, Day 10 →
Phase 6. Phases 3b and 5 do **not** fit in ten days — drop them explicitly
rather than half-doing them.

And start Phase 2a on Day 1 *in parallel* with the reading: reproducing the
ideal stack is an hour's work and it unblocks everything downstream, whereas
the literature phase will expand to fill whatever time you give it.

---

## Phase 0 — Set up and orient (short)

**Understand by the end:** why a multilayer is necessary at all, and the
order of magnitude of every important quantity.

Tasks
- `direnv allow` (once), then `pytest -q` — 17 tests should pass.
- Run `python studies/00_orientation.py`. It prints δ, β, attenuation lengths,
  single-interface reflectivity, and the naive vs corrected Bragg period.
- Answer in writing, from those numbers alone:
  - Why can no single surface work at normal incidence at 13.5 nm?
  - Mo's attenuation length is ~167 nm and the stack is ~280 nm. What does
    that imply about how many of the 40 periods actually do work?
  - Why 13.5 nm specifically? (Hint: look at β for Si as a function of energy
    around 99 eV, and think about what is on the other side of the Si L-edge.
    Then find out what sets the source side of that choice.)

**Gate:** you can explain, without notes, why the material pair is Mo/Si and
why the wavelength is 13.5 nm — including the part that is about the *source*,
not the mirror.

---

## Phase 1 — Process flow and defect taxonomy  → *Deliverable 1*

**Understand by the end:** the real manufacturing sequence, and which step
creates which defect.

This is the literature phase. Resist the urge to skip it; the modelling in
Phase 2–3 is only meaningful if you know which errors a real tool actually
makes and at what magnitude.

Tasks
- Fill in `docs/01-process-flow.md`. The skeleton lists the steps; your job is
  the numbers and the physics of each: substrate spec, deposition method and
  why, rate control, in-situ metrology, capping, anneal/stabilisation,
  patterning of the absorber stack for masks.
- Fill in `docs/02-defect-taxonomy.md`. For each defect: physical origin,
  process step that creates it, typical size, optical signature class
  (amplitude / phase / both), how it is detected, whether it can be repaired.
- Decide and record: are you studying a **mask blank** or a **projection
  mirror**? They share the multilayer but have different specs, different
  defect economics, and different repair options. Pick one as primary. (The
  mask blank is the better choice for this project: the defect and repair
  literature is far richer, and "repairability" is a real question there.)

Key things to pin down with citations
- Magnetron sputtering vs ion-beam sputtering vs e-beam: which is used for
  production multilayers, and why. Deposition rate, energy of arriving
  species, resulting density and roughness.
- Achieved thickness control (period reproducibility, centre-wavelength
  uniformity across a 6" blank). Find the actual specification numbers.
- Reported interface widths for Mo-on-Si vs Si-on-Mo, and *why they differ*.
- Substrate: low-thermal-expansion material, polishing spec, HSFR/MSFR/LSFR
  roughness bands and what each band does optically.
- Defect densities achieved on blanks, and the historical trend.

Also pin down, because a blank is a mechanical part and not only an optical one
- **Backside conductive coating** (CrN or similar) and electrostatic
  chucking: what the coating is for, and what chucking does to flatness and
  therefore to pattern placement. A blank carries a *flatness* spec, not just
  a roughness spec — find the number and the reason.
- **Defect size conventions.** Blank defect counts are quoted in SEVD
  (spherical-equivalent volume diameter), not height — so a "20 nm defect" is
  not 20 nm tall. Work out the conversion *before* you compare an inspection
  spec against your own (height, FWHM) axes, or the printability map will be
  plotted against the wrong variable.
- **The defect criterion and its historical trend** — what defect size and
  density the roadmap demanded, by year, versus what blanks actually achieved.
  `lit/` has both ends of this: Wang (2017) Fig. 2.3 for the trend since 2012,
  Seki (2012) for the contemporaneous ITRS numbers.

**Settle figure licensing now, not on Day 10.** Both PDFs in `lit/` carry
explicit terms: the SPIE paper permits one personal copy and forbids
redistribution; the Berkeley thesis permits classroom use *with the full
citation on the page*. For a course deck that is fine, with the citation on
the slide. Do not build the deck around vendor TEM cross-sections or
before/after repair micrographs whose terms you have not checked — redraw them
as schematics, which is a better figure anyway because you choose what it
emphasises.

**Gate:** a one-page process flow diagram where you can name, for every arrow,
the dominant defect it can introduce and its typical magnitude.

---

## Phase 2 — Reflectivity sensitivity model  → *Deliverable 2*

**Understand by the end:** which process errors matter, how much, and why —
quantitatively, with the mechanism named in each case.

### The validation ladder

Work up it in order, and do not skip a rung because the next one looks more
impressive. Each rung is cheap and each catches a different class of error.

1. **Orientation numbers** (Phase 0) — δ, β, attenuation lengths. Catches bad
   optical constants and unit mistakes.
2. **Analytic Bragg condition and phase budget** — by hand. Catches sign and
   convention errors, which otherwise produce plausible-looking curves.
3. **Energy conservation** — see below. The strongest single test available,
   and right now it is missing.
4. **Published measured curves** — your R_peak, λ_peak and FWHM against
   measured Mo/Si data. Explain each discrepancy; do not average them away.
   *(Done 2026-11-23 against Attwood Fig. 4.6: sharp-interface theory, the
   measured value, and the reconciling Debye-Waller sigma all reproduce to
   ~1 point of reflectance. Pinned as a test. See `studies/audit-log.md`.)*
5. **Rigorous solver spot-check** (Phase 3, optional) — RCWA or FDTD at *one*
   point, and only once rungs 1–4 pass. *(Done 2026-11-24. `src/euvml/rcwa.py`
   is a minimal TE, 1-D RCWA written for this; it reproduces `tmm` to 1e-15
   with the defect removed. Verdict is split: printability agrees within 3%,
   the near field does not agree at all. See `studies/audit-log.md`.)*

**Energy conservation is a Phase 2 task now, not a "known gap".**
*(Done 2026-11-23 — and it found two real bugs in the absorption path, which
is exactly why this rung exists. Results in `studies/audit-log.md`. Rung 3 is
green; rung 4 still needs a measured curve from the literature.)* In the
lossless limit R + T + A must sum to 1. Implement the check, sweep it across
angle and wavelength, and record the residual. If it fails you have found a
real bug in the solver, and that is a result worth reporting. It also happens
to be the only real test of `tmm.field_profile`, whose field-matching relation
is asserted but never derived — see `AUDIT.md` §E.

### 2a. Get the ideal mirror right
- `studies/01_ideal_stack.py`: reproduce R_peak ≈ 0.74, λ_peak = 13.5 nm,
  FWHM ≈ 0.55–0.6 nm for a sharp, 50-period stack.
- Derive the corrected Bragg condition by hand. Confirm numerically that the
  mean-index formula beats the naive one but is still ~1% off, and explain the
  residual. (`test_bragg_estimate_is_good_but_not_exact` has the answer —
  derive it before reading it.)
- Optimise γ numerically. Derive, at least semi-quantitatively, why the
  optimum is near 0.4 rather than 0.5. Plot the standing wave at γ = 0.3, 0.4,
  0.5 with `tmm.field_profile` and make the argument from the field, not the
  curve.
- Sweep N from 5 to 150. Find where it saturates and connect that number to
  the attenuation length you computed in Phase 0.

### 2b. Error sensitivity
- `studies/02_thickness_errors.py`: for each error class in `euvml.errors`
  (random, correlated, drift, uniform scale, lateral gradient), produce the
  sensitivity of R_peak, λ_centroid and FWHM.
- Derive the **phase-error tolerance** analytically: an error δz in one layer
  costs phase ~4πδz/λ. Work out what per-layer r.m.s. this implies for, say,
  a 1% loss in R_peak over 40 periods. Compare your analytic estimate with the
  Monte Carlo result from `errors.monte_carlo`. They should agree to a factor
  of ~2; understanding the discrepancy is worth a paragraph.
- **The result to go after:** correlated errors are far more damaging than
  white noise of the same r.m.s. Quantify the penalty vs correlation length.
  This has a direct process consequence — the spec belongs on low-frequency
  rate drift, not on instantaneous scatter — and that is the kind of
  conclusion that makes a good report.

### 2c. Interfaces
- `studies/03_interfaces.py`: compare three ways of modelling interface
  imperfection at matched width — Névot-Croce roughness, Debye-Waller grading,
  and an explicit MoSi₂ interlayer (`stack.with_interdiffusion`).
- They are *not* interchangeable. Work out where they diverge and which one
  is right for which physical situation.
- Model the asymmetry: Mo-on-Si is the WIDER one, 1.00 nm against 0.50 nm
  for Si-on-Mo (Rosen 1993, measured by HREM). Note this is the reverse of
  what the code asserted before 2026-11-24. Then model B₄C barriers
  (`periodic_mosi(..., barrier_nm=0.3)`). Barriers cost absorption and buy
  interface sharpness — find the break-even thickness. This is a genuine
  engineering trade and a nice self-contained result.
- Note explicitly, in the report, that the roughness exponentials do **not**
  conserve energy: the light they remove becomes diffuse scatter, which is
  the flare that limits imaging contrast. Your model tracks the loss but not
  its destination; say so.

**Gate:** a sensitivity table — one row per error mechanism, columns for
ΔR_peak, Δλ, ΔFWHM per unit error, plus the mechanism name and the process
knob that controls it. That table is the heart of Deliverable 2.

---

## Phase 3 — Defect simulation  → *Deliverable 3*

**Understand by the end:** how a substrate defect becomes a printed defect,
and why height alone is a bad specification.

- `studies/04_defect_growth.py`: propagate bumps, pits, particles and
  scratches up through the stack with `defects.grow_profile`. Produce the
  **replication factor curve** (through-stack attenuation vs lateral period).
  Its knee is where the substrate polishing spec should sit — say why.
- Calibrate the smoothing length `L_s` against something published, and show
  how your conclusions move if you change it by 2×. Do not hide this
  parameter; it is the main assumption in the whole defect model.
- Compare defect *shapes* at matched height and width (Gaussian vs spherical
  cap vs flat trench). The sharp-edged ones carry more high-k content and are
  smoothed harder. This says something non-obvious about which defects to
  worry about.
- `studies/05_defect_printability.py`: near field → aerial image →
  printability metrics, as a function of height, width and **defocus**.
  - At best focus, a wide smooth phase bump produces ~0% intensity change.
    Confirm this, and understand it: `|r e^{iφ}|² = |r|²`.
  - Then run the same defect through focus and watch it appear. **Report
    through-focus series, never a single best-focus number.** Wide smooth
    phase errors are a placement/overlay problem, not an intensity problem.
  - Produce a printability map in (height, width) space with your chosen CD
    threshold marked. Cite the threshold.
- Separate the two mechanisms cleanly: a defect perturbs (i) the local layer
  thicknesses, de-tuning the Bragg resonance — an *amplitude* defect; and
  (ii) the top-surface position, adding a propagation phase — a *phase*
  defect. Run each in isolation to show which dominates for a smoothly
  replicated defect. (Prediction: phase. Verify it.)

**Honesty requirement.** `local_reflectance_map` is a columnar/thin-element
approximation. It is sound when the lateral defect scale is large compared
with both λ and the ~100–150 nm penetration depth; for a 50 nm defect it is
**not**, and will exaggerate sharpness. State this, estimate the feature size
where it breaks, and name the rigorous alternatives (RCWA for periodic cases,
FDTD/FEM for isolated defects). Knowing why the cheap model fails and where
is a better result than an unlabelled number from an expensive one. If you
have time and a solver available, do one rigorous spot-check and report the
discrepancy — that single comparison would be the strongest result in the
project.

### Calibrate the sweep against the literature, not against convenience

`lit/` fixes the domain the printability map should cover. Wang (2017) §2.2.1
uses Gaussian phase defects of **height 0.5–1.5 nm with FWHM 10–100 nm**,
against mask roughness of **77 pm r.m.s. at ~100 nm correlation length**. Use
that domain, and notice what it tells you: the defects industry actually fears
are about a nanometre tall and tens of nanometres wide — not the 2 nm × 30 nm
a back-of-envelope reaches for, and far shorter than feels intuitive.

Two consequences, which you should state deliberately rather than discover
late:

- **The critical regime sits inside the region where your model is invalid.**
  The columnar approximation needs lateral scales large compared with both λ
  and the ~100–150 nm penetration depth. The literature's critical FWHM range
  is 10–100 nm. So the defects that matter most are exactly the ones the cheap
  model handles worst. That is not a reason to abandon it — handled honestly
  it is the most defensible result in the project: **draw the validity
  boundary on the printability map itself**, show which conclusions survive on
  each side, and state which way the error points (the columnar model
  exaggerates the perturbation's sharpness, so it over-predicts rather than
  under-predicts the signature).
- **Roughness is the detection floor.** 77 pm of mask roughness produces
  speckle, and a defect can only be found against that. So printability and
  detectability are different questions with different thresholds — which is
  precisely what makes Phase 4's four quadrants non-empty instead of a tidy
  diagonal.

**The analytic anchor for this phase.** A top-surface displacement h adds a
round-trip phase Δφ = 4πh·cos θ / λ. At 6°, h = 1 nm gives ≈ 0.93 rad ≈ 53°,
and a full π needs only h ≈ λ/(4 cos θ) ≈ 3.4 nm. Derive it by hand, use it to
predict the phase map before running the code, then check the code against it.
It is also the one-line answer to "why does a nanometre of substrate bump
matter" — put it in the report.

**Illumination limitation.** `aerial_image` uses a single coherent plane wave
through a hard circular pupil. Real inspection tools and real scanners are
partially coherent — Wang (2017) uses a disk illumination of NA 0.1 inside an
outer NA of 0.2, and note those are *inspection-tool* numbers, not the
scanner's 0.33. Partial coherence smooths the through-focus behaviour and
changes contrast. Say so; and if you want one extra result cheaply, sum over a
handful of illumination angles and report how far the printability contour
moves.

**Gate:** a printability map you can defend, with its validity limits drawn
on it.

---

## Phase 3b — Absorber, pattern shift and mask 3D (stretch; only after the Phase 3 gate)

**Understand by the end:** why a defect's *position relative to the pattern*
matters as much as its size — and why that is the basis of the only mitigation
available for a buried defect.

This phase exists because Phase 4 otherwise asserts something Phase 3 cannot
support. "Hide the blank defect under an absorber line" is a claim about a
*patterned* mask, and everything in Phase 3 models a bare multilayer. So
either do this, or label the pattern-shift discussion in Deliverable 4 as
cited-not-computed. Both are respectable. Pretending is not.

- Put a Ta-based absorber line/space pattern on the capped stack. Then place
  one phase defect (a) beneath a line, (b) at a line edge, (c) centred in a
  space, and compare the through-focus signal. Wang (2017) Fig. 3.5 reports
  exactly this for a 1 nm × 40 nm FWHM defect — **predict the ordering before
  you look it up.**
- **Compensational repair:** the defect is never removed; a nearby absorber
  edge is modified to cancel its imaging effect. Work out precisely what
  quantity is being cancelled, and why that can only be partial (hint: the
  defect's effect is defocus-dependent and the compensation is not).
- **Mask 3D effects.** At 6° on a 280 nm stack under a ~55–60 nm absorber the
  mask is not a thin object. The signatures are Bossung tilt, an H–V
  best-focus split, and feature placement shifting through focus. Wang (2017)
  Ch. 4 reaches Bossung tilt through SRAF placement — use it to name the
  mechanism even if you only cite it.
- Honest constraint: a columnar model *cannot* produce true mask-3D
  shadowing, because shadowing is exactly light crossing laterally between
  columns. Any mask-3D result you claim must come from a rigorous solver or a
  citation, labelled as such.

**Gate:** one figure of defect signal vs defocus for the three defect
positions relative to the pattern, with the mitigation conclusion stated and
its provenance — computed or cited — marked on the figure itself.

---

## Phase 4 — Inspection and repair decision framework  → *Deliverable 4*

**Understand by the end:** why some defects are prevented, some inspected
and compensated, and some repaired — and that the boundaries are set by
physics *and* economics.

- Fill in `docs/05-inspection-repair.md`.
- Build the decision framework around the axes your own simulations produced:
  **detectability** (can any available tool see it?) × **printability** (does
  it matter?) × **repairability** (can anything be done?).
  - Detectable + printable + repairable → repair.
  - Detectable + printable + not repairable → scrap, or mitigate by pattern
    shift / absorber-assisted compensation.
  - Printable + **not** detectable → this is the dangerous quadrant, and the
    reason actinic inspection exists. Explain why non-actinic (DUV, e-beam,
    AFM) inspection systematically mis-ranks buried phase defects: they probe
    a different physical quantity than the one that prints.
  - Detectable + not printable → the false-alarm quadrant. Over-tight specs
    cost yield for nothing. Your printability map is what sets this boundary.
- Cover these inspection modes and state what each actually measures:
  actinic blank inspection, actinic patterned-mask inspection / AIT-style
  imaging, e-beam, DUV optical, AFM, and at-wavelength reflectometry. For
  each: what quantity, what sensitivity, what it is blind to.
- Cover repair/mitigation honestly: absorber-pattern repair is mature; **true
  repair of a buried multilayer phase defect is essentially not possible** —
  the practical responses are compensation (local absorber modification to
  cancel the phase defect's imaging effect), defect avoidance by pattern
  placement on the blank, and prevention. Make sure the framework reflects
  that asymmetry rather than implying a repair exists for everything.
- Add these four, because they are what the `lit/` sources actually contribute:
  - **Why non-actinic fails — with a published counter-example.** Seki et al.
    (2012) inspected the same defects at 13.5, 193, 257, 365, 488 and 532 nm
    and found that *each wavelength caught defects the others missed*, and that
    some defects visible only at the longer wavelengths were printable. Longer
    wavelengths penetrate deeper into the multilayer, but that extra
    penetration does not convert into better detection. This is a sharper
    argument than "DUV cannot see phase": it says the map from measured signal
    to printed consequence is tool-dependent and non-monotonic. Aim it at the
    dangerous quadrant.
  - **Phase-contrast inspection.** Zernike phase contrast turns a phase object
    into an intensity signal by shifting the pupil background by ±90°; Wang
    (2017) Ch. 2 quantifies the SNR gain, and CXRO's SHARP microscope is the
    at-wavelength instrument behind those measurements. You already know from
    Phase 3 why a pure phase object vanishes in bright field at best focus —
    explain what the pupil trick does about it.
  - **SNR, not sensitivity.** Detection is signal against speckle plus camera
    plus shot noise. A sensitivity figure with no noise floor is not a
    specification. Wang (2017) defines defect SNR and reports the photon
    density and pixel size needed for SNR ≥ 15 — note the tool-design
    consequence, that source power, pixel size and inspection time trade
    against one another.
  - **Registration and coordinate transfer.** Unglamorous and essential:
    having found a 50 nm defect somewhere on a 152 mm blank, how does its
    position reach the repair tool, and then the pattern-placement decision?
    What accuracy is required, and what sets it? A defect you cannot relocate
    is one you can neither repair nor avoid.
- Close the loop: for each defect class in your Phase 1 taxonomy, assign
  prevention / inspection / repair, and justify it with a number from your
  own Phase 2–3 results where you have one.

**Gate:** a one-page decision chart where every branch is justified either by
one of your simulation results or by a citation.

---

## Phase 5 — Experiment (if samples and equipment allow)  → *Deliverable 5*

**Understand by the end:** how far a model gets you before measurement
disciplines it.

Realistically you will not have a 40-period EUV multilayer or an EUV
reflectometer. That is fine — **the experiment's job is to validate the
modelling machinery, not to make an EUV mirror.** Options, best first:

1. **Single sputtered film, thickness + density + roughness.** Deposit one
   Mo (or Si, or any available metal) film. Measure thickness by XRR,
   profilometry or ellipsometry; roughness by AFM. Then fit the XRR curve
   with your own code (the same Parratt recursion already handles it — XRR is
   just this model at ~0.154 nm and grazing incidence). Fitting a real XRR
   curve with your own solver is the single highest-learning experiment
   available, because it tests the optics, the density assumption, and the
   roughness model all at once, against data.
2. **A periodic bilayer stack**, even 5–10 periods of any two materials. The
   XRR Bragg peaks give you period and interface width directly, and you can
   check the thickness-error sensitivity predictions at the same time.
3. **Substrate roughness PSD by AFM**, fed into the defect model as a real
   input instead of a synthetic bump. Even without any deposition, this makes
   the defect study quantitative about a real surface.
4. **Deposition rate stability log** from whatever tool you can access →
   feeds `errors.correlated_errors` with a measured correlation length
   instead of a guessed one.

Write `experiment/plan.md` with: hypothesis, measurable, instrument,
uncertainty budget, and *what result would falsify your model*. Do that before
touching a tool.

If no experiment is possible, say so plainly in the report and substitute a
**validation-against-literature** section: compare your computed R_peak,
FWHM, and λ_peak against published measured Mo/Si curves and explain each
discrepancy. That is a legitimate and respectable substitute, and it is much
better than a token experiment.

---

## Phase 6 — Synthesis

- Write the report around the research question, not around the deliverables.
  The deliverables are evidence; the question is the spine.
- The argument you should end up able to make: *errors fall into
  distinguishable classes with distinguishable signatures; the class
  determines whether prevention, inspection, or repair is the right response;
  and the boundaries between those responses can be computed, not just
  asserted.*
- Include a limitations section with real content: columnar approximation,
  atomic scattering factors near the Si L-edge, uncalibrated smoothing length,
  no diffuse-scatter accounting, no thermal or lifetime modelling.
- Include a "what I would do next with more time" section. Rigorous solver
  cross-check, measured PSD input, and thermal/oxidation lifetime are the
  three obvious candidates.
- **High-NA (0.55 NA) and pellicles are not supported by the literature now
  in `lit/`.** Neither source covers anamorphic 4×/8× imaging, the half-field,
  or pellicle membranes. If you want them in future work, fetch sources first;
  otherwise hold each to one sentence and mark it unverified. Do not let the
  future-work slide be the least-sourced part of the deck.

---

## Deliverable → artefact map

| # | Deliverable | Where it lives |
|---|---|---|
| 1 | Process flow + defect taxonomy | `docs/01-process-flow.md`, `docs/02-defect-taxonomy.md` |
| 2 | Multilayer optical model + sensitivity | `src/euvml/{materials,tmm,stack,errors}.py`, `studies/01–03`, `docs/03-optical-model.md` |
| 3 | Defect simulation study | `src/euvml/defects.py`, `studies/04–05`, `docs/04-defect-study.md` |
| 4 | Inspection & repair framework | `docs/05-inspection-repair.md` |
| 5 | Experiment | `experiment/plan.md`, `experiment/` |
| 3b | Absorber / pattern-shift / mask-3D (stretch) | `studies/06_absorber_pattern.py`, folded into `docs/04-defect-study.md` |
| 6 | Deck + report | `docs/06-presentation.md` |

## Scope discipline

Things that are tempting, interesting, and **out of scope** unless Phases 1–4
are already finished: multilayer thermal/lifetime modelling, the EUV source,
resist modelling, absorber stack optimisation, alternative material pairs
beyond a short comparison, full RCWA implementation from scratch. If you find
yourself in one of these, you are avoiding Phase 1.

The RCWA line was relaxed on 2026-11-24, deliberately and with the trade
understood. `src/euvml/rcwa.py` is TE-only, 1-D, no conical mounting, and
exists to answer exactly one question — how wrong is the columnar
approximation — which is a far smaller thing than the general solver this
line was guarding against. A 2-D version is not proposed.

Phase 3b is the one sanctioned exception, and only after the Phase 3 gate is
passed — it is in scope because Deliverable 4 makes a claim that nothing else
in the project can support. Absorber *stack optimisation* remains out of
scope; putting one patterned absorber in the model to test pattern shift is
not the same thing.
