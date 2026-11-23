# Auditing the code you didn't write

You chose to keep the physics core and audit it. That only pays off if the
audit is adversarial. Reading code and nodding is worth nearly nothing; this
file is a sequence of checks designed so that **you cannot pass them without
understanding the physics**.

Work top to bottom. Each item is either a derivation you do on paper, or a
numerical check you run. Record results in `studies/audit-log.md`.

Rule: **do not read the docstring's answer before you have your own.** Several
docstrings state the conclusion. Cover them.

---

## A. Optical constants (`materials.py`)

**A1. Derive the δ/β formula.** Starting from the forward scattering amplitude
of a single atom, derive
`δ = (r_e λ²/2π) Σ N_j f1_j`. Check the units come out dimensionless with
lengths in nm. *Then* compare with the code.

**A2. Check against an independent source.** The code computes Mo at 13.5 nm
as δ=0.0762, β=0.00643. Look these up independently (CXRO's web calculator,
or any multilayer paper's table). Do they match? To what precision?

**A3. Find the limitation yourself.** Plot β for Si from 80 to 120 eV. You
will see the L-edge. Now: these are *atomic* scattering factors. Argue from
first principles where this approach must fail, and check whether 13.5 nm is
in the danger zone. What does that do to your confidence in a predicted
R_peak? (This matters: it is a real caveat for your report.)

**A4. Density sensitivity.** Mo's density is hardcoded as 10.22 g/cm³ (bulk).
Sputtered films are reported lower. Predict, analytically, the effect of a 3%
density deficit on λ_peak. Then test it. Were you right about the sign?

**A5. Break it.** `parse_formula` handles `MoSi2`, `B4C`, `SiO2`. Find an
input that it accepts but shouldn't, or rejects but should accept. Fix it or
document it.

---

## B. The solver (`tmm.py`) — the important one

**B1. Derive the Airy formula.** For a single film on a substrate, derive
`r = (r₀₁ + r₁₂ e^(2iβ))/(1 + r₀₁ r₁₂ e^(2iβ))` by summing the multiple
reflections. Then derive the recursion that generalises it to N layers.
Compare with the loop in `amplitude`. Convince yourself the loop bounds and
the index offsets (`ns` has N+2 entries, `ds` has N) are right — off-by-one
here is silent and wrong.

**B2. The sign convention. Do this one properly.**
The module claims that `n = 1 - δ - iβ` forces the propagator to be
`exp(-2i k_z d)` and that there is *no* branch of the square root that lets
you use `exp(+2i k_z d)`. Verify that claim yourself:
  - Write k_z = a + ib. What signs of a and b describe a wave that travels
    downward *and* decays?
  - For an absorber, where in the complex plane does `sqrt(n² - sin²θ)` land
    on the principal branch? And on the other branch?
  - Conclude whether the claim is true.
  - Now **introduce the bug**: flip the sign in `amplitude` and run
    `pytest -q`. Which tests catch it, and what is R_peak? (I hit this bug
    writing the code; R came out ~7700%.) Put it back.

**B3. Verify against an analytic limit.** `test_thick_absorber_...` checks a
semi-infinite slab against bare Fresnel. Derive a *second* independent limit
and test it. Suggestions: a half-wave transparent layer should be invisible;
a quarter-wave stack of two lossless materials has a closed-form peak
reflectance. Add your test to the suite.

**B4. Energy conservation.** For a lossless case (set β→0 by constructing a
fake material), check R + T = 1. The code only computes R, so you will need
to derive and add T. Does it hold at all angles? For both polarisations?
This is the strongest single check on a layered solver and it is currently
**missing from the test suite** — adding it is a real contribution.

**B5. Two roughness models.** Névot-Croce is `exp(-2 k_a k_b σ²)`,
Debye-Waller `exp(-2 k_a² σ²)`. Derive at least one of them. Then find,
numerically, the conditions (angle, absorption) under which they differ by
more than 10%. The test only checks they *agree* near normal incidence;
finding where they diverge is the useful result.

**B6. Where did the light go?** Neither exponential conserves energy. Compute
how much light a σ=0.5 nm stack loses, and connect it to flare. Can you
estimate the diffuse-scattered fraction from this model? (You can't, properly
— understand *why not*, because it is a limitation you must state.)

**B7. `field_profile` is the least-tested function here.** Read the
"Pass 2" comment block — it asserts a field-matching relation
`A_{j+1} = A_j (1+ρ_j)/(1+ρ_{j+1} p)` without deriving it. **Derive it, or
disprove it.** Then test it independently: the absorbed power integrated over
the whole stack must equal `1 - R`. If it doesn't, the function is wrong and
you have found a real bug. Treat this as an open question, not a given.

**B8. Reproduce the three headline numbers.** R_peak ≈ 0.74, FWHM ≈ 0.55–0.6
nm, γ_opt ≈ 0.4. For each, find an independent published value and explain
any discrepancy.

---

## C. Error models (`errors.py`)

**C1.** Derive the per-layer thickness tolerance from the phase budget
(δz → 4πδz/λ, accumulated over N periods, for a given tolerable R loss).
Compare with `monte_carlo`. Agreement to ~2× is expected; explain the gap.

**C2.** `drift_errors` uses `np.linspace(1, 0, n)` because layers are stored
top-down and deposition is bottom-up. Verify the direction is right by
checking that a positive drift makes the *top* of the stack thicker. If the
sign is flipped, every drift conclusion inverts.

**C3.** Predict, before running: does white-noise or correlated error of the
same r.m.s. hurt more? By how much? Then measure. (This is the headline
result of Phase 2b — make sure the prediction is written down first.)

**C4.** `depth_graded` normalises by `2*d.mean()`, which assumes a two-layer
period. Check what it does to a stack built with `barrier_nm > 0` (four
layers per period). Is it still correct? Fix or document.

---

## D. Defect model (`defects.py`)

**D1.** The smoothing law is `exp(-ν k^m τ)`. Derive the m=4 case from the
Mullins surface-diffusion equation. Why does surface diffusion give k⁴ and
viscous flow k²?

**D2. The parameter that controls everything.** ν comes from
`nu_from_smoothing_length(L_s, τ)`, and `L_s` is a guess. Find a published
value for sputtered Mo/Si. Then re-run your Phase 3 conclusions at 0.5×, 1×
and 2× that value. If your conclusions move, the honest result is a bounded
statement, not a single number.

**D3. The index flip.** `grow_profile` iterates `reversed(stack.layers)`
because growth is bottom-up. Verify this is right by growing an
*asymmetric* stack and checking the material order of the result. Getting
this backwards silently builds the mirror upside down.

**D4. Deviations vs absolute heights.** `grow_profile` returns height
*deviations*; `local_reflectance_map` adds nominal thickness back. I got this
wrong on the first attempt (every local thickness came out negative). Confirm
the bookkeeping: for a flat substrate, does `local_reflectance_map` reproduce
`amplitude` exactly? **Write that as a test** — it doesn't exist yet.

**D5. The two mechanisms.** A defect perturbs local thicknesses (amplitude
defect) *and* raises the whole column (phase defect). Modify the code to run
each in isolation. Predict which dominates for a smoothly replicated bump,
then check.

**D6. Validity boundary.** The columnar approximation should fail when the
lateral defect scale approaches λ or the penetration depth. Find the failure
scale *from the model's own behaviour* — e.g. look for where results become
unphysically sharp or stop converging with sample spacing `dx`. Then state the
limit in your report with a number attached.

**D7. Sampling.** Check convergence in both `nx` and `dx`. The FFT-based
smoothing and the pupil filter both have aliasing failure modes. Does a
2 nm bump on a 1 nm grid resolve properly? What about the sharp-edged
`scratch_pit`?

**D8. The pupil.** Verify the cutoff `f_max = NA/(reduction·λ)` gives ~164 nm
minimum resolved period at the mask for NA=0.33. Derive it. Then check the
defocus phase `exp(iπλ z f_w²)` — derive it from the parabolic approximation
to the spherical wavefront, and verify the wafer-side frequency scaling
`f_w = f_mask · reduction` is right.

**D9. Best focus is a trap.** Confirm that a wide smooth phase bump gives
~0% CD change at z=0 and a large one at z=80 nm. Explain it in one sentence.
This is the most important single insight in the defect study.

---

## E. What's missing (your opportunities)

Known gaps in the code as handed over. Each is a real contribution:

1. ~~**Transmission / energy conservation** — not implemented, not tested
   (B4).~~ **Done, 2026-11-23.** `tmm.transmission_amplitude` and
   `tmm.energy_balance`, with seven tests. See `studies/audit-log.md`.
2. ~~**`field_profile` derivation unverified** (B7). Possible bug.~~
   **It was a bug — two, in fact.** The suspicion was right: the missing
   piece was the one-way propagator between a medium's top (where `A_j`
   lives) and its bottom (where `rho_j` lives). A second bug dropped `Re(n)`
   from the absorbed power density. R+T+A read 1.066, now 1 to ~2.5e-8.
   Derivation written out in the code; findings in `studies/audit-log.md`.
   **Still worth doing yourself:** re-derive the interface relation from
   field matching and confirm the code's version, rather than taking the
   comment on trust. That is the whole point of this file.
3. **No test that `local_reflectance_map` reduces to `amplitude`** on a flat
   substrate (D4).
4. **2-D defects** — `defects.py` is 1-D only. Real defects are 2-D, and a
   2-D circular bump diffracts differently from a 1-D ridge. Extending
   `grow_profile` and `aerial_image` to 2-D is mostly straightforward
   (`rfft2`, radial pupil) and makes the printability numbers real.
5. **Partial coherence** — `aerial_image` assumes a single coherent plane
   wave. Real illumination is partially coherent and the source shape changes
   defect printability substantially. Even a crude Abbe sum over a few source
   points would be a meaningful upgrade.
6. **No diffuse scatter / flare model** (B6).
7. **Oxidation and carbon growth on the cap** — materials exist (`C`, `SIO2`)
   but no study uses them. Mirror lifetime is a real manufacturing concern.
8. **No thermal model** — the absorbed-power output of `field_profile` is the
   natural input to one.

Pick one or two of these. Finishing a gap you found yourself is worth more
than re-deriving something that already works.

---

## Audit sign-off

You are done auditing when you can answer, without looking:

- [ ] Why the propagator sign is `exp(-2i k_z d)` and not `exp(+2i k_z d)`.
- [ ] Why γ_opt ≈ 0.4 and not 0.5.
- [ ] Why the corrected Bragg period is *larger* than λ/(2cos θ).
- [ ] Why the mean-index Bragg formula is still ~1% wrong.
- [ ] Why 40–60 periods and not 200.
- [ ] Why Névot-Croce and an explicit MoSi₂ layer are not interchangeable.
- [ ] Why a wide smooth phase defect is invisible at best focus.
- [ ] At what defect size the columnar approximation stops being trustworthy.
- [ ] Which three numbers in the code are assumptions rather than results.
