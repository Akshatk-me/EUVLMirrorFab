# Audit log

Results of the checks in `AUDIT.md`. Record what you *found*, not what you
read. Entries are append-only — a wrong first conclusion that you later
corrected is more useful than a tidy record.

## Entries

### 2026-11-23 — B4 / E1: energy conservation implemented

**Check.** R + T + A = 1 for a layered stack. Added
`tmm.transmission_amplitude` (s-pol, Parratt-style recursion for t) and
`tmm.energy_balance`, plus seven tests.

**Method, and why it is staged.** Two separate checks, because they fail
differently:

1. *Lossless, sharp.* Substitute materials with β = 0, so A = 0 and R + T
   must be 1. Exercises only `amplitude` and `transmission_amplitude` — no
   fields. **Result: R + T = 1 to 4e-16** at 0°, 6°, 20°, 45°. The
   reflectance path was correct as handed over.
2. *Absorbing, sharp.* A from integrating `field_profile`'s absorbed power
   density. **This is what found the bugs below.**

**Two bugs found, both in the absorption path.**

| # | Bug | Symptom | Fix |
|---|---|---|---|
| 1 | `field_profile` omitted the one-way propagator `exp(-i k_z d)` between layers | downward amplitude never decayed across a layer; `\|E\|²` far too large deep in the stack; **R+T+A = 1.066** on 40 periods | multiply by `p_one_way_above` each step |
| 2 | absorbed power density used `4πβ/λ` instead of `4πβ·Re(n)/λ` | ε″ = 2n′n″, not 2n″; over-counts by δ, which is 7.6% in Mo — and Mo is where nearly all absorption happens. **R+T+A = 1.015** | multiply by `ns[j].real` |

Bug 1 is the one `AUDIT.md` E2 suspected ("field-matching relation asserted
but not derived"). It was real. The asserted relation
`A_{j+1} = A_j (1 + ρ_j)/(1 + ρ_{j+1} p_{j+1})` is *correct* at the first
interface — and that is why it survived — but A_j is referenced at the **top**
of medium j while ρ_j is referenced at its **bottom**, so every step after the
first needs the one-way propagator between those two reference planes. The
derivation is now written out in the code.

**After both fixes:** residual ~2.5e-8 across 1–60 periods, 0–45°, capped and
uncapped. The remaining residual is the depth sampling of the absorption
integral (`n_per_layer`), not physics.

**A third, smaller finding.** `field_profile` hardcoded
`InterfaceModel.NEVOT_CROCE` with no way to override it, so it silently
disagreed with `amplitude` for any stack with σ > 0 — which broke the books by
1.2% on a σ = 0.4 nm stack while appearing to be a physics problem. It now
takes an `interface` argument.

**Bonus capability (closes part of E6).** Run `energy_balance` with a rough
interface model and the residual is no longer a bug — it is the light removed
from the specular beam, i.e. an estimate of diffuse scatter. At σ = 0.4 nm on
40 periods: **0.27% (Névot-Croce), 0.54% (Debye-Waller)**. Quote it as an
upper bound on scatter — the model has no angular information.

**Open question for you.** Those two numbers differ by 2×. Which is the
better scatter estimate, and why do the two interface models disagree so much
about where the light goes when they nearly agree about R?

---

### 2026-11-23 — a test that encoded a bug

`test_absorption_is_concentrated_in_mo` asserted `mo > 3 * si`. That threshold
was calibrated while bug 2 above was inflating Mo's absorption. With the fix
the true ratio is **2.84**, and the test failed.

The fix was *not* to loosen the number. The ratio is now bounded on both
sides: above by the per-volume coefficient ratio (β·Re n)_Mo/(β·Re n)_Si ≈
3.25, below by 2.5. The measured value must sit **below** the coefficient
ratio, because the standing wave is deliberately arranged to keep field out of
the absorbing layer — the same physics as `gamma ≈ 0.4`.

Lesson worth carrying: a test with a hand-tuned threshold will happily lock in
whatever bug was present when it was written. Prefer a bound you can derive.

---

### 2026-11-23 — the library default period is off resonance

Found while writing `studies/01_ideal_stack.py`, not by an audit check.

`periodic_mosi` defaults to `period_nm=6.99`, the corrected-Bragg estimate.
But that estimate is itself ~0.8% high (section 5 of the study), so the
default stack peaks at **13.570 nm, 70 pm off** 13.5. Tuning numerically gives
d = 6.951 nm at N = 40.

**Decision for you, not for me:** change the default to the on-resonance
value, or keep 6.99 and document it as "the analytic estimate, deliberately
not the tuned value"? There is an argument for keeping it — the gap between
the estimate and the truth *is* one of the Phase 2a results, and burying it in
a tuned default would hide it. The study currently tunes explicitly and prints
both.

---

### 2026-11-23 — rung 4 closed against Attwood Fig. 4.6

Found already on disk, in `~/Work/BTPII/lit` — no new literature needed.

Attwood, *Soft X-Rays and Extreme Ultraviolet Radiation*, Fig. 4.6: a
40-layer-pair Mo/Si mirror, d = 6.77 nm, γ = 0.45, 5° from normal. Coated by
Montcalm (LLNL), measured by Underwood & Gullikson (LBNL).

| Quantity | Attwood | Ours | Δ |
|---|---|---|---|
| Sharp-interface R_peak | 0.74 | 0.7320 | −0.008 |
| λ_peak | ~13.2 nm | 13.166 nm | −34 pm |
| Measured R_peak | 0.665 | — | — |
| With Debye-Waller σ = 0.65 nm | 0.665 (target) | 0.6758 | +0.011 |

All three within about a point of reflectance. The gap on the sharp figure is
*expected and named by Attwood*: layer density variation and scattering-factor
accuracy near the Si L-edge account for ~2%. Our constants are CXRO tables at
bulk density, which is precisely that effect — and it is the same assumption
flagged as tunable in `README.md`.

**Independent support for §6.** Attwood, unprompted: "although both roughness
and (uniform) interdiffusion reduce reflectivity, only roughness generates
non-specular scattering." That is exactly the argument the interface study
makes from the energy balance, arrived at separately.

Pinned as `test_matches_attwood_measured_mo_si_mirror`. It is the project's
only anchor to measured data; if it drifts, suspect the densities first.

---

### 2026-11-23 — the relaxation exponent was unsourced, and it was wrong

Akshat added seven papers (see `lit/INDEX.md`). Reading [STEARNS1992] settled a
question the code had been answering by assertion.

**What the paper actually says.** Stearns builds the replication factor as
`f_i(s) = h_i(s) + a_i(s) f_{i-1}(s)` (his Eq. 14), and relaxes it with a
linearized Langevin equation carrying an **isotropic diffusion term**,
`∂f/∂t = ν∇²f + η` (Eq. 19) — `∇²`, not `∇⁴`. Two explicit forms follow:

| | Form | Exponent |
|---|---|---|
| Per interface, Eq. (48) | `a(s) = 1 / (1 + 4π²νts²)` — a **Lorentzian** | s² |
| Continuous-film limit, Eq. (52) | `exp(−4π²νts²)` | s² |

Since our `k = 2πs`, Eq. (52) is exactly `exp(−ν k² τ)` in this project's
convention. **So Stearns uses m = 2.** `defects.py` defaulted to **m = 4**
(Mullins surface diffusion) and justified it in its own docstring by appeal to
adatom mobility — an assertion with no citation, which contradicted the one
paper the module names. Default changed to m = 2; both documented.

**Two conventions to keep straight.** Stearns quotes the *half-amplitude*
thickness `t = 1/(4π²νs²)`; `nu_from_smoothing_length` uses *1/e*. They differ
by ln 2. And his per-interface factor is a Lorentzian, which is **not** the
same as applying the exponential layer by layer — a possible refinement.

**What it costs.** The knee goes as `(τ_total/τ_bilayer)^(1/m) · L_s`: 2.51×L_s
at m=4, **6.32×L_s at m=2**. At L_s = 7 nm the knee moves 18 nm → 44 nm, and a
50 nm-period feature's survival drops 0.985 → 0.457.

**This reversed a conclusion.** The previous §7 headline was that through-stack
smoothing offers *no* protection across the 10–100 nm critical band, because
the knee sat below it. Under Stearns' own exponent the knee sits **inside** the
band and smoothing bites hard. The honest position is now a bound across both
exponents, not a claim either way.

**But — and this is the more useful half — printability barely moved.** Worst-
case CD change at 50 nm FWHM differs by under 3% between m=2 and m=4
(26.8 vs 27.8 at h=0.5 nm; 73.7 vs 75.9 at h=1.5 nm). Two reasons: a Gaussian
of 50 nm FWHM sits at low k where both exponents are gentle, so the surviving
centre height differs by only ~10%; and CD change is sub-linear in height.

So one uncalibrated parameter feeds two conclusions with **very different**
sensitivity to it:

- **Substrate polishing spec** — highly sensitive. Still a bound.
- **Printability at 10–100 nm** — robust. Can be stated as a value.

Do not hedge both equally; that was the error the first draft of the report
made.

**Still missing.** Stearns sweeps ν as a free parameter (his Fig. 7) rather
than fitting it to Mo/Si, so the *form* is now sourced and the *magnitude* is
not. A fitted ν or L_s against measured Mo/Si PSD data remains the single
highest-value missing number in the project.

**Open question for Akshat.** Which exponent is right for *sputtered* Mo/Si at
the adatom energies of magnetron deposition? Stearns chose the lowest-order
linearization and says so; Mullins k⁴ is physically motivated for surface
diffusion. This is a decision to make and defend, not to average.

**First external number against one of our results.** [WINDT1994] specifies rms
substrate roughness < 1 Å over spatial wavelengths 10 nm – 1 µm. Our knee
(18–44 nm depending on exponent) sits inside that band. Comparing the two
properly is the next concrete task.

---

### 2026-11-24 — reading the remaining four papers

Windt 1992, Rosen 1993, Windt 1994 and Gullikson 1997 were still unread beyond
their abstracts. Reading them corrected one inherited error, validated one of
our own results against measurement, and sharpened §6 considerably.

#### 1. The interface asymmetry was backwards in our code

`stack.with_interdiffusion` asserted in its docstring that "the Si-on-Mo
interface is consistently reported wider (~1 nm) than Mo-on-Si (~0.5 nm)".
**That is inverted.** Rosen et al. measured both interlayers directly by
high-resolution electron microscopy on as-deposited Mo/Si:

| Interlayer | Formed by | Thickness |
|---|---|---|
| **Thick** | depositing **Mo onto Si** | **1.00 ± 0.05 nm** |
| **Thin** | depositing **Si onto Mo** | **0.50 ± 0.04 nm** |

Unambiguous in their own labelling — their Fig. 2 legends read
"Thick(Mo-on-Si)" and "Thin(Si-on-Mo)" — and the thick interlayer also grows
faster on annealing. Depositing molybdenum onto silicon produces twice the
silicide of the reverse.

The parameter *names* in the code were always right, so no computed result was
wrong; what was wrong was which configuration we called physical. Using the
inverted pair predicts R = 0.6962 where the correct pair gives **0.7035**, so
the assumption was costing 0.0073 of predicted reflectance — more than the
whole thickness-error budget of §5. Corrected in `stack.py`, `PLAN.md`,
`studies/03`, and the report.

**A result that fell out of the correction.** Against a symmetric stack
carrying exactly the same total silicide (0.75/0.75 → 0.7018), the arrangement
nature actually produces is the *better* one, 0.7035. Whether that is
coincidence or whether the thick interlayer sits on the low-intensity side of
the Mo layer is an open question worth checking against the standing wave from
study 01.

#### 2. Our scatter bound agrees with the only measurement of it

Gullikson et al. report the first measurement of non-specular scatter at
normal incidence from a Mo/Si multilayer: **total integrated scatter is less
than 1% of the incident intensity**, peaking on the short-wavelength side of
the Bragg peak. They also see an angular peak caused by roughness correlated
between interfaces, which is direct evidence that replication is real.

Our energy-balance deficit under a rough interface model is a kinematic upper
bound on exactly that quantity:

| σ / nm | Névot-Croce deficit | Debye-Waller deficit |
|---|---|---|
| 0.40 | 0.33% | 0.56% |
| 0.50 | 0.52% | 0.90% |
| 0.65 | 0.94% | 1.63% |

At σ = 0.65 nm, the width Attwood needs to reconcile his measured mirror,
Névot-Croce predicts 0.94% against a measured "< 1%". That is agreement.
Gullikson also notes that dynamical effects *reduce* scatter below the
kinematic prediction near the Bragg peak, which is exactly why our figure
should sit slightly high. **The scatter channel is now externally
corroborated**, and the capability that fell out of the energy audit is
validated rather than merely plausible.

#### 3. What "interface width" means depends entirely on the model

Windt states that for high-quality Mo/Si, "interfacial roughness is negligible
compared with interdiffuseness", with HRTEM giving 6–7 Å, and reports a
measured peak reflectance of **61 ± 2%** for 40 layer pairs at 13.5 nm, which
he says is consistent with 7–8 Å *using his exponential-profile model*.

Asking what width each of our three descriptions needs to reproduce that one
measured mirror:

| Description | Width needed for R = 0.61 |
|---|---|
| Névot-Croce | 9.4 Å |
| Debye-Waller | 9.3 Å |
| Explicit MoSi₂ interlayer | 15.7 Å |
| Windt's own exponential profile | 7–8 Å (his value) |
| HRTEM, directly measured | 6–7 Å (his value) |

The same measurement supports interface widths spanning more than a factor of
two depending only on which model is used to interpret it. **This is §6's
thesis demonstrated on published data rather than asserted**, and it is a
stronger form of the argument than the synthetic comparison we had.

**An honest loose end.** The silicide model needs more than twice the
directly measured HRTEM width to account for Windt's reflectance, so for that
sample a silicide layer of the measured thickness does not explain the loss on
its own. Layer density below bulk and scattering-factor accuracy near the Si L
edge — the ~2% Attwood attributes to them — plausibly make up part of the
remainder, and the 1992 coating is in any case a worse mirror than Attwood's
66.5% sample. This is not resolved and should not be presented as though it
were.

#### 4. Two measurements that agree with each other

Windt's HRTEM interface width of 6–7 Å and Rosen's two silicide interlayers
averaging (1.00 + 0.50)/2 = 7.5 Å are independent measurements of the same
physical quantity by the same technique on comparable samples, and they agree
to within their uncertainties.

#### 5. How the missing constant could actually be measured

Windt, following Stearns, notes that correlated roughness — the kind produced
by replication — scatters into otherwise forbidden quasi-Bragg orders, while
intrinsic roughness generated during growth does not. Gullikson then observes
exactly that angular peak. **So a non-specular scattering measurement
separates replicated roughness from intrinsic roughness and is the route to a
fitted smoothing length.** That belongs in `experiment/plan.md` alongside the
XRR proposal, and it is a better answer to the project's largest open
parameter than more reading would be.

Stearns 1993 adds a constraint from the other direction: a Mo/Si coating of up
to 80 layer pairs produces **no measurable increase** in the roughness of a
superpolished substrate, because amorphous Si suppresses defect propagation.
Our growth model's intrinsic-roughness term is set to zero by default, which
this supports. Single films, by contrast, roughen as t^α with α = 0.2–0.5.
