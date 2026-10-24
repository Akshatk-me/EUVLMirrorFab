# Deliverable 2 — Multilayer optical model and sensitivity analysis

> **Status: scaffold.** The code exists (`src/euvml/`); the physics
> understanding, derivations, and conclusions are yours. See `AUDIT.md` for
> how to verify the code, and `PLAN.md` Phase 2 for the task sequence.

## 1. Model description

- What does the model solve, and by what method?
- State the conventions explicitly: index convention, propagator sign, angle
  reference, units.
- What are the model's assumptions? List them as assumptions, not as facts.

## 2. Derivations (by hand, then checked numerically)

- Fresnel coefficients in the k_z formulation.
- The Airy/Parratt recursion.
- The corrected Bragg condition. **Why is the required period larger than
  λ/(2cos θ)?** And why is the mean-index formula still ~1% off?
- The γ optimum: why below 0.5?
- The per-layer thickness tolerance from the phase budget.

## 3. Validation

| Quantity | My model | Published value | Source | Discrepancy & explanation |
|---|---|---|---|---|
| δ, β for Mo at 13.5 nm | | | | |
| δ, β for Si at 13.5 nm | | | | |
| R_peak, ideal 50-period | | | | |
| FWHM | | | | |
| λ_peak at the design period | | | | |
| γ optimum | | | | |

## 4. Sensitivity table — the core result

One row per error mechanism.

| Error mechanism | ΔR_peak per unit error | Δλ_centroid per unit | ΔFWHM per unit | Mechanism (why) | Process knob |
|---|---|---|---|---|---|
| Random per-layer thickness | | | | | |
| Correlated thickness (ℓ = ?) | | | | | |
| Monotonic drift | | | | | |
| Uniform scale error | | | | | |
| Lateral gradient | | | | | |
| Interface roughness σ | | | | | |
| MoSi₂ interlayer thickness | | | | | |
| Mo density deficit | | | | | |
| Cap thickness error | | | | | |

For each row, also state: **is this error benign, recoverable, or fatal?**
A pure wavelength shift with no reflectance loss is not the same kind of
problem as a dephasing loss — make that distinction explicit.

## 5. Results to argue for

- Correlated vs white noise: which hurts more, by how much, and what does
  that imply for where the process spec should sit?
- Roughness vs grading vs explicit interlayer at matched width: do they
  agree? Where do they diverge, and which is physically right when?
- B₄C barriers: break-even thickness. Show the trade.
- Where does the field actually decay to nothing, and what does that say
  about both period count and defect burial depth?

## 6. Limitations

Be specific and quantitative where you can. At minimum: atomic scattering
factors near the Si L-edge; density assumptions; no diffuse-scatter
accounting; no energy conservation check on the roughness models; specular
only.
