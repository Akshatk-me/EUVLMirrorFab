# Studies

`00_orientation.py` is a guided tour of the library. Studies 01–05 are each specified
below by what it must *produce* and what question it must *answer* — not by
how to implement it. The library in `src/euvml/` has what you need; `AUDIT.md`
tells you what to distrust about it.

Workflow for every one: write the prediction in `predictions.md` → derive by
hand if there is a derivation → run → interpret → put the conclusion in the
matching `docs/` file.

---

### `01_ideal_stack.py` — the ideal mirror (Phase 2a)

Must produce: reflectance spectrum; R_peak vs N; R_peak vs γ; the standing
wave from `tmm.field_profile` at γ = 0.3 / 0.4 / 0.5.

Must answer: Why is γ_opt ≈ 0.4 and not 0.5 — argued from the **field**, not
the curve? Where does N saturate and does that match the attenuation length?
Why is the mean-index Bragg estimate still ~1% off?

### `02_thickness_errors.py` — error sensitivity (Phase 2b)

Must produce: one sensitivity curve per error class in `euvml.errors`; a
Monte-Carlo distribution of R_peak (report percentiles, not just the mean —
yield lives in the tail); the correlated-vs-white comparison at matched r.m.s.

Must answer: Which errors are benign, which recoverable, which fatal — and
*why*, by mechanism? Does the analytic phase-budget tolerance match the Monte
Carlo? Where should the process spec sit, given the correlation result?

### `03_interfaces.py` — interface imperfection (Phase 2c)

Must produce: Névot-Croce vs Debye-Waller vs explicit MoSi₂ interlayer at
matched width; the Si-on-Mo / Mo-on-Si asymmetry; B₄C barrier thickness sweep.

Must answer: Are the three models interchangeable? Where do they diverge and
which is right when? What is the B₄C break-even thickness? And: where does the
light removed by the roughness exponentials actually go — and what can this
model *not* tell you about that?

### `04_defect_growth.py` — replication through the stack (Phase 3)

Must produce: grown profiles for bump / pit / particle / scratch; the
**replication-factor curve** (attenuation vs lateral period); shape comparison
at matched height and width; sensitivity to `L_s` at 0.5× / 1× / 2×.

Must answer: Where is the knee, and what substrate polishing spec does it
imply? Which defect shapes survive to the surface, and why (think spatial
spectra)? How much do your conclusions move with `L_s` — state them as bounds.

### `05_defect_printability.py` — does it print? (Phase 3)

Must produce: complex r(x) amplitude and phase maps; aerial images **through
focus**, never best-focus only; a (height × width) printability map with your
cited CD threshold; the amplitude-mechanism vs phase-mechanism split.

Must answer: Why is a wide smooth phase defect invisible at best focus, and
what kind of wafer error does it actually cause instead? Which mechanism
dominates for a replicated bump? At what defect size does the columnar
approximation stop being trustworthy, and how did you determine that from the
model's own behaviour?

---

## Figure discipline

Save to `results/figures/` (gitignored — figures must be regenerable from
these scripts). Every figure needs axis labels with units, and a caption
stating the stack, wavelength, angle, and interface model used. A figure whose
conditions you cannot reconstruct six weeks later is not a result.
