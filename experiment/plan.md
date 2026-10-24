# Deliverable 5 — Experiment plan

> **Status: empty scaffold.** Fill this in *before* touching any instrument.
> See `PLAN.md` Phase 5 for the ranked options.

**The experiment's job is to validate the modelling machinery, not to make an
EUV mirror.** Keep that framing; it makes a modest experiment valuable
instead of disappointing.

## 1. Feasibility audit

Answer honestly before choosing:

- What deposition equipment can you actually access? Sputtering? What
  targets? What control over rate and thickness?
- What characterisation is available: XRR, AFM, SEM, TEM, profilometry,
  ellipsometry, XPS, four-point probe?
- Is there any grazing-incidence X-ray capability? (If yes, option 1 below is
  clearly the best choice.)
- What is the realistic time and sample budget?

## 2. Choice and hypothesis

- Which option (see `PLAN.md` Phase 5) and why?
- **Hypothesis**, stated so it can fail: what does your model predict, with
  a number and an uncertainty?
- **What result would falsify the model?** Write this down before measuring.
  If no result could falsify it, the experiment is not an experiment.

## 3. Measurables and instruments

| Quantity | Instrument | Expected value | Resolution | Dominant uncertainty |
|---|---|---|---|---|
| | | | | |

## 4. Uncertainty budget

Where does the error come from, and which term dominates? Propagate it to the
quantity you actually want to compare against the model.

## 5. Procedure

Numbered steps, including sample handling and contamination control.

## 6. Analysis plan — write this before you have data

- How will you fit? (For XRR: the same Parratt recursion in `tmm.py` works at
  Cu-Kα and grazing incidence. What are the free parameters — thickness,
  density, roughness? How will you avoid over-fitting with three correlated
  parameters?)
- What are the fit's degrees of freedom and how will you judge goodness of
  fit?
- What is the comparison figure going to look like? Sketch it now.

## 7. Results

## 8. Model vs measurement

| Quantity | Model | Measured | Agreement | Explanation of discrepancy |
|---|---|---|---|---|
| | | | | |

## 9. What the experiment changed about the model

The most valuable section. Did it change a parameter? Invalidate an
assumption? Confirm something you were unsure of? If it changed nothing,
say that and explain why the test was still worth doing — or admit it
wasn't.

---

## Fallback: validation against literature

If no experiment is possible, record that decision here with the reason, and
substitute a literature-validation section: compare computed R_peak, FWHM,
λ_peak and interface sensitivity against published *measured* Mo/Si curves,
and explain every discrepancy. This is legitimate and is better than a token
experiment.
