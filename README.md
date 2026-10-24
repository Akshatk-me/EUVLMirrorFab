# Mo/Si multilayer EUV mirrors — fabrication, defects, repairability

Course project, Nanomanufacturing Processes.

**Research question.** How do deposition-induced thickness and interface
errors, together with substrate defects, affect multilayer reflectivity and
defect visibility — and which defects are best addressed through process
prevention, inspection, or repair?

---

## Start here

```bash
direnv allow          # once; builds the uv venv on the flake's python311
pytest -q             # 17 tests, all should pass
python studies/00_orientation.py
```

Everything must run inside the flake shell (`direnv exec . <cmd>` if direnv
isn't auto-loading) — the PyPI numpy needs `LD_LIBRARY_PATH` from Nix.

Then read, in this order:

1. **`PLAN.md`** — six phases with gates. The spine of the project.
2. **`AUDIT.md`** — how to take ownership of the physics code you didn't
   write. Adversarial checks, not a code tour.
3. **`docs/`** — deliverable scaffolds. Deliberately empty: headings and
   questions only, because filling them is the point.

---

## What lives where, and why

### The physics core — `src/euvml/`

Seven modules, each with one job. The split is by *physical concept*, not by
convenience, so that an assumption can only live in one place.

| Module | What it is for | The decision it embeds |
|---|---|---|
| `constants.py` | Units and the 13.5 nm reference | Lengths in nm, angles from the **normal**. Papers often quote grazing angle instead — check before comparing. |
| `materials.py` | δ and β from atomic scattering factors | Optical constants are **computed from CXRO f₁/f₂ tables, not hardcoded**. Costs a download; buys the ability to model MoSi₂, SiO₂, B₄C, and to vary density explicitly. Density is the tunable assumption. |
| `stack.py` | Layer/Stack data types and builders | Stacks are stored **top-down** (optical order). Roughness attaches to a layer's *top* interface — one number per interface, no double counting. |
| `tmm.py` | The solver: reflectance, fields, Bragg | Uses **Parratt recursion, not a matrix product** — a 280 nm stack overflows the naive matrix form. Sign convention is locked: `n = 1-δ-iβ` forces `exp(-2ik_z d)`. |
| `errors.py` | Deposition error models | Errors are **separated by kind** (random / correlated / drift / scale / gradient) because they have different signatures and different process fixes. Lumping them into one number is the mistake this module prevents. |
| `defects.py` | Defect growth and printability | Growth uses a **k^m relaxation smoothing law**; the optics use a **columnar (thin-element) approximation** that is *not* valid for narrow defects. Both are documented limitations, not hidden ones. |
| `scripts/fetch_optical_constants.py` | Downloads the CXRO tables | Run once; data lands in `data/raw_nff/` (gitignored, regenerable). |

### The three places assumptions hide

Worth knowing explicitly, because your conclusions inherit them:

1. **Material densities** (`materials.py`) — bulk values. Sputtered films are
   denser or looser than bulk, and density scales δ linearly, so it moves the
   Bragg peak.
2. **The smoothing length `L_s`** (`defects.py`) — uncalibrated. It controls
   the entire defect-replication result. Report bounded conclusions until you
   have a published value.
3. **The printability threshold** (`defects.py`) — a convention, not a
   physical constant. Choose one, cite it, use it consistently.

### Everything else

| Path | What it is |
|---|---|
| `tests/` | 17 correctness anchors. Each exists because the matching bug is easy to write and hard to see. Run before trusting a figure. |
| `studies/` | Your analysis scripts and the prediction log. `00_orientation.py` is the only one written for you. |
| `docs/` | Deliverable scaffolds — structure and questions, no content. |
| `experiment/` | Experiment plan, to be filled *before* touching a tool. |
| `results/figures/` | Generated output, gitignored. Figures should always be reproducible from `studies/`. |

---

## Three working rules

1. **Predict, then compute.** Write your expected answer in
   `studies/predictions.md` before running a sweep. The gap is the lesson.
2. **Every number gets a provenance** — computed here, measured by you, or
   cited. Track it in `docs/refs/bibliography.md`.
3. **Derive by hand first.** The code is a checking tool, not a substitute
   for the derivation.

---

## Known gaps (left open deliberately)

These are contributions waiting to happen, not oversights. See `AUDIT.md` §E.

- No transmission or energy-conservation check — the strongest available
  test of a layered solver, and it's missing.
- `field_profile`'s field-matching relation is asserted but not derived.
  Possible bug. Treat as an open question.
- Defects are 1-D only; real defects are 2-D and diffract differently.
- Coherent single-plane-wave illumination only; real illumination is
  partially coherent and that changes printability.
- The roughness models remove light without accounting for where it goes
  (diffuse scatter → flare).
