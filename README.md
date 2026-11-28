# Mo/Si multilayer EUV mirrors — fabrication, defects, repairability

Course project, Nanomanufacturing Processes.

**In short.** A from-scratch EUV multilayer optics model (Parratt TMM, a 1-D
RCWA check, deposition-error and defect-growth models) used to map which Mo/Si
mask-blank defects print, validated on five rungs against published data, and
written up in a 37-page report (`report/report.pdf`). The optical model,
sensitivity study and defect printability map are complete; the process-flow
taxonomy, tool survey and experiment are the open phases listed below.

**Research question.** How do deposition-induced thickness and interface
errors, together with substrate defects, affect multilayer reflectivity and
defect visibility — and which defects are best addressed through process
prevention, inspection, or repair?

---

## Current state — 2026-11-24 (rung 5 climbed; defect shape measured)

| Phase | Gate | State |
|---|---|---|
| 0 Orientation | explain Mo/Si and 13.5 nm unaided | **done** |
| 1 Process flow + taxonomy | one-page flow, defect per arrow | **blocked** — needs the new lit read |
| 2 Optical model + sensitivity | sensitivity table | **done** — studies 01–03 |
| 3 Defect simulation | printability map with validity limits | **done** — studies 04–08 |
| 4 Inspection/repair framework | one-page decision chart | **partial** — framework built, tool survey missing |
| 5 Experiment | proposal before touching a tool | **not started** — access is proposal-gated |
| 6 Synthesis | report | **draft 1 published** |

- **Validation ladder: all five rungs pass.** Rung 4 is Attwood Fig. 4.6;
  rung 5 is `src/euvml/rcwa.py`, a minimal TE 1-D RCWA that reproduces `tmm`
  to 1e-15 with the defect removed. Its verdict is split: the columnar
  approximation gets **printability right to 3%** across the critical regime,
  and gets the **near field wrong** (it has no amplitude response at all).
  Use it for printability, never for inspection-signal modelling.
- **Defect shape matters more than solver rigour**, and the map is now
  redrawn for it. Study 07 found ratios of 0.32–1.15 against the infinite
  ridges everything else assumed — an order of magnitude bigger than the 3%
  above — and study 08 applied it across the whole map. The correction depends
  on width alone and barely on height, so it is one curve: 0.26 at 20 nm
  rising through unity near 70 nm to 1.70 at 200 nm. The specification-facing
  consequence is that at 20 nm width a ridge model condemns defects almost
  four times shallower than a round model does.
- **Leading geometric gap is now defect shape**: every defect in the map is a
  smooth Gaussian, while study 04 shows pits, particles and scratches survive
  growth differently and none has been carried through to printability.
- **Tests:** 53 passing. Seven are the energy-conservation checks, three
  anchor the model to measured data (Attwood's mirror, Rosen's interface
  asymmetry, Gullikson's scatter bound), fourteen guard the rigorous solver,
  and four guard the 2-D defect machinery.
- **Report:** two renditions of the same content, both built by
  `./scripts/build_report.sh`.
  - `report/report.pdf` — LaTeX, 37 pp, the submission artefact. Source is
    `report/report.tex`; build it alone with `cd report && latexmk -pdf report`.
  - `report/index.html` — web rendition of the same content.
  Figures live in `report/fig/` without their conditions baked in, because each
  rendition captions them; `results/figures/` holds the captioned set for
  standalone use.
- **Literature:** 9 papers in `lit/`, indexed with verified citations, licence
  terms and extracted numbers in `lit/INDEX.md`. All read at least targetedly.
  Reading them corrected one inherited error (the interface asymmetry ran the
  wrong way), validated the scatter capability against Gullikson's measurement,
  and sourced §6. Kearney 1997 is the one still only skimmed; it feeds Phase 1.
- **Open decisions:** the relaxation exponent (m = 2 vs 4), and
  whether `periodic_mosi`'s default period moves to the tuned value. Mask-blank
  emphasis for Phase 1 is settled.
- **Biggest open parameter** is still a fitted smoothing constant for sputtered
  Mo/Si. Neither Stearns paper gives one, but Windt 1994 and Gullikson 1997
  together show how it would be *measured* — correlated roughness scatters into
  forbidden quasi-Bragg orders and intrinsic roughness does not — which makes a
  non-specular scattering measurement the route to it.
- **`studies/predictions.md` is still empty.** Studies 01–05 were run before
  predictions were written; the prediction log is owed retrospectively.

---

## Tooling

Code, tests and report text were drafted with AI assistance (Claude Code,
Anthropic). The
physics was checked against the literature and pinned by the test suite —
see `AUDIT.md` and `studies/audit-log.md` for what was verified and how.

---

## Start here

```bash
direnv allow          # once; builds the uv venv on the flake's python311
pytest -q             # 17 tests, all should pass
python studies/00_orientation.py
```

Everything must run inside the flake shell (`direnv exec . <cmd>` if direnv
isn't auto-loading) — the PyPI numpy needs `LD_LIBRARY_PATH` from Nix.

**The project report** lives at `report/report.pdf`, with a web rendition at
`report/index.html` (open it in a browser). It is the
fastest way for someone new to get up to speed: findings, figures, and an
explicit list of what is done versus blocked. Refresh its figures with
`./scripts/build_report.sh`.

Then read, in this order:

1. **`PLAN.md`** — six phases with gates. The spine of the project.
2. **`AUDIT.md`** — adversarial checks on the physics code, not a code
   tour.
3. **`docs/`** — deliverable scaffolds. Deliberately empty: headings and
   questions only, because filling them is the point.
4. **`lit/INDEX.md`** — what is in the literature folder, what each source
   supports, its licence terms, and what it does *not* cover.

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
| `studies/` | Analysis scripts and the prediction log. `00_orientation.py` is a guided tour of the library. |
| `docs/` | Deliverable scaffolds — structure and questions, no content. |
| `experiment/` | Experiment plan, to be filled *before* touching a tool. |
| `results/figures/` | Generated output, gitignored. Figures should always be reproducible from `studies/`. |
| `report/` | The project report (`index.html`), its source of record. Figures in `report/fig/` are gitignored copies of `results/figures/`. |
| `lit/` | Source PDFs, indexed in `lit/INDEX.md`. `scripts/lit_to_text.sh` converts them once into `lit/.text/` (gitignored) so they can be grepped; the PDFs stay the source of record. |

---

## Three working rules

1. **Predict, then compute.** Write your expected answer in
   `studies/predictions.md` before running a sweep. The gap is the lesson.
2. **Every number gets a provenance** — computed here, measured by you, or
   cited. Track it in `docs/refs/bibliography.md`.
3. **Derive by hand first.** The code is a checking tool, not a substitute
   for the derivation.

---

## Known gaps

Contributions waiting to happen, not oversights. See `AUDIT.md` §E. Two of
these have been **promoted to scheduled tasks** in `PLAN.md` because they
turned out to be load-bearing rather than optional.

**Closed, 2026-11-23**

- ~~No transmission or energy-conservation check.~~ `tmm.energy_balance` and
  `tmm.transmission_amplitude` now exist, with seven tests. R + T + A = 1 to
  ~2.5e-8 across 1–60 periods and 0–45°.
- ~~`field_profile`'s field-matching relation is asserted, not derived.~~ It
  was wrong: it omitted the one-way propagator between layers, and the
  absorbed-power density dropped `Re(n)` from ε″ = 2n′n″. Together those read
  R + T + A = 1.066 on a 40-period stack. Both fixed and derived in-code; see
  `studies/audit-log.md`.
- **New capability from that work:** run `energy_balance` with a rough
  interface model and the residual *is* the light scattered out of the
  specular beam — 0.27% (Névot-Croce) / 0.54% (Debye-Waller) at σ = 0.4 nm
  on 40 periods. An upper bound on flare, with no angular content. This
  partially closes the diffuse-scatter gap below.

**Still open, and they bound your conclusions**

- **The columnar approximation fails where the interesting defects are.**
  `local_reflectance_map` needs lateral scales large against λ and the
  ~100–150 nm penetration depth, but the critical regime in the literature is
  0.5–1.5 nm tall × 10–100 nm FWHM (`lit/INDEX.md`, [WANG2017] §2.2.1). So
  the cheap model is worst exactly where it matters. Handled honestly — with
  the validity boundary drawn on the printability map — this is a result
  rather than a defect. See `PLAN.md` Phase 3.
- **Defects are 1-D only**; real defects are 2-D and diffract differently.
- **Coherent single-plane-wave illumination only.** Real tools are partially
  coherent, which smooths through-focus behaviour and shifts the printability
  contour.
- **No absorber anywhere in the model.** Nothing here can support a
  pattern-shift or compensational-repair claim, and nothing can produce true
  mask-3D shadowing — which is lateral light transport between columns, the
  one thing a columnar model cannot represent. `PLAN.md` Phase 3b is the
  optional fix; otherwise those claims must be labelled cited-not-computed.
- **The roughness models remove light without accounting for where it goes**
  (diffuse scatter → flare).
