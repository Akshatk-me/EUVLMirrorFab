# Working agreement for this project

## How to work with Akshat here

This project is optimised for **his learning**, not for deliverables getting
finished. He wants to stay in touch with what exists and why — at the level of
purpose, decisions and trade-offs, **not** algorithm walkthroughs or
line-by-line implementation.

- Before building anything substantial: say what it is, why it earns its
  place, and offer the choice of who writes it.
- After building: brief him on what lives where and what assumptions it
  embeds. Surface the decisions *he* should own and defend.
- Name what is assumption vs result. Flag gaps and open questions rather than
  presenting work as finished.
- For literature or judgment work, write scaffolds with questions, not
  pre-filled content.
- Coach research practice actively: predict-before-computing, provenance for
  every number, derive by hand before reading code, bounded conclusions when a
  parameter is uncalibrated.
- Do not fabricate citations. Flag what needs verifying.

## Environment

NixOS + flake + uv. **Run everything through the flake shell** — PyPI numpy
needs `LD_LIBRARY_PATH` from Nix:

```bash
direnv exec . python ...      # or just `python ...` if direnv is loaded
direnv exec . python -m pytest -q
```

`.envrc` builds and activates `.venv` on the flake's python311 automatically.
Optical-constant tables come from `python scripts/fetch_optical_constants.py`
into `data/raw_nff/` (gitignored, regenerable).

## Code conventions

- Units: nm for all lengths and wavelengths, eV for energy, radians
  internally, **angles from the surface normal**.
- Index convention `n = 1 - δ - iβ`, which locks the propagator to
  `exp(-2ik_z d)`. Do not change one without the other.
- Stacks are stored **top-down** (optical order); deposition is bottom-up, so
  growth code iterates `reversed(stack.layers)`.
- Roughness attaches to a layer's **top** interface.
- `tests/test_tmm.py` is the spec. Run it before trusting any figure. Each
  test exists because the matching bug is easy to write and hard to see.

## Documentation layout

- `PLAN.md` — six phases with gates. The spine.
- `AUDIT.md` — how Akshat takes ownership of the physics code he did not
  write, plus the list of known gaps left open as his contributions.
- `docs/*.md` — deliverable scaffolds, deliberately **headings and questions
  only**. Do not fill them with content.
- `studies/README.md` — specs for the analysis scripts he writes (01–05).
  `studies/predictions.md` — prediction log; nothing runs before its
  prediction is written.
