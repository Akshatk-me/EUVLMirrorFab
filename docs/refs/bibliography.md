# Bibliography

> **Status: empty scaffold.** I have deliberately not pre-filled citations —
> an unverified reference is worse than none, and finding these is part of
> Phase 1. Below are the *questions* to search against, plus starting points
> I am confident exist. **Verify every entry yourself** (DOI, exact title,
> year, page) before it enters the report.

## How to record an entry

```
[KEY] Authors. "Title." Venue vol(issue), pages (year). DOI.
  Answers: <which question in this project>
  Key numbers taken: <the specific values you used, with units>
  Confidence: <did you read the full text, the abstract, or a citation of it?>
```

Never carry a number into your report from a source you have not opened.

---

## Starting points I am confident exist (verify details anyway)

- **Henke, Gullikson & Davis**, atomic scattering factors, *Atomic Data and
  Nuclear Data Tables* (early 1990s) — the source of the f₁/f₂ data this
  project downloads. Cite this for every optical constant.
- **Névot & Croce** — the roughness correction to Fresnel coefficients,
  *Revue de Physique Appliquée* (around 1980).
- **Spiller**, *Soft X-Ray Optics*, SPIE Press — textbook treatment of
  multilayer design.
- **Stearns**, scattering from non-ideal multilayer structures, *Journal of
  Applied Physics* (late 1980s) — the standard reference for interface
  imperfection and for the growth/smoothing model used in `defects.py`.
- **Mullins**, surface-diffusion-driven surface smoothing, *Journal of
  Applied Physics* (late 1950s) — origin of the k⁴ law.
- **Bakshi (ed.)**, *EUV Lithography*, SPIE Press — edited volume, multiple
  editions; chapters on multilayers, mask blanks, and defects.
- **Erdmann**, *Optical and EUV Lithography: A Modeling Perspective*, SPIE
  Press — for imaging, pupils, partial coherence, and defect printability.

## Search questions

Organise your searching around these, not around keywords:

**Process (Phase 1)**
- What deposition method is used for production EUV multilayers, and what
  thickness control does it achieve?
- What are the measured interface widths for Mo-on-Si vs Si-on-Mo, and what
  explains the asymmetry?
- What substrate roughness is specified in each spatial-frequency band, and
  what is the optical consequence of each band?
- What centre-wavelength uniformity is achieved across a mask blank?
- Do production stacks use diffusion barriers? Which material, what
  thickness, what is the measured reflectance benefit?
- What is the cap layer, and what does it protect against?

**Optical model (Phase 2)**
- What peak reflectance has been measured for Mo/Si at 13.5 nm, and what is
  the theoretical limit?
- How close are atomic-scattering-factor predictions to measured optical
  constants for Si near the L-edge?
- What is the reported density of sputtered Mo thin films relative to bulk?
- What compaction and wavelength shift occur on anneal?

**Defects (Phase 3)**
- What smoothing length / relaxation parameter has been fitted for sputtered
  Mo/Si multilayers?
- What substrate defect height and width is considered printable at a given
  node? What CD-change threshold is used to define "printable"?
- How does phase-defect printability vary through focus?
- What rigorous methods are used for EUV mask defect simulation, and how do
  they compare to thin-element approximations?

**Inspection and repair (Phase 4)**
- What is the sensitivity of actinic blank inspection, and why is actinic
  necessary?
- What do non-actinic tools miss, and why?
- Is repair of a buried multilayer phase defect possible? If not, what is
  done instead?
- What is the state of defect-avoidance pattern placement?

## Where to search

- Journals: *Journal of Micro/Nanopatterning, Materials, and Metrology*
  (JM3, formerly J. Micro/Nanolith. MEMS MOEMS), *Applied Optics*, *Optics
  Express*, *Journal of Applied Physics*, *Journal of Vacuum Science &
  Technology B*, *Thin Solid Films*.
- Conference proceedings: SPIE Advanced Lithography (the single densest
  source for this topic), EUVL Symposium / EUVL Workshop.
- Institutions whose groups publish heavily here: CXRO / LBNL, Fraunhofer
  IOF, Rigaku/Osmic and other multilayer vendors, imec, ASML/Zeiss and
  Carl Zeiss SMT, AGC and Hoya (blanks).
- Databases: Google Scholar, the SPIE digital library, OSA/Optica Publishing,
  AIP. Use the CXRO web tools to cross-check optical constants.

## Entries

Two sources are in `lit/` and indexed in **`lit/INDEX.md`** — [WANG2017]
(Berkeley thesis, actinic inspection + mask 3D) and [SEKI2012] (SPIE,
multi-wavelength inspection). That index records full citations, licence
terms, the chapter/section each number came from, and what each source does
*not* cover.

It does **not** discharge the rule above. Every number you carry from them
into the report still has to be checked on the PDF page, and the index marks
which ones are second-hand within the source itself (Wang's defect-size range
and roughness values are attributed to his own references, so they are
citations-of-citations until you open the originals).

Add further entries here in the format above as you verify them.
