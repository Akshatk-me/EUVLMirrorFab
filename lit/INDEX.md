# Literature index

Two sources so far. Both were read as text (`scripts/lit_to_text.sh` →
`lit/.text/`); the PDFs in this folder are the sources of record.

**Rule carried over from `docs/refs/bibliography.md`:** a number does not
enter the report from this index. It enters from the PDF page, checked by you.
Everything below is a pointer plus the section it came from, so the check is
cheap — not a substitute for it.

---

## [WANG2017] — Berkeley PhD thesis, 136 pp.

> Yow-Gwo Wang. *Key Challenges in EUV Mask Technology: Actinic Mask
> Inspection and Mask 3D Effects.* PhD dissertation, EECS, UC Berkeley.
> Technical Report No. UCB/EECS-2017-188, 1 December 2017.
> Committee: A. Neureuther (chair), P. Naulleau, L. Waller, H. Taylor.
> <http://www2.eecs.berkeley.edu/Pubs/TechRpts/2017/EECS-2017-188.html>

**Licence:** copies for personal or classroom use permitted without fee,
provided the notice and full citation appear on the first page.
Redistribution or reposting needs permission. A cited course slide is fine.

**Relevance: high.** This is the closest published match to Phases 3–4, and
its defect parameterisation is the same one `euvml.defects` uses
(Gaussian, height × FWHM).

| Chapter | What it covers | Feeds |
|---|---|---|
| 2 | Actinic **blank** inspection; Zernike phase contrast; defect SNR vs pixel size, source type, photon density; SHARP microscope measurements of programmed defects | Phase 4 detectability axis; Phase 3 through-focus |
| 3 | **Patterned**-mask defects; phase effects; defect position relative to the pattern; absorber material candidates; optimum-phase-shift method | Phase 3b; Phase 4 repair/compensation |
| 4 | SRAF impact on Bossung curves and Bossung tilt | Phase 3b mask-3D mechanism |
| 5 | Fresnel zoneplate data preparation for SHARP | Not in scope; context for Ch. 2 |

**Numbers to verify on the page before use**

| Quantity | Value as read | Where |
|---|---|---|
| Phase-defect sweep domain | height 0.5–1.5 nm, FWHM 10–100 nm | §2.2.1 (attributed there to its ref. [9]) |
| Mask roughness | 77 pm r.m.s., correlation length ≈ 100 nm | §2.2.1 (refs. [23–25]) |
| Inspection imaging | outer NA 0.2, disk illumination NA 0.1 | §2.2.1 (ref. [26]) — **inspection tool, not the 0.33 scanner** |
| Defect SNR target | SNR ≥ 15 for capture | Fig. 2.36 |
| Pattern-defect case | height 1 nm, FWHM 40 nm, three positions vs pattern | Fig. 3.5 |
| Blank defect reduction trend | since 2012, quoted in SEVD | Fig. 2.3 |
| Photomask process flow | — | Fig. 2.1, repeated as Fig. 3.1 |
| Absorber replacement candidates | elements' optical properties at 13.5 nm | Fig. 3.3 (ref. [36]) |

**Not covered here** — do not cite this source for any of it: High-NA
(0.55 NA), anamorphic imaging, the half-field, pellicles, non-telecentricity
by name. Searching the text finds nothing for "anamorphic", "0.55" or
"telecentric", and only passing mentions of "pellicle" and "High NA".

**Open question for Akshat.** §2.2.1 says the defect height profile "is not
directly added to the mask roughness height profile" — find out what it does
instead, because it is a statement about how a buried defect is turned into a
surface phase, which is exactly what `defects.grow_profile` models. Compare
the two approaches; a difference here would matter.

---

## [SEKI2012] — SPIE Photomask Japan, 13 pp.

> Kazunori Seki, Karen Badger, Emily Gallagher, Toshio Konishi,
> Gregory McIntyre. "Shedding light on EUV mask inspection." *Proc. SPIE*
> **8441**, Photomask and Next-Generation Lithography Mask Technology XIX,
> 844114 (1 June 2012). doi:10.1117/12.976059
> Affiliations: Toppan Photomasks (Essex Junction, VT); IBM Microelectronics
> (Essex Junction, VT and Albany, NY).

**Licence:** SPIE copyright 2012. One print or electronic copy for personal
use only; systematic reproduction, redistribution or modification prohibited.
**So: cite it, quote a number, but do not reproduce its figures in the deck.**

**Relevance: high but narrow.** It is the empirical backbone for Phase 4's
dangerous quadrant, and it is a *better* argument than the one the plan
originally made.

**The result that matters.** Defects were inspected at 13.5, 193, 257, 365,
488 and 532 nm, by simulation and on real tools. Each wavelength detected
defects the others missed; some defects detectable *only* at the longer
wavelengths were printable. Longer wavelengths penetrate deeper into the
multilayer, but that deeper penetration does not by itself buy better
detection. Conclusion drawn by the authors: absent actinic inspection, a
*combination* of wavelengths is the most complete approach.

Use this to sharpen the claim in `docs/05-inspection-repair.md`. "DUV cannot
see phase defects" is too crude. The defensible statement is that the mapping
from measured signal to printed consequence is tool-dependent and
non-monotonic, so a non-actinic tool mis-*ranks* defects rather than simply
missing them.

**Other numbers**

| Quantity | Value as read | Where |
|---|---|---|
| Blank layer stack | LTEM substrate, backside conductive layer, 40–50 Mo/Si bilayers, Ru cap, Ta-based absorber | §1 |
| Defect criterion (ITRS, as quoted) | 25 nm in 2012, 18 nm in 2015 | §1 |

**Date caveat.** It is a 2012 paper, and it says actinic inspection is "at
least three years" away. That is now historical. Do not present its
availability claims as current — use Wang (2017) for the later state, and note
in the report that neither source is current to 2026.

---

## Added 2026-11-23 — the multilayer-growth set

Seven papers, covering every priority item from the first gap list. Citations
below are **verified from the PDF front matter**, not from a secondary source.
What each one is *for* is recorded; what it actually *says* is mostly still to
be read — grepping is not reading, and the notes flag which is which.

| Key | Citation | Unblocks |
|---|---|---|
| [STEARNS1992] | D. G. Stearns, "X-ray scattering from interfacial roughness in multilayer structures," *J. Appl. Phys.* **71**, 4286 (1992). LLNL. | The growth/replication model in `defects.py` |
| [STEARNS1993] | D. G. Stearns, R. S. Rosen, S. P. Vernon, "Multilayer mirror technology for soft-x-ray projection lithography," *Appl. Opt.* **32**, 6952 (1993). | Smoothing length; measured 66% @ 13.4 nm |
| [WINDT1992] | D. L. Windt, R. Hull, W. K. Waskiewicz, "Interface imperfections in metal/Si multilayers," *J. Appl. Phys.* **71**, 2675 (1992). doi:10.1063/1.351040 | Interface widths and the Mo-on-Si / Si-on-Mo asymmetry (§6) |
| [ROSEN1993] | R. S. Rosen, D. G. Stearns, M. A. Viliardos, M. E. Kassner, S. P. Vernon, Y. Cheng, "Silicide layer growth rates in Mo/Si multilayers," *Appl. Opt.* **32**, 6975 (1993). | Silicide thickness, interdiffusion coefficient, anneal stability |
| [WINDT1994] | D. L. Windt, W. K. Waskiewicz, J. E. Griffith, "Surface finish requirements for soft x-ray mirrors," *Appl. Opt.* **33**, 2025 (1994). | Substrate polishing spec (§7) |
| [KEARNEY1997] | P. A. Kearney, C. E. Moore, S. I. Tan, S. P. Vernon, R. A. Levesque, "Mask blanks for extreme ultraviolet lithography: Ion beam sputter deposition of low defect density Mo/Si multilayers," *J. Vac. Sci. Technol. B* **15**, 2452 (1997). doi:10.1116/1.589665 | IBS vs magnetron, blank defect density (§2) |
| [GULLIKSON1997] | E. M. Gullikson, D. G. Stearns, D. P. Gaines, J. H. Underwood, "Non-specular scattering from multilayer mirrors at normal incidence," *Proc. SPIE* **3113** (1997). LBNL/CXRO + LLNL. | Scatter and flare; the Névot-Croce vs Debye-Waller discrepancy |

### Read from the abstracts only (verify in the body before use)

- **[WINDT1994]** — "the rms surface roughness of these mirrors must be less
  than 1 Å over the range of spatial frequencies extending approximately from
  1 to 100 µm⁻¹ (i.e. spatial wavelengths from 1 µm to 10 nm)." That band is
  exactly the one the replication curve in `studies/04` covers, and its knee
  (18 nm) sits inside it. **This is the first external number that can be put
  against a result of ours.**
- **[STEARNS1993]** — "maximum normal-incidence reflectivity achieved to date
  is 66% for Mo/Si multilayers at 13.4 nm." Independent of, and consistent
  with, the 66.5% in Attwood Fig. 4.6 already used for ladder rung 4.
- **[ROSEN1993]** — anneal study at 250–350 °C finds two stages of interlayer
  growth: a primary surge, then slower steady-state growth with a constant
  interdiffusion coefficient. Relevant to §6 and to the compaction/wavelength
  drift noted in `stack.with_interdiffusion`.

### Read 2026-11-24 — numbers taken, verified on the page

| Source | Quantity | Value |
|---|---|---|
| [ROSEN1993] | Silicide interlayer, **Mo deposited on Si** | **1.00 ± 0.05 nm** (thick) |
| [ROSEN1993] | Silicide interlayer, **Si deposited on Mo** | **0.50 ± 0.04 nm** (thin) |
| [ROSEN1993] | Annealing, 298–342 °C | thick interlayer grows faster; w²(t) − w²(0) linear in t |
| [WINDT1992] | Interface width, HRTEM | 6–7 Å; roughness "negligible compared with interdiffuseness" |
| [WINDT1992] | Measured peak reflectance, 40 layer pairs @ 13.5 nm | **61 ± 2 %** |
| [WINDT1992] | Width consistent with that reflectance, his exponential-profile model | 7–8 Å |
| [WINDT1994] | Substrate roughness requirement | < 1 Å rms over spatial wavelengths 10 nm – 1 µm |
| [WINDT1994] | Band that reduces specular reflectance | 1.4–71 µm⁻¹ (0.7 µm – 14 nm) |
| [GULLIKSON1997] | **Total integrated scatter, measured** | **< 1 % of incident**, peaking short-ward of the Bragg peak |
| [GULLIKSON1997] | Angular peak in the scatter | caused by roughness correlated between interfaces |
| [STEARNS1993] | Roughness added by up to 80 layer pairs on a superpolished substrate | none measurable |
| [STEARNS1993] | Single-film roughening with thickness | σ ∝ t^α, α = 0.2–0.5 |
| [STEARNS1993] | Substrate polish used | < 0.1 nm rms |

**One correction and one validation came out of this** — both recorded in
`studies/audit-log.md`:

- The interface asymmetry in `stack.with_interdiffusion` was **inverted**.
  Mo-on-Si is the thick interlayer, not Si-on-Mo.
- Our energy-balance scatter bound (0.94 % at σ = 0.65 nm) agrees with
  Gullikson's measured "< 1 %". The capability is corroborated, not merely
  plausible.

**Still not found: a fitted ν for sputtered Mo/Si.** Neither Stearns paper
gives one; the 1992 paper sweeps it as a free parameter and the 1993 review
does not fit it. The useful consolation is that [WINDT1994] and
[GULLIKSON1997] together describe **how it would be measured** — correlated
roughness scatters into otherwise forbidden quasi-Bragg orders while intrinsic
roughness does not, and Gullikson observes exactly that peak. A non-specular
scattering measurement therefore separates the two and yields the smoothing
length. That belongs in `experiment/plan.md`.

---

### The first thing to settle, and it is not a small one

`defects.py` uses a relaxation law `a(k) = exp(-ν kᵐ τ)` and **defaults to
m = 4** (Mullins surface diffusion). [STEARNS1992] builds the same replication
factor — `f_i(s) = h_i(s) + a_i(s) f_{i-1}(s)`, its Eq. (14), around line 244
of `lit/.text/stearns.jap.71.4286.1992.txt` — but the relaxation it writes in
Eq. (19) reads as

    ∂f/∂t = ν ∇²f + η(x),     with film thickness replacing time

which is a **∇² diffusion term, i.e. m = 2**, not ∇⁴. If that is what the
paper means, our default exponent is wrong, and the knee's scaling changes
from (τ_total/τ_bilayer)^(1/4) to ^(1/2) — moving the substrate polishing
spec by a large factor.

**Do not act on this from the grep above.** The OCR is poor, Eq. (19) may be
one of several cases the paper considers, and `defects.py`'s own docstring
argues m = 4 is right for the adatom energies in magnetron sputtering. Read
§§III–IV properly, decide which exponent applies to *sputtered Mo/Si*, and
record the decision with its reasoning. A fitted numerical ν was not located
by search — line 783 mentions `ν = ν_Mo…`, so it may be in a table or figure.

---

## Gaps in the literature set

What the plan now needs that these two do not provide. Worth one focused
search session each — see the search questions in `docs/refs/bibliography.md`.

1. **A fitted smoothing length / relaxation parameter for sputtered Mo/Si.**
   Still the largest uncalibrated assumption in the project (`L_s` in
   `defects.py`). Stearns is the name to chase.
2. **Measured Mo/Si reflectance curves** for validation-ladder rung 4.
3. **Blank flatness and chucking specs**, and the backside coating.
4. **A printability CD-change threshold** stated as a convention, with its
   source, so Phase 3's map has a cited contour.
5. **High-NA and pellicles**, if they are to appear in future work at all.
6. **A rigorous-solver comparison** (RCWA or FDTD) against a thin-element or
   columnar model, to bound the Phase 3 honesty claim quantitatively.
