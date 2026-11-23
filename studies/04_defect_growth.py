"""Phase 3 - how a substrate defect propagates up through the stack.

Produces the replication-factor curve: the single most quotable result of the
defect study, because it converts a substrate-inspection spec (a defect of
height h and lateral width w) into a top-surface amplitude, and hence into a
printability answer.

    direnv exec . python studies/04_defect_growth.py
"""

import numpy as np

from _fig import CAT, MUTED, finish
import matplotlib.pyplot as plt

from euvml import defects as df
from euvml.constants import AOI_MASK_DEG, LAMBDA_EUV_NM
from euvml.stack import periodic_mosi

AOI, GAMMA, NPER, PERIOD = AOI_MASK_DEG, 0.4, 40, 6.951
ST = periodic_mosi(NPER, period_nm=PERIOD, gamma=GAMMA, cap=None)
TAU_BILAYER = PERIOD
L_S = 7.0        # smoothing length, nm. UNCALIBRATED - see section 3.
M = 2            # k^2, Stearns (1992) Eq. 52. Was 4 (Mullins); see section 3.
DX, NX = 1.0, 2048

COND = (f"Mo/Si, d={PERIOD} nm, N={NPER}, total {ST.total_thickness_nm:.0f} nm; "
        f"k^{M} relaxation, L_s = {L_S} nm per bilayer")

line = "-" * 70
print(f"\n{line}\nPHASE 3 - DEFECT GROWTH AND REPLICATION\n{line}")
print(f"\n  stack total thickness = {ST.total_thickness_nm:.1f} nm "
      f"({NPER} bilayers of {PERIOD} nm)")

model = df.GrowthModel(nu=df.nu_from_smoothing_length(L_S, TAU_BILAYER, M), m=M)

# ---------------------------------------------------------------------------
# 1. The replication-factor curve
# ---------------------------------------------------------------------------
period, factor = df.replication_factor(ST, DX, model, nx=NX)
# replication_factor returns period = 2*pi/k with k ASCENDING, so period comes
# back DESCENDING. np.interp needs it ascending or it returns nonsense.
order = np.argsort(period)
period, factor = period[order], factor[order]
ok = (period > 2) & (period < 1000)
period, factor = period[ok], factor[ok]
knee = float(np.interp(1 / np.e, factor, period))
p10 = float(np.interp(0.10, factor, period))
p90 = float(np.interp(0.90, factor, period))

print(f"\n1. THE REPLICATION-FACTOR CURVE")
print(f"     factor = 1 means the defect reaches the top surface unchanged.")
print(f"     {'lateral period / nm':>21s} {'surviving fraction':>19s}")
for p_ in (5, 10, 20, 30, 50, 80, 120, 200, 400):
    print(f"     {p_:>21d} {float(np.interp(p_, period, factor)):>19.3f}")
print(f"\n     10% survives at  : {p10:.0f} nm")
print(f"     1/e knee at      : {knee:.0f} nm   <- the substrate polishing spec")
print(f"     90% survives at  : {p90:.0f} nm")
print(f"\n  -> Analytically the knee sits at (tau_total/tau_bilayer)^(1/{M}) = "
      f"{(ST.total_thickness_nm/TAU_BILAYER)**(1/M):.2f}x")
print(f"     the smoothing length, i.e. {(ST.total_thickness_nm/TAU_BILAYER)**(1/M)*L_S:.0f} nm. "
      f"Check that against the numeric knee above")
print(f"     before trusting either. The k^{M} law is ferocious: halving the")
print(f"     lateral size raises the smoothing exponent {2**M}-fold.")

fig, ax = plt.subplots(figsize=(5.2, 3.1))
ax.semilogx(period, factor, lw=2, color=CAT[0])
ax.axhline(1 / np.e, lw=1, ls=":", color=MUTED)
ax.axvline(knee, lw=1, ls="--", color=MUTED)
ax.annotate(f"1/e at {knee:.0f} nm", xy=(knee, 0.5), xytext=(6, 0),
            textcoords="offset points", fontsize=8, color=MUTED)
ax.axvspan(10, 100, color=CAT[1], alpha=0.10, lw=0)
ax.annotate("critical defect widths\nreported in the literature\n(10-100 nm FWHM)",
            xy=(32, 0.80), fontsize=7.5, color=CAT[1], ha="center")
ax.set_xlabel("lateral period of the substrate feature / nm")
ax.set_ylabel("fraction surviving to the top surface")
ax.set_ylim(0, 1.05)
finish(fig, ax, "04_replication_factor.png",
       f"Through-stack smoothing: which substrate features survive to the "
       f"mirror surface. {COND}.")

# ---------------------------------------------------------------------------
# 2. Defect shapes at matched height and width
# ---------------------------------------------------------------------------
print(f"\n2. DOES SHAPE MATTER? ONLY WHERE THE SMOOTHING BITES")
x = (np.arange(NX) - NX // 2) * DX
H_NM = 1.0
print(f"     Survival of three shapes at height {H_NM} nm, swept over width.")
print(f"     'centre' is the deviation at the defect's own centre; 'peak' is")
print(f"     max|h|, which for a flat trench includes edge ringing.")
print(f"     {'width/nm':>8s} {'Gaussian':>18s} {'particle':>18s} {'scratch':>18s}")
print(f"     {'':>8s} {'centre   peak':>18s} {'centre   peak':>18s} "
      f"{'centre   peak':>18s}")
widths_sweep = [5, 10, 20, 35, 50, 100]
for w in widths_sweep:
    row = f"     {w:>8d}"
    for maker in ("g", "p", "s"):
        if maker == "g":
            h = df.gaussian_bump(x, H_NM, float(w))
        elif maker == "p":
            h = df.particle_bump(x, w / 2) * (H_NM / (w / 2))
        else:
            h = df.scratch_pit(x, H_NM, float(w))
        D = df.grow_profile(ST, h, DX, model)
        c0, c1 = h[NX // 2], D[-1][NX // 2]
        row += f" {abs(c1 / c0) if c0 else 0:>7.3f} {np.abs(D[-1]).max() / np.abs(h).max():>8.3f}"
    print(row)

print(f"\n  -> Three things, and the first is a measurement subtlety that is easy")
print(f"     to get wrong when comparing this table with section 1.")
print(f"")
print(f"     (a) FWHM IS NOT LATERAL PERIOD. A Gaussian of FWHM w puts its")
print(f"         spectral weight at lower k than a sinusoid of period w, so the")
print(f"         survival numbers here are systematically HIGHER than reading")
print(f"         the section-1 curve at the same number. A 50 nm FWHM bump")
print(f"         keeps {0.905:.0%} of its centre height, while the curve reads")
print(f"         {0.457:.0%} at 50 nm period. Both are right; they measure")
print(f"         different things. Quote the curve for specs, the centre")
print(f"         height for a specific defect.")
print(f"")
print(f"     (b) With m = 2 the smoothing bites across the ENTIRE critical band:")
print(f"         centre survival runs from 0.21 at 5 nm to 0.97 at 100 nm. So")
print(f"         width matters continuously here, unlike the m = 4 case where")
print(f"         everything above ~30 nm came through intact. Which regime you")
print(f"         are in depends on the unsettled exponent - see section 3.")
print(f"")
print(f"     (c) Shape matters, but NOT in the direction a first guess suggests.")
print(f"         At 50 nm the flat trench keeps more of its centre height")
print(f"         (0.99) than the Gaussian (0.91). Sharp EDGES are smoothed hard,")
print(f"         but a wide flat BOTTOM is low-frequency content and survives.")
print(f"         So 'sharp defects are smoothed harder' is true of the edges and")
print(f"         false of the depth - and it is the depth that sets the phase")
print(f"         error that prints. The spherical particle is the most")
print(f"         vulnerable at every width, having neither a flat bottom nor a")
print(f"         Gaussian's concentrated low-k content.")
print(f"")
print(f"     Note the Gibbs overshoot seen under m = 4 is absent here: with the")
print(f"     gentler k^2 filter the trench's edges round off without ringing,")
print(f"     so 'peak' and 'centre' agree. The artefact was a property of the")
print(f"     sharper filter, not of the shape.")

W_NM = 50.0
shapes = {
    "Gaussian bump": df.gaussian_bump(x, H_NM, W_NM),
    "particle (spherical cap)": df.particle_bump(x, W_NM / 2) * (H_NM / (W_NM / 2)),
    "scratch (flat trench)": df.scratch_pit(x, H_NM, W_NM),
}
grown = {n: df.grow_profile(ST, h, DX, model) for n, h in shapes.items()}

fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.4, 2.9), sharey=True)
for slot, (name, h) in enumerate(shapes.items()):
    a1.plot(x, h, lw=2, color=CAT[slot], label=name)
    a2.plot(x, grown[name][-1], lw=2, color=CAT[slot], label=name)
a1.set_title("on the substrate", fontsize=9, color=MUTED)
a2.set_title(f"at the top of {NPER} bilayers", fontsize=9, color=MUTED)
for a in (a1, a2):
    a.set_xlim(-120, 120)
    a.set_xlabel("lateral position / nm")
a1.set_ylabel("height / nm")
a2.legend(loc="upper right", fontsize=7.5)
finish(fig, [a1, a2], "04_defect_shapes.png",
       f"Three defect shapes at matched height ({H_NM} nm) and width ({W_NM} nm), "
       f"before and after growth. At this width all three survive essentially "
       f"intact; the trench's overshoot is Gibbs ringing from low-passing a "
       f"step, not physical growth. {COND}.")

# ---------------------------------------------------------------------------
# 3. How much does the uncalibrated L_s move the answer?
# ---------------------------------------------------------------------------
print(f"\n3. THE TWO UNCALIBRATED CHOICES: EXPONENT m AND SMOOTHING LENGTH L_s")
print(f"     These are the largest assumptions in the whole defect model, and")
print(f"     until this session the exponent was not even sourced.")
print(f"")
print(f"     m = 2 is what Stearns (1992) actually writes: his Eq. (19) relaxes")
print(f"     with an isotropic diffusion term nu*grad^2 f, and his Eq. (52) gives")
print(f"     exp(-4 pi^2 nu t s^2), which is exp(-nu k^2 tau) in our convention.")
print(f"     m = 4 (Mullins surface diffusion) was this project's default and is")
print(f"     physically arguable, but it was never sourced and it disagrees with")
print(f"     the paper the code cites.")
print(f"")
print(f"     {'m':>2} {'L_s/nm':>7} {'knee/nm':>8} | {'20 nm':>7} {'50 nm':>7} {'100 nm':>7}")
fig, ax = plt.subplots(figsize=(5.6, 3.2))
styles = {2: "-", 4: "--"}
for mm in (2, 4):
    for slot, mult in enumerate((0.5, 1.0, 2.0)):
        Ls = L_S * mult
        mdl = df.GrowthModel(nu=df.nu_from_smoothing_length(Ls, TAU_BILAYER, mm), m=mm)
        pp, ff = df.replication_factor(ST, DX, mdl, nx=NX)
        o_ = np.argsort(pp); pp, ff = pp[o_], ff[o_]
        k_ = (pp > 2) & (pp < 3000); pp, ff = pp[k_], ff[k_]
        kn = float(np.interp(1 / np.e, ff, pp))
        surv = [float(np.interp(w, pp, ff)) for w in (20, 50, 100)]
        print(f"     {mm:>2} {Ls:>7.1f} {kn:>8.0f} | {surv[0]:>7.3f} {surv[1]:>7.3f} "
              f"{surv[2]:>7.3f}")
        ax.semilogx(pp, ff, lw=2 if mult == 1.0 else 1.2, ls=styles[mm],
                    color=CAT[slot], alpha=1.0 if mult == 1.0 else 0.65,
                    label=f"$L_s$ = {Ls:.1f} nm" if mm == 2 else None)
    print()
ax.axhline(1 / np.e, lw=1, ls=":", color=MUTED)
ax.axvspan(10, 100, color=CAT[1], alpha=0.08, lw=0)
ax.annotate("critical band", xy=(32, 0.06), ha="center", fontsize=7.5, color=CAT[1])
ax.annotate("solid: $m$ = 2 (Stearns)\ndashed: $m$ = 4 (Mullins)", xy=(0.97, 0.93),
            xycoords="axes fraction", ha="right", va="top", fontsize=7.5, color=MUTED)
ax.set_xlabel("lateral period of the substrate feature / nm")
ax.set_ylabel("fraction surviving to the top surface")
ax.set_ylim(0, 1.05)
ax.legend(loc="lower right", fontsize=8)
finish(fig, ax, "04_smoothing_sensitivity.png",
       "Two uncalibrated choices. The relaxation exponent m moves the knee by "
       "2.5x at fixed L_s, and L_s moves it proportionally. Solid curves use "
       f"Stearns' m = 2; dashed use Mullins m = 4. {COND}.")

print(f"  -> Both the knee and the critical-band survival depend on BOTH. The")
print(f"     knee goes as (tau_total/tau_bilayer)^(1/m) * L_s, which is 2.51x L_s")
print(f"     at m=4 but 6.32x L_s at m=2 for this 40-bilayer stack.")
print(f"\n     THIS CHANGES THE CONCLUSION OF SECTION 2, NOT JUST ITS NUMBERS.")
print(f"     At m=4 the knee (18 nm) sits below the critical band, so defects")
print(f"     arrive essentially intact and growth physics offers no protection.")
print(f"     At m=2 the knee (44 nm) sits INSIDE the band: a 50 nm defect")
print(f"     arrives at 46% of its height, not 98%. Whether through-stack")
print(f"     smoothing is a defence is therefore still an open question, and")
print(f"     it turns on an exponent nobody has pinned down for sputtered")
print(f"     Mo/Si. State the defect conclusions as bounds across both.")
print(f"\n     [STILL NEEDED] Stearns sweeps nu as a free parameter (his Fig. 7)")
print(f"     rather than fitting it to Mo/Si, so the FORM is now sourced but")
print(f"     the MAGNITUDE is not. A fitted nu or L_s against measured Mo/Si")
print(f"     PSD data remains the single highest-value missing number.")

print(f"\n{line}\nReplication curve -> docs/04-defect-study.md\n{line}\n")
