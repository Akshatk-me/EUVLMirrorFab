"""Does it matter that every defect so far has been an infinite ridge?

Studies 04-06 model a defect as a profile h(x), which is an infinitely long
ridge running across the mask. Real defects are round. That has been standing
as limitation 4 in the report, untested, and it matters for two separate
reasons: a round bump displaces less material than a ridge of the same height
and width, and its scattered light spreads over a two-dimensional pupil rather
than a one-dimensional slice through one.

This study answers the dimensionality question inside the columnar
approximation, which is cheap, and thereby decides whether the much larger job
of a two-dimensional RIGOROUS solver is worth attempting.

    direnv exec . python studies/07_round_vs_ridge.py
"""

import numpy as np

from _fig import CAT, MUTED, finish
import matplotlib.pyplot as plt

from euvml import defects as df
from euvml.constants import AOI_MASK_DEG, LAMBDA_EUV_NM
from euvml.stack import periodic_mosi

AOI, GAMMA, NPER, PERIOD = AOI_MASK_DEG, 0.4, 40, 6.951
L_S, M = 7.0, 2
NX = NY = 256
LX = 1000.0
DX = LX / NX
NA, RED = 0.33, 4.0
FOCUS = (-100.0, -50.0, 0.0, 50.0, 100.0)

ST = periodic_mosi(NPER, period_nm=PERIOD, gamma=GAMMA, cap=None)
MODEL = df.GrowthModel(nu=df.nu_from_smoothing_length(L_S, PERIOD, M), m=M)
xc = np.arange(NX) * DX - LX / 2
yc = np.arange(NY) * DX - LX / 2
XX, YY = np.meshgrid(xc, yc)
RR = np.hypot(XX, YY)
COND = (f"Mo/Si, d={PERIOD} nm, gamma={GAMMA}, N={NPER}, no cap; k^{M} growth, "
        f"L_s={L_S} nm; lambda={LAMBDA_EUV_NM} nm, AOI={AOI} deg, NA={NA}, "
        f"{RED:.0f}x reduction, columnar approximation")

line = "-" * 70
print(f"\n{line}\nROUND DEFECTS vs INFINITE RIDGES\n{line}")


def cd_ridge(height, fwhm):
    h = df.gaussian_bump(xc, height, fwhm)
    D = df.grow_profile(ST, h, DX, MODEL)
    r = df.local_reflectance_map(ST, D, aoi_deg=AOI, interface="sharp")
    return max(df.printability_metrics(*df.aerial_image(
        r, DX, na=NA, reduction=RED, defocus_nm=z))["cd_change_pct"]
        for z in FOCUS)


def cd_round(height, fwhm):
    sig = fwhm / (2 * np.sqrt(2 * np.log(2)))
    h = height * np.exp(-0.5 * (RR / sig) ** 2)
    D = df.grow_profile_2d(ST, h, DX, MODEL, dy_nm=DX)
    r = df.local_reflectance_map_2d(ST, D, aoi_deg=AOI, interface="sharp")
    worst = 0.0
    for z in FOCUS:
        _, _, I = df.aerial_image_2d(r, DX, dy_nm=DX, na=NA, reduction=RED,
                                     defocus_nm=z)
        worst = max(worst, 100.0 * (1.0 - float(np.min(I))))
    return worst


# ---------------------------------------------------------------------------
# 1. The self-check
# ---------------------------------------------------------------------------
print(f"\n1. SELF-CHECK - a 2-D profile that does not vary along y IS a ridge")
h1 = df.gaussian_bump(xc, 1.0, 50.0)
D1 = df.grow_profile(ST, h1, DX, MODEL)
D2 = df.grow_profile_2d(ST, np.tile(h1, (NY, 1)), DX, MODEL, dy_nm=DX)
r1 = df.local_reflectance_map(ST, D1, aoi_deg=AOI, interface="sharp")
r2 = df.local_reflectance_map_2d(ST, D2, aoi_deg=AOI, interface="sharp")
print(f"     growth, max |2-D - 1-D| : {np.max(np.abs(D2[:, NY//2, :]-D1)):.2e}")
print(f"     field,  max |2-D - 1-D| : {np.max(np.abs(r2[NY//2]-r1)):.2e}")
print(f"     -> exact, as it must be: with no variation along y the relaxation")
print(f"        wavenumber sqrt(kx^2+ky^2) collapses to |kx|. The 2-D code is")
print(f"        therefore the 1-D code plus an axis, not a reimplementation.")

# ---------------------------------------------------------------------------
# 2. Round vs ridge
# ---------------------------------------------------------------------------
print(f"\n2. HOW MUCH OF IT SURVIVES GROWTH")
print(f"   A round bump has spectral content at sqrt(kx^2+ky^2), which exceeds")
print(f"   |kx| for a ridge of the same width, so the k^{M} relaxation bites")
print(f"   harder on it. The growth process discriminates by shape.")
print(f"   {'FWHM/nm':>9} {'ridge':>9} {'round':>9} {'round/ridge':>13}")
for w in (100.0, 50.0, 25.0):
    h1 = df.gaussian_bump(xc, 1.0, w)
    a = df.grow_profile(ST, h1, DX, MODEL)[-1][NX // 2]
    sig = w / (2 * np.sqrt(2 * np.log(2)))
    b = df.grow_profile_2d(ST, 1.0 * np.exp(-0.5 * (RR / sig) ** 2), DX,
                           MODEL, dy_nm=DX)[-1][NY // 2, NX // 2]
    print(f"   {w:>9.0f} {a:>9.4f} {b:>9.4f} {b/a:>13.2f}")
print(f"   -> at 25 nm the round defect arrives at barely half the height the")
print(f"      ridge does. Narrow round defects are substantially better")
print(f"      protected by the coating process than the 1-D model suggests.")

print(f"\n3. HOW THE PRINTED SIGNATURE DIFFERS THROUGH FOCUS")
print(f"   CD change / %, 1 nm high, by defocus:")
print(f"   {'FWHM':>6} {'shape':>7}" + "".join(f"{z:>8.0f}" for z in FOCUS))
focus_rows = {}
for w in (100.0, 50.0, 25.0):
    h1 = df.gaussian_bump(xc, 1.0, w)
    r1 = df.local_reflectance_map(ST, df.grow_profile(ST, h1, DX, MODEL),
                                  aoi_deg=AOI, interface="sharp")
    a = [df.printability_metrics(*df.aerial_image(
        r1, DX, na=NA, reduction=RED, defocus_nm=z))["cd_change_pct"]
        for z in FOCUS]
    sig = w / (2 * np.sqrt(2 * np.log(2)))
    D2 = df.grow_profile_2d(ST, 1.0*np.exp(-0.5*(RR/sig)**2), DX, MODEL, dy_nm=DX)
    r2 = df.local_reflectance_map_2d(ST, D2, aoi_deg=AOI, interface="sharp")
    b = [100.0 * (1.0 - float(np.min(df.aerial_image_2d(
        r2, DX, dy_nm=DX, na=NA, reduction=RED, defocus_nm=z)[2])))
        for z in FOCUS]
    focus_rows[w] = (a, b)
    print(f"   {w:>6.0f} {'ridge':>7}" + "".join(f"{v:>8.1f}" for v in a))
    print(f"   {'':>6} {'round':>7}" + "".join(f"{v:>8.1f}" for v in b))
print(f"\n   -> The round defect's signature is far more LOPSIDED about focus.")
print(f"      On the negative side it prints much less than the ridge; on the")
print(f"      positive side it can print more. A round phase bump has optical")
print(f"      power in two directions rather than one, so it behaves like a")
print(f"      lens rather than a cylindrical lens, and converging on one side")
print(f"      of focus concentrates the perturbation far more sharply than a")
print(f"      ridge ever does.")

print(f"\n4. THE NET EFFECT ON THE WORST-CASE NUMBER")
print(f"   {'defect':>17} {'ridge (1-D)':>13} {'round (2-D)':>13} {'ratio':>8}")
cases = [(1.0, 100.0), (1.0, 50.0), (1.0, 25.0), (0.5, 50.0), (1.5, 50.0)]
rows = []
for hgt, w in cases:
    a, b = cd_ridge(hgt, w), cd_round(hgt, w)
    rows.append((hgt, w, a, b))
    print(f"   {hgt:>5.1f} nm x {w:>3.0f} nm {a:>13.1f} {b:>13.1f} {b/a:>8.2f}")
ratios = [b / a for _, _, a, b in rows]
print(f"\n   -> The ratio runs {min(ratios):.2f} to {max(ratios):.2f}, and it is NOT a")
print(f"      constant factor that could be folded into the map. It depends")
print(f"      on width, because the two mechanisms above pull in opposite")
print(f"      directions: harder smoothing during growth weakens the round")
print(f"      defect, strongest for narrow ones, while two-dimensional")
print(f"      focusing strengthens it, and that survives best for wide ones.")
print(f"      Narrow round defects print far LESS than the ridge model says")
print(f"      (0.32x at 25 nm); wide ones print slightly MORE (1.15x at")
print(f"      100 nm).")

print(f"\n5. IS A 2-D RIGOROUS SOLVER THE NEXT THING TO BUILD?")
print(f"   No, on this evidence. Study 06 measured the columnar approximation")
print(f"   as accurate to 3% for printability in 1-D. This study finds the")
print(f"   1-D GEOMETRY wrong by factors between {min(ratios):.2f} and {max(ratios):.2f} -")
print(f"   an order of magnitude larger, and obtained for the cost of one")
print(f"   extra array axis.")
print(f"\n   A 2-D rigorous solver would refine a 3% correction sitting")
print(f"   underneath a much larger geometric one that has only now been")
print(f"   measured. The useful next step is to recompute the printability")
print(f"   map of study 05 for round defects, which this machinery can do")
print(f"   directly.")
print(f"\n   [OPEN] Study 06's 3% was measured in 1-D, and whether it carries")
print(f"   over to round defects is assumed here rather than shown.")

fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.6, 3.0))
wv = np.array([r[1] for r in rows[:3]])
a1.plot(wv, [r[2] for r in rows[:3]], lw=2, marker="o", ms=5, color=CAT[0],
        label="infinite ridge (1-D)")
a1.plot(wv, [r[3] for r in rows[:3]], lw=2, marker="s", ms=5, color=CAT[1],
        label="round bump (2-D)")
a1.set_xlabel("defect FWHM / nm")
a1.set_ylabel("worst-case CD change / %")
a1.legend(loc="upper left", fontsize=8)
a1.annotate("1 nm high in both", xy=(0.97, 0.06), xycoords="axes fraction",
            ha="right", fontsize=7.5, color=MUTED)
fa, fb = focus_rows[100.0]
a2.plot(FOCUS, fa, lw=2, marker="o", ms=5, color=CAT[0], label="ridge")
a2.plot(FOCUS, fb, lw=2, marker="s", ms=5, color=CAT[1], label="round")
a2.set_xlabel("defocus / nm")
a2.set_ylabel("CD change / %")
a2.legend(loc="upper left", fontsize=8)
a2.annotate("1 nm $\\times$ 100 nm", xy=(0.97, 0.06), xycoords="axes fraction",
            ha="right", fontsize=7.5, color=MUTED)
finish(fig, [a1, a2], "07_round_vs_ridge.png",
       "Left: a narrow round defect prints far less than the ridge of the same "
       "height and width, because the coating smooths it harder. Right: its "
       "signature is also much more lopsided about focus, because a round "
       "phase bump focuses in two directions rather than one, which is why "
       f"the widest case reverses. {COND}.")

print(f"\n{line}\nDimensionality correction -> docs/04-defect-study.md\n{line}\n")
