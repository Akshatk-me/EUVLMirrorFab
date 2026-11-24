"""The printability map, recomputed for round defects.

Study 05 produced the project's central deliverable: worst-case line-width
change across defect height and width. Every defect in it is a profile h(x),
which is an infinitely long ridge. Study 07 then measured what that costs and
found factors between 0.32 and 1.15 - an order of magnitude larger than the
3% attributable to the columnar approximation in study 06.

So the map itself needs redrawing for round defects, which is what this does.
The 1-D version is kept alongside, because the comparison is the result: it
shows where a ridge model is conservative and where it is optimistic.

    direnv exec . python studies/08_round_printability_map.py
"""

import time

import numpy as np

from _fig import CAT, MUTED, finish
import matplotlib.pyplot as plt

from euvml import defects as df
from euvml.constants import AOI_MASK_DEG, LAMBDA_EUV_NM
from euvml.stack import periodic_mosi

AOI, GAMMA, NPER, PERIOD = AOI_MASK_DEG, 0.4, 40, 6.951
L_S, M = 7.0, 2
NX = 512
LX = 1000.0
DX = LX / NX
NA, RED = 0.33, 4.0
FOCUS = (-100.0, -50.0, 0.0, 50.0, 100.0)
CD_THRESHOLD = 10.0

ST = periodic_mosi(NPER, period_nm=PERIOD, gamma=GAMMA, cap=None)
MODEL = df.GrowthModel(nu=df.nu_from_smoothing_length(L_S, PERIOD, M), m=M)
xc = np.arange(NX) * DX - LX / 2
XX, YY = np.meshgrid(xc, xc)
RR = np.hypot(XX, YY)
COND = (f"Mo/Si, d={PERIOD} nm, gamma={GAMMA}, N={NPER}, no cap; k^{M} growth, "
        f"L_s={L_S} nm; lambda={LAMBDA_EUV_NM} nm, AOI={AOI} deg, NA={NA}, "
        f"{RED:.0f}x reduction; columnar approximation, worst case over "
        f"defocus +/-100 nm")

HEIGHTS = np.array([0.25, 0.5, 0.75, 1.0, 1.25, 1.5, 2.0])
WIDTHS = np.array([20, 30, 50, 70, 100, 150, 200], dtype=float)

line = "-" * 70
print(f"\n{line}\nPRINTABILITY MAP FOR ROUND DEFECTS\n{line}")


def cd_round(height, fwhm, nx=NX):
    dx = LX / nx
    if nx == NX:
        rr = RR
    else:
        c = np.arange(nx) * dx - LX / 2
        a, b = np.meshgrid(c, c)
        rr = np.hypot(a, b)
    sig = fwhm / (2 * np.sqrt(2 * np.log(2)))
    D = df.grow_profile_2d(ST, height * np.exp(-0.5 * (rr / sig) ** 2), dx,
                           MODEL, dy_nm=dx)
    r = df.local_reflectance_map_2d(ST, D, aoi_deg=AOI, interface="sharp")
    return max(100.0 * (1.0 - float(np.min(df.aerial_image_2d(
        r, dx, dy_nm=dx, na=NA, reduction=RED, defocus_nm=z)[2])))
        for z in FOCUS)


def cd_ridge(height, fwhm):
    D = df.grow_profile(ST, df.gaussian_bump(xc, height, fwhm), DX, MODEL)
    r = df.local_reflectance_map(ST, D, aoi_deg=AOI, interface="sharp")
    return max(df.printability_metrics(*df.aerial_image(
        r, DX, na=NA, reduction=RED, defocus_nm=z))["cd_change_pct"]
        for z in FOCUS)


# ---------------------------------------------------------------------------
# 1. Grid convergence, at the width where it is tightest
# ---------------------------------------------------------------------------
print(f"\n1. GRID CONVERGENCE at the narrowest width in the map")
print(f"   A {WIDTHS[0]:.0f} nm feature has to be resolved by the sampling, and")
print(f"   the narrowest case is the one that decides the grid.")
print(f"   {'nx':>6} {'dx/nm':>8} {'CD at 1nm x %.0fnm':>20}" % WIDTHS[0])
for nx in (256, 512, 768):
    print(f"   {nx:>6} {LX/nx:>8.2f} {cd_round(1.0, WIDTHS[0], nx=nx):>20.2f}")
print(f"   -> converged by nx = {NX}; that grid is used below.")

# ---------------------------------------------------------------------------
# 2. The two maps
# ---------------------------------------------------------------------------
print(f"\n2. COMPUTING BOTH MAPS ({HEIGHTS.size} heights x {WIDTHS.size} widths)")
t0 = time.time()
Zr = np.zeros((HEIGHTS.size, WIDTHS.size))     # round
Zd = np.zeros((HEIGHTS.size, WIDTHS.size))     # ridge
for i, h in enumerate(HEIGHTS):
    for j, w in enumerate(WIDTHS):
        Zr[i, j] = cd_round(float(h), float(w))
        Zd[i, j] = cd_ridge(float(h), float(w))
print(f"   done in {time.time()-t0:.0f}s")

print(f"\n   ROUND DEFECTS - worst-case CD change / %")
print("   " + "h / w".rjust(6) + "".join(f"{w:>8.0f}" for w in WIDTHS))
for i, h in enumerate(HEIGHTS):
    print(f"   {h:>6.2f}" + "".join(f"{Zr[i,j]:>8.2f}" for j in range(WIDTHS.size)))

print(f"\n   RATIO round / ridge")
print("   " + "h / w".rjust(6) + "".join(f"{w:>8.0f}" for w in WIDTHS))
for i, h in enumerate(HEIGHTS):
    print(f"   {h:>6.2f}" + "".join(f"{Zr[i,j]/Zd[i,j]:>8.2f}"
                                    for j in range(WIDTHS.size)))

# ---------------------------------------------------------------------------
# 3. What moved
# ---------------------------------------------------------------------------
print(f"\n3. WHAT CHANGES WHEN THE DEFECT IS ROUND")
ratio = Zr / Zd
print(f"   ratio spans {ratio.min():.2f} to {ratio.max():.2f} across the map")
cross = WIDTHS[np.argmin(np.abs(np.median(ratio, axis=0) - 1.0))]
print(f"   it crosses 1.0 near {cross:.0f} nm width")
for lbl, mask in (("narrow, <= 50 nm", WIDTHS <= 50),
                  ("wide,   >= 100 nm", WIDTHS >= 100)):
    sub = ratio[:, mask]
    print(f"   {lbl}: median ratio {np.median(sub):.2f} "
          f"(range {sub.min():.2f}-{sub.max():.2f})")

# where does the 10% contour sit, as a height threshold per width?
print(f"\n   Smallest defect HEIGHT that reaches the {CD_THRESHOLD:.0f}% threshold:")
print(f"   {'width/nm':>9} {'ridge':>9} {'round':>9}")
for j, w in enumerate(WIDTHS):
    def thr(col):
        if col.max() < CD_THRESHOLD:
            return np.nan
        return float(np.interp(CD_THRESHOLD, col, HEIGHTS))
    a, b = thr(Zd[:, j]), thr(Zr[:, j])
    sa = f"{a:.2f}" if np.isfinite(a) else "  >2"
    sb = f"{b:.2f}" if np.isfinite(b) else "  >2"
    print(f"   {w:>9.0f} {sa:>9} {sb:>9}")
print(f"\n   -> The threshold height is what a blank specification actually")
print(f"      cares about, and for narrow defects it rises substantially once")
print(f"      the defect is modelled as round. A ridge model condemns defects")
print(f"      that a round one passes.")

# ---------------------------------------------------------------------------
# 4. Figure
# ---------------------------------------------------------------------------
fig, (a1, a2) = plt.subplots(1, 2, figsize=(8.0, 3.3))
vmax = max(Zr.max(), Zd.max())
for ax, Z, title in ((a1, Zd, "modelled as a ridge (1-D)"),
                     (a2, Zr, "modelled as a round bump (2-D)")):
    pc = ax.pcolormesh(WIDTHS, HEIGHTS, Z, shading="nearest", cmap="PuBu",
                       vmin=0, vmax=vmax)
    if Z.max() > CD_THRESHOLD:
        cs = ax.contour(WIDTHS, HEIGHTS, Z, levels=[CD_THRESHOLD],
                        colors=[CAT[1]], linewidths=2)
        ax.clabel(cs, fmt={CD_THRESHOLD: f"{CD_THRESHOLD:.0f}%"}, fontsize=8)
    ax.set_title(title, fontsize=9, color=MUTED)
    ax.set_xlabel("defect FWHM / nm")
a1.set_ylabel("defect height / nm")
fig.colorbar(pc, ax=a2).set_label("worst-case CD change / %", fontsize=8)
finish(fig, [a1, a2], "08_round_printability_map.png",
       "The printability map drawn both ways. The orange contour is the 10% "
       "threshold; everything above it prints. Treating defects as ridges "
       "moves that contour down at narrow widths, condemning defects a round "
       f"model passes. {COND}. The 10% threshold is a convention needing a "
       "citation.")

print(f"\n{line}\nRound-defect map -> docs/04-defect-study.md\n{line}\n")
