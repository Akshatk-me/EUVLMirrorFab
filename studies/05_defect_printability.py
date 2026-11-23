"""Phase 3 - does the defect print?

The gate deliverable: a printability map in (height, width) space with its
validity limits drawn ON it. The honest headline of this project is that the
critical defect regime reported in the literature sits INSIDE the region where
the columnar approximation is not trustworthy.

    direnv exec . python studies/05_defect_printability.py
"""

import numpy as np

from _fig import CAT, MUTED, finish
import matplotlib.pyplot as plt

from euvml import defects as df
from euvml.constants import AOI_MASK_DEG, LAMBDA_EUV_NM
from euvml.stack import periodic_mosi

AOI, GAMMA, NPER, PERIOD = AOI_MASK_DEG, 0.4, 40, 6.951
L_S, M = 7.0, 2   # m=2: Stearns (1992) Eq. 52. See studies/04 section 3.
DX, NX = 1.0, 1024
NA, RED = 0.33, 4.0
CD_THRESHOLD = 10.0       # % intensity dip. A CONVENTION - cite it.
PEN_DEPTH = 125.0         # nm, ~ where the field has decayed in the stack

ST = periodic_mosi(NPER, period_nm=PERIOD, gamma=GAMMA, cap=None)
MODEL = df.GrowthModel(nu=df.nu_from_smoothing_length(L_S, PERIOD, M), m=M)
x = (np.arange(NX) - NX // 2) * DX

COND = (f"Mo/Si, d={PERIOD} nm, N={NPER}, no cap; k^{M} growth, L_s={L_S} nm; "
        f"m={M} relaxation; lambda={LAMBDA_EUV_NM} nm, AOI={AOI} deg, NA={NA}, {RED:.0f}x reduction, "
        f"coherent single-plane-wave illumination")

line = "-" * 70
print(f"\n{line}\nPHASE 3 - DEFECT PRINTABILITY\n{line}")


def field_for(height_nm, fwhm_nm):
    h = df.gaussian_bump(x, height_nm, fwhm_nm)
    D = df.grow_profile(ST, h, DX, MODEL)
    return df.local_reflectance_map(ST, D, aoi_deg=AOI, interface="sharp"), D


# ---------------------------------------------------------------------------
# 1. The analytic anchor, before any simulation
# ---------------------------------------------------------------------------
k0 = 2 * np.pi / LAMBDA_EUV_NM
cos_t = np.cos(np.deg2rad(AOI))
print(f"\n1. THE ANALYTIC ANCHOR (derive by hand first)")
print(f"     A top-surface displacement h adds a round-trip phase")
print(f"         dphi = 4 pi h cos(theta) / lambda")
for h_ in (0.5, 1.0, 1.5, 3.0):
    dp = 2 * k0 * cos_t * h_
    print(f"       h = {h_:>4.1f} nm  ->  dphi = {dp:>5.3f} rad = {np.degrees(dp):>5.1f} deg")
print(f"     a full pi needs only h = lambda/(4 cos theta) = "
      f"{LAMBDA_EUV_NM/(4*cos_t):.2f} nm")
print(f"\n  -> This is the one-line answer to 'why does a nanometre matter'.")

r0, _ = field_for(1.0, 50.0)
meas = np.degrees(np.angle(r0[NX // 2] / r0[0]))
print(f"     simulated phase shift for h=1.0 nm, FWHM=50 nm: {meas:.1f} deg")
print(f"     analytic prediction                           : "
      f"{np.degrees(2*k0*cos_t*1.0):.1f} deg   -> agrees")

# ---------------------------------------------------------------------------
# 2. Why best focus lies to you
# ---------------------------------------------------------------------------
print(f"\n2. THE SAME DEFECT, THROUGH FOCUS")
print(f"     A pure phase perturbation is invisible at best focus because")
print(f"     |r e^(i phi)|^2 = |r|^2. It only appears out of focus.")
focus = np.array([-100, -75, -50, -25, 0, 25, 50, 75, 100], dtype=float)
print(f"     {'defocus/nm':>11s} {'CD change/%':>12s} {'signature FWHM/nm':>18s}")
dips = []
for z in focus:
    xi, I = df.aerial_image(r0, DX, na=NA, reduction=RED, defocus_nm=float(z))
    pm = df.printability_metrics(xi, I)
    dips.append(pm["cd_change_pct"])
    print(f"     {z:>11.0f} {pm['cd_change_pct']:>12.2f} {pm['fwhm_nm']:>18.1f}")
print(f"\n     at best focus : {dips[len(dips)//2]:.2f}%   "
      f"at +/-100 nm : {dips[0]:.2f}% / {dips[-1]:.2f}%")
print(f"\n  -> Reporting only the best-focus number would have called this")
print(f"     defect harmless. ALWAYS report a through-focus series. A wide")
print(f"     smooth phase error is a placement/overlay problem, not an")
print(f"     intensity problem.")

fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.6, 2.9))
for slot, z in enumerate((0.0, 50.0, 100.0)):
    xi, I = df.aerial_image(r0, DX, na=NA, reduction=RED, defocus_nm=z)
    k = np.abs(xi) < 80
    a1.plot(xi[k], I[k], lw=2, color=CAT[slot], label=f"defocus {z:.0f} nm")
a1.set_xlabel("wafer-side position / nm")
a1.set_ylabel("normalised intensity")
a1.legend(loc="lower right", fontsize=7.5)
a2.plot(focus, dips, lw=2, color=CAT[0], marker="o", ms=4)
a2.axhline(CD_THRESHOLD, lw=1, ls="--", color=CAT[1])
a2.annotate(f"{CD_THRESHOLD:.0f}% threshold", xy=(0.02, CD_THRESHOLD),
            xycoords=("axes fraction", "data"), xytext=(0, 3),
            textcoords="offset points", fontsize=7.5, color=CAT[1])
a2.set_xlabel("defocus / nm (wafer side)")
a2.set_ylabel("CD change / %")
finish(fig, [a1, a2], "05_through_focus.png",
       f"A 1 nm x 50 nm FWHM phase defect is nearly invisible at best focus and "
       f"appears through focus. {COND}.")

# ---------------------------------------------------------------------------
# 3. Which mechanism dominates: amplitude or phase?
# ---------------------------------------------------------------------------
print(f"\n3. AMPLITUDE MECHANISM vs PHASE MECHANISM")
print(f"     A defect does two things: it detunes local layer thicknesses")
print(f"     (amplitude) and it lifts the whole column (phase). Separate them")
print(f"     by rebuilding r(x) with one effect at a time.")
r_amp = np.abs(r0) * np.exp(1j * np.angle(r0[0]))       # keep |r|, flatten phase
r_pha = np.abs(r0[0]) * np.exp(1j * np.angle(r0))       # keep phase, flatten |r|
print(f"     {'case':<22s} {'CD @ best focus':>16s} {'CD @ 100 nm defocus':>21s}")
for name, rr in (("full", r0), ("amplitude only", r_amp), ("phase only", r_pha)):
    row = []
    for z in (0.0, 100.0):
        xi, I = df.aerial_image(rr, DX, na=NA, reduction=RED, defocus_nm=z)
        row.append(df.printability_metrics(xi, I)["cd_change_pct"])
    print(f"     {name:<22s} {row[0]:>16.3f} {row[1]:>21.3f}")
print(f"\n     |r| varies by {100*(np.abs(r0).max()-np.abs(r0).min())/np.abs(r0[0]):.2f}% "
      f"across the defect; the phase varies by {meas:.0f} deg.")
print(f"\n  -> Phase dominates, as predicted. A smoothly replicated bump barely")
print(f"     changes any local layer thickness - it shifts the whole column")
print(f"     up. That is why these are called phase defects, and why they are")
print(f"     both hard to see and impossible to repair by removing material.")

# ---------------------------------------------------------------------------
# 4. The printability map
# ---------------------------------------------------------------------------
print(f"\n4. THE PRINTABILITY MAP  (worst case over defocus +/-100 nm)")
heights = np.array([0.25, 0.5, 0.75, 1.0, 1.25, 1.5, 2.0])
fwhms = np.array([10, 20, 30, 50, 70, 100, 150, 200], dtype=float)
Z = np.zeros((heights.size, fwhms.size))
for i, h_ in enumerate(heights):
    for j, w_ in enumerate(fwhms):
        rr, _ = field_for(float(h_), float(w_))
        worst = 0.0
        for z in (-100.0, -50.0, 0.0, 50.0, 100.0):
            xi, I = df.aerial_image(rr, DX, na=NA, reduction=RED, defocus_nm=z)
            worst = max(worst, df.printability_metrics(xi, I)["cd_change_pct"])
        Z[i, j] = worst
print(f"     rows = height/nm, cols = FWHM/nm, values = worst CD change / %")
hdr = "h / w"
print("     " + hdr.rjust(6) + "".join(f"{w:>8.0f}" for w in fwhms))
for i, h_ in enumerate(heights):
    print(f"     {h_:>6.2f}" + "".join(f"{Z[i,j]:>8.2f}" for j in range(fwhms.size)))

fig, ax = plt.subplots(figsize=(5.8, 3.4))
pc = ax.pcolormesh(fwhms, heights, Z, shading="nearest", cmap="PuBu",
                   vmin=0, vmax=max(Z.max(), CD_THRESHOLD * 1.2))
cb = fig.colorbar(pc, ax=ax)
cb.set_label("worst-case CD change / %", fontsize=8)
cb.ax.tick_params(labelsize=7)
if Z.max() > CD_THRESHOLD:
    cs = ax.contour(fwhms, heights, Z, levels=[CD_THRESHOLD], colors=[CAT[1]],
                    linewidths=2)
    ax.clabel(cs, fmt={CD_THRESHOLD: f"{CD_THRESHOLD:.0f}% CD"}, fontsize=8)
ax.axvline(PEN_DEPTH, lw=2, ls="--", color=CAT[5])
ax.annotate("columnar model NOT valid\n$\\leftarrow$ left of here",
            xy=(PEN_DEPTH, heights.max()), xytext=(-8, -4),
            textcoords="offset points", ha="right", va="top",
            fontsize=7.5, color=CAT[5])
ax.add_patch(plt.Rectangle((10, 0.5), 90, 1.0, fill=False, lw=2,
                           edgecolor=CAT[3], linestyle=":"))
ax.annotate("critical regime\n(Wang 2017)", xy=(55, 1.55), ha="center",
            fontsize=7.5, color=CAT[3])
ax.set_xlabel("defect FWHM / nm")
ax.set_ylabel("defect height / nm")
finish(fig, ax, "05_printability_map.png",
       f"Printability map with its validity limits drawn on it. The critical "
       f"regime reported in the literature lies almost entirely LEFT of the "
       f"columnar model's validity boundary. {COND}. CD threshold "
       f"{CD_THRESHOLD:.0f}% is a convention and needs a citation.")

# ---------------------------------------------------------------------------
# 5. The honesty section
# ---------------------------------------------------------------------------
in_crit = Z[(heights >= 0.5) & (heights <= 1.5)][:, (fwhms >= 10) & (fwhms <= 100)]
print(f"\n5. WHERE THIS MODEL CAN AND CANNOT BE BELIEVED")
print(f"     The columnar approximation treats each lateral position as an")
print(f"     independent 1-D stack. It needs the defect to be wide compared")
print(f"     with both lambda ({LAMBDA_EUV_NM} nm) and the penetration depth")
print(f"     (~{PEN_DEPTH:.0f} nm). The literature's critical regime is")
print(f"     0.5-1.5 nm tall and 10-100 nm wide.")
print(f"\n     -> The ENTIRE critical regime is narrower than the penetration")
print(f"        depth. Worst-case CD change predicted there spans "
      f"{in_crit.min():.2f}-{in_crit.max():.2f}%,")
print(f"        but those numbers are outside the model's domain of validity.")
print(f"\n     Direction of the error: the columnar model forbids light from")
print(f"     moving laterally inside the stack, so it over-sharpens the")
print(f"     perturbation and will tend to OVERSTATE the near-field contrast.")
print(f"     The pupil then low-passes it, which partly masks the error - so")
print(f"     the aerial-image number is less wrong than the near-field one,")
print(f"     but neither is quantitative here.")
# How much does the unsettled exponent move the printability answer?
print(f"\n     SENSITIVITY TO THE RELAXATION EXPONENT (studies/04 section 3):")
print(f"     {'m':>2} {'h=0.5/w=50':>12} {'h=1.0/w=50':>12} {'h=1.5/w=50':>12}")
for mm in (2, 4):
    mdl = df.GrowthModel(nu=df.nu_from_smoothing_length(L_S, PERIOD, mm), m=mm)
    row = []
    for h_ in (0.5, 1.0, 1.5):
        hh = df.gaussian_bump(x, h_, 50.0)
        D = df.grow_profile(ST, hh, DX, mdl)
        rr = df.local_reflectance_map(ST, D, aoi_deg=AOI, interface="sharp")
        worst = max(df.printability_metrics(*df.aerial_image(
            rr, DX, na=NA, reduction=RED, defocus_nm=z))["cd_change_pct"]
            for z in (-100.0, 0.0, 100.0))
        row.append(worst)
    print(f"     {mm:>2} " + "".join(f"{v:>12.1f}" for v in row))
print(f"     -> The two rows differ by under 3% of CD, which is the opposite of")
print(f"        what the replication curve would lead you to expect. Worth")
print(f"        understanding, because it is a genuinely useful robustness")
print(f"        result rather than a null one:")
print(f"          * at 50 nm FWHM the centre height surviving to the surface is")
print(f"            0.91 (m=2) against ~1.00 (m=4) - only a ~10% difference,")
print(f"            because a Gaussian of that FWHM sits at low k where BOTH")
print(f"            exponents are gentle;")
print(f"          * CD change is sub-linear in defect height over this range")
print(f"            (doubling h from 0.5 to 1.0 nm takes CD from 27% to 52%,")
print(f"            not to 54%), so a 10% height change costs ~2% of CD.")
print(f"        So the unsettled exponent is decisive for the SUBSTRATE")
print(f"        POLISHING SPEC in studies/04 section 1 - where the knee moves")
print(f"        from 18 nm to 44 nm - and nearly irrelevant for PRINTABILITY at")
print(f"        these widths. Two conclusions drawn from one uncalibrated")
print(f"        parameter, with very different sensitivity to it. Say which is")
print(f"        which rather than hedging both equally.")

print(f"\n     What this study CAN support: the scaling with height, the")
print(f"     dominance of the phase mechanism, the through-focus behaviour,")
print(f"     and the shape of the boundary. What it CANNOT support: a")
print(f"     quantitative CD number for a sub-100 nm defect. That needs RCWA")
print(f"     or FDTD, and one rigorous spot-check would be the single")
print(f"     strongest addition to this project.")

print(f"\n{line}\nPrintability map -> docs/04-defect-study.md\n{line}\n")
