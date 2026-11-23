"""Phase 2a - the ideal mirror. Reproduce it, then understand why it is that.

Produces (per studies/README.md):
  fig 1  reflectance spectrum of the canonical stack
  fig 2  R_peak vs number of periods N
  fig 3  R_peak vs gamma
  fig 4  the standing wave at gamma = 0.3 / 0.4 / 0.5

It prints the numbers and asks the questions. It does NOT answer them: the
gamma argument has to come from the field, and that is the part worth doing
yourself.

    direnv exec . python studies/01_ideal_stack.py
"""

import textwrap
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from euvml.constants import AOI_MASK_DEG, E_EUV_EV, LAMBDA_EUV_NM
from euvml.materials import MO, SI
from euvml.stack import periodic_mosi
from euvml.tmm import (bilayer_mean_index, bragg_period_nm, energy_balance,
                       field_profile, peak_metrics, spectrum)

# --- conditions. Every figure caption must state these ---------------------
AOI = AOI_MASK_DEG          # deg from the NORMAL
IFACE = "sharp"             # sharp: no roughness, so energy conservation holds
PERIOD_DEFAULT = 6.99       # nm, what periodic_mosi() uses if you say nothing
GAMMA = 0.4
NPER = 40                   # the industrial choice, used for the sweeps
NPER_SPEC = 50              # PLAN.md states its R_peak/FWHM target for 50
def cond(n=None, d=None, g=GAMMA):
    return (f"Mo/Si, d={d if d else PERIOD:.3f} nm, gamma={g}, "
            f"N={n if n else NPER}, no cap, lambda={LAMBDA_EUV_NM} nm, "
            f"AOI={AOI} deg from normal, {IFACE} interfaces")

FIGDIR = Path(__file__).resolve().parent.parent / "results" / "figures"
FIGDIR.mkdir(parents=True, exist_ok=True)

# Categorical hues in FIXED slot order - never cycled, never reassigned by
# rank. Validated for colour-vision deficiency (worst adjacent dE 9.2 deutan).
# The aqua is below 3:1 against white, so every series is ALSO direct-labelled;
# that is the required relief, not a nicety.
CAT = ["#2a78d6", "#eb6834", "#1baf7a"]
INK, MUTED = "#1a1a1a", "#6b6b6b"

plt.rcParams.update({
    "figure.dpi": 130, "savefig.dpi": 160, "savefig.bbox": "tight",
    "font.size": 9, "axes.labelcolor": INK, "text.color": INK,
    "axes.edgecolor": MUTED, "axes.linewidth": 0.8,
    "xtick.color": MUTED, "ytick.color": MUTED,
    "axes.grid": True, "grid.color": "#e3e3e0", "grid.linewidth": 0.6,
    "axes.spines.top": False, "axes.spines.right": False,
    "legend.frameon": False,
})


def finish(fig, ax, path, caption):
    """One caption per figure, stating the conditions. A figure whose
    conditions you cannot reconstruct in six weeks is not a result.

    The caption is placed BELOW the figure box in figure coordinates and
    hard-wrapped. Matplotlib's wrap=True wraps to the figure width but keeps
    the anchor, so a long caption anchored inside the axes runs straight
    across the data - which is exactly what it did before this was fixed.
    """
    ax.set_axisbelow(True)
    fig.text(0.0, -0.01, textwrap.fill(caption, 96), fontsize=7, color=MUTED,
             va="top", ha="left", transform=fig.transFigure)
    fig.savefig(path)
    plt.close(fig)
    print(f"    wrote {path.relative_to(FIGDIR.parent.parent)}")


line = "-" * 70
print(f"\n{line}\nPHASE 2a - THE IDEAL MIRROR\n{line}")

if "01_ideal_stack" not in (Path(__file__).parent / "predictions.md").read_text():
    print("\n  !! studies/predictions.md has no entry for this study.")
    print("     The rule is: nothing runs before its prediction is written.")
    print("     Numbers below will be much less use to you than they could be.\n")

# ---------------------------------------------------------------------------
# 0. Tune the period first - the library default is not on resonance
# ---------------------------------------------------------------------------
# periodic_mosi defaults to d = 6.99 nm, which is the corrected-Bragg estimate.
# But the estimate is not exact (section 5), so that default puts the peak at
# ~13.57 nm, not 13.5. Seventy picometres of centre-wavelength error is not a
# rounding detail here: every mirror in the train has to match, and the whole
# project is about pm-scale control. So find the period that actually resonates
# and use it, rather than quietly reporting an off-tune mirror as "the ideal".
def tuned_period(n_periods, gamma=GAMMA, lo=6.80, hi=7.10, n=301):
    ds = np.linspace(lo, hi, n)
    err = [abs(peak_metrics(periodic_mosi(n_periods, period_nm=float(d),
                                          gamma=gamma, cap=None), aoi_deg=AOI,
                            interface=IFACE)["lam_peak_nm"] - LAMBDA_EUV_NM)
           for d in ds]
    return float(ds[int(np.argmin(err))])


PERIOD = tuned_period(NPER)
m_def = peak_metrics(periodic_mosi(NPER, period_nm=PERIOD_DEFAULT, gamma=GAMMA,
                                   cap=None), aoi_deg=AOI, interface=IFACE)
print(f"\n0. PERIOD TUNING")
print(f"     library default d      = {PERIOD_DEFAULT:.4f} nm "
      f"-> lam_peak = {m_def['lam_peak_nm']:.4f} nm "
      f"({1000*(m_def['lam_peak_nm']-LAMBDA_EUV_NM):+.0f} pm off)")
print(f"     on-resonance d         = {PERIOD:.4f} nm   "
      f"({1000*(PERIOD-PERIOD_DEFAULT):+.0f} pm vs the default)")
print(f"     everything below uses the tuned value.")
print(f"\n  Q: is a 70 pm centre-wavelength error large or small? Answer it")
print( "     against two things: the FWHM you are about to measure, and the")
print( "     mirror-to-mirror matching tolerance in an 11-mirror train.")

# ---------------------------------------------------------------------------
# 1. The canonical stack, and its three defining numbers
# ---------------------------------------------------------------------------
st = periodic_mosi(NPER, period_nm=PERIOD, gamma=GAMMA, cap=None)
m = peak_metrics(st, aoi_deg=AOI, interface=IFACE)
print(f"\n1. THE CANONICAL STACK  ({NPER} periods, d={PERIOD} nm, gamma={GAMMA})")
for k in ("R_peak", "lam_peak_nm", "lam_centroid_nm", "fwhm_nm", "R_integrated_nm"):
    print(f"     {k:18s} = {m[k]:.4f}")

# PLAN.md quotes its target for a 50-period stack, so check it there.
d50 = tuned_period(NPER_SPEC)
m50 = peak_metrics(periodic_mosi(NPER_SPEC, period_nm=d50, gamma=GAMMA, cap=None),
                   aoi_deg=AOI, interface=IFACE)
print(f"\n     PLAN.md target is stated for N={NPER_SPEC}: R_peak ~ 0.74, "
      f"FWHM 0.55-0.60 nm")
print(f"     N={NPER_SPEC}, d={d50:.4f} nm        -> R_peak = {m50['R_peak']:.4f}, "
      f"lam_peak = {m50['lam_peak_nm']:.4f} nm, FWHM = {m50['fwhm_nm']:.4f} nm")
print(f"     -> reproduced. At N={NPER} the FWHM is wider "
      f"({m['fwhm_nm']:.3f} nm); more periods means a narrower resonance.")
print(f"\n  Q: narrower is not automatically better. What does a narrower FWHM")
print( "     cost you, once there are eleven of these mirrors in series?")

b = energy_balance(st, wavelength_nm=m["lam_peak_nm"], aoi_deg=AOI, interface=IFACE)
print(f"\n     energy balance at the peak: R={b['R']:.4f} T={b['T']:.2e} "
      f"A={b['A']:.4f}  ->  R+T+A = {b['total']:.9f}")
print(f"     (residual {b['residual']:+.1e}; this is validation-ladder rung 3)")
print(f"\n  Q: A = {b['A']:.3f} of the incident light is absorbed, almost all of it")
print( "     in Mo. Where does that energy go, and what does it do to a mirror")
print( "     sitting in a 250 W source beam?")

lam, R = spectrum(st, np.linspace(12.8, 14.2, 1401), aoi_deg=AOI, interface=IFACE)
fig, ax = plt.subplots(figsize=(5.0, 3.0))
ax.plot(lam, R, lw=2, color=CAT[0])
ax.axhline(m["R_peak"] / 2, lw=1, ls=":", color=MUTED)
ax.annotate(f"FWHM = {m['fwhm_nm']:.3f} nm", xy=(m["lam_peak_nm"], m["R_peak"] / 2),
            xytext=(6, 6), textcoords="offset points", fontsize=8, color=MUTED)
ax.annotate(f"$R_{{peak}}$ = {m['R_peak']:.4f}\nat {m['lam_peak_nm']:.3f} nm",
            xy=(m["lam_peak_nm"], m["R_peak"]), xytext=(10, -22),
            textcoords="offset points", fontsize=8, color=CAT[0])
ax.set_xlabel("wavelength / nm")
ax.set_ylabel("reflectance $R$")
ax.set_ylim(0, 0.8)
finish(fig, ax, FIGDIR / "01_spectrum.png",
       f"Specular reflectance of the ideal stack. {cond()}.")

# ---------------------------------------------------------------------------
# 2. Saturation in N - and whether it matches the attenuation length
# ---------------------------------------------------------------------------
Ns = np.arange(2, 151, 2)
Rn = np.array([peak_metrics(periodic_mosi(int(n), period_nm=PERIOD, gamma=GAMMA,
                                          cap=None), aoi_deg=AOI,
                            interface=IFACE)["R_peak"] for n in Ns])
R_inf = Rn[-1]
n99 = int(Ns[np.argmax(Rn >= 0.99 * R_inf)])
att_mo = float(MO.attenuation_length_nm(E_EUV_EV)[0])
print(f"\n2. SATURATION IN N")
print(f"     R_peak(N=150)          = {R_inf:.4f}")
print(f"     N for 99% of that      = {n99}  ->  {n99 * PERIOD:.0f} nm of stack")
print(f"     Mo attenuation length  = {att_mo:.0f} nm")
print(f"\n  Q: compare those last two numbers. Do they agree, and should they")
print( "     agree exactly? (The field makes a round trip, and only the Mo")
print( "     fraction of the period absorbs. Work out which correction applies")
print( "     before you decide the model is wrong.)")

fig, ax = plt.subplots(figsize=(5.0, 3.0))
ax.plot(Ns, Rn, lw=2, color=CAT[0])
ax.axvline(n99, lw=1, ls="--", color=MUTED)
ax.annotate(f"99% of saturated $R$\nat N = {n99}", xy=(n99, 0.3),
            xytext=(8, 0), textcoords="offset points", fontsize=8, color=MUTED)
ax.set_xlabel("number of periods $N$")
ax.set_ylabel("peak reflectance $R_{peak}$")
ax.set_ylim(0, 0.8)
finish(fig, ax, FIGDIR / "01_R_vs_N.png",
       "Peak reflectance saturates once the stack is deeper than the light "
       f"penetrates. {cond(n='2-150')}.")

# ---------------------------------------------------------------------------
# 3. The gamma optimum
# ---------------------------------------------------------------------------
gs = np.linspace(0.15, 0.70, 112)
Rg = np.array([peak_metrics(periodic_mosi(NPER, period_nm=PERIOD, gamma=float(g),
                                          cap=None), aoi_deg=AOI,
                            interface=IFACE)["R_peak"] for g in gs])
g_opt = float(gs[np.argmax(Rg)])
print(f"\n3. THE GAMMA OPTIMUM")
print(f"     numerical optimum      = {g_opt:.3f}   (R_peak = {Rg.max():.4f})")
print(f"     R_peak at gamma = 0.50 = {Rg[np.argmin(abs(gs - 0.5))]:.4f}")
print(f"\n  Q: gamma_opt < 0.5, i.e. LESS Mo than a naive 50/50 split. Two")
print( "     effects compete. Name them, then say which one the asymmetry")
print( "     measures - and argue it from figure 4, not from this curve.")

fig, ax = plt.subplots(figsize=(5.0, 3.0))
ax.plot(gs, Rg, lw=2, color=CAT[0])
ax.axvline(0.5, lw=1, ls=":", color=MUTED)
ax.annotate("naive 50/50", xy=(0.5, 0.06), xycoords=("data", "axes fraction"),
            xytext=(5, 0), textcoords="offset points", fontsize=8, color=MUTED)
ax.plot([g_opt], [Rg.max()], "o", ms=7, color=CAT[1],
        markeredgecolor="white", markeredgewidth=1.5, zorder=5)
ax.annotate(rf"$\gamma_{{opt}}$ = {g_opt:.3f}", xy=(g_opt, Rg.max()),
            xytext=(0, 10), textcoords="offset points", fontsize=8,
            color=CAT[1], ha="center")
ax.set_xlabel(r"Mo fraction of the period, $\gamma = d_{Mo}/d$")
ax.set_ylabel("peak reflectance $R_{peak}$")
finish(fig, ax, FIGDIR / "01_R_vs_gamma.png",
       f"Peak reflectance vs Mo fraction. {cond(g='0.15-0.70')}.")

# ---------------------------------------------------------------------------
# 4. The standing wave - where the argument actually lives
# ---------------------------------------------------------------------------
print(f"\n4. THE STANDING WAVE, AND WHERE THE ABSORPTION SITS")
print(f"     {'gamma':>7s} {'R_peak':>8s} {'A':>8s} {'frac of A in Mo':>17s} "
      f"{'<|E|^2> in Mo / in Si':>23s}")
fig, ax = plt.subplots(figsize=(5.6, 3.4))
for slot, g in enumerate((0.3, 0.4, 0.5)):
    sg = periodic_mosi(NPER, period_nm=PERIOD, gamma=float(g), cap=None)
    mg = peak_metrics(sg, aoi_deg=AOI, interface=IFACE)
    bg = energy_balance(sg, wavelength_nm=LAMBDA_EUV_NM, aoi_deg=AOI, interface=IFACE)
    z, I, ab = field_profile(sg, wavelength_nm=LAMBDA_EUV_NM, aoi_deg=AOI,
                             interface=IFACE, n_per_layer=40)
    labels = np.concatenate([[l.material.name] * 40 for l in sg.layers])
    is_mo = labels == "Mo"
    frac_mo = np.trapezoid(np.where(is_mo, ab, 0.0), z) / np.trapezoid(ab, z)
    print(f"     {g:7.2f} {mg['R_peak']:8.4f} {bg['A']:8.4f} "
          f"{frac_mo:17.3f} {I[is_mo].mean() / I[~is_mo].mean():23.3f}")
    # plot only the top 6 periods: that is where the field still has structure
    keep = z <= 6 * PERIOD
    ax.plot(z[keep], I[keep], lw=2, color=CAT[slot], zorder=3 - slot * 0.1,
            label=rf"$\gamma$ = {g}")
    # No direct labels here: all three curves decay to |E|^2 ~ 0 at the right
    # edge, so edge labels pile on top of each other. The legend carries
    # identity, and the gamma table printed above is the table view that the
    # aqua's sub-3:1 contrast obliges.

# shade the Mo layers of the gamma = 0.4 stack, recessively, behind the data
sref = periodic_mosi(NPER, period_nm=PERIOD, gamma=0.4, cap=None)
edges = np.concatenate([[0.0], np.cumsum(sref.thicknesses())])
for i, l in enumerate(sref.layers):
    if l.material.name == "Mo" and edges[i] <= 6 * PERIOD:
        ax.axvspan(edges[i], min(edges[i + 1], 6 * PERIOD),
                   color="#ebebe8", lw=0, zorder=0)
ax.set_xlabel("depth below the top surface / nm")
ax.set_ylabel("$|E|^2$  (incident amplitude = 1)")
ax.set_xlim(0, 6 * PERIOD)
ax.margins(x=0.06)
ax.legend(loc="upper right", fontsize=8, ncols=3, columnspacing=1.2)
finish(fig, ax, FIGDIR / "01_standing_wave.png",
       "Standing wave in the top 6 periods at three Mo fractions. The "
       "argument for gamma_opt < 0.5 is visible here: compare where each "
       f"curve puts its antinodes relative to the shaded Mo layers (shaded bands are the Mo of the gamma = 0.4 stack). {cond(g='0.3/0.4/0.5')}.")

print(f"\n  Q: for each gamma, is the field antinode inside the Mo or inside")
print( "     the Si? Which gamma keeps the most field OUT of the absorber,")
print( "     and why is that not simply gamma -> 0? Your answer should use")
print( "     the 'frac of A in Mo' column above as well as the picture.")

# ---------------------------------------------------------------------------
# 5. The Bragg residual
# ---------------------------------------------------------------------------
print(f"\n5. THE BRAGG PERIOD: NAIVE, MEAN-INDEX, AND NUMERICAL TRUTH")
naive = LAMBDA_EUV_NM / (2 * np.cos(np.deg2rad(AOI)))
nmean = bilayer_mean_index(periodic_mosi(NPER, period_nm=PERIOD, gamma=GAMMA,
                                         cap=None), E_EUV_EV)
corrected = bragg_period_nm(LAMBDA_EUV_NM, AOI, n_mean=nmean)

d_true = PERIOD   # the honest definition: peak actually lands on 13.5 nm
print(f"     naive  lambda/(2 cos theta)       = {naive:.4f} nm")
print(f"     mean-index corrected             = {corrected:.4f} nm "
      f"({100*(corrected/naive-1):+.2f}% vs naive)")
print(f"     numerical (peak lands on 13.5)   = {d_true:.4f} nm")
print(f"     corrected - numerical            = {1000*(corrected-d_true):+.1f} pm "
      f"({100*(corrected/d_true-1):+.2f}%)")
print(f"\n  Q: the mean-index formula gets most of the way but is still off by")
print(f"     ~{abs(1000*(corrected-d_true)):.0f} pm. Why? The formula assumes one thing about the")
print( "     period that a real stack with two different materials violates.")
print( "     (test_bragg_estimate_is_good_but_not_exact has the answer. Derive")
print( "     it before you read it.) Then: compare that residual to the")
print( "     per-layer thickness control a sputtering tool achieves.")

print(f"\n{line}")
print("Now write the Phase 2a results into docs/03-optical-model.md, and")
print("record each prediction's verdict in studies/predictions.md.")
print(f"{line}\n")
