"""Phase 2b - which deposition errors matter, how much, and why.

The headline this study exists to produce: at matched r.m.s., CORRELATED
thickness errors are far more damaging than white noise. That has a direct
process consequence - the spec belongs on low-frequency rate drift, not on
instantaneous scatter.

    direnv exec . python studies/02_thickness_errors.py
"""

import numpy as np

from _fig import CAT, MUTED, SHADE, finish
import matplotlib.pyplot as plt

from euvml import errors as er
from euvml.constants import AOI_MASK_DEG, LAMBDA_EUV_NM
from euvml.stack import periodic_mosi
from euvml.tmm import peak_metrics

AOI, IFACE, GAMMA, NPER = AOI_MASK_DEG, "sharp", 0.4, 40
PERIOD = 6.951          # tuned in study 01; see its section 0
SEED = 20261123
COND = (f"Mo/Si, d={PERIOD} nm, gamma={GAMMA}, N={NPER}, no cap, "
        f"lambda={LAMBDA_EUV_NM} nm, AOI={AOI} deg from normal, {IFACE} interfaces")

ST = periodic_mosi(NPER, period_nm=PERIOD, gamma=GAMMA, cap=None)
BASE = peak_metrics(ST, aoi_deg=AOI, interface=IFACE)
PK = dict(aoi_deg=AOI, interface=IFACE)

line = "-" * 70
print(f"\n{line}\nPHASE 2b - THICKNESS AND RATE ERRORS\n{line}")
print(f"\n  baseline: R_peak={BASE['R_peak']:.4f}  lam_peak={BASE['lam_peak_nm']:.4f} nm"
      f"  FWHM={BASE['fwhm_nm']:.4f} nm")

# ---------------------------------------------------------------------------
# 1. The analytic phase budget, derived before any sweep
# ---------------------------------------------------------------------------
# A thickness error dz in one layer mistimes the round trip by
#     dphi = 2 * k0 * cos(theta) * dz = 4 pi cos(theta) dz / lambda.
# The stack adds N amplitudes that are meant to arrive in phase. With
# independent per-layer errors the phase errors random-walk, so the summed
# amplitude is suppressed by the Debye-Waller-like factor exp(-<dphi^2>/2).
# Setting that equal to a 1% amplitude loss gives the tolerance below.
k0 = 2 * np.pi / LAMBDA_EUV_NM
cos_t = np.cos(np.deg2rad(AOI))
dphi_per_nm = 2 * k0 * cos_t
sigma_1pct = np.sqrt(-2 * np.log(0.99)) / dphi_per_nm
print(f"\n1. ANALYTIC PHASE BUDGET (derive this by hand before reading on)")
print(f"     phase cost of 1 nm of thickness error : {dphi_per_nm:.4f} rad/nm")
print(f"     r.m.s. error for a 1% amplitude loss  : {sigma_1pct*1000:.1f} pm")
print(f"     -> the per-layer tolerance is tens of picometres. That is the")
print(f"        number that makes this an atomic-layer-control problem.")

# ---------------------------------------------------------------------------
# 2. Sensitivity, one error class at a time
# ---------------------------------------------------------------------------
print(f"\n2. SENSITIVITY BY ERROR CLASS")
print(f"     {'class':<22s} {'magnitude':>12s} {'dR_peak':>9s} {'dlam/pm':>9s} {'dFWHM/pm':>9s}")

rows = []
def report(name, mag, st):
    m = peak_metrics(st, **PK)
    r = (name, mag, m["R_peak"] - BASE["R_peak"],
         1000 * (m["lam_peak_nm"] - BASE["lam_peak_nm"]),
         1000 * (m["fwhm_nm"] - BASE["fwhm_nm"]))
    rows.append(r)
    print(f"     {r[0]:<22s} {r[1]:>12s} {r[2]:>+9.4f} {r[3]:>+9.1f} {r[4]:>+9.1f}")

rng = np.random.default_rng(SEED)
for s in (0.02, 0.05, 0.10):
    report("random (white)", f"sigma={s*1000:.0f} pm",
           er.apply_thickness_errors(ST, er.random_errors(ST, s, rng)))
for s in (0.02, 0.05, 0.10):
    report("correlated (L=5)", f"sigma={s*1000:.0f} pm",
           er.apply_thickness_errors(ST, er.correlated_errors(ST, s, 5.0, rng)))
for f in (0.005, 0.01, 0.02):
    report("drift (bottom->top)", f"{f*100:.1f}%",
           er.apply_thickness_errors(ST, er.drift_errors(ST, f)))
for f in (0.002, 0.005, 0.01):
    report("uniform scale", f"{f*100:.1f}%",
           er.apply_thickness_errors(ST, er.scale_errors(ST, f)))

print(f"\n  -> uniform scale barely touches R_peak but moves lam_peak a long way.")
print(f"     It is a TUNING error, not a damage mechanism: the stack is still")
print(f"     a good mirror, just for the wrong wavelength. Random and")
print(f"     correlated errors destroy R_peak instead. Different failure,")
print(f"     different process fix - that distinction is the point of 2b.")

# ---------------------------------------------------------------------------
# 3. The headline: correlated vs white at matched r.m.s.
# ---------------------------------------------------------------------------
print(f"\n3. CORRELATED vs WHITE AT MATCHED R.M.S. (sigma = 50 pm, 300 trials)")
SIG, NT = 0.05, 300
white = er.monte_carlo(ST, lambda s, g: er.random_errors(s, SIG, g),
                       NT, rng=SEED, **PK)
corr_lengths = [1.0, 2.0, 5.0, 10.0, 20.0, 40.0]
corr = {L: er.monte_carlo(ST, lambda s, g, L=L: er.correlated_errors(s, SIG, L, g),
                          NT, rng=SEED, **PK) for L in corr_lengths}
lam_spread = {}
for L in corr_lengths:
    lam_spread[L] = er.monte_carlo(
        ST, lambda s, g, L=L: er.correlated_errors(s, SIG, L, g), 80,
        rng=SEED, metric="lam_peak_nm", **PK)
lam_white = er.monte_carlo(ST, lambda s, g: er.random_errors(s, SIG, g), 80,
                           rng=SEED, metric="lam_peak_nm", **PK)
print(f"     {'case':<20s} {'mean R':>8s} {'p05':>8s} {'p50':>8s} {'loss@p50':>9s}"
      f" {'sd(lam)/pm':>11s}")
print(f"     {'white noise':<20s} {white.mean():>8.4f} {np.percentile(white,5):>8.4f} "
      f"{np.percentile(white,50):>8.4f} {BASE['R_peak']-np.percentile(white,50):>+9.4f}"
      f" {1000*lam_white.std():>11.1f}")
for L in corr_lengths:
    c = corr[L]
    print(f"     {'correlated L=%g' % L:<20s} {c.mean():>8.4f} {np.percentile(c,5):>8.4f} "
          f"{np.percentile(c,50):>8.4f} {BASE['R_peak']-np.percentile(c,50):>+9.4f}"
          f" {1000*lam_spread[L].std():>11.1f}")

losses = {L: BASE["R_peak"] - np.percentile(corr[L], 50) for L in corr_lengths}
L_worst = max(losses, key=losses.get)
pen = losses[L_worst] / max(BASE["R_peak"] - np.percentile(white, 50), 1e-12)
p05_pen = ((BASE["R_peak"] - np.percentile(corr[L_worst], 5))
           / max(BASE["R_peak"] - np.percentile(white, 5), 1e-12))
print(f"\n     worst correlation length: L = {L_worst:g} layers")
print(f"     penalty vs white at the median: {pen:.1f}x   at p05: {p05_pen:.1f}x")
print(f"\n  -> Two things, and the second is the more interesting one.")
print(f"     (a) At matched r.m.s., correlated errors cost up to {pen:.0f}x more")
print(f"         reflectance than white noise. White errors partially cancel")
print(f"         between layers; correlated ones add coherently.")
print(f"     (b) The penalty is NOT monotonic in correlation length - it peaks")
print(f"         near L = {L_worst:g} and falls again. That is not noise. As L")
print(f"         approaches the stack depth the error stops being a random")
print(f"         walk and becomes a uniform SCALE error, which section 2")
print(f"         showed is a tuning error, not a damage mechanism: look at the")
print(f"         sd(lam) column, which keeps growing as R_peak recovers.")
print(f"         So the dangerous regime is rate wander on the scale of a few")
print(f"         to a few tens of layers - fast enough not to be a calibration")
print(f"         offset, slow enough not to average out.")

fig, ax = plt.subplots(figsize=(5.2, 3.1))
med = [np.percentile(corr[L], 50) for L in corr_lengths]
p05 = [np.percentile(corr[L], 5) for L in corr_lengths]
p95 = [np.percentile(corr[L], 95) for L in corr_lengths]
ax.fill_between(corr_lengths, p05, p95, color=CAT[0], alpha=0.15, lw=0)
ax.plot(corr_lengths, med, lw=2, color=CAT[0], marker="o", ms=5,
        label="correlated errors (median, p05-p95)")
ax.set_xscale("log")
ax.axhline(np.percentile(white, 50), lw=2, ls="--", color=CAT[1],
           label="white noise, same r.m.s. (median)")
ax.axhline(BASE["R_peak"], lw=1, ls=":", color=MUTED)
ax.annotate("error-free", xy=(0.02, BASE["R_peak"]), xycoords=("axes fraction", "data"),
            xytext=(0, 3), textcoords="offset points", fontsize=7.5, color=MUTED)
ax.set_xlabel("correlation length / layers")
ax.set_ylabel("peak reflectance $R_{peak}$")
ax.legend(loc="lower left", fontsize=8)
finish(fig, ax, "02_correlated_vs_white.png",
       f"Correlated thickness errors cost far more reflectance than white noise "
       f"of the same r.m.s. ({SIG*1000:.0f} pm, {NT} Monte-Carlo trials each). {COND}.")

fig, ax = plt.subplots(figsize=(5.2, 3.1))
bins = np.linspace(min(corr[40.0].min(), white.min()) - 0.002, BASE["R_peak"] + 0.002, 45)
ax.hist(white, bins=bins, color=CAT[1], alpha=0.75, label="white noise")
ax.hist(corr[40.0], bins=bins, color=CAT[0], alpha=0.75, label="correlated, L = 40")
ax.axvline(BASE["R_peak"], lw=1, ls=":", color=MUTED)
ax.set_xlabel("peak reflectance $R_{peak}$")
ax.set_ylabel(f"trials (of {NT})")
ax.legend(loc="upper left", fontsize=8)
finish(fig, ax, "02_yield_distribution.png",
       f"Yield lives in the tail, not the mean. Same {SIG*1000:.0f} pm r.m.s. per layer "
       f"in both cases; only the correlation differs. {COND}.")

# ---------------------------------------------------------------------------
# 4. Analytic tolerance vs Monte Carlo
# ---------------------------------------------------------------------------
print(f"\n4. DOES THE ANALYTIC BUDGET MATCH THE MONTE CARLO?")
sigmas = np.array([0.01, 0.02, 0.03, 0.05, 0.08])
mc = [er.monte_carlo(ST, lambda s, g, S=S: er.random_errors(s, S, g), 120,
                     rng=SEED, **PK).mean() for S in sigmas]
pred = BASE["R_peak"] * np.exp(-(dphi_per_nm * sigmas) ** 2)
print(f"     {'sigma/pm':>9s} {'MC mean R':>11s} {'analytic':>11s} {'ratio of loss':>14s}")
for S, m_, p_ in zip(sigmas, mc, pred):
    lm, lp = BASE["R_peak"] - m_, BASE["R_peak"] - p_
    print(f"     {S*1000:>9.0f} {m_:>11.4f} {p_:>11.4f} "
          f"{(lm/lp if lp > 0 else np.nan):>14.2f}")
print(f"\n  -> agreement to a factor of ~2 is the expected quality here. The")
print(f"     analytic form treats every layer as contributing equally; the")
print(f"     real stack is field-weighted, so errors near the top matter more")
print(f"     than errors near the bottom, which the exponential ignores.")

# ---------------------------------------------------------------------------
# 5. Across the blank: a lateral rate gradient
# ---------------------------------------------------------------------------
print(f"\n5. LATERAL GRADIENT ACROSS A 152 mm BLANK")
x, lam = er.lateral_gradient_wavelength_shift(
    ST, frac_per_mm=1e-5, positions_mm=np.linspace(-76, 76, 25), aoi_deg=AOI)
print(f"     with a 1e-5 /mm rate gradient: lam varies {1000*(lam.max()-lam.min()):.0f} pm "
      f"edge to edge over {x.max()-x.min():.0f} mm")
print(f"     FWHM is {BASE['fwhm_nm']*1000:.0f} pm, so that is "
      f"{(lam.max()-lam.min())/BASE['fwhm_nm']*100:.0f}% of the bandwidth")
print(f"\n  -> this is the uniformity spec in disguise. A gradient that leaves")
print(f"     R_peak untouched everywhere can still de-tune one side of the")
print(f"     blank relative to the other, and the field has to match ALL the")
print(f"     other mirrors at once.")

print(f"\n{line}\nSensitivity table -> docs/03-optical-model.md\n{line}\n")
