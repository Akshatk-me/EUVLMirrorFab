"""Phase 2c - interface imperfection: three models that are not interchangeable.

Roughness, graded interdiffusion and an explicit silicide interlayer all
"widen the interface". They are different physics and they do different things
to the mirror. This study pins down where they diverge, models the measured
Mo-on-Si / Si-on-Mo asymmetry, and finds the B4C barrier break-even thickness.

    direnv exec . python studies/03_interfaces.py
"""

import numpy as np

from _fig import CAT, MUTED, finish
import matplotlib.pyplot as plt

from euvml.constants import AOI_MASK_DEG, LAMBDA_EUV_NM
from euvml.stack import periodic_mosi, with_interdiffusion
from euvml.tmm import energy_balance, peak_metrics

AOI, GAMMA, NPER, PERIOD = AOI_MASK_DEG, 0.4, 40, 6.951
PK = dict(aoi_deg=AOI)
COND = (f"Mo/Si, d={PERIOD} nm, gamma={GAMMA}, N={NPER}, no cap, "
        f"lambda={LAMBDA_EUV_NM} nm, AOI={AOI} deg from normal")

T_BLOCK = 0.6   # B4C thickness that fully blocks interdiffusion (ASSUMED), nm
SIGMA0 = 0.5    # interface width with no barrier (ASSUMED), nm

ST = periodic_mosi(NPER, period_nm=PERIOD, gamma=GAMMA, cap=None)
BASE = peak_metrics(ST, interface="sharp", **PK)

line = "-" * 70
print(f"\n{line}\nPHASE 2c - INTERFACES\n{line}")
print(f"\n  sharp-interface baseline: R_peak = {BASE['R_peak']:.4f}")

# ---------------------------------------------------------------------------
# 1. Three models at matched width
# ---------------------------------------------------------------------------
print(f"\n1. THREE MODELS OF 'INTERFACE WIDTH', AT MATCHED WIDTH")
print(f"     {'width/nm':>9s} {'Nevot-Croce':>12s} {'Debye-Waller':>13s} "
      f"{'MoSi2 layer':>12s} {'NC-silicide':>12s}")
widths = np.array([0.0, 0.2, 0.4, 0.6, 0.8, 1.0, 1.2])
nc, dw, sil = [], [], []
for w in widths:
    s_r = periodic_mosi(NPER, period_nm=PERIOD, gamma=GAMMA, cap=None, sigma_nm=float(w))
    nc.append(peak_metrics(s_r, interface="nevot-croce", **PK)["R_peak"])
    dw.append(peak_metrics(s_r, interface="debye-waller", **PK)["R_peak"])
    s_s = with_interdiffusion(ST, float(w), float(w)) if w > 0 else ST
    sil.append(peak_metrics(s_s, interface="sharp", **PK)["R_peak"])
    print(f"     {w:>9.1f} {nc[-1]:>12.4f} {dw[-1]:>13.4f} {sil[-1]:>12.4f} "
          f"{nc[-1]-sil[-1]:>+12.4f}")
nc, dw, sil = map(np.array, (nc, dw, sil))

print(f"\n  -> They are NOT interchangeable, and the gap grows with width.")
print(f"     At 1.0 nm the roughness models and the explicit silicide differ")
print(f"     by {abs(nc[-2]-sil[-2]):.3f} in R_peak - comparable to the entire error")
print(f"     budget from study 02. Which one is right depends on the physics:")
print(f"       Nevot-Croce  : true lateral height variation (roughness). The")
print(f"                      lost light is SCATTERED, and goes to flare.")
print(f"       Debye-Waller : a graded index with no lateral structure.")
print(f"       MoSi2 layer  : a real chemical phase with its own delta/beta.")
print(f"                      The lost light is ABSORBED, not scattered.")
print(f"     Only the silicide model conserves energy; see study 01 and")
print(f"     tmm.energy_balance. Roughness removes light without saying where")
print(f"     it went, which is why its residual is a flare estimate.")

e_sharp = energy_balance(periodic_mosi(NPER, period_nm=PERIOD, gamma=GAMMA,
                                       cap=None, sigma_nm=0.8), interface="sharp")
e_nc = energy_balance(periodic_mosi(NPER, period_nm=PERIOD, gamma=GAMMA,
                                    cap=None, sigma_nm=0.8), interface="nevot-croce")
e_sil = energy_balance(with_interdiffusion(ST, 0.8, 0.8), interface="sharp")
print(f"\n     at 0.8 nm width:  NC residual (-> scatter) = {e_nc['residual']:.4f}")
print(f"                       silicide: R+T+A = {e_sil['total']:.6f} (conserves),"
      f" A = {e_sil['A']:.4f} vs {e_sharp['A']:.4f} sharp")

fig, ax = plt.subplots(figsize=(5.2, 3.1))
for slot, (y, lbl) in enumerate([(nc, "Nevot-Croce (roughness)"),
                                 (dw, "Debye-Waller (graded)"),
                                 (sil, "explicit MoSi$_2$ interlayer")]):
    ax.plot(widths, y, lw=2, color=CAT[slot], marker="o", ms=4, label=lbl)
ax.set_xlabel("interface width / nm")
ax.set_ylabel("peak reflectance $R_{peak}$")
ax.legend(loc="lower left", fontsize=8)
finish(fig, ax, "03_interface_models.png",
       f"Three models of interface imperfection at matched width. They agree "
       f"near zero and diverge badly by 1 nm. {COND}.")

# ---------------------------------------------------------------------------
# 2. The measured asymmetry
# ---------------------------------------------------------------------------
print(f"\n2. THE Mo-on-Si / Si-on-Mo ASYMMETRY")
print(f"     Now sourced. Rosen et al., Appl. Opt. 32, 6975 (1993) measured both")
print(f"     interlayers by HREM on as-deposited Mo/Si:")
print(f"         Mo-on-Si = 1.00 +/- 0.05 nm   (thick)")
print(f"         Si-on-Mo = 0.50 +/- 0.04 nm   (thin)")
print(f"     Depositing Mo onto Si makes twice the silicide of the reverse. This")
print(f"     is the OPPOSITE of what this project assumed until 2026-11-24, and")
print(f"     the row marked (*) below is the physically correct configuration.")
print(f"     {'t(Mo-on-Si)':>12s} {'t(Si-on-Mo)':>12s} {'R_peak':>9s} {'loss':>9s}")
for a, b, tag in [(0.0, 0.0, ""), (0.5, 0.5, ""), (0.5, 1.0, ""),
                  (1.0, 0.5, " (*) Rosen 1993, as measured"),
                  (1.0, 1.0, ""), (0.75, 0.75, " same total as (*)")]:
    st = with_interdiffusion(ST, a, b) if (a or b) else ST
    m = peak_metrics(st, interface="sharp", **PK)
    print(f"     {a:>12.2f} {b:>12.2f} {m['R_peak']:>9.4f} "
          f"{m['R_peak']-BASE['R_peak']:>+9.4f}{tag}")
print(f"\n  -> Compare the measured configuration (*) against the symmetric")
print(f"     0.75/0.75 case, which carries exactly the same TOTAL silicide.")
print(f"     They are not equal, because the standing wave is not uniform")
print(f"     across the period, so the same material budget placed differently")
print(f"     gives a different mirror.")
print(f"\n     Note which way the difference runs: the arrangement nature")
print(f"     actually produces is the BETTER of the two. Worth asking whether")
print(f"     that is coincidence. The thick interlayer sits at the Mo-on-Si")
print(f"     boundary; check against the standing wave from study 01 whether")
print(f"     that is the lower-intensity side of the Mo layer.")

# ---------------------------------------------------------------------------
# 3. The B4C barrier trade
# ---------------------------------------------------------------------------
print(f"\n3. B4C DIFFUSION BARRIERS: THE BREAK-EVEN")
print(f"     A barrier buys interface sharpness and costs absorption.")
print(f"")
print(f"     Modelling note, because the obvious construction is wrong: you")
print(f"     cannot combine periodic_mosi(barrier_nm=t) with")
print(f"     with_interdiffusion(). Inserting B4C makes every interface")
print(f"     Mo|B4C or B4C|Si, so with_interdiffusion finds no Mo|Si pairs and")
print(f"     silently does nothing - the barrier then looks perfect at any")
print(f"     thickness. Residual mixing is modelled here as Nevot-Croce")
print(f"     roughness instead, which composes with the barrier correctly:")
print(f"       sigma(t) = sigma_0 * (1 - t/t_block),   sigma_0 = {SIGMA0} nm")
print(f"     The barrier is carved out of the Si spacer, so the period - and")
print(f"     hence the tuning - is preserved.")

ts = np.linspace(0.0, 0.8, 41)
Rb = []
for t in ts:
    frac = max(0.0, 1.0 - t / T_BLOCK)
    st = periodic_mosi(NPER, period_nm=PERIOD, gamma=GAMMA, cap=None,
                       barrier_nm=float(t), barrier_material="B4C",
                       sigma_nm=float(SIGMA0 * frac))
    Rb.append(peak_metrics(st, interface="nevot-croce", **PK)["R_peak"])
Rb = np.array(Rb)
i_opt = int(np.argmax(Rb))
print(f"\n     {'t(B4C)/nm':>10s} {'sigma/nm':>9s} {'R_peak':>9s}")
for t, r in zip(ts[::5], Rb[::5]):
    print(f"     {t:>10.2f} {SIGMA0*max(0,1-t/T_BLOCK):>9.3f} {r:>9.4f}")
print(f"\n     no barrier (sigma = {SIGMA0} nm)   : R_peak = {Rb[0]:.4f}")
print(f"     optimum barrier thickness     : {ts[i_opt]:.3f} nm "
      f"(R_peak = {Rb[i_opt]:.4f})")
print(f"     gain over no barrier          : {Rb[i_opt]-Rb[0]:+.4f}")
print(f"     full-block barrier ({T_BLOCK} nm)    : R_peak = "
      f"{Rb[np.argmin(abs(ts-T_BLOCK))]:.4f}  (sharp interfaces, but "
      f"{2*T_BLOCK:.1f} nm of B4C per period)")
print(f"\n  -> A genuine interior optimum: the barrier is worth having, but")
print(f"     NOT worth making thick enough to block interdiffusion completely.")
print(f"     Past the optimum you are paying absorption for sharpness you have")
print(f"     already bought.")
print(f"\n     Both model parameters are ASSUMED, not measured: t_block = "
      f"{T_BLOCK} nm")
print(f"     and sigma_0 = {SIGMA0} nm. The EXISTENCE of an interior optimum is")
print(f"     robust to both; its position is not. [CITATION NEEDED - measured")
print(f"     B4C barrier effectiveness vs thickness, and the no-barrier")
print(f"     interface width.]")

fig, ax = plt.subplots(figsize=(5.2, 3.1))
ax.plot(ts, Rb, lw=2, color=CAT[0])
ax.plot([ts[i_opt]], [Rb[i_opt]], "o", ms=7, color=CAT[1],
        markeredgecolor="white", markeredgewidth=1.5, zorder=5)
ax.annotate(f"optimum {ts[i_opt]:.2f} nm", xy=(ts[i_opt], Rb[i_opt]),
            xytext=(0, 10), textcoords="offset points", ha="center",
            fontsize=8, color=CAT[1])
ax.axvline(T_BLOCK, lw=1, ls=":", color=MUTED)
ax.annotate("interdiffusion fully\nblocked beyond here", xy=(T_BLOCK, 0.04),
            xycoords=("data", "axes fraction"), xytext=(-5, 0),
            textcoords="offset points", ha="right", fontsize=7.5, color=MUTED)
ax.set_xlabel("B$_4$C barrier thickness per interface / nm")
ax.set_ylabel("peak reflectance $R_{peak}$")
finish(fig, ax, "03_barrier_tradeoff.png",
       f"B4C barriers buy interface sharpness and cost absorption, giving an "
       f"interior optimum well short of full blocking. Residual mixing modelled "
       f"as Nevot-Croce roughness sigma = {SIGMA0} nm * (1 - t/{T_BLOCK} nm); both "
       f"parameters assumed, not measured. {COND}.")

print(f"\n{line}\nInterface conclusions -> docs/03-optical-model.md\n{line}\n")
