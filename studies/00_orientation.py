"""Phase 0 — orientation. Prints the order of magnitude of everything.

Run this first. It answers no questions by itself; it gives you the numbers
you need to answer the Phase 0 gate questions in PLAN.md yourself.
"""

import numpy as np

from euvml.constants import AOI_MASK_DEG, E_EUV_EV, LAMBDA_EUV_NM, nm_to_ev
from euvml.materials import MO, MOSI2, RU, SI, SIO2
from euvml.stack import periodic_mosi
from euvml.tmm import (bilayer_mean_index, bragg_period_nm, peak_metrics,
                       reflectance)

line = "-" * 68
print(f"\nEUV reference point: lambda = {LAMBDA_EUV_NM} nm  ->  E = {E_EUV_EV:.2f} eV")

print(f"\n{line}\n1. OPTICAL CONSTANTS  (n = 1 - delta - i*beta)\n{line}")
print(f"{'material':10s} {'delta':>9s} {'beta':>9s} {'1-n':>9s} {'att.len/nm':>11s}")
for m in (MO, SI, MOSI2, RU, SIO2):
    d, b = (v[0] for v in m.delta_beta(E_EUV_EV))
    print(f"{m.name:10s} {d:9.5f} {b:9.5f} {d:9.5f} "
          f"{m.attenuation_length_nm(E_EUV_EV)[0]:11.1f}")
print("\n  Q: every delta is ~1e-2 or less. What does that say about how far")
print("     n is from vacuum, and therefore about one interface?")

print(f"\n{line}\n2. WHY YOU CANNOT USE ONE SURFACE\n{line}")
from euvml.stack import Layer, Stack
one = Stack((Layer(SI, 1000.0),), Layer(MO, np.inf))
R1 = float(reflectance(one, wavelength_nm=LAMBDA_EUV_NM,
                       aoi_deg=AOI_MASK_DEG, interface="sharp"))
print(f"  single Si/Mo interface at {AOI_MASK_DEG} deg :  R = {R1:.3e}")
for n in (1, 10, 40):
    st = periodic_mosi(n, period_nm=6.95, gamma=0.4, cap=None)
    m = peak_metrics(st, interface="sharp", aoi_deg=AOI_MASK_DEG)
    print(f"  {n:3d} period(s)                        :  R = {m['R_peak']:.4f}")
print("\n  Q: how many interfaces does 40 periods give you, and why does")
print("     adding them help at all? What has to be true of their phases?")

print(f"\n{line}\n3. HOW DEEP DOES THE LIGHT GET\n{line}")
st40 = periodic_mosi(40, period_nm=6.95, gamma=0.4)
print(f"  40-period stack thickness      : {st40.total_thickness_nm:7.1f} nm")
print(f"  Mo attenuation length @13.5 nm : {MO.attenuation_length_nm(E_EUV_EV)[0]:7.1f} nm")
print(f"  Si attenuation length @13.5 nm : {SI.attenuation_length_nm(E_EUV_EV)[0]:7.1f} nm")
print("\n  Q: given those three numbers, how many of the 40 periods do real")
print("     work? Check your answer against the N sweep above.")
print("     Then: what does it imply for a defect buried 30 periods down?")

print(f"\n{line}\n4. THE BRAGG PERIOD: NAIVE vs CORRECTED\n{line}")
nmean = bilayer_mean_index(st40, E_EUV_EV)
d_naive = bragg_period_nm(n_mean=1.0, aoi_deg=AOI_MASK_DEG)
d_corr = bragg_period_nm(n_mean=nmean, aoi_deg=AOI_MASK_DEG)
print(f"  bilayer mean index <n>         : {nmean.real:.5f}")
print(f"  naive   lambda/(2 cos theta)   : {d_naive:.4f} nm")
print(f"  mean-n  lambda/(2 sqrt(...))   : {d_corr:.4f} nm   "
      f"({100*(d_corr/d_naive-1):+.2f}%)")
print(f"  difference                     : {1000*(d_corr-d_naive):.1f} pm")
print("\n  Q: the correction is LARGER, not smaller. Why? (Think about the")
print("     phase velocity inside a medium with n < 1.)")
print("     Then: pm-scale differences matter here. Compare that difference")
print("     to the per-layer thickness control a real tool achieves.")

print(f"\n{line}\n5. THE IDEAL MIRROR\n{line}")
ideal = periodic_mosi(50, period_nm=6.95, gamma=0.4, sigma_nm=0.0)
m = peak_metrics(ideal, interface="sharp", aoi_deg=AOI_MASK_DEG)
for k, v in m.items():
    print(f"  {k:20s} : {v:.4f}")
print(f"\n  throughput through 11 such mirrors: {m['R_peak']**11:.4f}")
print("\n  Q: that last number is why a 1% absolute reflectance loss is a")
print("     crisis. Work out what a 1% loss per mirror does to it.")

print(f"\n{line}\n6. WHY 13.5 nm\n{line}")
for lam in (12.0, 12.4, 13.0, 13.5, 14.0, 15.0):
    e = nm_to_ev(lam)
    _, b_si = (v[0] for v in SI.delta_beta(e))
    _, b_mo = (v[0] for v in MO.delta_beta(e))
    print(f"  lambda={lam:5.1f} nm (E={e:6.2f} eV)  beta_Si={b_si:.5f}  "
          f"beta_Mo={b_mo:.5f}")
print("\n  Q: find the Si L-edge in that table. Why does being on the")
print("     long-wavelength side of it make Si a good spacer?")
print("     Then: the mirror is only half the story. What sets 13.5 nm on")
print("     the SOURCE side? (This one needs the literature, not the code.)")
print(f"\n{line}\nNow answer the Phase 0 gate in PLAN.md in writing.\n{line}\n")
