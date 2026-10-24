"""Physical constants and unit conventions.

UNIT CONVENTION for this whole package — break it and nothing will line up:
  * lengths / thicknesses : nanometres (nm)
  * wavelengths           : nanometres (nm)
  * photon energies       : electronvolts (eV)
  * angles                : radians internally; degrees only at the UI edge,
                            and ALWAYS measured from the surface NORMAL
                            (EUV lithography papers often quote grazing
                            angle from the surface instead - check which one
                            a paper means before comparing numbers).
  * densities             : g/cm^3
  * reflectance R         : dimensionless intensity ratio in [0, 1]
"""

from __future__ import annotations

# --- fundamental ---------------------------------------------------------
R_E_NM = 2.8179403262e-6     # classical electron radius, nm
N_A = 6.02214076e23          # Avogadro, 1/mol
HC_EV_NM = 1239.84198        # h*c in eV*nm  =>  lambda[nm] = HC/E[eV]

# --- the number this whole project orbits --------------------------------
LAMBDA_EUV_NM = 13.5         # nominal EUV lithography wavelength
E_EUV_EV = HC_EV_NM / LAMBDA_EUV_NM   # ~91.84 eV

# Normal-incidence-ish angle of incidence inside an EUV projection optic.
# Real NXE/EXE optics see a distribution of angles, roughly 6 deg +- 4 deg at
# the mask and up to ~20+ deg on some mirrors in high-NA systems. The mask
# itself is specified at 6 deg chief-ray incidence (and High-NA uses an
# anamorphic 5.355 deg / 8.0 deg pair).
AOI_MASK_DEG = 6.0


def ev_to_nm(energy_ev: float) -> float:
    """Photon energy (eV) -> vacuum wavelength (nm)."""
    return HC_EV_NM / energy_ev


def nm_to_ev(wavelength_nm: float) -> float:
    """Vacuum wavelength (nm) -> photon energy (eV)."""
    return HC_EV_NM / wavelength_nm
