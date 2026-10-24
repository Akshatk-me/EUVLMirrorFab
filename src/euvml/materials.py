"""EUV refractive indices from atomic scattering factors.

THE ONE IDEA
------------
At 13.5 nm every material is *nearly* vacuum. We write

    n(lambda) = 1 - delta - i*beta

and both delta and beta are ~1e-2 or smaller. This single fact drives the
entire design of an EUV mirror:

  * No single surface can reflect usefully at normal incidence, because the
    Fresnel amplitude at one interface goes like (n1 - n2)/(n1 + n2) ~ 1e-2.
    One interface gives R ~ 1e-4.
  * So you stack ~40-60 interfaces and add their reflections in phase. That
    is a Bragg reflector, and it is the only reason EUV lithography exists.
  * You need one material with large delta (the "absorber"/scatterer, Mo) and
    one with small beta (the "spacer", Si). The figure of merit is the
    *contrast* in delta divided by the absorption you pay to get it.

Where delta and beta come from:

    delta = (r_e * lambda^2 / 2*pi) * sum_j N_j * f1_j
    beta  = (r_e * lambda^2 / 2*pi) * sum_j N_j * f2_j

with N_j the number density (atoms/nm^3) of element j and f1, f2 the atomic
scattering factors tabulated by Henke/CXRO. f1 ~ Z away from absorption
edges; f2 encodes photoabsorption (and is why the Si L-edge at ~99.4 eV /
12.4 nm makes Si a good spacer just above 13 nm, and why 13.5 nm was chosen
in the first place).

Caveat worth writing in your report: these tables are *atomic* scattering
factors. They ignore chemical bonding and solid-state effects, which matter
most within a few eV of an absorption edge - precisely where Si sits relative
to 13.5 nm. Measured Si optical constants near the L-edge deviate from the
atomic-sum prediction. Treat computed values as good to a few percent and say
so when you quote a predicted peak reflectance.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from functools import lru_cache
from pathlib import Path

import numpy as np

from .constants import N_A, R_E_NM, ev_to_nm

RAW_NFF = Path(__file__).resolve().parents[2] / "data" / "raw_nff"

# Standard atomic weights, g/mol
ATOMIC_WEIGHT = {
    "H": 1.008, "B": 10.81, "C": 12.011, "N": 14.007, "O": 15.999,
    "Si": 28.085, "Ti": 47.867, "Y": 88.906, "Zr": 91.224, "Nb": 92.906,
    "Mo": 95.95, "Rh": 102.906, "Ru": 101.07,
}

_FORMULA_TOKEN = re.compile(r"([A-Z][a-z]?)(\d*\.?\d*)")


def parse_formula(formula: str) -> dict[str, float]:
    """'MoSi2' -> {'Mo': 1.0, 'Si': 2.0};  'B4C' -> {'B': 4.0, 'C': 1.0}.

    Flat formulae only - no parentheses, no hydrates. That covers everything
    in a multilayer stack.
    """
    out: dict[str, float] = {}
    pos = 0
    for m in _FORMULA_TOKEN.finditer(formula):
        if m.start() != pos:
            raise ValueError(f"cannot parse {formula!r} at offset {pos}")
        pos = m.end()
        el, num = m.group(1), m.group(2)
        if el not in ATOMIC_WEIGHT:
            raise ValueError(f"unknown element {el!r} in {formula!r} "
                             "(add it to ATOMIC_WEIGHT and fetch its .nff)")
        out[el] = out.get(el, 0.0) + (float(num) if num else 1.0)
    if pos != len(formula):
        raise ValueError(f"trailing junk in formula {formula!r}")
    return out


@lru_cache(maxsize=None)
def _load_nff(element: str) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Read one CXRO .nff file -> (E_eV, f1, f2), sorted, f1 gaps masked.

    The archive uses -9999 as a sentinel for 'f1 not determined' at low
    energy. We drop those rows rather than silently interpolating through
    them.
    """
    path = RAW_NFF / f"{element.lower()}.nff"
    if not path.exists():
        raise FileNotFoundError(
            f"missing {path}. Run: python scripts/fetch_optical_constants.py"
        )
    rows = []
    for line in path.read_text().splitlines():
        parts = line.split()
        if len(parts) != 3:
            continue
        try:
            rows.append((float(parts[0]), float(parts[1]), float(parts[2])))
        except ValueError:
            continue  # header line, either style
    if not rows:
        raise ValueError(f"no numeric rows parsed from {path}")
    arr = np.array(sorted(rows))
    good = arr[:, 1] > -9000.0
    arr = arr[good]
    return arr[:, 0], arr[:, 1], arr[:, 2]


def scattering_factors(element: str, energy_ev: np.ndarray | float):
    """Interpolate (f1, f2) for one element at the given photon energies.

    Log-log interpolation in energy: f2 is close to a power law between
    absorption edges, so this is noticeably more faithful than linear
    interpolation on a coarse grid. f1 can change sign, so it is interpolated
    linearly in log(E) only.
    """
    e = np.atleast_1d(np.asarray(energy_ev, dtype=float))
    E, f1, f2 = _load_nff(element)
    if e.min() < E[0] or e.max() > E[-1]:
        raise ValueError(
            f"{element}: requested {e.min():.3g}-{e.max():.3g} eV but table "
            f"covers {E[0]:.3g}-{E[-1]:.3g} eV"
        )
    lg = np.log(E)
    i1 = np.interp(np.log(e), lg, f1)
    # f2 > 0 everywhere in these tables, so interpolate its logarithm.
    i2 = np.exp(np.interp(np.log(e), lg, np.log(f2)))
    return i1, i2


@dataclass(frozen=True)
class Material:
    """A material defined by composition + mass density.

    Density is the parameter you will spend real time on. Sputtered thin
    films are *not* at bulk density: thin Mo layers in a multilayer are
    commonly reported a few percent below bulk, and the amorphous/
    polycrystalline transition in Mo around 2 nm changes both density and
    roughness. Density enters delta and beta linearly, so a 3% density error
    is a 3% error in delta, which shifts the Bragg peak. Keep density an
    explicit, citable, tunable field - never a magic number inline.
    """

    name: str
    formula: str
    density_g_cm3: float
    note: str = ""
    _stoich: dict[str, float] = field(default=None, repr=False, compare=False)

    def __post_init__(self):
        object.__setattr__(self, "_stoich", parse_formula(self.formula))

    @property
    def molar_mass(self) -> float:
        """g/mol for one formula unit."""
        return sum(ATOMIC_WEIGHT[el] * n for el, n in self._stoich.items())

    def number_density_nm3(self) -> dict[str, float]:
        """Atoms of each element per nm^3."""
        # formula units per cm^3 -> per nm^3  (1 cm^3 = 1e21 nm^3)
        fu_per_nm3 = self.density_g_cm3 * N_A / self.molar_mass / 1e21
        return {el: fu_per_nm3 * n for el, n in self._stoich.items()}

    def delta_beta(self, energy_ev: np.ndarray | float):
        """(delta, beta) such that n = 1 - delta - i*beta."""
        e = np.atleast_1d(np.asarray(energy_ev, dtype=float))
        lam = ev_to_nm(e)
        pre = R_E_NM * lam**2 / (2.0 * np.pi)
        N = self.number_density_nm3()
        d = np.zeros_like(e)
        b = np.zeros_like(e)
        for el, n_el in N.items():
            f1, f2 = scattering_factors(el, e)
            d += pre * n_el * f1
            b += pre * n_el * f2
        return d, b

    def n(self, energy_ev: np.ndarray | float) -> np.ndarray:
        """Complex refractive index, convention n = 1 - delta - i*beta.

        SIGN WARNING: the opposite convention (n = 1 - delta + i*beta, with
        exp(-i w t) absorbed differently) appears in half the literature.
        Mixing conventions mid-calculation produces a stack that *amplifies*
        light. The transfer matrix in tmm.py assumes Im(n) <= 0 as returned
        here; if you ever port a formula from a paper, check its convention
        against a single-layer absorption test first.
        """
        d, b = self.delta_beta(energy_ev)
        return (1.0 - d) - 1j * b

    def attenuation_length_nm(self, energy_ev: np.ndarray | float) -> np.ndarray:
        """1/e intensity attenuation length at normal incidence, nm.

        = lambda / (4*pi*beta). This is the number that tells you why a
        multilayer saturates: once the stack is deeper than a few attenuation
        lengths, extra bilayers contribute nothing. Compute it for Mo at
        13.5 nm and you immediately know roughly how many periods matter.
        """
        e = np.atleast_1d(np.asarray(energy_ev, dtype=float))
        _, b = self.delta_beta(e)
        return ev_to_nm(e) / (4.0 * np.pi * b)


# ---------------------------------------------------------------------------
# Library. Densities are bulk values unless noted; every one of these is a
# modelling assumption you should be ready to defend or vary.
# ---------------------------------------------------------------------------
VACUUM = Material("vacuum", "H", 0.0, "placeholder; n == 1 exactly, handled specially")

MO = Material("Mo", "Mo", 10.22, "bulk; sputtered films often 1-4% lower")
SI = Material("Si", "Si", 2.33, "bulk c-Si; a-Si spacer layers ~2.29-2.33")
RU = Material("Ru", "Ru", 12.45, "standard cap layer, ~2-2.5 nm")
RH = Material("Rh", "Rh", 12.41, "alternative cap")
C = Material("C", "C", 2.2, "amorphous carbon contamination layer")
B4C = Material("B4C", "B4C", 2.52, "diffusion-barrier candidate at Mo-on-Si interface")
SIO2 = Material("SiO2", "SiO2", 2.2, "native/thermal oxide on Si; also the substrate")
MOSI2 = Material("MoSi2", "MoSi2", 6.31,
                 "the real interdiffusion product; forms preferentially at the "
                 "Si-on-Mo interface and is the main built-in loss mechanism")
MO5SI3 = Material("Mo5Si3", "Mo5Si3", 8.19, "silicide also reported at Mo-on-Si")
TIO2 = Material("TiO2", "TiO2", 4.23, "alternative cap / ALD oxide")

MATERIALS = {m.name: m for m in [
    MO, SI, RU, RH, C, B4C, SIO2, MOSI2, MO5SI3, TIO2,
]}


def get(name: str) -> Material:
    try:
        return MATERIALS[name]
    except KeyError:
        raise KeyError(f"unknown material {name!r}; have {sorted(MATERIALS)}") from None
