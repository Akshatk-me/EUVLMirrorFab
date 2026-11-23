"""Layer stacks: how we describe a multilayer before solving it.

ORDERING CONVENTION (used everywhere, do not deviate)
-----------------------------------------------------
A Stack is stored TOP-DOWN, the order light meets it:

    index 0            : the first real layer (e.g. the Ru cap)
    ...
    index -1           : the last real layer
    stack.substrate    : semi-infinite, below everything
    ambient            : vacuum above, n == 1, implicit

Roughness lives on each Layer as `sigma_nm`, and means "the r.m.s. width of
the interface forming the TOP of this layer". So the cap's sigma is the
vacuum/cap interface, and the substrate's sigma is the interface between the
last real layer and the substrate. One number per interface, no double
counting.
"""

from __future__ import annotations

from dataclasses import dataclass, replace
from typing import Sequence

import numpy as np

from .materials import Material, get


@dataclass(frozen=True)
class Layer:
    material: Material
    thickness_nm: float
    sigma_nm: float = 0.0   # r.m.s. width of this layer's TOP interface
    tag: str = ""           # free label, e.g. "Mo#17", "cap", "barrier"

    def __repr__(self) -> str:
        t = f" [{self.tag}]" if self.tag else ""
        return (f"Layer({self.material.name}, d={self.thickness_nm:.3f} nm, "
                f"sigma={self.sigma_nm:.3f}){t}")


@dataclass(frozen=True)
class Stack:
    layers: tuple[Layer, ...]
    substrate: Layer            # thickness ignored (semi-infinite); sigma used
    name: str = ""

    def __post_init__(self):
        object.__setattr__(self, "layers", tuple(self.layers))

    def __len__(self) -> int:
        return len(self.layers)

    @property
    def total_thickness_nm(self) -> float:
        return sum(l.thickness_nm for l in self.layers)

    def thicknesses(self) -> np.ndarray:
        return np.array([l.thickness_nm for l in self.layers])

    def with_thicknesses(self, d: Sequence[float]) -> "Stack":
        """Return a copy with layer thicknesses replaced (same materials)."""
        d = np.asarray(d, dtype=float)
        if d.shape != (len(self),):
            raise ValueError(f"expected {len(self)} thicknesses, got {d.shape}")
        return replace(self, layers=tuple(
            replace(l, thickness_nm=float(di)) for l, di in zip(self.layers, d)
        ))

    def with_sigma(self, sigma_nm: float | Sequence[float]) -> "Stack":
        """Return a copy with interface roughness set uniformly or per-layer."""
        if np.isscalar(sigma_nm):
            s = np.full(len(self), float(sigma_nm))
        else:
            s = np.asarray(sigma_nm, dtype=float)
            if s.shape != (len(self),):
                raise ValueError(f"expected {len(self)} sigmas, got {s.shape}")
        return replace(self, layers=tuple(
            replace(l, sigma_nm=float(si)) for l, si in zip(self.layers, s)
        ))

    def describe(self) -> str:
        head = f"{self.name or 'stack'}: {len(self)} layers, "\
               f"{self.total_thickness_nm:.2f} nm total"
        body = "\n".join(f"  {i:3d} {l!r}" for i, l in enumerate(self.layers))
        return f"{head}\n{body}\n  sub {self.substrate!r}"


# ---------------------------------------------------------------------------
# Builders
# ---------------------------------------------------------------------------

def periodic_mosi(
    n_periods: int = 40,
    period_nm: float = 6.99,
    gamma: float = 0.4,
    *,
    sigma_nm: float = 0.0,
    cap: tuple[str, float] | None = ("Ru", 2.5),
    barrier_nm: float = 0.0,
    barrier_material: str = "B4C",
    substrate: str = "SiO2",
    top_material: str = "Si",
) -> Stack:
    """The canonical Mo/Si EUV mirror.

    Parameters you will sweep in this project:

    n_periods : more periods -> higher peak R and narrower bandwidth, until
        absorption saturates it. Mo's 13.5 nm attenuation length is ~167 nm,
        so past ~50 periods the bottom of the stack is in the dark. 40 is the
        usual industrial choice; ASML/Zeiss mirrors use ~40-60.

    period_nm : d = lambda / (2 * sqrt(<n>^2 - sin^2(theta))) from the
        *corrected* Bragg condition. At 13.5 nm and 6 deg this lands near
        6.9-7.0 nm. Note it is NOT lambda/2 = 6.75 nm: the stack's mean
        refractive index pulls the required period UP, because <n> < 1 means
        the wave is faster inside than in vacuum. Getting this sign right is
        a good early self-test.

    gamma : the Mo fraction of the period, d_Mo / d. Optimum is ~0.4, not
        0.5 - because Mo is the absorber. Pushing gamma up adds scattering
        contrast but costs more absorption than it gains. Reproducing that
        optimum numerically is the first real result of this project.

    top_material : the growth order matters. In a Si-on-Mo / Mo-on-Si stack
        the two interfaces are chemically different (asymmetric
        interdiffusion), so "which material is on top" is a physical choice,
        not a bookkeeping one.

    barrier_nm : thin B4C (or C) layers inserted to block silicide formation.
        Set > 0 to model a barrier-interrupted stack.
    """
    if not 0.0 < gamma < 1.0:
        raise ValueError("gamma must be in (0, 1)")
    d_mo = gamma * period_nm
    d_si = period_nm - d_mo - 2 * barrier_nm
    if d_si <= 0:
        raise ValueError("barriers are thicker than the Si spacer; reduce barrier_nm")

    bar = get(barrier_material)
    layers: list[Layer] = []
    if cap is not None:
        cap_mat, cap_d = cap
        layers.append(Layer(get(cap_mat), cap_d, sigma_nm, tag="cap"))

    # One period, written top-down. With top_material="Si" each period is
    # Si (spacer) then Mo (absorber), so the light reaches a Si surface first.
    for i in range(n_periods):
        if top_material == "Si":
            seq = [(get("Si"), d_si, f"Si#{i}"), (bar, barrier_nm, f"bar-lo#{i}"),
                   (get("Mo"), d_mo, f"Mo#{i}"), (bar, barrier_nm, f"bar-hi#{i}")]
        elif top_material == "Mo":
            seq = [(get("Mo"), d_mo, f"Mo#{i}"), (bar, barrier_nm, f"bar-hi#{i}"),
                   (get("Si"), d_si, f"Si#{i}"), (bar, barrier_nm, f"bar-lo#{i}")]
        else:
            raise ValueError("top_material must be 'Si' or 'Mo'")
        for mat, d, tag in seq:
            if d > 0:
                layers.append(Layer(mat, d, sigma_nm, tag=tag))

    return Stack(
        layers=tuple(layers),
        substrate=Layer(get(substrate), np.inf, sigma_nm, tag="substrate"),
        name=f"Mo/Si x{n_periods} d={period_nm:.3f} g={gamma:.3f}",
    )


def with_interdiffusion(
    stack: Stack,
    t_mo_on_si_nm: float,
    t_si_on_mo_nm: float,
    silicide: str = "MoSi2",
) -> Stack:
    """Convert sharp Mo|Si interfaces into explicit silicide interlayers.

    This is the honest way to model interdiffusion, as opposed to hiding it in
    a roughness parameter. The two interfaces are deliberately separate
    arguments because they are physically different, and the asymmetry runs
    the OPPOSITE way to what this docstring claimed until 2026-11-24. Rosen et
    al. (1993) measured both interlayers directly by high-resolution electron
    microscopy on as-deposited Mo/Si and report

        Mo-on-Si  ->  1.00 +/- 0.05 nm   (the THICK interlayer)
        Si-on-Mo  ->  0.50 +/- 0.04 nm   (the THIN interlayer)

    i.e. depositing molybdenum onto silicon produces twice the silicide that
    depositing silicon onto molybdenum does. Their Fig. 2 legends label the
    two series "Thick(Mo-on-Si)" and "Thin(Si-on-Mo)" explicitly, and the
    thick interlayer also grows faster on annealing. The parameter names here
    were always right; only the claim about which is larger was inverted.
    Volume is
    conserved crudely here - the interlayer is carved symmetrically out of the
    two neighbours - which is itself an approximation worth a sentence in your
    report, since silicide formation densifies and is a known contributor to
    the ~1% total stack compaction (and hence wavelength drift) seen on anneal.
    """
    sil = get(silicide)
    out: list[Layer] = []
    eaten = np.zeros(len(stack))   # nm removed from each layer

    def is_mo(l: Layer) -> bool:
        return l.material.name == "Mo"

    def is_si(l: Layer) -> bool:
        return l.material.name == "Si"

    inserts: list[tuple[int, float]] = []   # (insert before index, thickness)
    for i in range(len(stack) - 1):
        a, b = stack.layers[i], stack.layers[i + 1]
        # top-down order: layer i sits ON TOP of layer i+1, so i+1 was
        # deposited first and layer i was grown ON it.
        if is_mo(a) and is_si(b):
            t = t_mo_on_si_nm            # Mo grown on Si
        elif is_si(a) and is_mo(b):
            t = t_si_on_mo_nm            # Si grown on Mo
        else:
            continue
        if t <= 0:
            continue
        inserts.append((i + 1, t))
        eaten[i] += t / 2
        eaten[i + 1] += t / 2

    ins = dict(inserts)
    for i, l in enumerate(stack.layers):
        d_new = l.thickness_nm - eaten[i]
        if d_new <= 0:
            raise ValueError(
                f"interlayers consume layer {i} ({l!r}) entirely; the "
                "sharp-interface picture has broken down - model the period "
                "as a 4-material unit cell instead."
            )
        if i in ins:
            out.append(Layer(sil, ins[i], l.sigma_nm, tag=f"{silicide}@{i}"))
        out.append(Layer(l.material, d_new, l.sigma_nm, tag=l.tag))
    return Stack(tuple(out), stack.substrate,
                 name=stack.name + f" +{silicide}({t_mo_on_si_nm:.2f}/{t_si_on_mo_nm:.2f})")
