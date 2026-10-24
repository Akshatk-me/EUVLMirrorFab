r"""Reflectance of a layered stack: Fresnel + Parratt recursion.

READ THIS BEFORE TRUSTING ANY NUMBER OUT OF HERE
================================================

Conventions
-----------
`materials.Material.n()` returns the EUV/X-ray literature convention
    n = 1 - delta - i*beta,                (Im n < 0).
Take k_z on the principal branch, k_z = k0 * sqrt(n^2 - sin^2 theta), which
has Re(k_z) >= 0 ("forward") and, for an absorber, Im(k_z) < 0. That index
convention is therefore locked to the time/space convention

    E ~ exp(-i k_z z + i omega t)      (downward, decaying)

so every round-trip phase factor in this module is exp(-2 i k_z d), NOT
exp(+2 i k_z d). Flip that one sign and a 40-period stack "reflects" 7700%,
because each layer amplifies instead of absorbing. There is no branch of the
square root with Re > 0 AND Im > 0, so you cannot fix it by re-branching -
the sign of the propagator is the fix. test_reflectance_never_exceeds_unity
and test_thick_absorber_approaches_single_surface_fresnel both guard this.

Geometry: `aoi_deg` is measured from the SURFACE NORMAL. Snell's law in the
form we need is just conservation of the in-plane wavevector:
    k_x = k0 * sin(theta_0)          (same in every layer, ambient n = 1)
    k_zj = sqrt(k0^2 n_j^2 - k_x^2)
No per-layer angles are ever computed, which is both faster and avoids the
branch-cut mess of complex arcsin.

Why Parratt recursion and not a product of 2x2 matrices
-------------------------------------------------------
A 40-period Mo/Si stack is ~280 nm thick. The individual propagation
matrices contain exp(+i k_z d) terms that grow exponentially for the
evanescent/absorbed solution, so the naive matrix product overflows or loses
all precision. The recursive (Airy / Parratt) form only ever evaluates
exp(2 i k_z d) with Im(k_z) >= 0, i.e. a number of magnitude <= 1, and is
unconditionally stable. The matrix form is kept in `field_profile()` where we
genuinely need the fields *inside* the stack, and there it is written in the
numerically safe "normalise as you go" style.

Interface width
---------------
Two different physical effects are often modelled by the same exponential:

  * Nevot-Croce (true roughness, lateral height variation): multiplies the
    interface reflectivity by exp(-2 k_zj k_z,j+1 sigma^2).
  * Debye-Waller (graded interface, interdiffusion, no lateral structure):
    multiplies by exp(-2 k_zj^2 sigma^2).

They differ at large angle and for strongly absorbing layers. Nevot-Croce is
the right default for *roughness*; a genuinely graded chemical interface is
better modelled either by Debye-Waller or - better still, and what you should
do for the interdiffusion study - by inserting an explicit silicide layer via
`stack.with_interdiffusion`. Crucially, neither exponential conserves energy:
they remove light from the specular beam without telling you where it went.
That missing light is diffuse scatter, and it is exactly the flare that
limits EUV imaging contrast. Note that in your report.
"""

from __future__ import annotations

from enum import Enum

import numpy as np

from .constants import LAMBDA_EUV_NM, ev_to_nm
from .stack import Stack


class Pol(str, Enum):
    S = "s"
    P = "p"
    UNPOL = "unpol"      # intensity average of s and p


class InterfaceModel(str, Enum):
    SHARP = "sharp"
    NEVOT_CROCE = "nevot-croce"
    DEBYE_WALLER = "debye-waller"


def _kz(n: np.ndarray, k0: np.ndarray, sin_t0: np.ndarray) -> np.ndarray:
    """Normal component of the wavevector, principal branch.

    n, k0, sin_t0 broadcast together. Principal sqrt gives Re(k_z) >= 0 (the
    forward-travelling solution); for an absorber Im(k_z) < 0, which together
    with the exp(-i k_z z) convention of this module means exp(-i k_z d)
    decays. See the module docstring.

    Below the critical angle the radicand goes negative real and k_z becomes
    nearly pure negative-imaginary: exp(-i k_z d) then decays as
    exp(-|k_z| d), the evanescent total-external-reflection case. That falls
    out of the same expression - no special casing needed.
    """
    return np.sqrt((k0 * n) ** 2 - (k0 * sin_t0) ** 2 + 0j)


def _fresnel(kz_a, kz_b, n_a, n_b, pol: Pol):
    """Amplitude reflection coefficient at a single sharp interface a -> b.

    s: r = (kz_a - kz_b) / (kz_a + kz_b)
    p: r = (n_b^2 kz_a - n_a^2 kz_b) / (n_b^2 kz_a + n_a^2 kz_b)

    At EUV, where every n is within ~10% of 1, r_s and r_p differ by well
    under a percent at 6 deg incidence - so polarisation is a small effect
    for mask-level work, but NOT for high-NA optics at 20+ deg, and not for
    grazing-incidence metrology. Always state which you used.
    """
    if pol is Pol.S:
        num, den = (kz_a - kz_b), (kz_a + kz_b)
    elif pol is Pol.P:
        na2, nb2 = n_a ** 2, n_b ** 2
        num, den = (nb2 * kz_a - na2 * kz_b), (nb2 * kz_a + na2 * kz_b)
    else:
        raise ValueError("resolve Pol.UNPOL before calling _fresnel")
    return num / den


def _interface_factor(kz_a, kz_b, sigma, model: InterfaceModel):
    if model is InterfaceModel.SHARP or sigma == 0.0:
        return 1.0
    if model is InterfaceModel.NEVOT_CROCE:
        return np.exp(-2.0 * kz_a * kz_b * sigma ** 2)
    if model is InterfaceModel.DEBYE_WALLER:
        return np.exp(-2.0 * kz_a ** 2 * sigma ** 2)
    raise ValueError(model)


def _n_profile(stack: Stack, energy_ev: np.ndarray) -> list[np.ndarray]:
    """Complex n for [ambient, layer0..layerN-1, substrate] at each energy."""
    ns = [np.ones_like(energy_ev, dtype=complex)]
    ns += [l.material.n(energy_ev) for l in stack.layers]
    ns.append(stack.substrate.material.n(energy_ev))
    return ns


def amplitude(
    stack: Stack,
    *,
    energy_ev=None,
    wavelength_nm=None,
    aoi_deg: float | np.ndarray = 6.0,
    pol: Pol | str = Pol.S,
    interface: InterfaceModel | str = InterfaceModel.NEVOT_CROCE,
) -> np.ndarray:
    """Complex specular reflection amplitude r of the whole stack.

    Exactly one of energy_ev / wavelength_nm. Both it and aoi_deg are
    broadcast, so you can sweep wavelength, angle, or a 2-D grid of both.

    The phase of r is not decoration: it is what carries defect information
    into the image. A buried bump that barely changes |r| can still print,
    because it changes arg(r) across the pupil. Keep the complex value.
    """
    pol = Pol(pol)
    interface = InterfaceModel(interface)
    if pol is Pol.UNPOL:
        raise ValueError("amplitude() is per-polarisation; use reflectance()")

    if (energy_ev is None) == (wavelength_nm is None):
        raise ValueError("give exactly one of energy_ev / wavelength_nm")
    if wavelength_nm is not None:
        lam = np.atleast_1d(np.asarray(wavelength_nm, dtype=float))
        e = np.vectorize(lambda x: 1239.84198 / x)(lam)
    else:
        e = np.atleast_1d(np.asarray(energy_ev, dtype=float))
        lam = ev_to_nm(e)

    aoi = np.atleast_1d(np.asarray(aoi_deg, dtype=float))
    e, aoi = np.broadcast_arrays(e, aoi)
    lam = ev_to_nm(e)

    k0 = 2.0 * np.pi / lam
    sin_t0 = np.sin(np.deg2rad(aoi))

    ns = _n_profile(stack, e)
    kzs = [_kz(n, k0, sin_t0) for n in ns]

    # sigmas[j] = width of interface j (between medium j and j+1).
    sigmas = [l.sigma_nm for l in stack.layers] + [stack.substrate.sigma_nm]
    ds = [l.thickness_nm for l in stack.layers]

    N = len(stack)                      # number of real layers
    # Bottom interface: last real layer (index N) -> substrate (index N+1).
    r = _fresnel(kzs[N], kzs[N + 1], ns[N], ns[N + 1], pol)
    r = r * _interface_factor(kzs[N], kzs[N + 1], sigmas[N], interface)
    rho = r

    # Walk upward. At each step: add the round-trip phase of the layer just
    # below interface j, then combine with that interface's Fresnel r.
    #   rho_j = (r_j + rho_{j+1} p) / (1 + r_j rho_{j+1} p),  p = exp(-2 i kz d)
    for j in range(N - 1, -1, -1):
        p = np.exp(-2j * kzs[j + 1] * ds[j])         # layer j+1 in n-indexing
        r_j = _fresnel(kzs[j], kzs[j + 1], ns[j], ns[j + 1], pol)
        r_j = r_j * _interface_factor(kzs[j], kzs[j + 1], sigmas[j], interface)
        rho = (r_j + rho * p) / (1.0 + r_j * rho * p)

    return rho if rho.size > 1 else rho.reshape(())[()]


def reflectance(stack: Stack, **kw) -> np.ndarray:
    """|r|^2. Accepts pol='unpol' to average the two polarisations."""
    pol = Pol(kw.pop("pol", Pol.S))
    if pol is Pol.UNPOL:
        rs = amplitude(stack, pol=Pol.S, **kw)
        rp = amplitude(stack, pol=Pol.P, **kw)
        return 0.5 * (np.abs(rs) ** 2 + np.abs(rp) ** 2)
    return np.abs(amplitude(stack, pol=pol, **kw)) ** 2


# ---------------------------------------------------------------------------
# Peak characterisation - the three numbers that define a mirror
# ---------------------------------------------------------------------------

def spectrum(stack: Stack, lam_nm=None, **kw):
    """Convenience sweep. Returns (lam_nm, R)."""
    if lam_nm is None:
        lam_nm = np.linspace(12.5, 14.5, 801)
    lam_nm = np.asarray(lam_nm, dtype=float)
    return lam_nm, reflectance(stack, wavelength_nm=lam_nm, **kw)


def peak_metrics(stack: Stack, lam_nm=None, refine: bool = True, **kw) -> dict:
    """Peak reflectance, centroid wavelength, FWHM bandwidth, integrated R.

    These are the mirror's whole specification as far as a scanner cares:

    R_peak      - throughput. 13 mirrors at R=0.70 give 0.70^13 = 1.0%, which
                  is why a 1% absolute reflectance loss is a catastrophe and
                  why this project's sensitivity analysis is the point.
    lam_centroid- must match the source and every other mirror in the system.
                  A 0.05 nm mismatch between mirrors de-tunes the whole train.
    fwhm        - the bandwidth that is actually usable; ~0.5-0.6 nm for
                  Mo/Si. Narrower is not better: it tightens the matching
                  tolerance on every other mirror.
    R_integrated- throughput against a finite-bandwidth source.
    """
    lam, R = spectrum(stack, lam_nm, **kw)
    i = int(np.argmax(R))
    lam_pk, R_pk = lam[i], R[i]

    if refine and 0 < i < len(lam) - 1:
        # Parabolic refinement on the three points around the max - the grid
        # is rarely fine enough to land on the true peak.
        y0, y1, y2 = R[i - 1], R[i], R[i + 1]
        denom = y0 - 2 * y1 + y2
        if denom != 0:
            shift = 0.5 * (y0 - y2) / denom
            lam_pk = lam[i] + shift * (lam[i + 1] - lam[i - 1]) / 2
            R_pk = y1 - 0.25 * (y0 - y2) * shift

    half = R_pk / 2.0
    above = R >= half
    fwhm = np.nan
    if above.any():
        idx = np.flatnonzero(above)
        lo, hi = idx[0], idx[-1]
        # linear interpolation on each flank
        def cross(a, b):
            if R[b] == R[a]:
                return lam[a]
            return lam[a] + (half - R[a]) * (lam[b] - lam[a]) / (R[b] - R[a])
        l_lo = cross(lo - 1, lo) if lo > 0 else lam[0]
        l_hi = cross(hi + 1, hi) if hi < len(lam) - 1 else lam[-1]
        fwhm = abs(l_hi - l_lo)

    centroid = float(np.trapezoid(lam * R, lam) / np.trapezoid(R, lam))
    return {
        "R_peak": float(R_pk),
        "lam_peak_nm": float(lam_pk),
        "lam_centroid_nm": centroid,
        "fwhm_nm": float(fwhm),
        "R_integrated_nm": float(np.trapezoid(R, lam)),
    }


# ---------------------------------------------------------------------------
# Fields inside the stack
# ---------------------------------------------------------------------------

def field_profile(
    stack: Stack,
    *,
    energy_ev: float | None = None,
    wavelength_nm: float | None = LAMBDA_EUV_NM,
    aoi_deg: float = 6.0,
    pol: Pol | str = Pol.S,
    n_per_layer: int = 12,
):
    """|E|^2 and absorbed power density vs depth, for a single wavelength.

    WHY YOU WANT THIS
    -----------------
    The standing wave inside a Mo/Si stack is the physical explanation for
    almost every result in the project:

      * It shows the field decaying into the stack, which is why bilayer 55
        contributes nothing and why a defect buried 40 periods deep is
        invisible while the same defect at the top is fatal.
      * The absorption density (beta * |E|^2) peaks in the Mo layers, which
        is where the thermal load and the damage mechanism live.
      * The field antinode position relative to the Mo/Si interfaces is what
        gamma = 0.4 is really optimising. Plot it at gamma = 0.3, 0.4, 0.5
        and the optimum stops being a curve-fitting result and becomes
        obvious.

    Returns (z_nm, I, absorb) with z measured downward from the top surface.
    """
    pol = Pol(pol)
    if (energy_ev is None) == (wavelength_nm is None):
        raise ValueError("give exactly one of energy_ev / wavelength_nm")
    e = np.atleast_1d(float(energy_ev) if energy_ev is not None
                      else 1239.84198 / float(wavelength_nm))
    lam = ev_to_nm(e)
    k0 = 2 * np.pi / lam
    sin_t0 = np.sin(np.deg2rad(aoi_deg))

    ns = _n_profile(stack, e)
    kzs = [np.atleast_1d(_kz(n, k0, sin_t0))[0] for n in ns]
    ns = [np.atleast_1d(n)[0] for n in ns]
    ds = [l.thickness_nm for l in stack.layers]
    N = len(stack)

    # Pass 1 (bottom-up): rho_j = reflection amplitude looking down from just
    # below interface j-1, i.e. at the TOP of medium j. Store per medium.
    sigmas = [l.sigma_nm for l in stack.layers] + [stack.substrate.sigma_nm]
    interface = InterfaceModel.NEVOT_CROCE

    rho = np.zeros(N + 2, dtype=complex)   # rho[j] for medium j, j=0..N+1
    r_if = np.zeros(N + 1, dtype=complex)  # Fresnel r at interface j
    for j in range(N + 1):
        r_if[j] = _fresnel(kzs[j], kzs[j + 1], ns[j], ns[j + 1], pol) * \
            _interface_factor(kzs[j], kzs[j + 1], sigmas[j], interface)

    rho[N + 1] = 0.0
    cur = r_if[N]
    rho[N] = cur
    for j in range(N - 1, -1, -1):
        p = np.exp(-2j * kzs[j + 1] * ds[j])
        cur = (r_if[j] + cur * p) / (1.0 + r_if[j] * cur * p)
        rho[j] = cur
    # rho[j] as built is "looking down from medium j across interface j";
    # rho[0] is the stack reflectivity.

    # Pass 2 (top-down): propagate the downward amplitude A_j at the top of
    # each medium. Incident A_0 = 1.
    #   t_j = (1 + r_j) for s-pol in the kz formulation; in general
    #   A_{j+1} = A_j (1 + rho_j) / (1 + r_j rho_{j+1} p_{j+1}) ... rather than
    # chase algebra, use the standard relation
    #   A_{j+1} = A_j * (1 + rho_j) / (1 + rho_{j+1} * p_{j+1})
    # which follows from matching the total field at the interface.
    z_out, I_out, abs_out = [], [], []
    A = 1.0 + 0j
    z0 = 0.0
    for j in range(1, N + 1):
        d = ds[j - 1]
        p = np.exp(-2j * kzs[j] * d)
        A = A * (1.0 + rho[j - 1]) / (1.0 + rho[j] * p)
        zz = np.linspace(0.0, d, max(2, n_per_layer))
        # Total field in medium j: down-going A e^{i kz z} plus up-going
        # A rho[j] p e^{-i kz z}, with z from the top of the medium.
        E = A * (np.exp(-1j * kzs[j] * zz) + rho[j] * p * np.exp(1j * kzs[j] * zz))
        I = np.abs(E) ** 2
        beta = -ns[j].imag
        z_out.append(z0 + zz)
        I_out.append(I)
        abs_out.append(4 * np.pi * beta / lam[0] * I)
        z0 += d

    return (np.concatenate(z_out), np.concatenate(I_out), np.concatenate(abs_out))


def bragg_period_nm(
    wavelength_nm: float = LAMBDA_EUV_NM,
    aoi_deg: float = 6.0,
    n_mean: complex | float = 1.0,
    order: int = 1,
) -> float:
    r"""Corrected Bragg period.

    Uncorrected:   m * lambda = 2 d cos(theta)
    Corrected:     m * lambda = 2 d sqrt(<n>^2 - sin^2 theta)

    where <n> is the thickness-weighted mean index of the period. Because
    <n> < 1 in the EUV, the required d is LARGER than lambda/2cos(theta) -
    about 2-3% larger for Mo/Si. That 2-3% is ~0.2 nm of period, which is
    some 30 times the per-layer thickness control you need. Deriving this and
    checking it against a numerical peak search is exercise 02.
    """
    s = np.sin(np.deg2rad(aoi_deg))
    nm = complex(n_mean).real
    return order * wavelength_nm / (2.0 * np.sqrt(nm ** 2 - s ** 2))


def mean_index(stack: Stack, energy_ev: float, n_layers: int | None = None) -> complex:
    """Thickness-weighted mean n over the first `n_layers` (default: all)."""
    ls = stack.layers[:n_layers] if n_layers else stack.layers
    d = np.array([l.thickness_nm for l in ls])
    n = np.array([np.atleast_1d(l.material.n(energy_ev))[0] for l in ls])
    return complex(np.sum(n * d) / np.sum(d))


def bilayer_mean_index(stack: Stack, energy_ev: float,
                       skip_cap: bool = True) -> complex:
    """Mean n over ONE Mo/Si period, excluding any cap layer.

    Separate from `mean_index` because including the Ru cap is a mistake that
    looks harmless and isn't: Ru has delta = 0.114, half again Mo's, so one
    2.5 nm cap in an 8-layer average drags <n> down and inflates the
    predicted period. Use this for the Bragg estimate; use `mean_index` only
    when you genuinely want a whole-stack average.
    """
    ls = list(stack.layers)
    if skip_cap and ls and ls[0].tag == "cap":
        ls = ls[1:]
    # take layers until the material of ls[0] repeats - that is one period
    first = ls[0].material.name
    period = [ls[0]]
    for l in ls[1:]:
        if l.material.name == first:
            break
        period.append(l)
    d = np.array([l.thickness_nm for l in period])
    n = np.array([np.atleast_1d(l.material.n(energy_ev))[0] for l in period])
    return complex(np.sum(n * d) / np.sum(d))


def amplitude_profile(
    stack: Stack,
    d_local,
    *,
    wavelength_nm: float = LAMBDA_EUV_NM,
    aoi_deg: float = 6.0,
    pol: Pol | str = Pol.S,
    interface: InterfaceModel | str = InterfaceModel.NEVOT_CROCE,
) -> np.ndarray:
    """Reflection amplitude for MANY stacks that differ only in thicknesses.

    `d_local` has shape (n_layers, nx): column i is one stack's thickness
    vector, top-down. Returns r with shape (nx,).

    This is the same Parratt recursion as `amplitude`, but with the loop over
    the nx columns pushed into numpy instead of Python. The defect study
    evaluates thousands of columns at a time, so the difference is not
    cosmetic: the naive version takes minutes, this takes milliseconds. The
    recursion itself is unchanged - only one wavelength and angle, so n and
    k_z are scalars per layer and only the propagation phases vary with x.
    """
    pol = Pol(pol)
    interface = InterfaceModel(interface)
    d_local = np.asarray(d_local, dtype=float)
    if d_local.ndim != 2 or d_local.shape[0] != len(stack):
        raise ValueError(f"d_local must be ({len(stack)}, nx), got {d_local.shape}")

    e = np.atleast_1d(1239.84198 / float(wavelength_nm))
    k0 = 2.0 * np.pi / float(wavelength_nm)
    sin_t0 = np.sin(np.deg2rad(aoi_deg))

    ns = [complex(np.atleast_1d(n)[0]) for n in _n_profile(stack, e)]
    kzs = [complex(np.atleast_1d(_kz(np.array([n]), k0, sin_t0))[0]) for n in ns]
    sigmas = [l.sigma_nm for l in stack.layers] + [stack.substrate.sigma_nm]
    N = len(stack)

    r_if = np.empty(N + 1, dtype=complex)
    for j in range(N + 1):
        r_if[j] = _fresnel(kzs[j], kzs[j + 1], ns[j], ns[j + 1], pol) * \
            _interface_factor(kzs[j], kzs[j + 1], sigmas[j], interface)

    rho = np.full(d_local.shape[1], r_if[N], dtype=complex)
    for j in range(N - 1, -1, -1):
        p = np.exp(-2j * kzs[j + 1] * d_local[j])
        rho = (r_if[j] + rho * p) / (1.0 + r_if[j] * rho * p)
    return rho
