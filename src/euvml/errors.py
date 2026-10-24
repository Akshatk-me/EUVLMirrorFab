"""Deposition error models: how a real tool fails to make the ideal stack.

The point of this module is to separate error *kinds*, because they have
completely different optical signatures and completely different process
fixes. Lumping them into one "thickness error" number is the mistake this
module exists to prevent.

  RANDOM (uncorrelated layer-to-layer)
      Shot-to-shot noise in deposition rate or shutter timing. Zero-mean,
      so the mean period is right. Effect: the Bragg peak stays put and
      loses height - it is a *dephasing* loss, like Debye-Waller. Fix:
      better rate control, in-situ monitoring.

  DRIFT (slow monotonic change through the stack)
      Target erosion, chamber conditioning, temperature ramp. The period at
      the top differs from the bottom, so different depths resonate at
      different wavelengths. Effect: peak broadens AND shifts; can become
      visibly asymmetric. Fix: rate feedback, or deliberately compensate.

  GRADIENT (lateral, across the substrate)
      Non-uniform flux across a 6-inch mask blank or a curved mirror.
      Effect: the centre wavelength varies across the optic - the famous
      "centre wavelength uniformity" spec, typically held to ~0.01-0.02 nm
      across a mask. Fix: substrate rotation, shaped masks/shields.

  SYSTEMATIC OFFSET (every layer wrong by the same amount)
      A miscalibrated rate. Effect: pure wavelength shift, no peak loss at
      all. This is the most benign error and also the easiest to miss,
      because the mirror looks perfect - just at the wrong wavelength.
      It is only fatal because it must match 10+ other mirrors.

  DEPTH-GRADED (intentional, not an error)
      A deliberately chirped period, used to broaden the angular bandwidth
      for high-NA optics. Included here so you can tell deliberate chirp
      from accidental drift.

A note on what "tolerance" means here. The thickness control required is set
by the phase budget: an error dz in one layer costs phase 4*pi*dz/lambda. To
keep the stack coherent you need the ACCUMULATED phase error over ~40 periods
small, so per-layer errors must stay around or below ~0.01 nm r.m.s. - a
fraction of an atomic spacing. That is the central manufacturing fact of EUV
optics, and quantifying it is deliverable 2.
"""

from __future__ import annotations

import numpy as np

from .stack import Stack


def apply_thickness_errors(stack: Stack, dz_nm) -> Stack:
    """Add an absolute per-layer thickness error vector (nm)."""
    d = stack.thicknesses() + np.asarray(dz_nm, dtype=float)
    if np.any(d <= 0):
        raise ValueError("error vector drove a thickness non-positive")
    return stack.with_thicknesses(d)


def random_errors(stack: Stack, sigma_nm: float, rng=None) -> np.ndarray:
    """Zero-mean i.i.d. Gaussian thickness error, one draw per layer."""
    rng = np.random.default_rng(rng)
    return rng.normal(0.0, sigma_nm, size=len(stack))


def correlated_errors(stack: Stack, sigma_nm: float, corr_layers: float,
                      rng=None) -> np.ndarray:
    """Gaussian errors with exponential correlation over `corr_layers`.

    Real deposition noise is not white: a rate excursion lasts several
    layers. Correlation makes errors *much* more damaging than the same
    r.m.s. of white noise, because neighbouring layers no longer cancel.
    Demonstrating that is one of the more useful results you can produce -
    it says the process spec should be on the rate's low-frequency drift,
    not just its instantaneous scatter.
    """
    rng = np.random.default_rng(rng)
    n = len(stack)
    i = np.arange(n)
    C = sigma_nm ** 2 * np.exp(-np.abs(i[:, None] - i[None, :]) / max(corr_layers, 1e-9))
    # Cholesky with a jitter floor; C is PSD but can be numerically marginal.
    L = np.linalg.cholesky(C + 1e-12 * np.eye(n) * sigma_nm ** 2)
    return L @ rng.normal(size=n)


def drift_errors(stack: Stack, total_drift_frac: float,
                 profile: str = "linear") -> np.ndarray:
    """Monotonic fractional thickness drift from substrate (bottom) to top.

    `total_drift_frac` = 0.01 means the top of the stack is deposited 1%
    thicker than the bottom. Sign matters: positive = thicker at the top.
    """
    n = len(stack)
    # layers are stored top-down, so index 0 is the LAST deposited
    frac_from_bottom = np.linspace(1.0, 0.0, n)
    if profile == "linear":
        f = frac_from_bottom
    elif profile == "sqrt":
        f = np.sqrt(frac_from_bottom)
    elif profile == "exp":
        f = 1.0 - np.exp(-3.0 * frac_from_bottom)
        f /= f.max()
    else:
        raise ValueError(f"unknown drift profile {profile!r}")
    return stack.thicknesses() * total_drift_frac * f


def scale_errors(stack: Stack, frac: float) -> np.ndarray:
    """Uniform fractional thickness offset - a pure rate miscalibration."""
    return stack.thicknesses() * frac


def depth_graded(stack: Stack, d_top_nm: float, d_bottom_nm: float,
                 power: float = 1.0) -> Stack:
    """Rebuild the stack with a chirped period (intentional depth grading).

    Keeps gamma and material order, varies the period from d_top at the
    surface to d_bottom at the substrate as a power law. Used for broadband
    or wide-angle mirrors: the top periods handle one angle/wavelength, the
    deeper ones another. Costs peak reflectance, buys bandwidth - and that
    trade is a genuinely interesting thing to quantify for high-NA.
    """
    d = stack.thicknesses()
    n = len(stack)
    t = np.linspace(0.0, 1.0, n) ** power     # 0 at top, 1 at substrate
    # current nominal period, inferred from the mean of a 2-layer group
    scale = (d_top_nm + (d_bottom_nm - d_top_nm) * t)
    # normalise by the stack's own mean period so gamma is preserved
    mean_period = 2.0 * d.mean()
    return stack.with_thicknesses(d * scale / mean_period)


def lateral_gradient_wavelength_shift(
    stack: Stack, frac_per_mm: float, positions_mm, *, aoi_deg: float = 6.0,
) -> tuple[np.ndarray, np.ndarray]:
    """Centre-wavelength variation across an optic with a linear flux gradient.

    Returns (positions_mm, lam_centroid_nm). This is directly comparable to
    a published "centre wavelength uniformity" map, and connects a process
    number (flux non-uniformity, %/mm) to a specification number (nm of
    wavelength spread), which is exactly the kind of bridge your report
    should be making.
    """
    from .tmm import peak_metrics   # local import: avoids a cycle
    x = np.asarray(positions_mm, dtype=float)
    lam = np.empty_like(x)
    for i, xi in enumerate(x):
        st = apply_thickness_errors(stack, scale_errors(stack, frac_per_mm * xi))
        lam[i] = peak_metrics(st, aoi_deg=aoi_deg)["lam_centroid_nm"]
    return x, lam


def monte_carlo(stack: Stack, make_errors, n_trials: int = 200, *,
                rng=None, metric: str = "R_peak", **peak_kw) -> np.ndarray:
    """Sample one peak metric over many error realisations.

    `make_errors(stack, rng) -> dz_nm`. Returns the metric for each trial.

    Report the whole distribution, not just the mean. Yield is set by the
    tail: a process whose mean R is 0.70 but whose 5th percentile is 0.66 is
    a different process from one with the same mean and a 0.695 fifth
    percentile, and only the second one ships.
    """
    from .tmm import peak_metrics
    rng = np.random.default_rng(rng)
    out = np.empty(n_trials)
    for i in range(n_trials):
        st = apply_thickness_errors(stack, make_errors(stack, rng))
        out[i] = peak_metrics(st, **peak_kw)[metric]
    return out
