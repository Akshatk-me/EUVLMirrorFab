r"""Substrate defects: how a bump or pit propagates through the stack and what
it does to the reflected field.

THE THREE QUESTIONS, AND WHICH MODEL ANSWERS EACH
=================================================

1. "A substrate bump is 2 nm high and 50 nm wide. What does the top of the
   40-period stack look like?"
      -> `grow_profile`. A kinematic growth model with surface relaxation.
         This is where *defect smoothing* comes from, and it is the reason
         narrow defects are less dangerous than wide ones of the same height.

2. "What is the complex reflected field just above that deformed stack?"
      -> `local_reflectance_map`. Column-by-column TMM. Cheap, intuitive,
         and WRONG for narrow defects - see the validity section.

3. "Will it print?"
      -> `aerial_image`. Push the field through a finite-NA pupil. A defect
         that perturbs the near field at spatial frequencies the pupil
         cannot pass does not print, no matter how ugly the near field is.
         This is the whole basis of a printability spec.

THE SMOOTHING MODEL
-------------------
During growth, the surface both replicates what is under it and relaxes. In
spatial-frequency space, for a deposited increment tau, each Fourier
component of the surface height is multiplied by

    a(k) = exp(-nu * k^m * tau)

  * m = 2  : STEARNS' OWN CHOICE, and the one to default to. Stearns (1992)
             Eq. (19) writes the relaxation as a linearized Langevin equation
             with an isotropic DIFFUSION term, nu * grad^2 f - not grad^4.
             His Eq. (52), the continuous-film limit, is
                 T(s;t) = exp(-4 pi^2 nu t s^2) h_sub(s)
             and since our k = 2 pi s, that is exactly exp(-nu k^2 tau) in the
             convention used here. He also gives a per-interface replication
             factor, Eq. (48), a(s) = 1 / (1 + 4 pi^2 nu t s^2) - a LORENTZIAN,
             which is not the same as applying the exponential layer by layer.
             Physically: viscous flow / evaporation-condensation, or an
             effective law for ion-assisted smoothing.
  * m = 4  : surface diffusion (Mullins). Plausible for mobile adatoms at
             sputtering energies, and it WAS this module's default - but that
             was never sourced, and it disagrees with Stearns, whom the module
             cites. Smooths short wavelengths ferociously: halving the lateral
             feature size raises the smoothing exponent 16-fold.
  * m = 1  : often used as an empirical fit to measured multilayer data.

THE EXPONENT IS NOT A DETAIL - IT MOVES THE HEADLINE RESULT
-----------------------------------------------------------
The through-stack knee scales as (tau_total/tau_bilayer)^(1/m) * L_s. For a
40-bilayer stack that is 2.51x L_s at m=4 but 6.32x L_s at m=2. With
L_s = 7 nm the knee moves from 18 nm to 44 nm, and the survival of a 50 nm
defect drops from 0.985 to 0.457. At m=4 smoothing does not protect you across
the 10-100 nm critical band; at m=2 it bites hard inside it. Report defect
conclusions as bounds across both until the exponent is settled against
measured Mo/Si PSD data.

`nu` has units nm^(m-1) and must be *calibrated*, not guessed. In Stearns
(1992) nu is swept as a free parameter (his Fig. 7), not fitted to Mo/Si, so
that paper fixes the FORM of the law but not its magnitude - an absolute value
for sputtered Mo/Si is still outstanding. A convenient way to parameterise it
here is the "smoothing length" L_s, the lateral period at which one bilayer of
growth attenuates the profile by 1/e. Note Stearns quotes the HALF-amplitude
thickness instead, t = 1/(4 pi^2 nu s^2), so his convention differs from ours
by ln 2. Use `nu_from_smoothing_length`, and state both the number and the
exponent you chose.

The same machinery generates *intrinsic* roughness if you add a random
increment at each layer (`roughness_growth=...`), which reproduces the
observed saturation of multilayer roughness: new roughness is injected at
every layer and relaxed away at a rate that grows with k, so the PSD reaches
a steady state instead of growing without bound.

VALIDITY - READ THIS BEFORE QUOTING A NUMBER
--------------------------------------------
`local_reflectance_map` makes the *columnar / thin-element* approximation:
each lateral position is treated as an independent 1-D stack. It is sound
when the defect's lateral scale is large compared with both the wavelength
(13.5 nm) and the depth light penetrates into the stack (~100-150 nm for
Mo/Si). For a 50 nm wide defect it is NOT sound: light entering at one
lateral position exits at another, and there is real diffraction inside the
stack. The model will typically overestimate the perturbation's sharpness.

So: use it for trends, scaling, and "which regime am I in", and say in your
report that quantitative printability for sub-100 nm defects needs a rigorous
solver - RCWA (for periodic/array cases) or FDTD/FEM (for isolated defects).
Knowing *why* the cheap model fails, and at what feature size, is a better
result than an unlabelled number from an expensive one.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .constants import LAMBDA_EUV_NM
from .stack import Stack
from .tmm import InterfaceModel, Pol, amplitude_profile


# ---------------------------------------------------------------------------
# Defect shapes on the substrate
# ---------------------------------------------------------------------------

def gaussian_bump(x_nm, height_nm: float, fwhm_nm: float, x0_nm: float = 0.0):
    """Gaussian bump (height > 0) or pit (height < 0).

    Gaussian because it is smooth, has one obvious width parameter, and has a
    Gaussian spectrum - so you can predict analytically how the k^m smoothing
    law will attenuate it before you run anything. A good first check of your
    own understanding: for a Gaussian of FWHM w, which Fourier components
    dominate, and what does exp(-nu k^4 tau) do to them?
    """
    x = np.asarray(x_nm, dtype=float)
    sigma = fwhm_nm / (2.0 * np.sqrt(2.0 * np.log(2.0)))
    return height_nm * np.exp(-0.5 * ((x - x0_nm) / sigma) ** 2)


def particle_bump(x_nm, radius_nm: float, x0_nm: float = 0.0):
    """Spherical particle sitting on the substrate: a circular cap profile.

    Sharper-edged than a Gaussian, so it carries much more high-k content -
    and is therefore smoothed much harder by the growth model. Compare the
    two shapes at matched height and width; the difference is a real,
    reportable result about which defect *shapes* matter.
    """
    x = np.asarray(x_nm, dtype=float)
    d = np.abs(x - x0_nm)
    out = np.zeros_like(x)
    m = d < radius_nm
    out[m] = np.sqrt(radius_nm ** 2 - d[m] ** 2)
    return out


def scratch_pit(x_nm, depth_nm: float, width_nm: float, x0_nm: float = 0.0):
    """Flat-bottomed trench - a polishing scratch or an etch pit."""
    x = np.asarray(x_nm, dtype=float)
    return np.where(np.abs(x - x0_nm) <= width_nm / 2.0, -abs(depth_nm), 0.0)


# ---------------------------------------------------------------------------
# Growth / smoothing
# ---------------------------------------------------------------------------

def nu_from_smoothing_length(L_s_nm: float, tau_nm: float, m: int = 4) -> float:
    """Pick `nu` from an intuitive calibration point.

    Defines nu so that a lateral feature of period L_s is attenuated by
    exactly 1/e after depositing `tau` nm:

        nu * (2 pi / L_s)^m * tau = 1

    Typical reported smoothing lengths for sputtered Mo/Si are of order a few
    nm to a few tens of nm. Pick a value, cite your source, and show the
    sensitivity of your conclusions to it.
    """
    k = 2.0 * np.pi / L_s_nm
    return 1.0 / (k ** m * tau_nm)


@dataclass
class GrowthModel:
    """Kinematic growth with relaxation; optional intrinsic roughness."""

    nu: float                      # relaxation coefficient, nm^(m-1)
    m: int = 4                     # 4 = surface diffusion, 2 = viscous, 1 = empirical
    roughness_growth_nm: float = 0.0   # intrinsic r.m.s. added per nm deposited
    rng_seed: int | None = 0

    def relax(self, h, dx_nm: float, tau_nm: float) -> np.ndarray:
        """Attenuate the surface profile by one deposition increment."""
        H = np.fft.rfft(h)
        k = 2.0 * np.pi * np.fft.rfftfreq(h.size, d=dx_nm)
        return np.fft.irfft(H * np.exp(-self.nu * k ** self.m * tau_nm), n=h.size)


def grow_profile(stack: Stack, h_substrate, dx_nm: float,
                 model: GrowthModel) -> np.ndarray:
    """Propagate a substrate profile up through the stack.

    Returns `D`, the height DEVIATION of each interface from its nominal flat
    position, with shape (len(stack) + 1, nx):

        D[0]   = the substrate deviation (what you passed in)
        D[j]   = deviation of the top surface of the j-th DEPOSITED layer
        D[-1]  = deviation of the finished mirror's top surface

    Deviations, not absolute heights, because that is what the smoothing law
    acts on and what every plot in the defect study wants. To recover absolute
    interface positions add the cumulative nominal thickness - `local_
    reflectance_map` does that for you.

    Note the index flip: `stack.layers` is stored top-down (optical order)
    but growth happens bottom-up, so this walks `reversed(stack.layers)`.
    Mixing those up is the single most likely bug in your own defect code -
    it silently gives you a mirror grown upside down, which looks plausible
    and is wrong.
    """
    h = np.asarray(h_substrate, dtype=float).copy()
    nx = h.size
    rng = np.random.default_rng(model.rng_seed)

    out = np.empty((len(stack) + 1, nx))
    out[0] = h
    for j, layer in enumerate(reversed(stack.layers), start=1):
        tau = layer.thickness_nm
        h = model.relax(h, dx_nm, tau)
        if model.roughness_growth_nm > 0.0:
            # white intrinsic roughness, injected then relaxed next step;
            # this competition is what makes the roughness saturate.
            h = h + rng.normal(0.0, model.roughness_growth_nm * np.sqrt(tau), nx)
        out[j] = h
    return out


def replication_factor(stack: Stack, dx_nm: float, model: GrowthModel,
                       nx: int = 4096) -> tuple[np.ndarray, np.ndarray]:
    """Through-stack attenuation vs lateral period: the smoothing transfer fn.

    Returns (period_nm, factor). factor = 1 means the defect reaches the top
    surface unchanged (dangerous); factor ~ 0 means the stack has buried it.

    This single curve is the most quotable result of the defect study: it
    converts a substrate-inspection spec (a defect of height h and width w)
    into a top-surface amplitude, and hence into a printability answer. The
    knee of this curve is where your substrate polishing spec should sit.
    """
    tau_total = stack.total_thickness_nm
    k = 2.0 * np.pi * np.fft.rfftfreq(nx, d=dx_nm)[1:]
    factor = np.exp(-model.nu * k ** model.m * tau_total)
    return 2.0 * np.pi / k, factor


# ---------------------------------------------------------------------------
# Optical response
# ---------------------------------------------------------------------------

def local_reflectance_map(
    stack: Stack,
    H,
    *,
    wavelength_nm: float = LAMBDA_EUV_NM,
    aoi_deg: float = 6.0,
    pol: Pol | str = Pol.S,
    interface: InterfaceModel | str = InterfaceModel.NEVOT_CROCE,
) -> np.ndarray:
    """Complex reflected amplitude r(x) in the columnar approximation.

    `H` is the deviation array from `grow_profile`. Local layer thicknesses
    are the nominal thickness plus the difference of the deviations bounding
    that layer, and the column's top-surface deviation is folded in as an
    extra propagation phase:

        r_local(x) -> r_stack(x) * exp(2 i k0 cos(theta) * h_top(x))

    That phase term matters more than the thickness term for a smoothly
    replicated defect: a bump that propagates coherently to the top changes
    almost no layer thickness, yet shifts the whole column up, imprinting a
    pure phase ripple on the reflected wave. Phase defects are exactly the
    class of EUV mask defect that is hardest to find and hardest to repair,
    and this is where that falls out of the model.
    """
    H = np.asarray(H, dtype=float)
    if H.shape[0] != len(stack) + 1:
        raise ValueError(f"H has {H.shape[0]} surfaces, expected {len(stack)+1}")
    nx = H.shape[1]

    # Local thickness of each deposited layer = nominal + change in deviation
    # across it. D is bottom-up; stack.layers is top-down.
    d_nom_bottom_up = stack.thicknesses()[::-1][:, None]
    d_local = d_nom_bottom_up + np.diff(H, axis=0)     # (n_layers, nx)
    d_optical = d_local[::-1]                          # back to top-down

    if np.any(d_optical <= 0):
        bad = int(np.sum(d_optical <= 0))
        raise ValueError(
            f"{bad} sample(s) have non-positive local thickness. The defect "
            "is steep enough to break the columnar picture outright - reduce "
            "its height/slope, or move to a rigorous solver."
        )

    k0 = 2.0 * np.pi / wavelength_nm
    cos_t = np.cos(np.deg2rad(aoi_deg))
    h_top = H[-1]

    r = amplitude_profile(stack, d_optical, wavelength_nm=wavelength_nm,
                          aoi_deg=aoi_deg, pol=pol, interface=interface)
    # extra round-trip phase from the raised/lowered top surface
    return r * np.exp(2j * k0 * cos_t * h_top)


def aerial_image(r_x, dx_nm: float, *, na: float = 0.33,
                 wavelength_nm: float = LAMBDA_EUV_NM,
                 reduction: float = 4.0,
                 defocus_nm: float = 0.0,
                 magnify: bool = True):
    """Low-pass the near field through a circular pupil -> printed intensity.

    Returns (x_nm, I) with I normalised so that a defect-free field gives 1.

    The pupil cutoff is the whole story. At the MASK, the collected spatial
    frequency limit is NA/(reduction * lambda), so for NA = 0.33, 4x
    reduction, 13.5 nm:

        k_max = 0.33 / (4 * 13.5 nm)  ->  smallest resolved period ~164 nm

    Anything finer than that in the near field is simply not transmitted. So
    a 30 nm wide phase bump does not print *as a 30 nm feature*; it prints as
    a blurred intensity dip whose depth depends on its integrated phase. That
    is why "defect height" alone is a bad spec and why printability specs are
    written against the aerial image, not the surface metrology.

    DEFOCUS IS NOT OPTIONAL FOR PHASE DEFECTS
    -----------------------------------------
    At best focus a slowly varying pure phase perturbation produces almost no
    intensity change: |r e^{i phi(x)}|^2 = |r|^2. Run a wide, smooth bump
    through this function at defocus_nm = 0 and you will correctly get ~0% CD
    change - and would wrongly conclude it is harmless. Phase defects reveal
    themselves through focus, as an asymmetric, defocus-dependent signature,
    and they also shift feature placement. So:

      * always report a through-focus series, not a single best-focus number;
      * treat large smooth phase errors as a placement/overlay problem rather
        than an intensity problem.

    `defocus_nm` is specified in WAFER-side nanometres and applied as the
    standard quadratic pupil phase exp(i * pi * lambda_w * z * f_w^2), where
    wafer-side quantities follow from the reduction: lambda is unchanged by
    the projection optic, wafer-side spatial frequency is f_mask * reduction,
    and wafer-side NA is na.

    Set magnify=False to stay in mask coordinates (useful for comparing with
    an AFM profile); the default returns wafer-scale coordinates.
    """
    r_x = np.asarray(r_x, dtype=complex)
    nx = r_x.size
    fx = np.fft.fftfreq(nx, d=dx_nm)             # cycles / nm, mask scale
    f_max = na / (reduction * wavelength_nm)
    pupil = (np.abs(fx) <= f_max).astype(float)

    H = pupil.astype(complex)
    if defocus_nm != 0.0:
        # wafer-side spatial frequency and the usual quadratic defocus phase
        fw = fx * reduction
        H = H * np.exp(1j * np.pi * wavelength_nm * defocus_nm * fw ** 2)

    R = np.fft.fft(r_x)
    field = np.fft.ifft(R * H)
    I = np.abs(field) ** 2

    # normalise against the unperturbed level, taken from the array edges
    edge = max(4, nx // 32)
    ref = 0.5 * (I[:edge].mean() + I[-edge:].mean())
    I = I / ref if ref > 0 else I

    x = (np.arange(nx) - nx // 2) * dx_nm
    if magnify:
        x = x / reduction      # mask nm -> wafer nm
    return x, I


def printability_metrics(x_nm, I) -> dict:
    """Numbers a mask-shop decision is actually made on.

    cd_change_pct : intensity dip depth, the usual proxy for CD error. The
        conventional printability threshold in the literature is a few
        percent CD change (often quoted as <=10% of the target CD, with 2-3%
        as a conservative working limit). Pick one, cite it, use it
        consistently.
    fwhm_nm : how wide the printed signature is - sets whether a repair has
        to be localised or can be spread out.
    """
    I = np.asarray(I, dtype=float)
    x = np.asarray(x_nm, dtype=float)
    i0 = int(np.argmin(I))
    dip = 1.0 - I[i0]
    half = 1.0 - dip / 2.0
    below = I <= half
    fwhm = float(np.ptp(x[below])) if below.any() else 0.0
    return {
        "dip_frac": float(dip),
        "cd_change_pct": float(100.0 * dip),
        "x_center_nm": float(x[i0]),
        "fwhm_nm": fwhm,
        "peak_overshoot_frac": float(I.max() - 1.0),
    }


# ---------------------------------------------------------------------------
# Two dimensions
# ---------------------------------------------------------------------------
#
# Everything above treats a defect as an infinitely long ridge, because the
# profile is a function of x alone. A real defect is a round bump, and a round
# bump scatters differently: its light spreads over a two-dimensional pupil
# instead of a one-dimensional slice of one, and the volume of material
# displaced for a given height and width is different too.
#
# The functions below are the same physics with the extra axis carried
# through. They are cheap, because the columnar approximation treats every
# position independently and `amplitude_profile` already solves tens of
# thousands of columns at once.
#
# THE SELF-CHECK: a 2-D profile that does not vary along y is a ridge, and
# must reproduce the 1-D answer exactly. In the relaxation that happens
# because k = sqrt(kx^2 + ky^2) collapses to |kx| when ky = 0, so it is an
# identity rather than an approximation. `tests/test_defects_2d.py` pins it.


def grow_profile_2d(stack: Stack, h_substrate, dx_nm: float,
                    model: GrowthModel, dy_nm: float | None = None):
    """Propagate a 2-D substrate profile up through the stack.

    `h_substrate` has shape (ny, nx); the result has shape
    (len(stack) + 1, ny, nx) and follows the same bottom-up ordering and sign
    convention as `grow_profile` - deviations are HEIGHTS, so positive is a
    bump sitting closer to the top.
    """
    if dy_nm is None:
        dy_nm = dx_nm
    h = np.asarray(h_substrate, dtype=float).copy()
    ny, nx = h.shape
    rng = np.random.default_rng(model.rng_seed)

    kx = 2.0 * np.pi * np.fft.rfftfreq(nx, d=dx_nm)[None, :]
    ky = 2.0 * np.pi * np.fft.fftfreq(ny, d=dy_nm)[:, None]
    k = np.sqrt(kx ** 2 + ky ** 2)

    out = np.empty((len(stack) + 1, ny, nx))
    out[0] = h
    for j, layer in enumerate(reversed(stack.layers), start=1):
        tau = layer.thickness_nm
        H = np.fft.rfft2(h)
        h = np.fft.irfft2(H * np.exp(-model.nu * k ** model.m * tau), s=(ny, nx))
        if model.roughness_growth_nm > 0.0:
            h = h + rng.normal(0.0, model.roughness_growth_nm * np.sqrt(tau),
                               (ny, nx))
        out[j] = h
    return out


def local_reflectance_map_2d(stack: Stack, H, **kw) -> np.ndarray:
    """Complex reflected amplitude r(x, y), columnar approximation.

    `H` is the deviation array from `grow_profile_2d`, shape
    (n_interfaces, ny, nx). Returns r with shape (ny, nx).

    This flattens the two lateral axes and defers to the 1-D routine, which
    is legitimate precisely because the columnar approximation treats every
    lateral position as independent - the same property that makes it wrong
    for narrow defects, as Section 9 of the report establishes.
    """
    H = np.asarray(H, dtype=float)
    n_if, ny, nx = H.shape
    r = local_reflectance_map(stack, H.reshape(n_if, ny * nx), **kw)
    return r.reshape(ny, nx)


def aerial_image_2d(r_xy, dx_nm: float, *, dy_nm: float | None = None,
                    na: float = 0.33, wavelength_nm: float = LAMBDA_EUV_NM,
                    reduction: float = 4.0, defocus_nm: float = 0.0,
                    magnify: bool = True):
    """Low-pass a 2-D near field through a CIRCULAR pupil.

    Returns (x_nm, y_nm, I). The pupil is a disc in two-dimensional spatial
    frequency, which is the substantive difference from `aerial_image`: a
    1-D calculation implicitly keeps every spatial frequency along y, whereas
    a real pupil truncates both axes together.
    """
    if dy_nm is None:
        dy_nm = dx_nm
    r = np.asarray(r_xy, dtype=complex)
    ny, nx = r.shape
    fx = np.fft.fftfreq(nx, d=dx_nm)[None, :]
    fy = np.fft.fftfreq(ny, d=dy_nm)[:, None]
    f2 = fx ** 2 + fy ** 2
    f_max = na / (reduction * wavelength_nm)

    Hp = (f2 <= f_max ** 2).astype(complex)
    if defocus_nm != 0.0:
        Hp = Hp * np.exp(1j * np.pi * wavelength_nm * defocus_nm
                         * f2 * reduction ** 2)
    I = np.abs(np.fft.ifft2(np.fft.fft2(r) * Hp)) ** 2

    # Normalise against the unperturbed level, averaged over all FOUR
    # corners rather than one. Two reasons. A single corner is a fragile
    # reference, since whatever residual ripple happens to sit there biases
    # every number downstream. And averaging four corners makes this
    # agree EXACTLY with the 1-D routine for a profile that does not vary
    # along y: for such a field the two left corners both equal the mean of
    # the left edge and the two right corners the mean of the right edge, so
    # the average reduces to the 1-D convention. Using one corner left a
    # constant 0.2% offset between the two routines, which is small but is
    # the kind of thing that quietly becomes a "2-D effect".
    edge = max(2, nx // 32)
    ref = 0.25 * float(np.mean(I[:edge, :edge]) + np.mean(I[:edge, -edge:])
                       + np.mean(I[-edge:, :edge]) + np.mean(I[-edge:, -edge:]))
    I = I / ref if ref > 0 else I

    x = (np.arange(nx) - nx // 2) * dx_nm
    y = (np.arange(ny) - ny // 2) * dy_nm
    if magnify:
        x, y = x / reduction, y / reduction
    return x, y, I
