"""Correctness anchors for the two-dimensional defect machinery.

Every one of these rests on the same idea: a two-dimensional profile that
does not vary along y IS an infinite ridge, so the 2-D code must reproduce
the 1-D code exactly on such a profile. That is an identity rather than an
approximation - in the relaxation law the wavenumber sqrt(kx^2 + ky^2)
collapses to |kx| when ky = 0, and in the pupil the disc f^2 <= f_max^2
collapses to |fx| <= f_max along the line fy = 0.

So these tests establish that the 2-D functions are the 1-D functions plus an
axis, not a reimplementation that happens to look similar. Only once that
holds is the round-defect comparison in studies/07 worth anything.
"""

import numpy as np
import pytest

from euvml import defects as df
from euvml.stack import periodic_mosi

NX, NY, LX = 128, 32, 1000.0
DX = LX / NX
XC = np.arange(NX) * DX - LX / 2
ST = periodic_mosi(40, period_nm=6.951, gamma=0.4, cap=None)
MODEL = df.GrowthModel(nu=df.nu_from_smoothing_length(7.0, 6.951, 2), m=2)


def _ridge(height=1.0, fwhm=50.0):
    h1 = df.gaussian_bump(XC, height, fwhm)
    return h1, np.tile(h1, (NY, 1))


def test_2d_growth_of_a_ridge_is_the_1d_answer():
    h1, h2 = _ridge()
    D1 = df.grow_profile(ST, h1, DX, MODEL)
    D2 = df.grow_profile_2d(ST, h2, DX, MODEL, dy_nm=DX)
    assert np.max(np.abs(D2[:, NY // 2, :] - D1)) < 1e-12


def test_2d_reflectance_of_a_ridge_is_the_1d_answer():
    h1, h2 = _ridge()
    r1 = df.local_reflectance_map(
        ST, df.grow_profile(ST, h1, DX, MODEL), aoi_deg=6.0, interface="sharp")
    r2 = df.local_reflectance_map_2d(
        ST, df.grow_profile_2d(ST, h2, DX, MODEL, dy_nm=DX),
        aoi_deg=6.0, interface="sharp")
    assert np.max(np.abs(r2[NY // 2] - r1)) < 1e-12


@pytest.mark.parametrize("defocus", [0.0, 100.0])
def test_2d_aerial_image_of_a_ridge_is_the_1d_answer(defocus):
    """The circular pupil must reduce to the 1-D pupil along fy = 0.

    This is the test that would catch a wrong defocus scaling: the quadratic
    phase has to use the wafer-side frequency in both routines, and an error
    there shows up out of focus while looking perfect at best focus - which
    is why best focus alone is not accepted here.
    """
    h1, h2 = _ridge()
    r1 = df.local_reflectance_map(
        ST, df.grow_profile(ST, h1, DX, MODEL), aoi_deg=6.0, interface="sharp")
    r2 = df.local_reflectance_map_2d(
        ST, df.grow_profile_2d(ST, h2, DX, MODEL, dy_nm=DX),
        aoi_deg=6.0, interface="sharp")
    _, I1 = df.aerial_image(r1, DX, defocus_nm=defocus)
    _, _, I2 = df.aerial_image_2d(r2, DX, dy_nm=DX, defocus_nm=defocus)
    assert np.max(np.abs(I2[NY // 2] - I1)) < 1e-9


def test_a_round_defect_is_smoothed_harder_than_a_ridge():
    """Growth discriminates by shape, and this is the direction.

    A round bump carries content at sqrt(kx^2 + ky^2), which exceeds |kx| for
    a ridge of the same width, so the relaxation attenuates it more. The
    effect is strongest for narrow defects, which is the physically
    interesting part: narrow round defects are better protected by the
    coating process than the 1-D model suggests.
    """
    xx, yy = np.meshgrid(XC, np.arange(NY) * DX - NY * DX / 2)
    rr = np.hypot(xx, yy)
    prev = None
    for fwhm in (100.0, 50.0, 25.0):
        sig = fwhm / (2 * np.sqrt(2 * np.log(2)))
        ridge = df.grow_profile(
            ST, df.gaussian_bump(XC, 1.0, fwhm), DX, MODEL)[-1][NX // 2]
        round_ = df.grow_profile_2d(
            ST, np.exp(-0.5 * (rr / sig) ** 2), DX, MODEL,
            dy_nm=DX)[-1][NY // 2, NX // 2]
        assert round_ < ridge, (fwhm, round_, ridge)
        ratio = round_ / ridge
        if prev is not None:
            assert ratio < prev, "the gap must widen as the defect narrows"
        prev = ratio
