"""Correctness anchors for the optical model.

Every test here exists because the corresponding bug is easy to write and
hard to notice: a wrong sign makes a mirror that reflects 300%, a wrong
Fresnel branch makes absorption negative, a wrong period makes a beautiful
peak at the wrong wavelength. Run `pytest -q` before believing any figure.
"""

import numpy as np
import pytest

from euvml import materials as mt
from euvml.constants import E_EUV_EV, LAMBDA_EUV_NM
from euvml.stack import Layer, Stack, periodic_mosi, with_interdiffusion
from euvml.tmm import (
    Pol, amplitude, bilayer_mean_index, bragg_period_nm, field_profile,
    mean_index,
    peak_metrics, reflectance,
)


# --- optical constants ----------------------------------------------------

def test_optical_constants_match_literature():
    """Mo and Si at 13.5 nm against the standard CXRO values."""
    d_mo, b_mo = (v[0] for v in mt.MO.delta_beta(E_EUV_EV))
    d_si, b_si = (v[0] for v in mt.SI.delta_beta(E_EUV_EV))
    assert d_mo == pytest.approx(0.0762, rel=0.02)
    assert b_mo == pytest.approx(0.00643, rel=0.05)
    assert d_si == pytest.approx(0.00100, abs=2e-4)
    assert b_si == pytest.approx(0.00183, rel=0.05)


def test_mo_si_contrast_is_the_whole_point():
    """delta(Mo) >> delta(Si) but beta(Si) < beta(Mo): that asymmetry is why
    this material pair works at 13.5 nm."""
    d_mo, b_mo = (v[0] for v in mt.MO.delta_beta(E_EUV_EV))
    d_si, b_si = (v[0] for v in mt.SI.delta_beta(E_EUV_EV))
    assert d_mo / d_si > 50
    assert b_si < b_mo


def test_formula_parsing():
    assert mt.parse_formula("MoSi2") == {"Mo": 1.0, "Si": 2.0}
    assert mt.parse_formula("B4C") == {"B": 4.0, "C": 1.0}
    assert mt.parse_formula("SiO2") == {"Si": 1.0, "O": 2.0}
    with pytest.raises(ValueError):
        mt.parse_formula("Xx2")


# --- sign conventions -----------------------------------------------------

def test_reflectance_never_exceeds_unity():
    """The classic sign bug produces R > 1. Sweep hard and check."""
    st = periodic_mosi(60, sigma_nm=0.4)
    for aoi in (0.0, 6.0, 20.0, 45.0, 80.0):
        for pol in (Pol.S, Pol.P):
            R = reflectance(st, wavelength_nm=np.linspace(5, 30, 200),
                            aoi_deg=aoi, pol=pol)
            assert np.all(R >= 0.0)
            assert np.all(R <= 1.0 + 1e-9), f"R>1 at {aoi} deg, {pol}"


def test_thick_absorber_approaches_single_surface_fresnel():
    """A semi-infinite slab must give the bare Fresnel reflectivity."""
    thick = Stack((Layer(mt.MO, 5000.0),), Layer(mt.MO, np.inf))
    n = complex(np.atleast_1d(mt.MO.n(E_EUV_EV))[0])
    th = np.deg2rad(6.0)
    kz0 = np.cos(th)
    kz1 = np.sqrt(n ** 2 - np.sin(th) ** 2)
    r_exact = abs((kz0 - kz1) / (kz0 + kz1)) ** 2
    R = reflectance(thick, wavelength_nm=LAMBDA_EUV_NM, aoi_deg=6.0,
                    pol=Pol.S, interface="sharp")
    assert float(R) == pytest.approx(r_exact, rel=1e-6)


def test_single_interface_reflectivity_is_tiny():
    """One Si/Mo interface reflects ~1e-3. This is WHY we need 40 periods."""
    st = Stack((Layer(mt.SI, 1000.0),), Layer(mt.MO, np.inf))
    R = float(reflectance(st, wavelength_nm=LAMBDA_EUV_NM, aoi_deg=6.0,
                          interface="sharp"))
    assert 1e-5 < R < 1e-2


def test_zero_thickness_layers_are_transparent():
    base = periodic_mosi(10, cap=None)
    padded = Stack(
        base.layers + (Layer(mt.B4C, 0.0),), base.substrate)
    a = amplitude(base, wavelength_nm=LAMBDA_EUV_NM, interface="sharp")
    b = amplitude(padded, wavelength_nm=LAMBDA_EUV_NM, interface="sharp")
    assert complex(a) == pytest.approx(complex(b), rel=1e-10)


# --- the physics the project is about -------------------------------------

def test_peak_reflectance_in_the_right_ballpark():
    """An ideal, sharp-interface 50-period Mo/Si stack should land near the
    theoretical ~0.74-0.75; with realistic roughness it must drop."""
    ideal = periodic_mosi(50, period_nm=6.99, gamma=0.4, sigma_nm=0.0)
    m = peak_metrics(ideal, interface="sharp", aoi_deg=6.0)
    assert 0.65 < m["R_peak"] < 0.80, m
    assert 13.0 < m["lam_peak_nm"] < 14.0, m
    assert 0.3 < m["fwhm_nm"] < 0.9, m

    rough = periodic_mosi(50, period_nm=6.99, gamma=0.4, sigma_nm=0.8)
    mr = peak_metrics(rough, interface="nevot-croce", aoi_deg=6.0)
    assert mr["R_peak"] < m["R_peak"] - 0.05


def test_bragg_correction_raises_the_period():
    """Because <n> < 1 in the EUV, the true period exceeds lambda/(2 cos)."""
    st = periodic_mosi(40)
    nm = bilayer_mean_index(st, E_EUV_EV)
    d_naive = bragg_period_nm(n_mean=1.0, aoi_deg=6.0)
    d_corr = bragg_period_nm(n_mean=nm, aoi_deg=6.0)
    assert d_corr > d_naive
    assert 1.01 < d_corr / d_naive < 1.06


def test_bragg_estimate_is_good_but_not_exact():
    """The hierarchy of period estimates - the point of exercise 02.

    naive  lambda/(2 cos theta)                -> ~2.4% low  (0.16 nm!)
    mean-n lambda/(2 sqrt(<n>^2 - sin^2))      -> ~0.9% high (0.06 nm)
    numerical peak search                      -> exact by definition

    The residual 0.9% is NOT numerical error. The mean-index formula averages
    the index but ignores the phase shift picked up on reflection at each
    individual Mo/Si interface; that phase is what moves the true resonance.
    No analytic one-liner recovers it, which is why real multilayer design is
    always a numerical optimisation.
    """
    nm = bilayer_mean_index(periodic_mosi(40), E_EUV_EV)
    d_naive = bragg_period_nm(n_mean=1.0, aoi_deg=6.0)
    d_mean = bragg_period_nm(n_mean=nm, aoi_deg=6.0)

    ds = np.linspace(6.7, 7.2, 101)
    peaks = np.array([
        peak_metrics(periodic_mosi(40, period_nm=float(d), gamma=0.4),
                     interface="sharp")["lam_peak_nm"] for d in ds])
    d_true = float(np.interp(13.5, peaks, ds))

    assert d_naive < d_true < d_mean
    assert abs(d_mean / d_true - 1) < 0.02
    assert abs(d_naive / d_true - 1) > 0.015


def test_more_periods_saturate_not_improve_forever():
    """Absorption caps the useful stack depth - the reason 40-60 is standard."""
    R = [peak_metrics(periodic_mosi(n, sigma_nm=0.0), interface="sharp")["R_peak"]
         for n in (10, 20, 40, 80, 160)]
    assert R[0] < R[1] < R[2]            # still growing
    assert R[4] - R[3] < 0.002           # saturated
    assert R[4] < 0.85


def test_gamma_optimum_is_below_one_half():
    """Mo is the absorber, so the optimum Mo fraction is ~0.4, not 0.5."""
    gammas = np.linspace(0.2, 0.7, 26)
    Rs = [peak_metrics(periodic_mosi(50, gamma=float(g)),
                       interface="sharp")["R_peak"] for g in gammas]
    g_best = gammas[int(np.argmax(Rs))]
    assert 0.3 < g_best < 0.5, g_best


def test_interdiffusion_costs_reflectance():
    base = periodic_mosi(50, sigma_nm=0.0)
    sil = with_interdiffusion(base, 0.5, 1.0)
    r0 = peak_metrics(base, interface="sharp")["R_peak"]
    r1 = peak_metrics(sil, interface="sharp")["R_peak"]
    assert r1 < r0
    assert len(sil) > len(base)


def test_roughness_models_agree_at_normal_incidence_for_weak_absorption():
    """Nevot-Croce and Debye-Waller coincide when kz_a ~ kz_b."""
    st = periodic_mosi(20, sigma_nm=0.3)
    kw = dict(wavelength_nm=LAMBDA_EUV_NM, aoi_deg=0.0)
    a = float(reflectance(st, interface="nevot-croce", **kw))
    b = float(reflectance(st, interface="debye-waller", **kw))
    assert a == pytest.approx(b, rel=0.25)


# --- fields ---------------------------------------------------------------

def test_field_profile_decays_and_absorption_is_positive():
    st = periodic_mosi(60, period_nm=6.99, gamma=0.4, cap=None)
    z, I, A = field_profile(st, wavelength_nm=LAMBDA_EUV_NM, aoi_deg=6.0)
    assert np.all(np.isfinite(I)) and np.all(I >= 0)
    assert np.all(A >= -1e-12)
    top = I[z < 50].max()
    deep = I[z > 300].max()
    assert deep < 0.25 * top, (top, deep)


def test_absorption_is_concentrated_in_mo():
    """Integrated absorption density should be far higher in Mo than Si."""
    st = periodic_mosi(40, cap=None, sigma_nm=0.0)
    z, I, A = field_profile(st, wavelength_nm=LAMBDA_EUV_NM, n_per_layer=24)
    # rebuild the material label per sample point
    labels = []
    for l in st.layers:
        labels += [l.material.name] * 24
    labels = np.array(labels)
    mo = A[labels == "Mo"].mean()
    si = A[labels == "Si"].mean()
    assert mo > 3 * si, (mo, si)


def test_amplitude_profile_matches_scalar_amplitude():
    """The vectorised defect-study solver must agree with the scalar one."""
    from euvml.tmm import amplitude_profile
    st = periodic_mosi(30, sigma_nm=0.3)
    rng = np.random.default_rng(1)
    d = st.thicknesses()[:, None] * (1 + rng.normal(0, 0.01, (len(st), 7)))
    got = amplitude_profile(st, d, wavelength_nm=LAMBDA_EUV_NM, aoi_deg=6.0)
    for i in range(7):
        want = complex(amplitude(st.with_thicknesses(d[:, i]),
                                 wavelength_nm=LAMBDA_EUV_NM, aoi_deg=6.0))
        assert got[i] == pytest.approx(want, rel=1e-10)
