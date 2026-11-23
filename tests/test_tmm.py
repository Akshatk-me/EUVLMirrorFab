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
    InterfaceModel, Pol, amplitude, bilayer_mean_index, bragg_period_nm,
    energy_balance, field_profile,
    mean_index,
    peak_metrics, reflectance, transmission_amplitude,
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
    """Absorption sits in Mo - but by LESS than the material ratio alone.

    This test used to assert `mo > 3 * si` against a hardcoded 3. That
    threshold was calibrated while `field_profile` was over-counting
    absorption (it omitted Re(n) in eps'' = 2 n' n''), and the true ratio is
    ~2.84, so the old form failed once the physics was fixed. Rather than
    loosen the number, assert the two-sided mechanism, which is what the
    result actually says:

      upper bound - the per-volume absorption coefficient ratio,
        (beta Re n)_Mo / (beta Re n)_Si ~= 3.25. The measured ratio must be
        BELOW this, because the standing wave is deliberately arranged to put
        less field in the absorbing layer. That is what gamma ~ 0.4 buys, and
        it is the same physics as test_gamma_optimum_is_below_one_half.

      lower bound - absorption is still firmly concentrated in Mo.

    A ratio at or above the coefficient ratio would mean the field is not
    being pushed out of the Mo, i.e. the standing wave is misplaced.
    """
    st = periodic_mosi(40, cap=None, sigma_nm=0.0)
    z, I, A = field_profile(st, wavelength_nm=LAMBDA_EUV_NM, n_per_layer=24)
    labels = []
    for l in st.layers:
        labels += [l.material.name] * 24
    labels = np.array(labels)
    mo = A[labels == "Mo"].mean()
    si = A[labels == "Si"].mean()

    d_mo, b_mo = (v[0] for v in mt.MO.delta_beta(E_EUV_EV))
    d_si, b_si = (v[0] for v in mt.SI.delta_beta(E_EUV_EV))
    coeff_ratio = (b_mo * (1 - d_mo)) / (b_si * (1 - d_si))

    assert mo / si > 2.5, (mo, si)
    assert mo / si < coeff_ratio, (mo / si, coeff_ratio)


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


# --- energy conservation: rung 3 of the validation ladder -----------------
#
# These are the strongest tests in the file. R alone cannot distinguish a
# correct solver from several plausible wrong ones, because almost any bug
# still yields 0 <= R <= 1 with a peak near 13.5 nm. R + T + A = 1 is an
# identity, and a broken solver has no reason to satisfy it.
#
# Both of the following caught real bugs when first written:
#   * field_profile omitted the one-way propagator between layers, so the
#     downward amplitude never decayed across a layer  -> total = 1.066
#   * the absorbed power density omitted Re(n) in eps'' = 2 n' n''
#                                                        -> total = 1.015
# Keep them; they are cheap and they are load-bearing.


class _Lossless:
    """n = 1 - delta exactly, with beta = 0. Only for the R + T = 1 test."""

    def __init__(self, delta):
        self.delta = delta

    def n(self, energy_ev):
        e = np.atleast_1d(np.asarray(energy_ev, dtype=float))
        return np.full(e.shape, 1.0 - self.delta, dtype=complex)


def _lossless_like(stack):
    import dataclasses
    layers = [
        dataclasses.replace(l, material=_Lossless(0.0762 if i % 2 == 0 else 0.001))
        for i, l in enumerate(stack.layers)
    ]
    sub = dataclasses.replace(stack.substrate, material=_Lossless(0.02197))
    return Stack(layers=layers, substrate=sub)


@pytest.mark.parametrize("aoi", [0.0, 6.0, 20.0, 45.0])
def test_energy_conservation_lossless_is_exact(aoi):
    """With beta = 0 and sharp interfaces, R + T = 1 to round-off.

    This isolates `amplitude` and `transmission_amplitude`: no fields, no
    absorption bookkeeping. If this fails, nothing downstream matters.
    """
    st = _lossless_like(periodic_mosi(6, cap=None))
    b = energy_balance(st, wavelength_nm=LAMBDA_EUV_NM, aoi_deg=aoi)
    assert b["A"] == pytest.approx(0.0, abs=1e-12)
    assert b["R"] + b["T"] == pytest.approx(1.0, abs=1e-10)


@pytest.mark.parametrize("n_periods", [1, 2, 10, 40])
def test_energy_conservation_absorbing_stack(n_periods):
    """R + T + A = 1 for the real, absorbing stack with sharp interfaces.

    This is the only real test of `field_profile`, whose field-matching
    relation is derived in its comments but was wrong before this test
    existed. The tolerance is set by the depth sampling of the absorption
    integral, not by the physics - raise n_per_layer before suspecting the
    solver.
    """
    st = periodic_mosi(n_periods, cap=None)
    b = energy_balance(st, wavelength_nm=LAMBDA_EUV_NM, aoi_deg=6.0)
    assert b["total"] == pytest.approx(1.0, abs=1e-6)
    assert b["A"] > 0.0
    assert 0.0 <= b["T"] <= 1.0


@pytest.mark.parametrize("aoi", [0.0, 6.0, 20.0])
def test_energy_conservation_holds_off_normal(aoi):
    """The cos(theta_0) flux factor is easy to forget; at 20 deg it is 6%."""
    b = energy_balance(periodic_mosi(40, cap=None),
                       wavelength_nm=LAMBDA_EUV_NM, aoi_deg=aoi)
    assert b["total"] == pytest.approx(1.0, abs=1e-6)


def test_capped_stack_also_conserves():
    """The Ru cap is a different material with much higher beta - a good
    check that nothing is hardcoded to a two-material period."""
    b = energy_balance(periodic_mosi(40), wavelength_nm=LAMBDA_EUV_NM)
    assert b["total"] == pytest.approx(1.0, abs=1e-6)


def test_rough_interfaces_lose_energy_from_the_specular_beam():
    """Nevot-Croce and Debye-Waller do NOT conserve energy, by design.

    They remove light from the specular beam without saying where it goes.
    The deficit is the diffuse scatter - the flare that limits imaging
    contrast - so the residual is a usable upper bound on scatter. This test
    pins the SIGN and the fact that the model is flagged non-conserving, so
    nobody later reads that residual as a bug.
    """
    st = periodic_mosi(40, sigma_nm=0.4)
    sharp = energy_balance(st, interface=InterfaceModel.SHARP)
    assert sharp["conserving"] is True
    assert sharp["total"] == pytest.approx(1.0, abs=1e-5)

    for model in (InterfaceModel.NEVOT_CROCE, InterfaceModel.DEBYE_WALLER):
        rough = energy_balance(st, interface=model)
        assert rough["conserving"] is False
        # less specular reflectance than the sharp case ...
        assert rough["R"] < sharp["R"]
        # ... and the books no longer balance, in the direction of loss
        assert rough["total"] < 1.0


def test_transmission_falls_as_the_stack_thickens():
    """Sanity: a thicker stack passes less light into the substrate."""
    ts = [abs(transmission_amplitude(periodic_mosi(n, cap=None),
                                     wavelength_nm=LAMBDA_EUV_NM)) ** 2
          for n in (5, 10, 20, 40)]
    assert all(a > b for a, b in zip(ts, ts[1:]))


# --- rung 4: against a published MEASURED curve ---------------------------

def test_matches_attwood_measured_mo_si_mirror():
    """Validation-ladder rung 4, against a real measured mirror.

    Attwood, *Soft X-Rays and Extreme Ultraviolet Radiation*, Fig. 4.6 and the
    surrounding text: a 40-layer-pair Mo/Si mirror, d = 6.77 nm, gamma = 0.45,
    at 5 deg from normal. Coated by Montcalm (LLNL), measured by Underwood and
    Gullikson (LBNL). The book quotes:

        measured peak reflectivity   66.5% at 13.2 nm
        sharp-interface theory       74%
        Debye-Waller sigma needed to reconcile the two   6.5 Angstrom

    We reproduce all three to about a point of reflectance. The residual gap
    on the sharp-interface figure is expected and is called out by Attwood
    himself: density variations in the deposited layers and the accuracy of
    the scattering factors near the Si L-edge account for differences of
    order 2%. Our optical constants come from the CXRO tables at bulk density,
    so this is exactly that discrepancy.

    This test is the project's only anchor to measured data. If it drifts,
    suspect the material densities before the solver.
    """
    kw = dict(aoi_deg=5.0)
    st = periodic_mosi(40, period_nm=6.77, gamma=0.45, cap=None)
    m = peak_metrics(st, interface="sharp", **kw)
    assert m["R_peak"] == pytest.approx(0.74, abs=0.015)
    assert m["lam_peak_nm"] == pytest.approx(13.2, abs=0.05)

    rough = periodic_mosi(40, period_nm=6.77, gamma=0.45, cap=None, sigma_nm=0.65)
    md = peak_metrics(rough, interface="debye-waller", **kw)
    assert md["R_peak"] == pytest.approx(0.665, abs=0.015)


def test_interface_asymmetry_runs_the_way_rosen_measured():
    """The thick silicide interlayer forms when Mo is deposited onto Si.

    Rosen et al., Appl. Opt. 32, 6975 (1993), measured both interlayers by
    high-resolution electron microscopy on as-deposited Mo/Si:

        Mo-on-Si  ->  1.00 +/- 0.05 nm   (thick)
        Si-on-Mo  ->  0.50 +/- 0.04 nm   (thin)

    This project asserted the opposite until 2026-11-24, which cost 0.0073 of
    predicted reflectance. The test pins the direction so the inversion cannot
    come back silently, and it also pins the more interesting consequence:
    at matched TOTAL silicide, the arrangement nature actually produces beats
    the symmetric one, because the standing wave is not uniform across the
    period.
    """
    base = periodic_mosi(40, period_nm=6.951, gamma=0.4, cap=None)
    kw = dict(interface="sharp", aoi_deg=6.0)

    measured = peak_metrics(with_interdiffusion(base, 1.00, 0.50), **kw)["R_peak"]
    inverted = peak_metrics(with_interdiffusion(base, 0.50, 1.00), **kw)["R_peak"]
    symmetric = peak_metrics(with_interdiffusion(base, 0.75, 0.75), **kw)["R_peak"]

    # Placement matters at all: same total silicide, different mirror.
    assert measured != pytest.approx(symmetric, abs=1e-4)
    # And it matters in this direction.
    assert measured > symmetric > inverted


def test_scatter_estimate_respects_the_measured_upper_bound():
    """Our kinematic scatter bound agrees with the one published measurement.

    Gullikson et al., Proc. SPIE 3113 (1997), measured non-specular scatter at
    normal incidence from a Mo/Si multilayer and found total integrated
    scatter below 1% of the incident intensity. The energy-balance deficit
    under a rough interface model is an upper bound on that same quantity, so
    at the interface width that reproduces a real measured mirror it must come
    out at or just under one percent - and slightly high is expected, since
    Gullikson notes dynamical effects reduce the true scatter below the
    kinematic estimate near the Bragg peak.
    """
    st = periodic_mosi(40, period_nm=6.951, gamma=0.4, cap=None, sigma_nm=0.65)
    # residual = 1 - (R + T + A), so for a non-conserving model it is already
    # positive and equals the fraction removed from the specular beam.
    deficit = energy_balance(st, interface=InterfaceModel.NEVOT_CROCE)["residual"]
    assert 0.0 < deficit < 0.012, deficit
