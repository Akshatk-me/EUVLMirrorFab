"""Correctness anchors for the rigorous solver.

The whole value of `rcwa` is that it is an INDEPENDENT check on `tmm` and on
the columnar approximation in `defects`. That is worth nothing unless the
rigorous solver is itself right, so these tests come before any result is
quoted from it.

The first test is the load-bearing one. With no lateral variation the
permittivity is constant, its convolution matrix is diagonal, the diffraction
orders stop coupling, and the zeroth order reduces to exactly the problem
`tmm.amplitude` solves. Agreement is therefore required by theory rather than
hoped for, and any discrepancy beyond round-off is a bug.
"""

import numpy as np
import pytest

from euvml import rcwa
from euvml.constants import E_EUV_EV, LAMBDA_EUV_NM
from euvml.stack import Layer, Stack, periodic_mosi
from euvml.tmm import InterfaceModel, Pol, amplitude
from euvml.materials import MO, SI, SIO2


def _eps_sub(stack):
    return complex(stack.substrate.material.n(E_EUV_EV).reshape(-1)[0]) ** 2


def _tmm_r(stack, aoi):
    return complex(np.atleast_1d(amplitude(
        stack, wavelength_nm=LAMBDA_EUV_NM, aoi_deg=aoi, pol=Pol.S,
        interface=InterfaceModel.SHARP))[0])


@pytest.mark.parametrize("n_periods", [1, 5, 40])
@pytest.mark.parametrize("aoi", [0.0, 6.0, 20.0])
def test_flat_stack_reproduces_the_transfer_matrix(n_periods, aoi):
    """The theorem: no lateral structure means RCWA order 0 IS the TMM answer.

    This covers a 40-period stack specifically, because a thick stack is what
    exposes a wrong branch choice for k_z. With the branch wrong the
    evanescent orders grow instead of decaying through the cascade and the
    result diverges, which a one-period test would not reveal.
    """
    st = periodic_mosi(n_periods, period_nm=6.951, gamma=0.4, cap=None)
    sl = rcwa.slices_from_stack(st, E_EUV_EV, nx=1)
    out = rcwa.solve(sl, period_nm=500.0, eps_out=_eps_sub(st),
                     wavelength_nm=LAMBDA_EUV_NM, aoi_deg=aoi, n_orders=11)
    assert out["r0"] == pytest.approx(_tmm_r(st, aoi), rel=1e-10, abs=1e-12)


def test_flat_stack_puts_nothing_into_the_other_orders():
    """A mirror with no lateral structure cannot diffract."""
    st = periodic_mosi(40, period_nm=6.951, gamma=0.4, cap=None)
    sl = rcwa.slices_from_stack(st, E_EUV_EV, nx=1)
    out = rcwa.solve(sl, period_nm=500.0, eps_out=_eps_sub(st), aoi_deg=6.0,
                     n_orders=11)
    others = np.delete(np.abs(out["r"]), len(out["r"]) // 2)
    assert np.max(others) < 1e-12


def test_single_interface_matches_fresnel():
    """The simplest case the solver should get right, independent of tmm."""
    st = Stack((Layer(SI, 50.0),), Layer(MO, np.inf))
    sl = [rcwa.Slice(np.array([complex(SI.n(E_EUV_EV).reshape(-1)[0]) ** 2]), 50.0)]
    eps_mo = complex(MO.n(E_EUV_EV).reshape(-1)[0]) ** 2
    out = rcwa.solve(sl, period_nm=400.0, eps_out=eps_mo, aoi_deg=6.0, n_orders=7)
    assert out["r0"] == pytest.approx(_tmm_r(st, 6.0), rel=1e-10, abs=1e-12)


def test_staircase_converges_on_the_exact_answer():
    """Running a ZERO defect through the slicing machinery must converge.

    This separates discretisation error from defect physics. If it did not
    converge, every number in studies/06 would be measuring the staircase
    rather than the approximation it is meant to test.
    """
    st = periodic_mosi(40, period_nm=6.951, gamma=0.4, cap=None)
    from euvml import defects as df
    nx = 64
    D0 = df.grow_profile(
        st, np.zeros(nx), 1000.0 / nx,
        df.GrowthModel(nu=df.nu_from_smoothing_length(7.0, 6.951, 2), m=2))
    exact = abs(_tmm_r(st, 6.0))
    errs = []
    for dz in (1.4, 0.7, 0.35):
        sl = rcwa.slices_from_stack(st, E_EUV_EV, deviations=D0, dz_nm=dz)
        out = rcwa.solve(sl, period_nm=1000.0, eps_out=_eps_sub(st),
                         aoi_deg=6.0, n_orders=11)
        errs.append(abs(abs(out["r0"]) - exact))
    assert errs[0] > errs[1] > errs[2], errs
    assert errs[-1] < 1e-3, errs


def test_a_defect_actually_diffracts():
    """Sanity: lateral structure must put light into non-zero orders.

    The columnar approximation cannot do this at all, which is the whole
    reason this module exists.
    """
    from euvml import defects as df
    st = periodic_mosi(40, period_nm=6.951, gamma=0.4, cap=None)
    nx, lam_x = 128, 1000.0
    xc = np.arange(nx) * (lam_x / nx) - lam_x / 2
    D = df.grow_profile(
        st, df.gaussian_bump(xc, 1.0, 50.0), lam_x / nx,
        df.GrowthModel(nu=df.nu_from_smoothing_length(7.0, 6.951, 2), m=2))
    sl = rcwa.slices_from_stack(st, E_EUV_EV, deviations=D, dz_nm=0.7)
    out = rcwa.solve(sl, period_nm=lam_x, eps_out=_eps_sub(st), aoi_deg=6.0,
                     n_orders=31)
    others = np.delete(out["R"], len(out["R"]) // 2)
    assert np.sum(others) > 1e-6
    assert out["R_total"] <= 1.0


def test_even_order_count_is_rejected():
    """Order 0 has to be in the retained set or the incident wave has no home."""
    st = periodic_mosi(1, cap=None)
    sl = rcwa.slices_from_stack(st, E_EUV_EV, nx=1)
    with pytest.raises(ValueError, match="odd"):
        rcwa.solve(sl, period_nm=400.0, eps_out=_eps_sub(st), n_orders=10)
