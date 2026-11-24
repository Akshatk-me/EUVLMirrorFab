r"""Rigorous coupled-wave analysis: rung 5 of the validation ladder.

WHY THIS EXISTS
===============
`defects.local_reflectance_map` treats every lateral position as an
independent 1-D stack. That approximation needs the defect to be wide
compared with both the wavelength (13.5 nm) and the depth light penetrates
the stack (~125 nm), and the defects the literature calls critical are
10-100 nm wide. So the cheap model is least trustworthy exactly where the
answer matters, and the printability map in studies/05 carries a line drawn
across it saying so.

This module exists to find out how wrong it is, at one or two points. It is
deliberately NOT a general-purpose solver:

  * TE / s-polarisation only. The project works at 6 deg from normal where
    the two polarisations differ by well under a percent, and s is what
    `tmm.amplitude` uses by default.
  * 1-D periodicity (grooves along y, variation along x). Real defects are
    2-D; see the limitations list in the report.
  * No conical mounting.

THE SELF-CHECK THAT MAKES IT TRUSTWORTHY
----------------------------------------
Remove the lateral variation and epsilon(x) becomes constant, its Toeplitz
matrix becomes diagonal, the diffraction orders decouple, and the zeroth
order MUST reproduce `tmm.amplitude` exactly. That is not a sanity check that
happens to pass - it is a theorem about the two formulations, so any
disagreement beyond round-off is a bug in this file. `tests/test_rcwa.py`
pins it at several angles and stack depths before any defect is simulated.
This is the same laddering that caught the two absorption bugs in `tmm`.

CONVENTIONS, LOCKED TO THE REST OF THE PROJECT
----------------------------------------------
Lengths in nm, angles from the surface NORMAL, index n = 1 - delta - i*beta,
and the downward propagator exp(-i k_z d) - all as in `tmm`. The branch of
k_z is chosen so that Re(k_z) >= 0 for propagating orders and Im(k_z) <= 0
for evanescent ones, which makes every exponential in the S-matrix cascade
have magnitude <= 1. Getting that branch wrong is the classic way to make an
RCWA code that "works" for a thin stack and explodes for a thick one, and a
40-period Mo/Si stack is thick enough to expose it immediately.

WHY S-MATRICES RATHER THAN TRANSFER MATRICES
--------------------------------------------
Same reason `tmm` uses Parratt recursion: a 280 nm stack sliced finely enough
to staircase a deformed interface runs to hundreds of slices, and a transfer
matrix product accumulates exp(+|k_z| d) factors from the evanescent orders
that overflow long before the bottom. The Redheffer star product below only
ever multiplies decaying exponentials.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .constants import LAMBDA_EUV_NM


# ---------------------------------------------------------------------------
# Geometry description
# ---------------------------------------------------------------------------

@dataclass
class Slice:
    """One z-slice of the structure, laterally periodic in x.

    `eps_x` is the permittivity sampled on a uniform grid across ONE period,
    starting at x = 0. `thickness_nm` is the slice depth. A slice whose
    `eps_x` is constant is homogeneous and is handled analytically, which is
    both faster and exactly what the self-check needs.
    """

    eps_x: np.ndarray        # complex, shape (nx,)
    thickness_nm: float

    @property
    def is_homogeneous(self) -> bool:
        e = np.asarray(self.eps_x)
        return bool(np.allclose(e, e.flat[0], rtol=0, atol=1e-14))


def _toeplitz_eps(eps_x: np.ndarray, n_orders: int) -> np.ndarray:
    """Convolution matrix of eps(x), built from its Fourier coefficients.

    Element (m, n) is the (m - n)-th Fourier coefficient of eps, which is the
    standard Laurent rule. For TE polarisation the Laurent rule converges
    properly, so no inverse-rule correction is needed here - that correction
    (Li's factorisation) matters for TM, which this module does not do.
    """
    nx = eps_x.size
    # f[k] = (1/nx) sum_j eps_j exp(-2 pi i k j / nx), for k = -(N-1)..(N-1)
    f = np.fft.fft(eps_x) / nx
    idx = np.arange(n_orders)
    diff = idx[:, None] - idx[None, :]          # m - n
    return f[np.mod(diff, nx)]


def _kz_branch(lam: np.ndarray, k0: float) -> np.ndarray:
    """k_z from lambda = (k_z/k0)^2, on the branch this project uses.

    Propagating orders get Re(k_z) >= 0; evanescent orders get Im(k_z) <= 0.
    Both choices make exp(-i k_z d) decay or oscillate rather than blow up,
    which is what keeps the S-matrix cascade stable.
    """
    kz = k0 * np.sqrt(np.asarray(lam, dtype=complex))
    kz = np.where(kz.imag > 0, -kz, kz)
    kz = np.where((kz.imag == 0) & (kz.real < 0), -kz, kz)
    return kz


# ---------------------------------------------------------------------------
# The solver
# ---------------------------------------------------------------------------

def _slice_modes(sl: Slice, Kx2: np.ndarray, k0: float, n_orders: int):
    """Eigenmodes of one slice: returns (W, kz).

    The TE coupled-wave equation reduces to an eigenproblem for
    M = E - Kx^2, whose eigenvalues are (k_z/k0)^2 and whose eigenvectors W
    give the lateral profile of each mode.

    A homogeneous slice is diagonal in this basis, so W = I and the orders
    never mix. Short-circuiting that case is not merely an optimisation: it
    removes any dependence on the eigensolver's arbitrary ordering and sign
    of eigenvectors, which is what lets the flat-stack check agree with `tmm`
    to round-off rather than merely closely.
    """
    if sl.is_homogeneous:
        eps = complex(np.asarray(sl.eps_x).flat[0])
        W = np.eye(n_orders, dtype=complex)
        kz = _kz_branch(eps - np.diag(Kx2), k0)
        return W, kz
    E = _toeplitz_eps(sl.eps_x, n_orders)
    M = E - Kx2
    lam, W = np.linalg.eig(M)
    return W, _kz_branch(lam, k0)


def _star(SA, SB):
    """Redheffer star product of two scattering matrices.

    Each S is (S11, S12, S21, S22) with the usual meaning: S11 reflects a
    downward wave back up, S21 transmits it down, and so on.
    """
    A11, A12, A21, A22 = SA
    B11, B12, B21, B22 = SB
    I = np.eye(A11.shape[0], dtype=complex)
    D = np.linalg.solve(I - B11 @ A22, B11)
    F = np.linalg.solve(I - A22 @ B11, A22)
    S11 = A11 + A12 @ D @ A21
    S12 = A12 @ np.linalg.solve(I - B11 @ A22, B12)
    S21 = B21 @ np.linalg.solve(I - A22 @ B11, A21)
    S22 = B22 + B21 @ F @ B12
    return (S11, S12, S21, S22)


def _interface_S(W1, V1, W2, V2):
    """Scattering matrix of the interface between two mode bases.

    Matching E_y and H_x across the boundary gives

        W1 (a1 + b1) = W2 (a2 + b2)
        V1 (a1 - b1) = V2 (a2 - b2)

    which rearranges into the pair below. For two homogeneous media this
    collapses to the s-polarisation Fresnel coefficient
    (kz1 - kz2)/(kz1 + kz2), identical to `tmm._fresnel`, which is why the
    flat-stack self-check works.
    """
    A = np.linalg.solve(W2, W1)
    B = np.linalg.solve(V2, V1)
    I = np.eye(A.shape[0], dtype=complex)
    P = 0.5 * (A + B)        # maps a1 -> a2 part
    Q = 0.5 * (A - B)        # maps a1 -> b2 part
    Pinv = np.linalg.inv(P)
    S11 = -Pinv @ Q          # reflection, down -> up, in medium 1
    S12 = Pinv               # transmission up -> up
    S21 = P - Q @ Pinv @ Q   # transmission down -> down
    S22 = Q @ Pinv
    return (S11, S12, S21, S22)


def solve(
    slices: list[Slice],
    period_nm: float,
    *,
    eps_in: complex = 1.0 + 0j,
    eps_out: complex,
    wavelength_nm: float = LAMBDA_EUV_NM,
    aoi_deg: float = 6.0,
    n_orders: int = 21,
) -> dict:
    """Reflected diffraction orders of a laterally periodic layered stack.

    Returns a dict with the complex reflected amplitudes `r` (one per
    retained order), their diffraction efficiencies `R`, the order indices
    `orders`, and `R_total`.

    `n_orders` must be odd; the retained orders run from -(n-1)/2 to +(n-1)/2
    with the zeroth order in the middle. Convergence in this number is the
    thing to check before believing any result - see
    `test_rcwa_converges_in_order_count`.
    """
    if n_orders % 2 == 0:
        raise ValueError("n_orders must be odd so that order 0 is included")
    k0 = 2.0 * np.pi / wavelength_nm
    m = np.arange(n_orders) - (n_orders - 1) // 2

    # In-plane wavevector of each order, normalised to k0. The incident
    # medium sets the zeroth order; the grating adds m * lambda / period.
    n_in = np.sqrt(eps_in)
    Kx = np.real(n_in) * np.sin(np.deg2rad(aoi_deg)) + m * wavelength_nm / period_nm
    Kx2 = np.diag(Kx ** 2)

    # Half-infinite media above and below.
    kz_in = _kz_branch(eps_in - Kx ** 2, k0)
    kz_out = _kz_branch(eps_out - Kx ** 2, k0)
    I = np.eye(n_orders, dtype=complex)
    W_in, V_in = I, np.diag(kz_in / k0)
    W_out, V_out = I, np.diag(kz_out / k0)

    # Start from the identity S-matrix and cascade downward.
    Z = np.zeros((n_orders, n_orders), dtype=complex)
    S = (Z.copy(), I.copy(), I.copy(), Z.copy())

    W_prev, V_prev = W_in, V_in
    for sl in slices:
        W, kz = _slice_modes(sl, Kx2, k0, n_orders)
        V = W @ np.diag(kz / k0)
        S = _star(S, _interface_S(W_prev, V_prev, W, V))
        # Propagate through the slice. |X| <= 1 by the branch choice above.
        X = np.diag(np.exp(-1j * kz * sl.thickness_nm))
        S = _star(S, (Z.copy(), X.copy(), X.copy(), Z.copy()))
        W_prev, V_prev = W, V
    S = _star(S, _interface_S(W_prev, V_prev, W_out, V_out))

    # Unit-amplitude incident wave in order 0 only.
    inc = np.zeros(n_orders, dtype=complex)
    inc[(n_orders - 1) // 2] = 1.0
    r = S[0] @ inc

    # Diffraction efficiency carries the ratio of normal energy flux, which
    # for TE is Re(kz_m) / Re(kz_0) - the same factor as in tmm.energy_balance.
    kz0 = kz_in[(n_orders - 1) // 2]
    R = np.abs(r) ** 2 * np.real(kz_in) / np.real(kz0)
    R = np.where(np.real(kz_in) > 0, R, 0.0)      # evanescent orders carry none
    return {"orders": m, "r": r, "R": R, "R_total": float(np.sum(R)),
            "r0": complex(r[(n_orders - 1) // 2]),
            "R0": float(R[(n_orders - 1) // 2])}


# ---------------------------------------------------------------------------
# Turning a Stack (and optionally a defect) into slices
# ---------------------------------------------------------------------------

def slices_from_stack(stack, energy_ev: float, nx: int = 1,
                      deviations=None, dz_nm: float | None = None):
    """Build the slice list for a Stack, optionally deformed by a defect.

    `deviations` is the array returned by `defects.grow_profile`: shape
    (n_interfaces, nx), giving how far each interface has moved from its
    nominal depth at each lateral position. Passing None gives the flat
    stack, which is the self-check case.

    With a defect present the interfaces are no longer planar, so the
    structure has to be staircased in z: each thin slice is assigned, at each
    lateral position, whichever material occupies that depth. `dz_nm` sets
    that resolution and is the dominant convergence parameter after the
    order count - too coarse and the staircase itself becomes the error being
    measured.
    """
    mats = [l.material for l in stack.layers]
    d = np.array([l.thickness_nm for l in stack.layers], dtype=float)
    eps = np.array([complex(m.n(energy_ev).reshape(-1)[0]) ** 2 for m in mats])

    if deviations is None:
        return [Slice(np.full(nx, eps[j]), float(d[j])) for j in range(len(d))]

    D = np.asarray(deviations, dtype=float)
    nx = D.shape[1]
    # Nominal interface depths from the top, then displaced. grow_profile
    # returns interfaces bottom-up while the stack is stored top-down, so the
    # deviation array is reversed here. Mixing that up silently builds the
    # mirror upside down - the same trap documented in defects.grow_profile.
    edges_nom = np.concatenate([[0.0], np.cumsum(d)])
    disp = D[::-1]                                   # (n_layers+1, nx)
    # MINUS, not plus. grow_profile returns HEIGHTS: a positive deviation is a
    # bump, meaning the interface sits closer to the top, i.e. at smaller z.
    # Adding it buries the bump instead of raising it, which flips the sign of
    # the reflected phase - the first defect run did exactly that and produced
    # -42 deg where the analytic answer is +49 deg.
    edges = edges_nom[:, None] - disp

    if dz_nm is None:
        dz_nm = float(np.min(d)) / 4.0
    z_max = float(np.max(edges[-1]))
    z_min = float(np.min(edges[0]))
    nz = max(1, int(np.ceil((z_max - z_min) / dz_nm)))
    z_edges = np.linspace(z_min, z_max, nz + 1)

    out = []
    for i in range(nz):
        zc = 0.5 * (z_edges[i] + z_edges[i + 1])
        # Which layer occupies depth zc at each lateral position?
        which = np.sum(edges[1:] < zc, axis=0)       # 0..n_layers
        which = np.clip(which, 0, len(d) - 1)
        above = zc < edges[0]
        below = zc >= edges[-1]
        e = eps[which]
        e = np.where(above, 1.0 + 0j, e)
        e = np.where(below, complex(stack.substrate.material.n(energy_ev)
                                    .reshape(-1)[0]) ** 2, e)
        out.append(Slice(e, float(z_edges[i + 1] - z_edges[i])))
    return out
