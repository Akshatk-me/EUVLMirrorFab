"""
EM field reflection from a Mo/Si Bragg (multilayer) mirror at EUV wavelengths.
Transfer-matrix method, exact amplitudes in every layer.

Conventions:
  - time dependence exp(-i*w*t), complex index n = 1 - delta + i*beta (beta>0 absorbs)
  - z = 0 is the top surface, z increases INTO the mirror
  - theta = angle of incidence from the surface normal
  - field plots are for s-polarisation (TE): E is along y (out of the plane of incidence)
"""

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation

# ---------------------------------------------------------------------------
# Optical constants near 13.5 nm (approximate, CXRO/Henke-type values).
# For wide wavelength scans, replace with wavelength-dependent data
# from https://henke.lbl.gov/optical_constants/
# ---------------------------------------------------------------------------
N_VAC = 1.0 + 0.0j
N_MO = 0.9238 + 0.00643j
N_SI = 0.9990 + 0.00183j


# ----------------------------- structure -----------------------------------
def bragg_period(wl, theta_deg, gamma, n_mo=N_MO, n_si=N_SI, m=1):
    """Refraction-corrected Bragg law: m*wl = 2 d sqrt(n_avg^2 - sin^2 theta)."""
    n_avg = gamma * n_mo.real + (1 - gamma) * n_si.real
    return m * wl / (2 * np.sqrt(n_avg**2 - np.sin(np.radians(theta_deg)) ** 2))


def build_stack(n_pairs=40, period=6.95, gamma=0.4, n_mo=N_MO, n_si=N_SI, n_sub=N_SI):
    """vacuum | Si | Mo | Si | Mo | ... | Mo | substrate. gamma = d_Mo / period."""
    d_mo = gamma * period
    d_si = period - d_mo
    n, d, names = [N_VAC], [0.0], ["vac"]
    for _ in range(n_pairs):
        n += [n_si, n_mo]
        d += [d_si, d_mo]
        names += ["Si", "Mo"]
    n.append(n_sub)
    d.append(0.0)
    names.append("sub")
    return np.array(n), np.array(d), names


def layer_tops(d):
    """z-coordinate of the top of each layer (vacuum and first layer both at 0)."""
    return np.concatenate([[0.0, 0.0], np.cumsum(d[1:-1])])


# ----------------------------- solver --------------------------------------
def solve_amplitudes(n, d, wl, theta_deg, pol="s"):
    """
    Field in layer j:  F(z) = A_j exp(i kz_j (z - z_j)) + B_j exp(-i kz_j (z - z_j))
    F = E_y for s-pol, H_y for p-pol. Normalised to incident amplitude A_0 = 1,
    so the amplitude reflection coefficient is r = B_0.
    """
    k0 = 2 * np.pi / wl
    kx = k0 * n[0].real * np.sin(np.radians(theta_deg))
    kz = np.sqrt((k0 * n) ** 2 - kx**2 + 0j)
    kz = np.where(kz.imag < 0, -kz, kz)  # decaying branch
    q = kz if pol == "s" else kz / n**2  # boundary-condition factor

    L = len(n)
    A = np.zeros(L, complex)
    B = np.zeros(L, complex)
    A[-1] = 1.0  # only a transmitted wave in substrate
    for j in range(L - 2, -1, -1):
        u = A[j + 1] + B[j + 1]  # continuity of field
        v = (q[j + 1] / q[j]) * (A[j + 1] - B[j + 1])  # continuity of derivative
        phi = kz[j] * d[j]
        A[j] = 0.5 * (u + v) * np.exp(-1j * phi)
        B[j] = 0.5 * (u - v) * np.exp(1j * phi)
    A0 = A[0]
    return A / A0, B / A0, kz, kx


def reflectance(n, d, wl, theta_deg, pol="s"):
    _, B, _, _ = solve_amplitudes(n, d, wl, theta_deg, pol)
    return abs(B[0]) ** 2


def field_profile(n, d, A, B, kz, z):
    """Field F(z) and dF/dz on an array of depths z."""
    zt = layer_tops(d)
    idx = np.searchsorted(zt[1:], z, side="right")
    dz = z - zt[idx]
    fwd = A[idx] * np.exp(1j * kz[idx] * dz)
    bwd = B[idx] * np.exp(-1j * kz[idx] * dz)
    return fwd + bwd, 1j * kz[idx] * (fwd - bwd), idx


def poynting_s(E, dE, kx, k0):
    """
    Time-averaged Poynting vector for s-pol, normalised so the incident
    wave alone has S = (sin theta, cos theta).
    """
    Sx = (kx / k0) * np.abs(E) ** 2
    Sz = np.imag(np.conj(E) * dE) / k0
    return Sx, Sz


# ----------------------------- set-up --------------------------------------
wl0 = 13.5  # nm
theta0 = 6.0  # deg from normal (EUV lithography optics use ~6 deg)
N_PAIRS = 40
GAMMA = 0.4  # Mo fraction of each period

period = bragg_period(wl0, theta0, GAMMA)
n, d, names = build_stack(N_PAIRS, period, GAMMA)
zt = layer_tops(d)
stack_depth = zt[-1]
k0 = 2 * np.pi / wl0

print(
    f"Period d = {period:.3f} nm  (Mo {GAMMA*period:.2f} nm, Si {(1-GAMMA)*period:.2f} nm)"
)
print(f"R_s at {wl0} nm, {theta0} deg = {reflectance(n, d, wl0, theta0, 's'):.3f}")
print(f"R_p at {wl0} nm, {theta0} deg = {reflectance(n, d, wl0, theta0, 'p'):.3f}")


# ------------------- Figure 1: reflectivity spectra ------------------------
wls = np.linspace(12.5, 14.5, 600)
angs = np.linspace(0, 50, 600)
Rs_wl = [reflectance(n, d, w, theta0, "s") for w in wls]
Rp_wl = [reflectance(n, d, w, theta0, "p") for w in wls]
Rs_an = [reflectance(n, d, wl0, a, "s") for a in angs]
Rp_an = [reflectance(n, d, wl0, a, "p") for a in angs]

fig1, (a1, a2) = plt.subplots(1, 2, figsize=(12, 4))
a1.plot(wls, Rs_wl, label="s")
a1.plot(wls, Rp_wl, "--", label="p")
a1.set(
    xlabel="Wavelength (nm)",
    ylabel="Reflectance",
    title=f"R vs wavelength, θ = {theta0}°",
)
a1.legend()
a1.grid(alpha=0.3)
a2.plot(angs, Rs_an, label="s")
a2.plot(angs, Rp_an, "--", label="p")
a2.set(
    xlabel="Angle of incidence (deg)",
    ylabel="Reflectance",
    title=f"R vs angle, λ = {wl0} nm",
)
a2.legend()
a2.grid(alpha=0.3)
fig1.tight_layout()


# ------------------- Figure 2: standing wave vs depth ----------------------
A, B, kz, kx = solve_amplitudes(n, d, wl0, theta0, "s")
z = np.linspace(-20, stack_depth + 10, 8000)
E, dE, _ = field_profile(n, d, A, B, kz, z)
I = np.abs(E) ** 2
_, Sz = poynting_s(E, dE, kx, k0)

fig2, axs = plt.subplots(2, 1, figsize=(12, 7))
for ax, zmax in zip(axs, [stack_depth + 10, 6 * period]):
    for j, nm in enumerate(names):
        if nm == "Mo":
            ax.axvspan(zt[j], zt[j] + d[j], color="0.85", lw=0)
    ax.axvline(0, color="k", lw=0.8)
    ax.plot(z, I, color="C3", label="|E|² (incident = 1)")
    ax.set_xlim(-20, zmax)
    ax.set_xlabel("Depth z (nm)   [grey = Mo, white = Si]")
    ax.set_ylabel("|E|²", color="C3")
    ax2 = ax.twinx()
    ax2.plot(z, Sz, color="C0", lw=1.2, label="S_z (net power into mirror)")
    ax2.set_ylabel("S_z  (incident = cos θ)", color="C0")
    ax2.set_ylim(0, 1.05 * np.cos(np.radians(theta0)))
axs[0].set_title("Standing wave in the full stack")
axs[1].set_title("Zoom: first few periods (antinodes sit in Si, nodes near Mo)")
fig2.tight_layout()


# ------------------- Figure 3: 2D field map + energy flow ------------------
lam_x = 2 * np.pi / kx if kx > 0 else 3 * wl0  # field period along the surface
x = np.linspace(0, 2 * lam_x, 500)
zz = np.linspace(-30, 45, 400)
Ez, dEz, _ = field_profile(n, d, A, B, kz, zz)
E2d = Ez[:, None] * np.exp(1j * kx * x)[None, :]  # E_y(x, z) at t = 0
extent = [x[0], x[-1], zz[-1], zz[0]]  # z increases downward

fig3, (b1, b2) = plt.subplots(2, 1, figsize=(13, 8))
vmax = np.abs(E2d).max()
im1 = b1.imshow(
    np.real(E2d),
    extent=extent,
    origin="upper",
    cmap="RdBu_r",
    vmin=-vmax,
    vmax=vmax,
    aspect="equal",
)
b1.set_title("Re[E_y(x, z)] snapshot, s-pol (E points out of the page)")
fig3.colorbar(im1, ax=b1, fraction=0.02)

im2 = b2.imshow(
    np.abs(E2d) ** 2, extent=extent, origin="upper", cmap="inferno", aspect="equal"
)
b2.set_title("|E|² with energy-flow direction (Poynting vector, colour = magnitude)")
fig3.colorbar(im2, ax=b2, fraction=0.02)

# Poynting arrows (unit length, coloured by magnitude)
xs = x[::40]
zs_idx = np.arange(0, len(zz), 12)
Sx_z, Sz_z = poynting_s(Ez[zs_idx], dEz[zs_idx], kx, k0)
X, Z = np.meshgrid(xs, zz[zs_idx])
U = np.repeat(Sx_z[:, None], len(xs), axis=1)
V = np.repeat(Sz_z[:, None], len(xs), axis=1)
mag = np.hypot(U, V)
b2.quiver(
    X,
    Z,
    U / mag,
    V / mag,
    mag,
    cmap="cool",
    angles="xy",
    scale_units="xy",
    scale=1 / 6,
    width=0.002,
)

# Incident / reflected wave directions in vacuum
for ax in (b1, b2):
    for j in range(1, len(zt)):
        if zz[0] < zt[j] < zz[-1]:
            ax.axhline(zt[j], color="w" if ax is b2 else "k", lw=0.3, alpha=0.5)
    s, c = np.sin(np.radians(theta0)), np.cos(np.radians(theta0))
    x0, L = x[len(x) // 6], 22
    ax.annotate(
        "",
        xy=(x0 + L * s, -27 + L * c),
        xytext=(x0, -27),
        arrowprops=dict(arrowstyle="->", color="lime", lw=2),
    )
    ax.annotate(
        "",
        xy=(x0 + 30 + L * s, -27 + L * 0 - 0),
        xytext=(x0 + 30, -27 + L * c),
        arrowprops=dict(arrowstyle="->", color="orange", lw=2),
    )
    ax.text(x0, -29, "k_in", color="lime", fontsize=9)
    ax.text(x0 + 30, -29, "k_r", color="orange", fontsize=9)
    ax.set_xlabel("x along surface (nm)")
    ax.set_ylabel("Depth z (nm)")
fig3.tight_layout()


# ------------------- Figure 4 (optional): animation ------------------------
def animate_field(E2d, extent, frames=40):
    fig, ax = plt.subplots(figsize=(13, 4))
    im = ax.imshow(
        np.real(E2d),
        extent=extent,
        origin="upper",
        cmap="RdBu_r",
        vmin=-vmax,
        vmax=vmax,
        aspect="equal",
    )
    ax.set(
        title="E_y(x, z, t): standing wave in z, travelling wave along x",
        xlabel="x (nm)",
        ylabel="z (nm)",
    )

    def update(f):
        im.set_data(np.real(E2d * np.exp(-2j * np.pi * f / frames)))
        return (im,)

    return FuncAnimation(fig, update, frames=frames, interval=60, blit=True)


anim = animate_field(E2d, extent)  # keep a reference or it gets garbage-collected
# anim.save("mosi_field.gif", writer="pillow", fps=20)

plt.show()
