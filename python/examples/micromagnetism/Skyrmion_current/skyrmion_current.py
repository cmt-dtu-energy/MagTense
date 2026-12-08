"""Skyrmion driven by a current: Zhang-Li spin-transfer torque and spin-orbit torque, against mumax3
and against the Thiele equation.

This example relaxes a Neel skyrmion (interfacial DMI) in a film periodic in x and y, 64 x 64 nm of
1 nm cells, without demagnetization (the shape anisotropy is folded into K_eff = Ku - mu0 Ms^2 / 2),
with the energy minimizer, and then drives it along x for 0.4 ns with Gilbert damping alpha = 0.1.
Its centre is the centroid of (1 - m_z)/2, and the velocity the slope of the centre over the last
three quarters of the run. This is the Python counterpart of
matlab/examples/Micromagnetism/Skyrmion_current/Skyrmion_current.m and checks the same things:

  mumax3         the same problem in mumax3 3.12 (started from the MagTense skyrmion; the input
                 files and the skyrmion centre against time are in
                 documentation/examples_mumag_validation/Validation_skyrmion_current): velocity
                 within 2e-3 of |v|, for Zhang-Li with beta = 0, alpha, 2 alpha and for the
                 damping-like spin-orbit torque
  Thiele         for a rigid texture, projecting the Gilbert equation on its translations gives
                     (G - alpha D) v = gamma0 F,   G_ij = int m . (d_i m x d_j m) dA,
                     D_ij = int d_i m . d_j m dA,  F_i = int H_torque . d_i m dA,
                 with the torque written as the field MagTense adds (Zhang-Li:
                 H = -(m x g + beta g)/gamma0, g = (u . grad) m; spin-orbit: H = H_D m x sigma),
                 all evaluated on the relaxed skyrmion. The skyrmion Hall angle agrees to 0.2 deg
                 and the speed to 2 %; the rest is the finite-difference gradient on 1 nm cells
                 (mumax3 shows the same)
  beta = alpha   the texture moves with the drift velocity u: no Hall angle, |v_y / v_x| < 1e-3
  reversal       reversing the current reverses the velocity

The figures show the relaxed skyrmion and the path of its centre for the four currents, MagTense
against mumax3.
"""

from __future__ import annotations

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from magtense.micromag import MicromagProblem

VALIDATION_DIR = (
    Path(__file__).resolve().parents[4] / "documentation" / "examples_mumag_validation" / "Validation_skyrmion_current"
)

MU0 = 4e-7 * np.pi
G0 = 2.211e5                                  # gamma0 mu0 [m/(A s)]
MUB, QE, HBAR = 9.2740100783e-24, 1.602176634e-19, 1.054571817e-34
MS, AEX, KU, DMI = 5.8e5, 15e-12, 0.8e6, 3.0e-3
KEFF = KU - 0.5 * MU0 * MS ** 2
NX, H = 64, 1e-9
N = NX * NX
ALPHA = 0.1
P, J_ZL = 0.5, 4e11                           # Zhang-Li: |u| = P muB J / (e Ms (1 + beta^2)) ~ 20 m/s
THETA, TF, J_SOT = 0.1, 1e-9, 5e10            # spin-orbit: H_D = hbar theta J / (2 e mu0 Ms t_F) ~ 2.3 kA/m
T_RUN, NT = 0.4e-9, 41

# The four currents, in the order of the columns of mumax3_skyrmion_centre.txt
NAMES = ("Zhang-Li, beta = 0", "Zhang-Li, beta = alpha", "Zhang-Li, beta = 2 alpha", "spin-orbit torque")
LABELS = (r"Zhang-Li, $\beta$ = 0", r"Zhang-Li, $\beta$ = $\alpha$", r"Zhang-Li, $\beta$ = 2$\alpha$",
          "spin-orbit torque")

X = (np.arange(N) % NX + 0.5) * H
Y = (np.arange(N) // NX + 0.5) * H


def problem(m0, alpha, solver="dynamic", cuda=False, **torque):
    p = MicromagProblem(res=[NX, NX, 1], grid_L=[NX * H, NX * H, H], m0=m0, Ms=MS, A0=AEX, K0=KEFF,
                        gamma=G0 / (1 + alpha ** 2), alpha=alpha * G0 / (1 + alpha ** 2), solver=solver,
                        usedemag=False, tol=1e-7, exchPBC=[1, 1, 0], dmi_D=DMI, dmi_n=[0, 0, 1], cuda=cuda,
                        **torque)
    p.u_ea = np.asfortranarray(np.tile([0.0, 0.0, 1.0], (N, 1)))
    p.window_enabled = 0
    return p


def run(p, t_end, nt):
    r = p.run_simulation(t_end=t_end, nt=nt, fct_h_ext=lambda t: np.zeros((len(t), 3)), nt_h_ext=2)
    return np.asarray(r[0]).ravel(), np.asarray(r[1])[:, :, 0, :]


def gradients(m):
    """Central differences, periodic in x and y."""
    M = m.reshape(NX, NX, 3)
    dx = (np.roll(M, -1, 1) - np.roll(M, 1, 1)) / (2 * H)
    dy = (np.roll(M, -1, 0) - np.roll(M, 1, 0)) / (2 * H)
    return dx.reshape(N, 3), dy.reshape(N, 3)


def centre(m, c0):
    """Centroid of (1 - m_z)/2 in the periodic window of one box length around c0."""
    w = (1 - m[:, 2]) / 2
    ddx = (X - c0[0] + NX * H / 2) % (NX * H) - NX * H / 2
    ddy = (Y - c0[1] + NX * H / 2) % (NX * H) - NX * H / 2
    return c0 + np.array([np.sum(w * ddx), np.sum(w * ddy)]) / np.sum(w)


def trajectory(M):
    """The skyrmion centre in every snapshot, followed from the middle of the box."""
    c = np.array([NX * H / 2, NX * H / 2])
    cs = []
    for m in M:
        c = centre(m, c)
        cs.append(c)
    return np.array(cs)


def fit_velocity(t, cs):
    """Slope of a straight line through the centre over the last three quarters of the run."""
    k = t > t[-1] / 4
    return np.array([np.polyfit(t[k], cs[k, 0], 1)[0], np.polyfit(t[k], cs[k, 1], 1)[0]])


def load_mumax():
    """The mumax3 centre: t and, per current, the (x, y) path and its fitted velocity."""
    data = np.loadtxt(VALIDATION_DIR / "mumax3_skyrmion_centre.txt", comments="%")
    t = data[:, 0]
    paths = {name: data[:, 1 + 2 * i:3 + 2 * i] for i, name in enumerate(NAMES)}
    return t, paths, {name: fit_velocity(t, cs) for name, cs in paths.items()}


def thiele(m, Hfield):
    """(G - alpha D) v = gamma0 F on the texture m, see the module docstring."""
    dx, dy = gradients(m)
    dA = H * H
    Gxy = np.sum(np.einsum("ij,ij->i", m, np.cross(dx, dy))) * dA
    D = np.array([[np.sum(dx * dx), np.sum(dx * dy)], [np.sum(dy * dx), np.sum(dy * dy)]]) * dA
    F = np.array([np.sum(Hfield * dx), np.sum(Hfield * dy)]) * dA
    return np.linalg.solve(np.array([[0.0, Gxy], [-Gxy, 0.0]]) - ALPHA * D, G0 * F)


def hall(v):
    return np.degrees(np.arctan2(v[1], v[0]))


def check(name, value, limit, below=True):
    ok = bool(np.isfinite(value) and (value < limit if below else value > limit))
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}: {value:.3e} (limit {'<' if below else '>'} {limit:g})")
    return {"check": name, "value": float(value), "limit": float(limit), "passed": ok}


def plot_results(m, Q, radius, t, paths, vs, t_mumax, paths_mumax, figpath=None):
    """The relaxed skyrmion, and the path of its centre for each current, MagTense against mumax3."""
    x_nm = (np.arange(NX) + 0.5) * H * 1e9

    fig1, ax = plt.subplots(figsize=(6, 5))
    im = ax.imshow(m[:, 2].reshape(NX, NX), origin="lower", extent=[0, NX * H * 1e9, 0, NX * H * 1e9],
                   cmap="RdBu_r", vmin=-1, vmax=1)
    s = slice(1, NX, 4)
    ax.quiver(x_nm[s], x_nm[s], m[:, 0].reshape(NX, NX)[s, s], m[:, 1].reshape(NX, NX)[s, s],
              color="k", pivot="middle", scale=20, width=0.004)
    fig1.colorbar(im, ax=ax, label="$m_z$")
    ax.set_xlabel("x [nm]")
    ax.set_ylabel("y [nm]")
    ax.set_title(f"Relaxed Neel skyrmion\nQ = {Q:.3f}, radius (m$_z$ < 0) = {radius * 1e9:.2f} nm")
    fig1.tight_layout()

    fig2, axs = plt.subplots(2, 1, sharex=True, figsize=(9, 6))
    for i, name in enumerate(NAMES):
        colour = f"C{i}"
        cs = (paths[name] - paths[name][0]) * 1e9
        cm = (paths_mumax[name] - paths_mumax[name][0]) * 1e9
        angle = np.degrees(np.arctan2(vs[name][1], -vs[name][0]))
        for k, ax in enumerate(axs):
            ax.plot(t * 1e9, cs[:, k], "-", color=colour, label=f"{LABELS[i]}: {angle:.2f} deg")
            ax.plot(t_mumax[::2] * 1e9, cm[::2, k], "o", color=colour, markerfacecolor="none", markersize=5)
    axs[0].plot([], [], "k-", label="MagTense")
    axs[0].plot([], [], "ko", markerfacecolor="none", label="mumax3")
    axs[0].set_ylabel("x - x(0) [nm]")
    axs[1].set_ylabel("y - y(0) [nm]")
    axs[1].set_xlabel("t [ns]")
    for ax in axs:
        ax.grid(alpha=0.3)
    axs[0].legend(fontsize=8, loc="center left", bbox_to_anchor=(1.02, 0.0),
                  title="skyrmion Hall angle\n(motion from -x)", title_fontsize=8)
    axs[0].set_title("Skyrmion centre: MagTense (lines) and mumax3 (circles)")
    fig2.tight_layout()

    if figpath is None:
        plt.show()
    else:
        figpath = Path(figpath)
        figpath.mkdir(parents=True, exist_ok=True)
        fig1.savefig(figpath / "skyrmion_relaxed.png", dpi=150)
        fig2.savefig(figpath / "skyrmion_paths.png", dpi=150)
        plt.close(fig1)
        plt.close(fig2)


def run_example(cuda: bool = True, plotting: bool = True, figpath: Path | None = None) -> list[dict]:
    """Relax the skyrmion, drive it with the four currents and the reversed current, and compare.

    Args:
        cuda: use CUDA for the calculations.
        plotting: show the figures (figpath None) or save them as PNG files in figpath.
        figpath: folder for the figures; None shows them on screen.

    Returns:
        A list of checks {'check', 'value', 'limit', 'passed'}.
    """
    checks = []
    t_mumax, paths_mumax, mumax_v = load_mumax()

    print("Relaxing the skyrmion (energy minimizer)")
    c0 = NX * H / 2
    r = np.hypot(X - c0, Y - c0)
    th = np.pi * np.exp(-(r / 6e-9) ** 2)
    ph = np.arctan2(Y - c0, X - c0)
    m0 = np.stack([np.sin(th) * np.cos(ph), np.sin(th) * np.sin(ph), np.cos(th)], axis=1)
    _, M = run(problem(m0, 1.0, solver="explicit", cuda=cuda), 1e-9, 2)
    m = M[-1]
    dx, dy = gradients(m)
    Q = np.sum(np.einsum("ij,ij->i", m, np.cross(dx, dy))) * H * H / (4 * np.pi)
    radius = np.sqrt(np.sum(m[:, 2] < 0) * H * H / np.pi)
    print(f"  topological charge {Q:.4f}, radius (m_z < 0) {radius * 1e9:.2f} nm")
    checks.append(check("relaxed skyrmion: |1 - |Q||", abs(1 - abs(Q)), 0.05))

    cases = []
    for name, beta in zip(NAMES[:3], (0.0, ALPHA, 2 * ALPHA)):
        u = np.array([-P * MUB * J_ZL / (QE * MS * (1 + beta ** 2)), 0.0, 0.0])    # along the electron flow, -x
        g = u[0] * dx + u[1] * dy
        cases.append((name, dict(stt_J=[J_ZL, 0.0, 0.0], stt_P=P, stt_beta=beta), -(np.cross(m, g) + beta * g) / G0, u))
    HD = HBAR * THETA * J_SOT / (2 * QE * MU0 * MS * TF)
    sigma = np.array([0.0, 1.0, 0.0])                                             # n x J/|J|, n = z
    cases.append((NAMES[3], dict(sot_J=[J_SOT, 0.0, 0.0], sot_theta=THETA, sot_tF=TF),
                  HD * np.cross(m, sigma), None))

    vs, paths = {}, {}
    for name, torque, Hfield, u in cases:
        t, M = run(problem(m, ALPHA, cuda=cuda, **torque), T_RUN, NT)
        paths[name] = trajectory(M)
        v = fit_velocity(t, paths[name])
        vs[name] = v
        vt = thiele(m, Hfield)
        vm = mumax_v[name]
        print(f"{name}: v = ({v[0]:.4f}, {v[1]:.4f}) m/s, mumax3 ({vm[0]:.4f}, {vm[1]:.4f}), "
              f"Thiele ({vt[0]:.4f}, {vt[1]:.4f}); Hall angle {hall(v):.3f} deg, Thiele {hall(vt):.3f} deg")
        checks.append(check(f"{name}: |v - v(mumax3)| / |v(mumax3)|", np.linalg.norm(v - vm) / np.linalg.norm(vm), 2e-3))
        checks.append(check(f"{name}: |v - v(Thiele)| / |v(Thiele)|", np.linalg.norm(v - vt) / np.linalg.norm(vt), 2e-2))
        checks.append(check(f"{name}: |Hall angle - Thiele| [deg]", abs((hall(v) - hall(vt) + 180) % 360 - 180), 0.2))
        if u is not None and name.endswith("= alpha"):
            checks.append(check(f"{name}: no Hall angle, |v_y / v_x|", abs(v[1] / v[0]), 1e-3))
            checks.append(check(f"{name}: |v_x / u - 1|", abs(v[0] / u[0] - 1), 2e-2))
        if name.endswith("= 0"):
            checks.append(check(f"{name}: Hall angle, |v_y / v_x|, not small", abs(v[1] / v[0]), 0.05, below=False))
    checks.append(check("spin-orbit torque: Hall angle against the current, |v_y / v_x|, not small",
                        abs(vs["spin-orbit torque"][1] / vs["spin-orbit torque"][0]), 1.0, below=False))

    print("Reversed current")
    t_rev, M = run(problem(m, ALPHA, cuda=cuda, stt_J=[-J_ZL, 0.0, 0.0], stt_P=P, stt_beta=0.0), T_RUN, NT)
    v = fit_velocity(t_rev, trajectory(M))
    v0 = vs["Zhang-Li, beta = 0"]
    checks.append(check("Zhang-Li, beta = 0, reversed current: |v(-J) + v(J)| / |v(J)|", np.linalg.norm(v + v0) / np.linalg.norm(v0), 1e-3))

    if plotting:
        plot_results(m, Q, radius, t, paths, vs, t_mumax, paths_mumax, figpath)
    return checks


if __name__ == "__main__":
    results = run_example(cuda="cpu" not in sys.argv[1:])
    n_passed = sum(c["passed"] for c in results)
    print(f"\n{n_passed}/{len(results)} checks passed")
    print("all passed" if n_passed == len(results) else "FAILED")
