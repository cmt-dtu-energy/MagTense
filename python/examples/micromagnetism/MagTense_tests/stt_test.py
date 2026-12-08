"""Zhang-Li spin-transfer torque (stt_J, stt_P, stt_beta, stt_profile).

A current of density J flowing in the ferromagnet acts on a non-uniform magnetization through the
two terms of Zhang and Li, in the Gilbert form of the equation of motion
    dm/dt = ... - (u . grad) m + beta m x (u . grad) m,   u = -P mu_B J / (e Ms (1 + beta^2)),
with e > 0, so that the drift velocity u is along the electron flow. In the Landau-Lifshitz form
that the solver integrates, with g = (u . grad) m,
    dm/dt = ... - a g + b m x g,   a = (1 + alpha beta) / (1 + alpha^2),  b = (beta - alpha) / (1 + alpha^2),
for the Gilbert damping alpha. The checks use a spin helix without exchange, anisotropy and
demagnetization, periodic along its axis, for which the equation has a closed solution:
    m = (sin(theta) cos(k x - phi), sin(theta) sin(k x - phi), cos(theta)),
    phi = a u k t,    tan(theta/2) = tan(theta_0/2) exp(-b u k t),
i.e. the helix moves along u at the speed a u while its cone angle opens or closes; for beta = alpha
it moves rigidly at u. On a uniform grid the gradient is the central difference, so k is replaced
by sin(k h) / h for cells of size h and the solution is exact for the discrete equation.

  uniform grid   beta = alpha, 0 and 0.5: m against the closed solution in every cell
  direction      helix and current along y; current perpendicular to the helix axis: nothing moves;
                 current reversed: the helix moves the other way
  prisms         the same cells as unstructured prisms give the same m
  tetrahedra     Kuhn tetrahedra: speed and rate of the cone angle against the continuum
                 solution over a short time. Without exchange nothing damps the modes at the
                 scale of the cells, which the gradient of an irregular mesh lets grow, so the
                 long run of the other checks is not possible here; with exchange the motion
                 is stable (see the example Domain_wall_current)
  J per cell     a current in one helix of two side by side: only that one moves
  time profile   a factor 1/2 on J equals half the current; a linear ramp gives half the phase
  refusals       the energy minimizer, and gamma = 0, stop with a message

``run_test()`` returns a list of checks {'check', 'value', 'limit', 'passed'} like the other tests.
"""

from __future__ import annotations

import subprocess
import sys

import numpy as np

from magtense.micromag import MicromagProblem

from dmi_test import box_grid, geometry, kuhn_box, uniform_grid

MUB, QE = 9.2740100783e-24, 1.602176634e-19
MS, GAMMA0, ALPHA_G = 1.0e6, 2.211e5, 0.1
POL = 0.5
NX, H = 32, 2.0e-9                           # cells per period of the helix and their size
K = 2 * np.pi / (NX * H)
TH0 = 1.0                                    # initial cone angle [rad]
U = 100.0                                    # drift velocity [m/s]
T_END, NT = 0.5e-9, 51


def current(u, beta):
    """Current density [A/m^2] along the electron drift velocity u [m/s] reversed: u = -c J."""
    return -u * QE * MS * (1 + beta ** 2) / (POL * MUB)


def helix(x, theta, phi):
    psi = K * x - phi
    return np.stack([np.sin(theta) * np.cos(psi), np.sin(theta) * np.sin(psi), np.cos(theta) + 0 * psi], axis=-1)


def closed(t, u, beta, k_eff):
    """phi(t) and theta(t) of the helix for the drift velocity u along its axis."""
    a = (1 + ALPHA_G * beta) / (1 + ALPHA_G ** 2)
    b = (beta - ALPHA_G) / (1 + ALPHA_G ** 2)
    return a * u * k_eff * t, 2 * np.arctan(np.tan(TH0 / 2) * np.exp(-b * u * k_eff * t))


def problem(grid, m0, pbc, solver="dynamic", cuda=False, gamma0=GAMMA0, **stt):
    cen, _ = geometry(grid)
    if grid[0] == "uni":
        gk = dict(grid_type="uniform", res=grid[3], grid_L=list(grid[4]))
    elif grid[0] == "box":
        ext = (cen + grid[2] / 2).max(axis=0) - (cen - grid[2] / 2).min(axis=0)
        gk = dict(grid_type="unstructuredPrisms", grid_pts=cen, grid_abc=grid[2], res=(len(cen), 1, 1),
                  grid_L=list(ext))
    else:
        ext = grid[1].max(axis=0) - grid[1].min(axis=0)
        gk = dict(grid_type="tetrahedron", grid_nod=grid[1], grid_ele=(grid[2] + 1).T, grid_pts=cen,
                  res=(len(cen), 1, 1), grid_L=list(ext))
    p = MicromagProblem(m0=m0, Ms=MS, A0=0.0, K0=0.0, alpha=ALPHA_G * gamma0 / (1 + ALPHA_G ** 2),
                        gamma=gamma0 / (1 + ALPHA_G ** 2), solver=solver, cuda=cuda, usedemag=False,
                        exch_presize=400, exchPBC=list(pbc), tol=1e-8, stt_P=POL, **gk, **stt)
    p.window_enabled = 0
    return p


def run(p, t_end=T_END, nt=NT):
    r = p.run_simulation(t_end=t_end, nt=nt, fct_h_ext=lambda t: np.zeros((len(t), 3)), nt_h_ext=2)
    return np.asarray(r[0]).ravel(), np.asarray(r[1])[:, :, 0, :]


def phase_and_cone(M, x, vol):
    """phi and theta of a helix along the coordinate x from the cell values, volume weighted."""
    z = ((M[..., 0] + 1j * M[..., 1]) * np.exp(-1j * K * x) * vol).sum(axis=-1) / vol.sum()
    mz = (M[..., 2] * vol).sum(axis=-1) / vol.sum()
    return -np.unwrap(np.angle(z)), np.arctan2(np.abs(z), mz)


def check(name, value, limit, below=True):
    ok = bool(np.isfinite(value) and (value < limit if below else value > limit))
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}: {value:.3e} (limit {'<' if below else '>'} {limit:g})")
    return {"check": name, "value": float(value), "limit": float(limit), "passed": ok}


def refusal(which):
    """Run in a subprocess by run_test: the solver stops the process."""
    g = uniform_grid(NX, 1, 1, NX * H, H, H)
    cen, _ = geometry(g)
    kw = dict(solver="explicit") if which == "minimizer" else dict(gamma0=0.0)
    p = problem(g, helix(cen[:, 0], TH0, 0.0), [1, 0, 0], stt_J=[1e12, 0.0, 0.0], **kw)
    p.run_simulation(t_end=1e-10, nt=2, fct_h_ext=lambda t: np.zeros((len(t), 3)), nt_h_ext=1)
    print("SOLVER_RAN")


def run_test(cuda: bool = False) -> list[dict]:
    checks = []
    kd = np.sin(K * H) / H
    print(f"Helix of period {NX * H * 1e9:.0f} nm, u = {U:g} m/s, k_eff / k = {kd / K:.4f}")

    print("Uniform grid, helix and current along x")
    g = uniform_grid(NX, 1, 1, NX * H, H, H)
    cen, vol = geometry(g)
    m0 = helix(cen[:, 0], TH0, 0.0)
    M_uni = {}
    for beta in (ALPHA_G, 0.0, 0.5):
        t, M = run(problem(g, m0, [1, 0, 0], cuda=cuda, stt_J=[current(U, beta), 0.0, 0.0], stt_beta=beta))
        phi, th = closed(t, U, beta, kd)
        ref = helix(cen[None, :, 0], th[:, None], phi[:, None])
        checks.append(check(f"uniform, beta = {beta:g}: max |m - closed solution|", np.max(np.abs(M - ref)), 1e-6))
        M_uni[beta] = M
        if beta == ALPHA_G:
            checks.append(check("uniform, beta = alpha: phase at the end, not small [rad]", phi[-1], 1.0, below=False))
        else:
            checks.append(check(f"uniform, beta = {beta:g}: change of the cone angle, not small [rad]",
                                abs(th[-1] - TH0), 0.05, below=False))

    print("Direction of the current")
    beta = 0.5
    t, M = run(problem(g, m0, [1, 0, 0], cuda=cuda, stt_J=[-current(U, beta), 0.0, 0.0], stt_beta=beta))
    phi, th = closed(t, -U, beta, kd)
    checks.append(check("current reversed: max |m - closed solution|",
                        np.max(np.abs(M - helix(cen[None, :, 0], th[:, None], phi[:, None]))), 1e-6))
    _, M = run(problem(g, m0, [1, 0, 0], cuda=cuda, stt_J=[0.0, current(U, beta), current(U, beta)], stt_beta=beta))
    checks.append(check("current perpendicular to the helix axis: max |m - m_0|", np.max(np.abs(M - m0)), 1e-12))
    gy = uniform_grid(1, NX, 1, H, NX * H, H)
    ceny, _ = geometry(gy)
    t, M = run(problem(gy, helix(ceny[:, 1], TH0, 0.0), [0, 1, 0], cuda=cuda,
                       stt_J=[0.0, current(U, beta), 0.0], stt_beta=beta))
    phi, th = closed(t, U, beta, kd)
    checks.append(check("helix and current along y: max |m - closed solution|",
                        np.max(np.abs(M - helix(ceny[None, :, 1], th[:, None], phi[:, None]))), 1e-6))

    print("Unstructured prisms, the same cells")
    gb = box_grid(NX, 1, 1, NX * H, H, H)
    _, M = run(problem(gb, m0, [1, 0, 0], cuda=cuda, stt_J=[current(U, beta), 0.0, 0.0], stt_beta=beta))
    checks.append(check("prisms: max |m - m(uniform grid)|", np.max(np.abs(M - M_uni[beta])), 1e-9))

    print("Kuhn tetrahedra")
    gt = kuhn_box(NX, 2, 2, NX * H, 2 * H, 2 * H)
    cent, volt = geometry(gt)
    t, M = run(problem(gt, helix(cent[:, 0], TH0, 0.0), [1, 0, 0], cuda=cuda,
                       stt_J=[current(U, beta), 0.0, 0.0], stt_beta=beta), t_end=T_END / 10, nt=11)
    phi, th = phase_and_cone(M, cent[:, 0], volt)
    phi_c, th_c = closed(t, U, beta, K)
    checks.append(check("tetrahedra: |phase / continuum - 1| at the end", abs((phi[-1] - phi[0]) / phi_c[-1] - 1), 2e-2))
    checks.append(check("tetrahedra: |change of the cone angle / continuum - 1|",
                        abs((th[-1] - th[0]) / (th_c[-1] - TH0) - 1), 2e-2))

    print("J per cell: two helices side by side, current in the first")
    g2 = uniform_grid(NX, 4, 1, NX * H, 4 * H, H)
    cen2, vol2 = geometry(g2)
    first = cen2[:, 1] < 2 * H
    J = np.zeros((len(cen2), 3))
    J[first, 0] = current(U, ALPHA_G)
    m2 = helix(cen2[:, 0], TH0, 0.0)
    t, M = run(problem(g2, m2, [1, 0, 0], cuda=cuda, stt_J=J, stt_beta=ALPHA_G))
    checks.append(check("J per cell: max |m - m_0| in the cells without current",
                        np.max(np.abs(M[:, ~first] - m2[~first])), 1e-12))
    phi = closed(t, U, ALPHA_G, kd)[0]
    checks.append(check("J per cell: max |m - closed solution| in the cells with current",
                        np.max(np.abs(M[:, first] - helix(cen2[None, first, 0], TH0, phi[:, None]))), 1e-6))

    print("Time profile of the current")
    Jx = current(U, beta)

    def evolve(Jc, profile=None):
        return run(problem(g, m0, [1, 0, 0], cuda=cuda, stt_J=[Jc, 0.0, 0.0], stt_beta=beta, stt_profile=profile))[1]

    half = evolve(Jx / 2)
    checks.append(check("profile: factor 1/2 against half the current, max |dm|",
                        np.max(np.abs(evolve(Jx, np.array([[0.0, 0.5], [T_END, 0.5]])) - half)), 1e-8))
    # a linear ramp from 0 to 1: the phase and the exponent are those of half the current
    checks.append(check("profile: ramp from 0 to 1 against half the current, |dm| at the end",
                        np.max(np.abs(evolve(Jx, np.array([[0.0, 0.0], [T_END, 1.0]]))[-1] - half[-1])), 1e-6))
    checks.append(check("profile: factor 0, max |m - m_0|",
                        np.max(np.abs(evolve(Jx, np.array([[0.0, 0.0], [T_END, 0.0]])) - m0)), 1e-12))

    print("Refusals")
    for which, word in (("minimizer", "energy minimizer"), ("gamma", "gamma")):
        r = subprocess.run([sys.executable, __file__, "--refusal", which], capture_output=True, text=True)
        out = r.stdout + r.stderr
        refused = r.returncode != 0 and "SOLVER_RAN" not in out and "spin-transfer torque" in out and word in out
        checks.append(check(f"{which}: stopped with a message (0 = yes)", 0.0 if refused else 1.0, 0.5))
    return checks


if __name__ == "__main__":
    if "--refusal" in sys.argv[1:]:
        refusal(sys.argv[sys.argv.index("--refusal") + 1])
    else:
        results = run_test(cuda="cuda" in sys.argv[1:])
        print("all passed" if all(c["passed"] for c in results) else "FAILED")
