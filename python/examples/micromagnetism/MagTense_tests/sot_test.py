"""Spin-orbit torque (sot_J, sot_theta, sot_xi, sot_tF, sot_n, sot_profile, sot_sigma).

A charge current of density J in a heavy metal next to the ferromagnet acts on the magnetization
through the field
    H_SOT = H_D (m x sigma) + xi H_D sigma,   H_D = hbar theta_SH |J| / (2 e mu0 Ms t_F),
with sigma = n x J / |J| and n the normal from the heavy metal into the ferromagnet. In the
Landau-Lifshitz equation of the solver, dm/dt = -gamma m x H - alpha m x (m x H), the first term is
the damping-like torque, which turns m towards sigma for theta_SH > 0, and the second the
field-like one. The checks use cells without exchange and demagnetization (macrospins), for which
the equation has closed solutions:

  static tilt    field H along x, sigma along y, xi = 0: the equilibrium is m_z = H_D / H, which
                 tests the value of H_D and the sense of the damping-like torque; found with the
                 dynamic solver and with the LL relaxation ('explicit_ll')
  field-like     the same with xi = 2: m parallel to H x + xi H_D y + H_D (m x y)
  damping        field H along z, sigma along z: the polar angle follows
                     tan(theta/2) = tan(theta_0/2) exp(-(gamma H_D + alpha H) t)
                 and the azimuth turns at gamma H - alpha H_D; with the current reversed and
                 gamma H_D = alpha H the torque cancels the damping and theta stays constant
  J per cell     three cells with J, 0 and -J: m_z = H_D / H, 0 and -H_D / H
  sot_sigma      the polarisation given directly: sigma = y with a normal that alone would give
                 no torque reproduces the default run; per cell, with J along x, y and -z, only
                 |J| counts; a cell with a current and sigma = 0 is refused
  time profile   a constant factor 1/2 on J equals half the current; a factor 0 equals no current;
                 a step in the factor at half time equals the two halves run one after the other
  minimizer      the torque is not the gradient of an energy, so the energy minimizer refuses it
  surface helper set_sot_surface_current puts the current on the cells of one surface, scaled so
                 that the torque per area is the same on any mesh: the cells it selects on a
                 uniform grid, sum_i J_i V_i = J t_F (interface area) on tetrahedra, and a film
                 two cells thick with exchange, which tilts as one macrospin by half the H_D of
                 its surface layer, on a uniform grid, prisms and tetrahedra

``run_test()`` returns a list of checks {'check', 'value', 'limit', 'passed'} like the other tests.
"""

from __future__ import annotations

import subprocess
import sys

import numpy as np

from magtense.micromag import MicromagProblem

from dmi_test import box_grid, geometry, kuhn_box, uniform_grid

MU0 = 4e-7 * np.pi
HBAR, QE = 1.054571817e-34, 1.602176634e-19
MS, GAMMA, ALPHA = 1.0e6, 2.21e5, 0.1 * 2.21e5
THETA_SH, TF = 0.1, 1.0e-9
H0 = 1.0e5                                  # applied field [A/m]


def h_d(J, Ms=MS):
    return HBAR * THETA_SH * J / (2 * QE * MU0 * Ms * TF)


def problem(m0, solver="dynamic", cuda=False, **sot):
    m0 = np.atleast_2d(np.asarray(m0, dtype=float))
    n = len(m0)
    p = MicromagProblem(res=(n, 1, 1), grid_L=[n * 5e-9, 5e-9, 5e-9], m0=m0, Ms=MS, A0=0.0, K0=0.0,
                        alpha=ALPHA, gamma=GAMMA, solver=solver, cuda=cuda, usedemag=False,
                        tol=1e-8, sot_theta=THETA_SH, sot_tF=TF, **sot)
    p.window_enabled = 0
    return p


def run(p, t_end, nt, H):
    r = p.run_simulation(t_end=t_end, nt=nt, fct_h_ext=lambda t: np.tile(H, (len(t), 1)), nt_h_ext=2)
    return np.asarray(r[0]).ravel(), np.asarray(r[1])[:, :, 0, :]


def film_problem(grid, m0, cuda=False):
    """Film with exchange, no demagnetization; the spin-orbit torque is set by the caller."""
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
    p = MicromagProblem(m0=np.tile(m0, (len(cen), 1)), Ms=MS, A0=1.5e-11, K0=0.0, alpha=ALPHA, gamma=GAMMA,
                        solver="dynamic", cuda=cuda, usedemag=False, exch_presize=400, exch_meth="sushi",
                        tol=1e-8, sot_theta=THETA_SH, **gk)
    p.window_enabled = 0
    return p


def check(name, value, limit, below=True):
    ok = bool(np.isfinite(value) and (value < limit if below else value > limit))
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}: {value:.3e} (limit {'<' if below else '>'} {limit:g})")
    return {"check": name, "value": float(value), "limit": float(limit), "passed": ok}


def minimizer_refusal():
    """Run in a subprocess by run_test: the solver stops the process."""
    p = problem([0.0, 0.0, 1.0], solver="explicit", sot_J=[1e12, 0.0, 0.0])
    p.run_simulation(t_end=1e-9, nt=2, fct_h_ext=lambda t: np.zeros((len(t), 3)), nt_h_ext=1)
    print("MINIMIZER_RAN")


def sigma_refusal():
    """Run in a subprocess by run_test: a current with sigma = 0 stops the process."""
    p = problem(np.tile([1.0, 0.0, 0.1], (2, 1)), sot_J=[1e12, 0.0, 0.0],
                sot_sigma=[[0.0, 1.0, 0.0], [0.0, 0.0, 0.0]])
    p.run_simulation(t_end=1e-11, nt=2, fct_h_ext=lambda t: np.zeros((len(t), 3)), nt_h_ext=2)
    print("SIGMA_RAN")


def run_test(cuda: bool = False) -> list[dict]:
    checks = []
    J = 1.0e12
    HD = h_d(J)
    Hx = np.array([H0, 0.0, 0.0])
    t_relax = 10e-9                          # 22 decay times of the damping at H0

    print(f"Static tilt: H = {H0:.3g} A/m along x, J = {J:.3g} A/m^2 along x, H_D = {HD:.4g} A/m")
    for solver in ("dynamic", "explicit_ll"):
        p = problem([1.0, 0.0, 0.1], solver=solver, cuda=cuda, sot_J=[J, 0.0, 0.0])
        if solver == "dynamic":
            _, M = run(p, t_relax, 3, Hx)
        else:
            r = p.run_simulation(t_end=t_relax, nt=3, fct_h_ext=lambda t: np.tile(Hx, (len(t), 1)), nt_h_ext=1)
            M = np.asarray(r[1])[:, :, 0, :]
        m = M[-1, 0]
        checks.append(check(f"static tilt, {solver}: |m_z - H_D/H|", abs(m[2] - HD / H0), 1e-5))
        checks.append(check(f"static tilt, {solver}: |m_y|", abs(m[1]), 1e-5))

    print("Field-like torque, xi = 2")
    xi = 2.0
    p = problem([1.0, 0.0, 0.1], cuda=cuda, sot_J=[J, 0.0, 0.0], sot_xi=xi)
    _, M = run(p, t_relax, 3, Hx)
    ref = np.array([1.0, 0.0, 0.0])
    for _ in range(200):                     # m parallel to the total field
        ref = Hx + xi * HD * np.array([0.0, 1.0, 0.0]) + HD * np.cross(ref, [0.0, 1.0, 0.0])
        ref /= np.linalg.norm(ref)
    checks.append(check("field-like: max |m - equilibrium|", np.max(np.abs(M[-1, 0] - ref)), 1e-5))
    checks.append(check("field-like: m_y of the equilibrium, not small", ref[1], 0.3, below=False))

    print("Damping-like torque along the field: decay of the polar angle and precession")
    Hz = np.array([0.0, 0.0, H0])
    th0 = 2.0
    m0 = [np.sin(th0), 0.0, np.cos(th0)]
    T, nt = 1.0e-9, 201
    # sigma = n x J/|J| = z with n along x and J along y
    for name, Jc in (("sigma along +z", J), ("sigma along -z", -J), ("torque cancels the damping", -ALPHA * H0 / GAMMA / h_d(1.0))):
        hd = h_d(Jc)
        p = problem(m0, cuda=cuda, sot_J=[0.0, Jc, 0.0], sot_n=[1.0, 0.0, 0.0])
        t, M = run(p, T, nt, Hz)
        th_ref = 2 * np.arctan(np.tan(th0 / 2) * np.exp(-(GAMMA * hd + ALPHA * H0) * t))
        th = np.arctan2(np.hypot(M[:, 0, 0], M[:, 0, 1]), M[:, 0, 2])
        checks.append(check(f"{name}: max |theta - analytical| [rad]", np.max(np.abs(th - th_ref)), 1e-4))
        phi = np.unwrap(np.arctan2(M[:, 0, 1], M[:, 0, 0]))
        k = np.sin(th) > 0.05                # the azimuth is not defined at the pole
        w = np.polyfit(t[k], phi[k], 1)[0]
        checks.append(check(f"{name}: |omega / (gamma H - alpha H_D) - 1|", abs(w / (GAMMA * H0 - ALPHA * hd) - 1), 1e-4))
    checks.append(check("torque cancels the damping: max |theta - theta_0| [rad]", np.max(np.abs(th - th0)), 1e-4))

    print("J per cell")
    Jc = np.array([[J, 0.0, 0.0], [0.0, 0.0, 0.0], [-J, 0.0, 0.0]])
    p = problem(np.tile([1.0, 0.0, 0.1], (3, 1)), cuda=cuda, sot_J=Jc)
    _, M = run(p, t_relax, 3, Hx)
    checks.append(check("J per cell: max |m_z - (H_D/H, 0, -H_D/H)|",
                        np.max(np.abs(M[-1, :, 2] - np.array([HD, 0.0, -HD]) / H0)), 1e-5))

    print("Polarisation given directly (sot_sigma)")
    # by default sigma = n x J/|J| = z x x = y; given as y, with a normal for which n x J = 0
    T1 = 1e-9
    _, M0 = run(problem([1.0, 0.0, 0.1], cuda=cuda, sot_J=[J, 0.0, 0.0]), T1, 11, Hx)
    _, M1 = run(problem([1.0, 0.0, 0.1], cuda=cuda, sot_J=[J, 0.0, 0.0], sot_n=[1.0, 0.0, 0.0],
                        sot_sigma=[0.0, 2.0, 0.0]), T1, 11, Hx)
    checks.append(check("sot_sigma = y against the default sigma = n x J/|J| = y, max |dm|",
                        np.max(np.abs(M1 - M0)), 1e-12))
    checks.append(check("sot_sigma: the torque turns m out of the plane, m_z - 0.1, not small",
                        M1[-1, 0, 2] - 0.1, 1e-3, below=False))
    p = problem(np.tile([1.0, 0.0, 0.1], (3, 1)), cuda=cuda,
                sot_J=[[J, 0.0, 0.0], [0.0, J, 0.0], [0.0, 0.0, -J]],
                sot_sigma=[[0.0, 1.0, 0.0], [0.0, -1.0, 0.0], [0.0, 0.5, 0.0]])
    _, M = run(p, t_relax, 3, Hx)
    checks.append(check("sot_sigma per cell, J along x, y, -z: max |m_z - (H_D/H, -H_D/H, H_D/H)|",
                        np.max(np.abs(M[-1, :, 2] - np.array([HD, -HD, HD]) / H0)), 1e-5))
    r = subprocess.run([sys.executable, __file__, "--sigma-refusal"], capture_output=True, text=True)
    out = r.stdout + r.stderr
    refused = r.returncode != 0 and "SIGMA_RAN" not in out and "sot_sigma is zero" in out
    checks.append(check("sot_sigma = 0 in a cell with a current: stopped with a message (0 = yes)",
                        0.0 if refused else 1.0, 0.5))

    print("Time profile of the current")
    T2, nt2 = 0.4e-9, 41
    m0 = [1.0, 0.0, 0.1]

    def evolve(Jx, profile=None, t_end=T2, start=m0, n=nt2):
        return run(problem(start, cuda=cuda, sot_J=[Jx, 0.0, 0.0], sot_profile=profile), t_end, n, Hx)[1][:, 0]

    half = evolve(J / 2)
    checks.append(check("profile: factor 1/2 against half the current, max |dm|",
                        np.max(np.abs(evolve(J, np.array([[0.0, 0.5], [T2, 0.5]])) - half)), 1e-8))
    checks.append(check("profile: factor 0 against no current, max |dm|",
                        np.max(np.abs(evolve(J, np.array([[0.0, 0.0], [T2, 0.0]])) - evolve(0.0))), 1e-8))
    # off in the first half, on in the second: the two halves run one after the other
    eps = 1e-15
    step = np.array([[0.0, 0.0], [T2 / 2 - eps, 0.0], [T2 / 2 + eps, 1.0], [T2, 1.0]])
    first = evolve(0.0, t_end=T2 / 2, n=21)
    second = evolve(J, t_end=T2 / 2, start=first[-1], n=21)
    checks.append(check("profile: step at half time against two runs, |dm| at the end",
                        np.max(np.abs(evolve(J, step)[-1] - second[-1])), 1e-4))
    checks.append(check("profile: the current changes the end state, |dm|, not small",
                        np.max(np.abs(second[-1] - evolve(0.0)[-1])), 1e-2, below=False))

    print("Surface current helper")
    Lf, hf = 4e-9, 1e-9
    p = film_problem(uniform_grid(4, 4, 3, Lf, Lf, 3 * hf), [1.0, 0.0, 0.1], cuda)
    info = p.set_sot_surface_current([J, 0.0, 0.0])
    on = np.linalg.norm(p.sot_J, axis=1) > 0
    checks.append(check("helper, uniform grid: cells off the first layer along z that carry J, or on it that do not",
                        float(np.sum(on != (np.arange(48) < 16))), 0.5))
    checks.append(check("helper, uniform grid: max |J_i - J| / J in the layer", np.max(np.abs(p.sot_J[on, 0] - J)) / J, 1e-12))
    checks.append(check("helper, uniform grid: |t_F - h| / h", abs(info["t_F"] - hf) / hf, 1e-12))
    info = p.set_sot_surface_current([J, 0.0, 0.0], n=[0.0, 0.0, -1.0])
    on = np.linalg.norm(p.sot_J, axis=1) > 0
    checks.append(check("helper, uniform grid, n = -z: cells not in the last layer that carry J, or in it that do not",
                        float(np.sum(on != (np.arange(48) >= 32))), 0.5))

    g = kuhn_box(4, 4, 2, Lf, Lf, 2 * hf)
    _, vol = geometry(g)
    p = film_problem(g, [1.0, 0.0, 0.1], cuda)
    info = p.set_sot_surface_current([J, 0.0, 0.0])
    checks.append(check("helper, tetrahedra: |interface area / (Lx Ly) - 1|", abs(info["area"] / Lf ** 2 - 1), 1e-12))
    checks.append(check("helper, tetrahedra: |sum_i J_i V_i / (J t_F area) - 1|",
                        abs(np.sum(p.sot_J[:, 0] * vol) / (J * info["t_F"] * info["area"]) - 1), 1e-12))
    checks.append(check("helper, tetrahedra: |effective thickness / t_F - 1|",
                        abs(info["effective_thickness"] / info["t_F"] - 1), 1e-12))
    checks.append(check("helper, tetrahedra: interface cells - 32", abs(info["cells"] - 32), 0.5))

    # the film is much thinner than the exchange length, so it tilts as one macrospin under the
    # torque of its surface layer averaged over the two layers
    for name, g in (("uniform grid", uniform_grid(4, 4, 2, Lf, Lf, 2 * hf)),
                    ("prisms", box_grid(4, 4, 2, Lf, Lf, 2 * hf)),
                    ("tetrahedra", kuhn_box(4, 4, 2, Lf, Lf, 2 * hf))):
        _, vol = geometry(g)
        p = film_problem(g, [1.0, 0.0, 0.1], cuda)
        info = p.set_sot_surface_current([J, 0.0, 0.0], t_F=hf)
        _, M = run(p, 3e-9, 3, Hx)            # 6.6 decay times, from m_z = 0.1 to 0.13
        mz = np.sum(M[-1, :, 2] * vol) / vol.sum()
        checks.append(check(f"helper, film of two layers, {name}: |<m_z> / (H_D(h) / 2H) - 1|",
                            abs(mz / (h_d(J) * TF / hf / (2 * H0)) - 1), 1e-2))
        checks.append(check(f"helper, film of two layers, {name}: spread of m_z over the cells / <m_z>",
                            np.ptp(M[-1, :, 2]) / mz, 2e-2))

    print("The energy minimizer refuses the torque")
    r = subprocess.run([sys.executable, __file__, "--minimizer-refusal"], capture_output=True, text=True)
    out = r.stdout + r.stderr
    refused = r.returncode != 0 and "MINIMIZER_RAN" not in out and "spin-orbit torque" in out
    checks.append(check("minimizer: stopped with a message (0 = yes)", 0.0 if refused else 1.0, 0.5))
    return checks


if __name__ == "__main__":
    if "--minimizer-refusal" in sys.argv[1:]:
        minimizer_refusal()
    elif "--sigma-refusal" in sys.argv[1:]:
        sigma_refusal()
    else:
        results = run_test(cuda="cuda" in sys.argv[1:])
        print("all passed" if all(c["passed"] for c in results) else "FAILED")
