"""Domain wall in a perpendicular strip driven by a current: spin-orbit torque and Zhang-Li torque.

A current along the strip moves a domain wall between an up and a down domain, by one of two
mechanisms that MagTense models:

  spin-orbit torque  the damping-like torque of a current in a heavy-metal underlayer. It needs
                     the interfacial DMI, which makes the wall a Neel wall of fixed chirality.
  Zhang-Li torque    the spin-transfer torque of a current in the magnet itself, which moves the
                     wall along the electron flow, with and without DMI.

Strip 1200 x 8 x 1 nm, periodic along y, 2 nm cells; A = 15 pJ/m, Ku = 0.6 MJ/m^3 along z (wall
width parameter Delta = 5 nm), Ms = 0.58 MA/m, D = 1.91 mJ/m^2 (half the critical value) where
the DMI is on, Gilbert damping alpha = 0.3, no demagnetization. Spin-orbit torque: spin Hall angle
0.1, t_F = 1 nm, currents of H_SH = 0.2, 0.5, 1 and 2 times alpha H_DMI. Zhang-Li torque:
polarization P = 0.5, beta = 0, 0.3 and 0.6, and the current along +x gives the drift velocity
u = P mu_B J / (e Ms (1 + beta^2)) = 100 m/s along -x. The wall is relaxed without current and then
driven for 1 ns; its position follows from the mean m_z, q = L (1 + <m_z>) / 2, and the velocity
from a straight line through the second half of the run.

References.
  mumax3       the same problems in mumax3 3.12, whose tables are in
               documentation/examples_mumag_validation/Validation_domain_wall_current (see the
               README.txt there; the velocities are fitted from them in the same way). The
               spin-orbit torque is mumax3's Slonczewski torque with Lambda = 1, Pol = theta_SH,
               FixedLayer = sigma, the current along z and one cell of thickness t_F; the Zhang-Li
               torque has Pol = P, xi = beta and the current along x. The two codes have the same
               finite-difference exchange, the same central difference for the gradient and the
               same sign conventions for dmi_D and sigma on this grid, so they should agree
               closely. For the Zhang-Li torque both are 2.7 % below the 1D model at 2 nm cells,
               the error of the central difference across a wall of Delta = 5 nm; with 1 nm cells
               it is 0.7 %.
  1D model     rigid wall with position q and in-plane angle phi of its moment.
               Spin-orbit torque (Thiaville et al., EPL 100, 57002 (2012)): without
               demagnetization the DMI is the only thing holding phi, and the steady state is
                   tan(phi) = H_SH / (alpha H_DMI),
                   v = (pi/2) gamma_0 Delta H_SH / sqrt(alpha^2 + (H_SH / H_DMI)^2),
               H_SH = hbar theta_SH J / (2 e mu0 Ms t_F), H_DMI = D / (mu0 Ms Delta). The velocity
               saturates at (pi/2) gamma_0 Delta H_DMI as the wall turns into a Bloch wall.
               Zhang-Li torque (Thiaville et al., Europhys. Lett. 69, 990 (2005)): without DMI
               nothing holds phi, and the wall moves and turns at
                   v = u (1 + alpha beta) / (1 + alpha^2),
                   dphi/dt = +-(beta - alpha) u / ((1 + alpha^2) Delta),
               for any u: at u for beta = alpha, when it does not turn. With the DMI the wall is a
               Neel wall held by the DMI field, and below the Walker breakdown
                   v = (beta / alpha) u,
               so that it does not move at all for beta = 0 (intrinsic pinning).

The solver integrates the Landau-Lifshitz form, so gamma = gamma_0 / (1 + alpha^2) and
alpha_LL = alpha gamma_0 / (1 + alpha^2) are passed for the Gilbert damping alpha.

Checks. Spin-orbit torque: the velocities on the uniform grid against mumax3 and the model, the
angle of the wall moment, the direction of motion and its reversal with the current, and one
current on unstructured prisms. Tetrahedra give 643.7 m/s at H_SH = alpha H_DMI (model 643.5) but
take minutes in the time integration, so they only run with ``run_example(tets=True)``. Zhang-Li
torque: the velocities on the uniform grid against mumax3 and the model, the turning rate of the
wall moment without DMI, the pinned wall, the reversal with the current, 1 nm cells, unstructured
prisms, and Kuhn tetrahedra on a shorter strip, also at a low damping of 0.02.

``run_example()`` returns a list of checks {'check', 'value', 'limit', 'passed'} and plots the
wall position against time and the velocity against the drive, for MagTense, mumax3 and the
1D model.
"""

from __future__ import annotations

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from magtense.micromag import MicromagProblem

VALIDATION_DIR = (Path(__file__).resolve().parents[4] / "documentation" / "examples_mumag_validation"
                  / "Validation_domain_wall_current")

MU0 = 4e-7 * np.pi
A, K, MS = 1.5e-11, 6.0e5, 5.8e5
D = 0.5 * 4 * np.sqrt(A * K) / np.pi
ALPHA, GAMMA0 = 0.3, 2.211e5
THETA_SH, TF = 0.1, 1.0e-9                  # spin-orbit torque
POL, U = 0.5, 100.0                         # Zhang-Li torque
HBAR, QE, MUB = 1.054571817e-34, 1.602176634e-19, 9.2740100783e-24
DELTA = np.sqrt(A / K)
H_DMI = D / (MU0 * MS * DELTA)
L, W = 1200e-9, 8e-9
T_END = 1e-9
# the mumax3 runs: mumax3_sot_wall_<i>.txt for H_SH / (alpha H_DMI) = SOT_DRIVES[i] and
# mumax3_stt_wall_<i>.txt for (DMI, beta) = STT_RUNS[i]
SOT_DRIVES = (0.2, 0.5, 1.0, 2.0)
STT_RUNS = ((False, 0.0), (False, 0.3), (False, 0.6), (True, 0.3), (True, 0.6))


def check(name, value, limit):
    ok = bool(np.isfinite(value) and value < limit)
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}: {value:.3e} (limit < {limit:g})")
    return {"check": name, "value": float(value), "limit": float(limit), "passed": ok}


def uniform_grid(nx, ny, nz, Lx, Ly, Lz):
    """Uniform grid; the cell centres are in the order of the solver (x runs fastest)."""
    hx, hy, hz = Lx / nx, Ly / ny, Lz / nz
    Z, Y, X = np.meshgrid((np.arange(nz) + 0.5) * hz, (np.arange(ny) + 0.5) * hy,
                          (np.arange(nx) + 0.5) * hx, indexing="ij")
    cen = np.stack([X.ravel(), Y.ravel(), Z.ravel()], axis=1)
    return ("uni", cen, np.tile([hx, hy, hz], (len(cen), 1)), (nx, ny, nz), (Lx, Ly, Lz))


def box_grid(nx, ny, nz, Lx, Ly, Lz):
    """The same boxes as unstructured prisms."""
    hx, hy, hz = Lx / nx, Ly / ny, Lz / nz
    X, Y, Z = np.meshgrid((np.arange(nx) + 0.5) * hx, (np.arange(ny) + 0.5) * hy,
                          (np.arange(nz) + 0.5) * hz, indexing="ij")
    cen = np.stack([X.ravel(), Y.ravel(), Z.ravel()], axis=1)
    return ("box", cen, np.tile([hx, hy, hz], (len(cen), 1)))


def kuhn_box(nx, ny, nz, Lx, Ly, Lz):
    """Boxes split into six tetrahedra; nodes (M, 3) and 0-based connectivity (N, 4)."""
    gx, gy, gz = (np.arange(n + 1) * (Lg / n) for n, Lg in ((nx, Lx), (ny, Ly), (nz, Lz)))
    X, Y, Z = np.meshgrid(gx, gy, gz, indexing="ij")
    nodes = np.stack([X.ravel(), Y.ravel(), Z.ravel()], axis=1)
    nid = np.arange(len(nodes)).reshape(nx + 1, ny + 1, nz + 1)
    ele = []
    for i in range(nx):
        for j in range(ny):
            for k in range(nz):
                for pm in ((0, 1, 2), (0, 2, 1), (1, 0, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0)):
                    c = [i, j, k]
                    t = [nid[tuple(c)]]
                    for ax in pm:
                        c[ax] += 1
                        t.append(nid[tuple(c)])
                    ele.append(t)
    return ("tet", nodes, np.array(ele))


def geometry(grid):
    """Cell centres and volumes."""
    if grid[0] == "tet":
        v = grid[1][grid[2]]
        vol = np.abs(np.einsum("ij,ij->i", v[:, 1] - v[:, 0], np.cross(v[:, 2] - v[:, 0], v[:, 3] - v[:, 0]))) / 6
        return v.mean(axis=1), vol
    return grid[1], np.prod(grid[2], axis=1)


def mumax3_run(torque, i):
    """Times [s] and wall positions [m] of the mumax3 run mumax3_<torque>_wall_<i>.txt."""
    d = np.loadtxt(VALIDATION_DIR / f"mumax3_{torque}_wall_{i}.txt", comments="%")
    return d[:, 0], L * (1 + d[:, 3]) / 2


def wall_velocity(t, q, t_end=T_END):
    """Slope [m/s] of a straight line through the second half of the run."""
    late = t > 0.5 * t_end
    return np.polyfit(t[late], q[late], 1)[0]


def sot_model_velocity(f):
    """Velocity [m/s] of the 1D model for the current along +x that gives H_SH = f alpha H_DMI."""
    hsh = f * ALPHA * H_DMI
    return -np.pi / 2 * GAMMA0 * DELTA * hsh / np.sqrt(ALPHA ** 2 + (hsh / H_DMI) ** 2)


def stt_model_velocity(dmi, beta, alpha=ALPHA, u=U):
    """Velocity [m/s] of the 1D model for the current along +x (electrons along -x)."""
    return -beta / alpha * u if dmi else -u * (1 + alpha * beta) / (1 + alpha ** 2)


def sot_current(f):
    """Spin-orbit torque inputs for the current along +x that gives H_SH = f alpha H_DMI (f < 0:
    along -x)."""
    J = f * ALPHA * H_DMI * 2 * QE * MU0 * MS * TF / (HBAR * THETA_SH)
    return dict(sot_J=[J, 0.0, 0.0], sot_theta=THETA_SH, sot_tF=TF)


def stt_current(u, beta):
    """Zhang-Li torque inputs for the current along +x that gives the drift velocity u along -x
    (u < 0: current along -x)."""
    J = u * QE * MS * (1 + beta ** 2) / (POL * MUB)
    return dict(stt_J=[J, 0.0, 0.0], stt_P=POL, stt_beta=beta)


def problem(grid, m0, solver, dmi, alpha=ALPHA, cuda=False, **kw):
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
    p = MicromagProblem(m0=m0, Ms=MS, A0=A, K0=K, alpha=alpha * GAMMA0 / (1 + alpha ** 2),
                        gamma=GAMMA0 / (1 + alpha ** 2), solver=solver, cuda=cuda, usedemag=False,
                        exch_presize=400, exchPBC=[0, 1, 0], dmi_D=D if dmi else 0.0, tol=1e-6, **gk, **kw)
    p.window_enabled = 0
    p.u_ea = np.asfortranarray(np.tile([0.0, 0.0, 1.0], (len(cen), 1)))
    return p


def no_field(t):
    return np.zeros((len(t), 3))


def relaxed_wall(grid, x0, dmi, cuda=False):
    """Up domain at x < x0, down domain beyond, relaxed without current."""
    cen, _ = geometry(grid)
    th = 2 * np.arctan(np.exp((cen[:, 0] - x0) / DELTA))
    m0 = np.stack([np.sin(th), 0 * th, np.cos(th)], axis=1)
    p = problem(grid, m0, "explicit", dmi, cuda=cuda)
    r = p.run_simulation(t_end=1e-9, nt=2, fct_h_ext=no_field, nt_h_ext=1)
    return np.asarray(r[1])[-1, :, 0, :]


def drive(grid, M0, dmi, current, alpha=ALPHA, length=L, t_end=T_END, cuda=False):
    """Drives the wall with the current (the inputs of sot_current or stt_current) and returns the
    times [s], the wall position [m] and the x and y components of the wall moment, the in-plane
    m of the cells in the wall (|m_z| < 0.5) summed over their volume."""
    cen, vol = geometry(grid)
    p = problem(grid, M0, "dynamic", dmi, alpha=alpha, cuda=cuda, **current)
    r = p.run_simulation(t_end=t_end, nt=101, fct_h_ext=no_field, nt_h_ext=2)
    t = np.asarray(r[0]).ravel()
    M = np.asarray(r[1])[:, :, 0, :]
    q = (length + length * (M[:, :, 2] * vol).sum(axis=1) / vol.sum()) / 2
    wall = (np.abs(M[:, :, 2]) < 0.5) * vol
    return t, q, (M[:, :, 0] * wall).sum(axis=1), (M[:, :, 1] * wall).sum(axis=1)


def run_sot(cuda, tets, runs):
    """The wall driven by the spin-orbit torque."""
    checks = []
    print(f"Spin-orbit torque: Delta = {DELTA * 1e9:.2f} nm, H_DMI = {H_DMI:.4g} A/m, "
          f"saturation velocity {np.pi / 2 * GAMMA0 * DELTA * H_DMI:.0f} m/s")

    print("Uniform grid, 600 x 4 x 1 cells, wall starting at x = 1000 nm")
    g = uniform_grid(600, 4, 1, L, W, 1e-9)
    M0 = relaxed_wall(g, 1000e-9, True, cuda)
    for i, f in enumerate(SOT_DRIVES):
        t, q, mx, my = drive(g, M0, True, sot_current(f), cuda=cuda)
        v, tanphi = wall_velocity(t, q), my[-1] / mx[-1]
        tr, qr = mumax3_run("sot", i)
        vr, vm = wall_velocity(tr, qr), sot_model_velocity(f)
        runs.append(dict(drive=f, t=t, q=q, v=v, t_ref=tr, q_ref=qr, v_ref=vr))
        print(f"  H_SH = {f:g} alpha H_DMI: v = {v:.2f} m/s (mumax3 {vr:.2f}, model {vm:.2f}), "
              f"m_y/m_x of the wall {tanphi:.3f} (model {f:g})")
        checks.append(check(f"uniform, H_SH = {f:g} alpha H_DMI: |v / v(mumax3) - 1|", abs(v / vr - 1), 2e-3))
        checks.append(check(f"uniform, H_SH = {f:g} alpha H_DMI: |v / v(1D model) - 1|", abs(v / vm - 1), 1.5e-2))
        # the angle of the rigid wall of the model; the wall deforms at the largest current (0.11)
        checks.append(check(f"uniform, H_SH = {f:g} alpha H_DMI: |tan(phi) / (H_SH / (alpha H_DMI)) - 1|",
                            abs(abs(tanphi) / f - 1), 5e-2 if f <= 1 else 0.15))
    v_ref = runs[SOT_DRIVES.index(0.5)]["v_ref"]

    print("Reversed current, wall starting at x = 200 nm")
    t, q, _, _ = drive(g, relaxed_wall(g, 200e-9, True, cuda), True, sot_current(-0.5), cuda=cuda)
    checks.append(check("uniform, current along -x: |v / (-v(mumax3)) - 1|", abs(wall_velocity(t, q) / -v_ref - 1), 2e-3))

    print("Unstructured prisms")
    g = box_grid(600, 4, 1, L, W, 1e-9)
    t, q, _, _ = drive(g, relaxed_wall(g, 1000e-9, True, cuda), True, sot_current(0.5), cuda=cuda)
    checks.append(check("prisms, H_SH = 0.5 alpha H_DMI: |v / v(mumax3) - 1|", abs(wall_velocity(t, q) / v_ref - 1), 2e-3))

    if tets:
        print("Kuhn tetrahedra (slow)")
        g = kuhn_box(600, 4, 1, L, W, 1e-9)
        t, q, _, _ = drive(g, relaxed_wall(g, 1000e-9, True, cuda), True, sot_current(1.0), cuda=cuda)
        checks.append(check("tetrahedra, H_SH = alpha H_DMI: |v / v(1D model) - 1|",
                            abs(wall_velocity(t, q) / sot_model_velocity(1.0) - 1), 1.5e-2))
    return checks


def run_stt(cuda, runs):
    """The wall driven by the Zhang-Li torque."""
    checks = []
    print(f"Zhang-Li torque: Delta = {DELTA * 1e9:.2f} nm, u = {U:g} m/s, alpha = {ALPHA:g}")

    g = uniform_grid(600, 4, 1, L, W, 1e-9)
    for dmi in (False, True):
        print(f"Uniform grid, 600 x 4 x 1 cells, {'interfacial DMI' if dmi else 'no DMI'}, wall starting at x = 600 nm")
        M0 = relaxed_wall(g, 600e-9, dmi, cuda)
        for beta in (0.0, ALPHA, 2 * ALPHA):
            t, q, mx, my = drive(g, M0, dmi, stt_current(U, beta), cuda=cuda)
            v, dq = wall_velocity(t, q), q[-1] - q[0]
            late = t > 0.5 * T_END
            w = np.polyfit(t[late], np.unwrap(np.arctan2(my, mx))[late], 1)[0]
            vm = stt_model_velocity(dmi, beta)
            name = f"uniform, {'DMI' if dmi else 'no DMI'}, beta = {beta:g}"
            if dmi and beta == 0.0:
                runs.append(dict(dmi=dmi, drive=beta, t=t, q=q, v=v, t_ref=None, q_ref=None, v_ref=None))
                print(f"  beta = 0: v = {v:.3f} m/s, displacement {dq * 1e9:.2f} nm")
                checks.append(check(f"{name}: |v| of the pinned wall [m/s]", abs(v), 0.1))
                checks.append(check(f"{name}: displacement of the pinned wall / Delta", abs(dq) / DELTA, 1.0))
                continue
            tr, qr = mumax3_run("stt", STT_RUNS.index((dmi, round(beta, 6))))
            vr = wall_velocity(tr, qr)
            runs.append(dict(dmi=dmi, drive=beta, t=t, q=q, v=v, t_ref=tr, q_ref=qr, v_ref=vr))
            print(f"  beta = {beta:g}: v = {v:.3f} m/s (mumax3 {vr:.3f}, model {vm:.3f}), dphi/dt = {w:.4g} rad/s")
            checks.append(check(f"{name}: |v / v(mumax3) - 1|", abs(v / vr - 1), 2e-3))
            checks.append(check(f"{name}: |v / v(1D model) - 1|", abs(v / vm - 1), 4e-2))
            if not dmi and beta != ALPHA:
                wm = (beta - ALPHA) * U / ((1 + ALPHA ** 2) * DELTA)
                checks.append(check(f"{name}: ||dphi/dt| / model - 1|", abs(abs(w) / abs(wm) - 1), 4e-2))
            else:
                checks.append(check(f"{name}: |dphi/dt| Delta / u, wall does not turn", abs(w) * DELTA / U, 1e-3))
    v_ref = runs[-1]["v_ref"]                # DMI, beta = 2 alpha

    print("Reversed current, DMI, beta = 2 alpha")
    M0 = relaxed_wall(g, 600e-9, True, cuda)
    t, q, _, _ = drive(g, M0, True, stt_current(-U, 2 * ALPHA), cuda=cuda)
    checks.append(check("uniform, DMI, current along -x: |v / (-v(mumax3)) - 1|",
                        abs(wall_velocity(t, q) / -v_ref - 1), 2e-3))

    print("Uniform grid with 1 nm cells, DMI, beta = 2 alpha")
    g1 = uniform_grid(1200, 4, 1, L, W / 2, 1e-9)
    t, q, _, _ = drive(g1, relaxed_wall(g1, 600e-9, True, cuda), True, stt_current(U, 2 * ALPHA), cuda=cuda)
    v, vm = wall_velocity(t, q), stt_model_velocity(True, 2 * ALPHA)
    print(f"  v = {v:.3f} m/s (model {vm:.3f})")
    checks.append(check("uniform, 1 nm cells, DMI, beta = 0.6: |v / v(1D model) - 1|", abs(v / vm - 1), 1e-2))

    print("Unstructured prisms")
    gb = box_grid(600, 4, 1, L, W, 1e-9)
    t, q, _, _ = drive(gb, relaxed_wall(gb, 600e-9, True, cuda), True, stt_current(U, 2 * ALPHA), cuda=cuda)
    checks.append(check("prisms, DMI, beta = 0.6: |v / v(mumax3) - 1|", abs(wall_velocity(t, q) / v_ref - 1), 2e-3))

    print("Kuhn tetrahedra, strip of 300 nm, no DMI")
    Lt, te = 300e-9, 0.5e-9
    gt = kuhn_box(150, 4, 1, Lt, W, 2e-9)
    M0 = relaxed_wall(gt, 200e-9, False, cuda)
    for alpha in (ALPHA, 0.02):
        beta = 2 * alpha
        t, q, _, _ = drive(gt, M0, False, stt_current(U, beta), alpha=alpha, length=Lt, t_end=te, cuda=cuda)
        v, vm = wall_velocity(t, q, te), stt_model_velocity(False, beta, alpha=alpha)
        print(f"  alpha = {alpha:g}, beta = {beta:g}: v = {v:.3f} m/s (model {vm:.3f})")
        checks.append(check(f"tetrahedra, alpha = {alpha:g}, beta = {beta:g}: |v / v(1D model) - 1|", abs(v / vm - 1), 2e-2))
    return checks


def plot_results(sot_runs, stt_runs, figpath=None):
    """Wall position against time, and velocity against the drive, for MagTense (lines and filled
    markers), mumax3 (open markers) and the 1D model (curves)."""
    figs = {}

    fig, axs = plt.subplots(1, 2, figsize=(11, 4.2))
    for ax, runs, title in ((axs[0], sot_runs, "Spin-orbit torque, DMI"), (axs[1], stt_runs, "Zhang-Li torque")):
        for k, r in enumerate(runs):
            if "dmi" in r:
                label = f"{'DMI' if r['dmi'] else 'no DMI'}, $\\beta$ = {r['drive']:g}"
            else:
                label = f"$H_{{SH}}$ = {r['drive']:g} $\\alpha H_{{DMI}}$"
            ax.plot(r["t"] * 1e9, (r["q"] - r["q"][0]) * 1e9, color=f"C{k}", label=label)
            if r["t_ref"] is not None:
                s = slice(None, None, max(1, len(r["t_ref"]) // 20))
                ax.plot(r["t_ref"][s] * 1e9, (r["q_ref"][s] - r["q_ref"][0]) * 1e9, "o", color=f"C{k}", mfc="none", ms=5)
        ax.plot([], [], "k-", label="MagTense")
        ax.plot([], [], "ko", mfc="none", label="mumax3")
        ax.set_title(title)
        ax.set_xlabel("t [ns]")
        ax.set_ylabel("wall displacement q(t) - q(0) [nm]")
        ax.legend(fontsize=8)
        ax.grid(True, alpha=0.3)
    fig.tight_layout()
    figs["domain_wall_current_position"] = fig

    fig, axs = plt.subplots(1, 2, figsize=(11, 4.2))
    ax = axs[0]
    f = np.linspace(0, 2.2, 200)
    ax.plot(f, np.abs(sot_model_velocity(f)), "k-", label="1D model")
    ax.plot([r["drive"] for r in sot_runs], [abs(r["v"]) for r in sot_runs], "C0s", label="MagTense")
    ax.plot([r["drive"] for r in sot_runs], [abs(r["v_ref"]) for r in sot_runs], "C3o", mfc="none", ms=10,
            label="mumax3")
    ax.axhline(np.pi / 2 * GAMMA0 * DELTA * H_DMI, color="k", ls=":", lw=1, label="saturation")
    ax.set_xlabel("$H_{SH}$ / ($\\alpha H_{DMI}$)")
    ax.set_ylabel("|v| [m/s]")
    ax.set_title("Spin-orbit torque, DMI")
    ax = axs[1]
    b = np.linspace(0, 0.66, 100)
    for dmi, c in ((False, "C0"), (True, "C1")):
        runs = [r for r in stt_runs if r["dmi"] == dmi]
        name = "DMI" if dmi else "no DMI"
        ax.plot(b, stt_model_velocity(dmi, b), "-", color=c, lw=1, label=f"1D model, {name}")
        ax.plot([r["drive"] for r in runs], [r["v"] for r in runs], "s", color=c, label=f"MagTense, {name}")
        ref = [r for r in runs if r["v_ref"] is not None]
        ax.plot([r["drive"] for r in ref], [r["v_ref"] for r in ref], "o", color=c, mfc="none", ms=10,
                label=f"mumax3, {name}")
    ax.set_xlabel("$\\beta$")
    ax.set_ylabel(f"v [m/s], u = {U:g} m/s along -x")
    ax.set_title("Zhang-Li torque")
    for ax in axs:
        ax.legend(fontsize=8)
        ax.grid(True, alpha=0.3)
    fig.tight_layout()
    figs["domain_wall_current_velocity"] = fig

    if figpath is None:
        plt.show()
    else:
        figpath = Path(figpath)
        figpath.mkdir(parents=True, exist_ok=True)
        for name, fig in figs.items():
            fig.savefig(figpath / f"{name}.png", dpi=150)
            plt.close(fig)


def run_example(cuda: bool = True, plotting: bool = True, figpath: Path | None = None,
                tets: bool = False) -> list[dict]:
    """Runs both torques and returns the checks; tets adds the slow spin-orbit torque run on Kuhn
    tetrahedra. With plotting, the figures are shown, or saved as PNGs in figpath if it is given."""
    sot_runs, stt_runs = [], []
    checks = run_sot(cuda, tets, sot_runs)
    checks += run_stt(cuda, stt_runs)
    if plotting:
        plot_results(sot_runs, stt_runs, figpath)
    return checks


if __name__ == "__main__":
    results = run_example(cuda="cpu" not in sys.argv[1:], tets="tets" in sys.argv[1:])
    print(f"\n{sum(c['passed'] for c in results)}/{len(results)} checks passed")
    print("Domain_wall_current PASSED" if all(c["passed"] for c in results) else "Domain_wall_current FAILED")
