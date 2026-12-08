"""Nanopillar free layer under the Slonczewski spin-transfer torque, against mumax3.

A current flowing through the layers of a spin valve, from a fixed layer magnetized along p into
the free layer, acts on the free layer through the field
    H_SL = b_J [eps (m x p) + eps' p],   b_J = hbar J / (e mu0 Ms d),
    eps = P L^2 / ((L^2 + 1) + (L^2 - 1) m . p),
with L the asymmetry parameter Lambda; the torque of mumax3. The solver integrates the
Landau-Lifshitz form, so gamma = gamma0 / (1 + alpha^2) and alpha_LL = alpha gamma0 / (1 + alpha^2)
are passed for the Gilbert damping alpha.

The free layer is 100 x 50 x 3 nm, 40 x 20 x 1 cells, Ms = 0.8 MA/m, A = 13 pJ/m, alpha = 0.01,
with exchange and demagnetization. The fixed layer is magnetized in plane at 20 degrees to x
(P = 0.5669, d = 3 nm), and m starts along (1, 0.1, 0). The current is negative, so the torque
turns m away from p. Two runs of 2 ns:

  run 0   J = -1e11 A/m^2, Lambda = 2, eps' = 0.05: a precession about x of growing amplitude
  run 1   J = -3e11 A/m^2, Lambda = 1, eps' = 0: the free layer reverses, <m_x> crosses 0 near 1.1 ns

The mean m is compared with mumax3 3.12 every 0.1 ns (both interpolated linearly to those times);
for run 0 over the whole 2 ns, for run 1 before 0.8 ns and after 1.6 ns, as the time of the
reversal is sensitive to small differences, and the time at which <m_x> crosses 0 to 0.5 %. The
mumax3 scripts and tables (mumax3_nanopillar_0..1.txt, <m> every 10 ps) are in
documentation/examples_mumag_validation/Validation_Slonczewski. This is the Python counterpart of
matlab/examples/Micromagnetism/Slonczewski_nanopillar/Slonczewski_nanopillar.m and checks the same
things. The macrospin tests of the torque are in MagTense_tests/slonczewski_test.py.

The figures show <m> against time for the two runs, MagTense against mumax3, and the final m of
run 1.
"""

from __future__ import annotations

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from magtense.micromag import MicromagProblem

VALIDATION_DIR = (
    Path(__file__).resolve().parents[4] / "documentation" / "examples_mumag_validation" / "Validation_Slonczewski"
)

MU0 = 4e-7 * np.pi
G0 = 1.7595e11 * MU0                        # gamma0 [m/(A s)], mumax3's GammaLL
NX, NY = 40, 20
LX, LY, LZ = 100e-9, 50e-9, 3e-9
MS, AEX, ALPHA = 8e5, 1.3e-11, 0.01
POL, ANGLE = 0.5669, np.deg2rad(20.0)
T_END, NT = 2e-9, 401
CASES = {0: (-1.0e11, 2.0, 0.05), 1: (-3.0e11, 1.0, 0.0)}   # J [A/m^2], Lambda, eps'


def gilbert(alpha):
    return dict(gamma=G0 / (1 + alpha ** 2), alpha=alpha * G0 / (1 + alpha ** 2))


def pillar(case, cuda=False):
    """The nanopillar run: time, mean m every 5 ps, and the final m of every cell."""
    J, lam, epsp = CASES[case]
    n = NX * NY
    m0 = np.tile(np.array([1.0, 0.1, 0.0]) / np.hypot(1.0, 0.1), (n, 1))
    p = MicromagProblem(res=[NX, NY, 1], grid_L=[LX, LY, LZ], m0=m0, Ms=MS, A0=AEX, K0=0.0,
                        solver="dynamic", cuda=cuda, usedemag=True, tol=1e-7, **gilbert(ALPHA),
                        slonc_J=J, slonc_fixed=[np.cos(ANGLE), np.sin(ANGLE), 0.0], slonc_P=POL,
                        slonc_lambda=lam, slonc_epsp=epsp, slonc_d=LZ)
    p.window_enabled = 0
    r = p.run_simulation(t_end=T_END, nt=NT, fct_h_ext=lambda t: np.zeros((len(t), 3)), nt_h_ext=2)
    t = np.asarray(r[0]).ravel()
    M = np.asarray(r[1])[:, :, 0, :]
    return t, M.mean(axis=1), M[-1]


def load_mumax(case):
    """The mumax3 table of a run: t and <m>."""
    data = np.loadtxt(VALIDATION_DIR / f"mumax3_nanopillar_{case}.txt", comments="%")
    return data[:, 0], data[:, 1:4]


def resample(t, m, tg):
    return np.stack([np.interp(tg, t, m[:, i]) for i in range(3)], axis=1)


def switch_time(t, m):
    """The time at which <m_x> first crosses 0, interpolated linearly between the two samples."""
    i = np.argmax(m[:, 0] < 0)
    return t[i - 1] + (t[i] - t[i - 1]) * m[i - 1, 0] / (m[i - 1, 0] - m[i, 0])


def name_of(case):
    J, lam, epsp = CASES[case]
    return f"pillar, J = {J:.2g} A/m^2, Lambda = {lam:g}, eps' = {epsp:g}"


def check(name, value, limit, below=True):
    ok = bool(np.isfinite(value) and (value < limit if below else value > limit))
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}: {value:.3e} (limit {'<' if below else '>'} {limit:g})")
    return {"check": name, "value": float(value), "limit": float(limit), "passed": ok}


def plot_results(runs, mumax, ts, ts_mumax, m_final, figpath=None):
    """<m> against time for the two runs, MagTense against mumax3, and the final m of run 1."""
    fig1, axes = plt.subplots(1, 2, figsize=(12, 4.5), sharey=True)
    for case, ax in zip((0, 1), axes):
        t, m = runs[case]
        tm, mm = mumax[case]
        J, lam, epsp = CASES[case]
        for i, comp in enumerate("xyz"):
            ax.plot(t * 1e9, m[:, i], "-", color=f"C{i}", label=f"$\\langle m_{comp} \\rangle$ MagTense")
            ax.plot(tm[::4] * 1e9, mm[::4, i], "o", color=f"C{i}", markerfacecolor="none", markersize=4,
                    label=f"$\\langle m_{comp} \\rangle$ mumax3")
        if case == 1:
            ax.axvline(ts * 1e9, color="k", linestyle="-", linewidth=0.8,
                       label=f"switch, MagTense: {ts * 1e9:.4f} ns")
            ax.axvline(ts_mumax * 1e9, color="k", linestyle="--", linewidth=0.8,
                       label=f"switch, mumax3: {ts_mumax * 1e9:.4f} ns")
        ax.set_xlabel("t [ns]")
        ax.set_title(f"Run {case}: J = {J:.0e} A/m$^2$, $\\Lambda$ = {lam:g}, $\\epsilon'$ = {epsp:g}")
        ax.grid(alpha=0.3)
    axes[0].set_ylabel("$\\langle m \\rangle$")
    axes[1].legend(fontsize=7, loc="lower left")
    fig1.tight_layout()

    fig2, ax = plt.subplots(figsize=(8, 4.5))
    x = (np.arange(NX) + 0.5) * LX / NX * 1e9
    y = (np.arange(NY) + 0.5) * LY / NY * 1e9
    mx = m_final[:, 0].reshape(NY, NX)
    my = m_final[:, 1].reshape(NY, NX)
    im = ax.imshow(mx, origin="lower", extent=[0, LX * 1e9, 0, LY * 1e9], cmap="RdBu_r", vmin=-1, vmax=1)
    s = slice(1, None, 2)
    ax.quiver(x[s], y[s], mx[s, s], my[s, s], color="k", pivot="middle", scale=30, width=0.003)
    fig2.colorbar(im, ax=ax, label="$m_x$", shrink=0.8)
    ax.set_xlabel("x [nm]")
    ax.set_ylabel("y [nm]")
    ax.set_title(f"Run 1, m at t = {T_END * 1e9:g} ns (fixed layer at 20 deg to x)")
    fig2.tight_layout()

    if figpath is None:
        plt.show()
    else:
        figpath = Path(figpath)
        figpath.mkdir(parents=True, exist_ok=True)
        fig1.savefig(figpath / "slonczewski_nanopillar_m.png", dpi=150)
        fig2.savefig(figpath / "slonczewski_nanopillar_final_m.png", dpi=150)
        plt.close(fig1)
        plt.close(fig2)


def run_example(cuda: bool = True, plotting: bool = True, figpath: Path | None = None) -> list[dict]:
    """Run the two nanopillar cases and compare the mean m with mumax3.

    Args:
        cuda: use CUDA for the calculations.
        plotting: show the figures (figpath None) or save them as PNG files in figpath.
        figpath: folder for the figures; None shows them on screen.

    Returns:
        A list of checks {'check', 'value', 'limit', 'passed'}.
    """
    checks = []
    tg = np.linspace(0.0, T_END, 21)
    runs, mumax = {}, {}
    ts = ts_mumax = np.nan
    m_final = None
    print("Nanopillar with exchange and demagnetization against mumax3")
    for case in (0, 1):
        t, mean, m_end = pillar(case, cuda)
        runs[case] = (t, mean)
        mumax[case] = load_mumax(case)
        mg = resample(t, mean, tg)
        ref = resample(*mumax[case], tg)
        name = name_of(case)
        if case == 0:
            print(f"  {name}: <m_y> at 2 ns {mg[-1, 1]:.4f} (mumax3 {ref[-1, 1]:.4f})")
            checks.append(check(f"{name}: max |<m> - <m>(mumax3)| over 2 ns", np.max(np.abs(mg - ref)), 1e-2))
            amp = np.max(np.abs(mean[t > 1.5e-9, 1]))
            checks.append(check(f"{name}: amplitude of <m_y> after 1.5 ns, grows from 0.1", amp, 0.2, below=False))
        else:
            m_final = m_end
            ts = switch_time(t, mean)
            ts_mumax = switch_time(*mumax[case])
            print(f"  {name}: <m_x> crosses 0 at {ts * 1e9:.4f} ns (mumax3 {ts_mumax * 1e9:.4f} ns)")
            checks.append(check(f"{name}: |t_switch / t_switch(mumax3) - 1|", abs(ts / ts_mumax - 1), 5e-3))
            early, late = tg < 0.8e-9, tg > 1.6e-9
            checks.append(check(f"{name}: max |<m> - <m>(mumax3)| before 0.8 ns", np.max(np.abs(mg[early] - ref[early])), 1e-2))
            checks.append(check(f"{name}: max |<m> - <m>(mumax3)| after 1.6 ns", np.max(np.abs(mg[late] - ref[late])), 1e-2))

    if plotting:
        plot_results(runs, mumax, ts, ts_mumax, m_final, figpath)
    return checks


if __name__ == "__main__":
    results = run_example(cuda="cpu" not in sys.argv[1:])
    n_passed = sum(c["passed"] for c in results)
    print(f"\n{n_passed}/{len(results)} checks passed")
    print("all passed" if n_passed == len(results) else "FAILED")
