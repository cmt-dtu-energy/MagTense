"""Slonczewski spin-transfer torque (slonc_J, slonc_fixed, slonc_P, slonc_lambda, slonc_epsp, slonc_d,
slonc_prof).

A current flowing through the layers of a spin valve or tunnel junction, from a fixed layer
magnetized along p into the free layer, acts on the free layer through the field
    H_SL = b_J [eps (m x p) + eps' p],   b_J = hbar J / (e mu0 Ms d),
    eps = P L^2 / ((L^2 + 1) + (L^2 - 1) m . p),
with L the asymmetry parameter Lambda. In the Gilbert form of the equation of motion this is the
damping-like torque gamma0 b_J eps m x (p x m), which turns m towards p for J > 0, and the
field-like torque of a field b_J eps' p; the torque of mumax3 (J_z > 0 with the fixed layer on
top). The solver integrates the Landau-Lifshitz form, so gamma = gamma0 / (1 + alpha^2) and
alpha_LL = alpha gamma0 / (1 + alpha^2) are passed for the Gilbert damping alpha.

Macrospins (cells without exchange and demagnetization), p along z and no field, for which the
polar angle theta and the azimuth phi follow
    dtheta/dt = -c (b_J eps(cos theta) + alpha b_J eps') sin theta,
    dphi/dt   =  c (b_J eps' - alpha b_J eps(cos theta)),        c = gamma0 / (1 + alpha^2):

  L = 1, eps' = 0   tan(theta/2) = tan(theta0/2) exp(-c b_J P t / 2) and
                    phi = phi0 + alpha ln(tan(theta/2) / tan(theta0/2))
  L = 2, eps' = 0   (L^2 + 1) ln(tan(theta/2) / tan(theta0/2)) + (L^2 - 1) ln(sin theta / sin theta0)
                    = -c b_J P L^2 t, the same phi(theta): tests the dependence on m . p
  L = 1, eps' > 0   tan(theta/2) = tan(theta0/2) exp(-c b_J (P/2 + alpha eps') t),
                    phi = phi0 + c b_J (eps' - alpha P/2) t
  L = 2, eps' > 0   the equation integrated numerically
  mumax3            the four cases in mumax3 3.12, m at 1 and 2 ns read from the tables
                    mumax3_macrospin_0..3.txt in
                    documentation/examples_mumag_validation/Validation_Slonczewski; its single
                    precision limits the agreement to about 1e-5

  static tilt       field H along x, p along y: the equilibrium m_z = b_J eps(0) / H, with the
                    dynamic solver and the LL relaxation ('explicit_ll'); with eps' the equilibrium
                    m parallel to the total field
  threshold         uniaxial anisotropy along z, m near -z, p along +z: the torque destabilises
                    m = -p above b_J eps(-1) = alpha H_K, J_c = 2 alpha H_K e mu0 Ms d / (hbar P L^2):
                    m stays at 0.95 J_c and switches at 1.05 J_c; the trajectory at 1.5 J_c against
                    the equation integrated numerically
  per cell          J and p per cell
  time profile      a factor 1/2 equals half the current, a factor 0 no current
  refusals          the energy minimizer and slonc_d = 0 stop the solver with a message

The nanopillar with exchange and demagnetization against mumax3 is now the example
Slonczewski_nanopillar (python/examples/micromagnetism/Slonczewski_nanopillar). The mumax3 scripts
and tables are in documentation/examples_mumag_validation/Validation_Slonczewski.

``run_test()`` returns a list of checks {'check', 'value', 'limit', 'passed'} like the other tests.
"""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

from magtense.micromag import MicromagProblem

MU0 = 4e-7 * np.pi
HBAR, QE = 1.054571817e-34, 1.602176634e-19
G0 = 1.7595e11 * MU0                        # gamma0 [m/(A s)], mumax3's GammaLL
MS, ALPHA, POL, D = 8.0e5, 0.1, 0.4, 2.0e-9
J0 = 1.0e11
TH0, PH0 = 2.5, 0.3
H0 = 1.0e5

# mumax3 3.12, t, m_x, m_y, m_z every 0.1 ns in mumax3_macrospin_<index>.txt; key: (Lambda, eps')
MUMAX_DIR = Path(__file__).resolve().parents[4] / "documentation" / "examples_mumag_validation" / "Validation_Slonczewski"
MUMAX_MACRO = {(2.0, 0.0): 0, (1.0, 0.1): 1, (2.0, 0.1): 2, (1.0, 0.0): 3}


def mumax_macro(lam, epsp):
    """m of mumax3 at 1 and 2 ns, the rows of the table nearest those times."""
    data = np.loadtxt(MUMAX_DIR / f"mumax3_macrospin_{MUMAX_MACRO[(lam, epsp)]}.txt", comments="%")
    return [data[np.argmin(np.abs(data[:, 0] - tt)), 1:4] for tt in (1e-9, 2e-9)]


def b_j(J, Ms=MS, d=D):
    return HBAR * J / (QE * MU0 * Ms * d)


def eps(mp, lam, P=POL):
    return P * lam ** 2 / ((lam ** 2 + 1) + (lam ** 2 - 1) * mp)


def gilbert(alpha):
    return dict(gamma=G0 / (1 + alpha ** 2), alpha=alpha * G0 / (1 + alpha ** 2))


def problem(m0, solver="dynamic", cuda=False, K0=0.0, **sl):
    m0 = np.atleast_2d(np.asarray(m0, dtype=float))
    n = len(m0)
    sl.setdefault("slonc_P", POL)
    sl.setdefault("slonc_d", D)
    p = MicromagProblem(res=(n, 1, 1), grid_L=[n * 5e-9, 5e-9, D], m0=m0, Ms=MS, A0=0.0, K0=K0,
                        solver=solver, cuda=cuda, usedemag=False, tol=1e-8, **gilbert(ALPHA), **sl)
    p.window_enabled = 0
    if K0 != 0.0:
        p.u_ea = np.asfortranarray(np.tile([0.0, 0.0, 1.0], (n, 1)))
    return p


def run(p, t_end, nt, H):
    r = p.run_simulation(t_end=t_end, nt=nt, fct_h_ext=lambda t: np.tile(H, (len(t), 1)), nt_h_ext=2)
    return np.asarray(r[0]).ravel(), np.asarray(r[1])[:, :, 0, :]


def angles(m):
    th = np.arctan2(np.hypot(m[..., 0], m[..., 1]), m[..., 2])
    ph = np.unwrap(np.arctan2(m[..., 1], m[..., 0]))
    return th, ph


def theta_ode(t, th0, lam, epsp, HK=0.0, J=J0):
    """theta(t) of a macrospin with p along z, the field H_K cos(theta) along z and no other field."""
    c, b = G0 / (1 + ALPHA ** 2), b_j(J)

    def rhs(_, y):
        return [-c * np.sin(y[0]) * (ALPHA * HK * np.cos(y[0]) + b * eps(np.cos(y[0]), lam) + ALPHA * b * epsp),
                c * (b * epsp - ALPHA * b * eps(np.cos(y[0]), lam))]
    r = solve_ivp(rhs, (0.0, t[-1]), [th0, PH0], t_eval=t, method="DOP853", rtol=1e-12, atol=1e-13)
    return r.y[0], r.y[1]


def check(name, value, limit, below=True):
    ok = bool(np.isfinite(value) and (value < limit if below else value > limit))
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}: {value:.3e} (limit {'<' if below else '>'} {limit:g})")
    return {"check": name, "value": float(value), "limit": float(limit), "passed": ok}


def refusal(kind):
    """Run in a subprocess by run_test: the solver stops the process."""
    if kind == "minimizer":
        p = problem([0.0, 0.0, 1.0], solver="explicit", slonc_J=J0, slonc_fixed=[1.0, 0.0, 0.0])
    else:
        p = problem([0.0, 0.0, 1.0], slonc_J=J0, slonc_fixed=[1.0, 0.0, 0.0], slonc_d=0.0)
    p.run_simulation(t_end=1e-10, nt=2, fct_h_ext=lambda t: np.zeros((len(t), 3)), nt_h_ext=2)
    print("SOLVER_RAN")


def run_test(cuda: bool = False) -> list[dict]:
    checks = []
    c, b = G0 / (1 + ALPHA ** 2), b_j(J0)
    m0 = [np.sin(TH0) * np.cos(PH0), np.sin(TH0) * np.sin(PH0), np.cos(TH0)]
    T, nt = 3e-9, 301
    print(f"Macrospins, p along z, no field: b_J = {b:.5g} A/m, P = {POL}, alpha = {ALPHA}")
    for lam, epsp in ((1.0, 0.0), (2.0, 0.0), (1.0, 0.1), (2.0, 0.1)):
        p = problem(m0, cuda=cuda, slonc_J=J0, slonc_fixed=[0.0, 0.0, 1.0], slonc_lambda=lam, slonc_epsp=epsp)
        t, M = run(p, T, nt, np.zeros(3))
        th, ph = angles(M[:, 0])
        name = f"Lambda = {lam:g}, eps' = {epsp:g}"
        if epsp == 0.0 and lam == 1.0:
            th_ref = 2 * np.arctan(np.tan(TH0 / 2) * np.exp(-c * b * POL / 2 * t))
        elif epsp == 0.0:
            l2 = lam ** 2

            def F(x, tt):
                return ((l2 + 1) * np.log(np.tan(x / 2) / np.tan(TH0 / 2)) + (l2 - 1) * np.log(np.sin(x) / np.sin(TH0))
                        + c * b * POL * l2 * tt)
            th_ref = np.array([TH0 if tt == 0 else brentq(F, 1e-14, TH0, args=(tt,), xtol=1e-15) for tt in t])
        elif lam == 1.0:
            th_ref = 2 * np.arctan(np.tan(TH0 / 2) * np.exp(-c * b * (POL / 2 + ALPHA * epsp) * t))
        else:
            th_ref, ph_ode = theta_ode(t, TH0, lam, epsp)
        if epsp == 0.0:
            ph_ref = PH0 + ALPHA * np.log(np.tan(th_ref / 2) / np.tan(TH0 / 2))
        elif lam == 1.0:
            ph_ref = PH0 + c * b * (epsp - ALPHA * POL / 2) * t
        else:
            ph_ref = ph_ode
        kind = "numerical" if (lam != 1.0 and epsp != 0.0) else "analytical"
        print(f"  {name}: theta {th[0]:.3f} -> {th[-1]:.4f} (reference {th_ref[-1]:.4f})")
        checks.append(check(f"{name}: max |theta - {kind}| [rad]", np.max(np.abs(th - th_ref)), 1e-5))
        k = np.sin(th) > 0.05                     # the azimuth is not defined at the pole
        checks.append(check(f"{name}: max |phi - {kind}| [rad], sin(theta) > 0.05",
                            np.max(np.abs(ph[k] - ph_ref[k])), 1e-4))
        mref = mumax_macro(lam, epsp)
        dev = max(np.max(np.abs(M[np.argmin(np.abs(t - tt)), 0] - mm)) for tt, mm in zip((1e-9, 2e-9), mref))
        checks.append(check(f"{name}: max |m - m(mumax3)| at 1 and 2 ns", dev, 1e-4))

    print(f"Static tilt: H = {H0:.3g} A/m along x, p along y")
    Hx = np.array([H0, 0.0, 0.0])
    lam = 2.0
    ref_mz = b * eps(0.0, lam) / H0
    for solver in ("dynamic", "explicit_ll"):
        p = problem([1.0, 0.0, 0.1], solver=solver, cuda=cuda, slonc_J=J0, slonc_fixed=[0.0, 1.0, 0.0], slonc_lambda=lam)
        if solver == "dynamic":
            _, M = run(p, 10e-9, 3, Hx)
        else:
            r = p.run_simulation(t_end=10e-9, nt=3, fct_h_ext=lambda t: np.tile(Hx, (len(t), 1)), nt_h_ext=1)
            M = np.asarray(r[1])[:, :, 0, :]
        checks.append(check(f"static tilt, Lambda = 2, {solver}: |m_z / (b_J eps(0) / H) - 1|", abs(M[-1, 0, 2] / ref_mz - 1), 1e-5))
        checks.append(check(f"static tilt, Lambda = 2, {solver}: |m_y|", abs(M[-1, 0, 1]), 1e-5))
    epsp = 0.5
    p = problem([1.0, 0.0, 0.1], cuda=cuda, slonc_J=J0, slonc_fixed=[0.0, 1.0, 0.0], slonc_lambda=lam, slonc_epsp=epsp)
    _, M = run(p, 10e-9, 3, Hx)
    ref = np.array([1.0, 0.0, 0.0])
    py = np.array([0.0, 1.0, 0.0])
    for _ in range(200):                          # m parallel to the total field
        ref = Hx + b * (eps(ref @ py, lam) * np.cross(ref, py) + epsp * py)
        ref /= np.linalg.norm(ref)
    checks.append(check("static tilt, Lambda = 2, eps' = 0.5: max |m - equilibrium|", np.max(np.abs(M[-1, 0] - ref)), 1e-5))
    checks.append(check("static tilt, eps' = 0.5: m_y of the equilibrium, not small", ref[1], 0.1, below=False))

    print("J and p per cell")
    p = problem(np.tile([1.0, 0.0, 0.1], (4, 1)), cuda=cuda, slonc_J=[J0, 0.0, -J0, J0],
                slonc_fixed=[[0.0, 1.0, 0.0], [0.0, 1.0, 0.0], [0.0, 1.0, 0.0], [0.0, -1.0, 0.0]], slonc_lambda=lam)
    _, M = run(p, 10e-9, 3, Hx)
    checks.append(check("per cell: max |m_z - (1, 0, -1, -1) b_J eps(0) / H| / (b_J eps(0) / H)",
                        np.max(np.abs(M[-1, :, 2] - np.array([1.0, 0.0, -1.0, -1.0]) * ref_mz)) / ref_mz, 1e-5))

    print("Switching threshold: anisotropy along z, m near -z, p along +z, Lambda = 2")
    K = 2.0e5
    HK = 2 * K / (MU0 * MS)
    Jc = 2 * ALPHA * HK * QE * MU0 * MS * D / (HBAR * POL * lam ** 2)
    th0 = np.pi - 0.1
    ms = [np.sin(th0), 0.0, np.cos(th0)]
    print(f"  H_K = {HK:.4g} A/m, J_c = {Jc:.4g} A/m^2")
    for f, below in ((0.95, True), (1.05, False)):
        p = problem(ms, cuda=cuda, K0=K, slonc_J=f * Jc, slonc_fixed=[0.0, 0.0, 1.0], slonc_lambda=lam)
        _, M = run(p, 15e-9, 3, np.zeros(3))
        mz = M[-1, 0, 2]
        print(f"  J = {f:g} J_c: m_z = {mz:.5f}")
        if below:
            checks.append(check("threshold: J = 0.95 J_c, m_z + 1 (stays at -p)", mz + 1, 1e-3))
        else:
            checks.append(check("threshold: J = 1.05 J_c, 1 - m_z (switched to +p)", 1 - mz, 1e-3))
    p = problem(ms, cuda=cuda, K0=K, slonc_J=1.5 * Jc, slonc_fixed=[0.0, 0.0, 1.0], slonc_lambda=lam)
    t, M = run(p, 3e-9, 301, np.zeros(3))
    th, _ = angles(M[:, 0])
    th_ref, _ = theta_ode(t, th0, lam, 0.0, HK=HK, J=1.5 * Jc)
    print(f"  J = 1.5 J_c: theta {th[0]:.3f} -> {th[-1]:.4f} (reference {th_ref[-1]:.4f})")
    checks.append(check("threshold: J = 1.5 J_c, max |theta - numerical| [rad]", np.max(np.abs(th - th_ref)), 1e-4))
    checks.append(check("threshold: J = 1.5 J_c switches within 3 ns, theta at the end [rad]", th[-1], 0.1))

    print("Time profile of the current")
    T2, nt2 = 0.4e-9, 41

    def evolve(Jx, prof=None):
        p = problem(m0, cuda=cuda, slonc_J=Jx, slonc_fixed=[0.0, 0.0, 1.0], slonc_lambda=2.0, slonc_prof=prof)
        return run(p, T2, nt2, np.zeros(3))[1][:, 0]

    checks.append(check("profile: factor 1/2 against half the current, max |dm|",
                        np.max(np.abs(evolve(J0, np.array([[0.0, 0.5], [T2, 0.5]])) - evolve(J0 / 2))), 1e-8))
    checks.append(check("profile: factor 0 against no current, max |dm|",
                        np.max(np.abs(evolve(J0, np.array([[0.0, 0.0], [T2, 0.0]])) - evolve(0.0))), 1e-8))

    print("Refusals")
    for kind, word in (("minimizer", "Slonczewski torque"), ("thickness", "slonc_d")):
        r = subprocess.run([sys.executable, __file__, f"--refusal-{kind}"], capture_output=True, text=True)
        out = r.stdout + r.stderr
        refused = r.returncode != 0 and "SOLVER_RAN" not in out and word in out
        checks.append(check(f"refusal, {kind}: stopped with a message (0 = yes)", 0.0 if refused else 1.0, 0.5))
    return checks


if __name__ == "__main__":
    if "--refusal-minimizer" in sys.argv[1:]:
        refusal("minimizer")
    elif "--refusal-thickness" in sys.argv[1:]:
        refusal("thickness")
    else:
        results = run_test(cuda="cuda" in sys.argv[1:])
        print("all passed" if all(c["passed"] for c in results) else "FAILED")
