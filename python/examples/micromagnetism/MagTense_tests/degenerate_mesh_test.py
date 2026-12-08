"""Exchange operators of unstructured grids on degenerate meshes: a clear stop, not a crash.

A Delaunay tessellation of node coordinates of order 1e-8 m (MATLAB's delaunayn on a 50 nm box)
can collapse to two tetrahedra that share no face. The cell Hessian exchange operator fits a
quadratic (9 unknowns) to the neighbours of every cell, which such a mesh cannot support: the
empty stencils made the fit matrix NaN, MKL refused it ("Parameter 4 was incorrect on entry to
DGELSD") and the host process crashed with an access violation. The operator now stops with a
message saying that the fit cannot be made and why; in MATLAB that is the error MagTense:abort,
here an error stop, so each refusal runs in a subprocess.

Cases (all at nm scale, the meshes built explicitly rather than by Delaunay, so that they do not
depend on the Qhull version):

  two disjoint tetrahedra    no cell has a neighbour                 cell Hessian stops
  two tetrahedra, one face   a neighbour each, 7 fit rows < 9        cell Hessian stops
  two prisms apart           the same for the prism grid             cell Hessian stops
  one Kuhn cube (6 tets)     a small mesh that supports the fit      cell Hessian runs
  the three degenerate ones  with the Direct Laplacian and SUSHI-g   run, finite matrix (a zero
                             operator from SUSHI-g on the disjoint cells used to crash the solver)

``run_test()`` returns a list of checks {'check', 'value', 'limit', 'passed'} like the other tests.
"""

from __future__ import annotations

import subprocess
import sys

import numpy as np

from magtense.micromag import MicromagProblem

H = 10e-9               # edge of the elements [m]
MS, A = 8.0e5, 1.3e-11
REFUSAL = "stencil fit cannot be made"


def unit_tet(shift):
    nodes = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]], dtype=float) * H
    return nodes + np.asarray(shift, dtype=float) * H


def mesh(name):
    """('tet', nodes, 0-based elements) or ('box', centres, sizes)."""
    if name == "two disjoint tetrahedra":
        nodes = np.vstack([unit_tet([0, 0, 0]), unit_tet([3, 0, 0])])
        return "tet", nodes, np.array([[0, 1, 2, 3], [4, 5, 6, 7]])
    if name == "two tetrahedra, one face":
        # the second tetrahedron is the reflection of the first through its face x + y + z = H
        nodes = np.vstack([unit_tet([0, 0, 0]), [[H, H, H]]]) * 1.0
        nodes[4] *= 2 / 3
        return "tet", nodes, np.array([[0, 1, 2, 3], [1, 2, 3, 4]])
    if name == "two prisms apart":
        return "box", np.array([[0.0, 0.0, 0.0], [3 * H, 0.0, 0.0]]), np.full((2, 3), H)
    if name == "one Kuhn cube":
        nodes = np.array([[x, y, z] for x in (0, 1) for y in (0, 1) for z in (0, 1)], dtype=float) * H
        nid = lambda c: 4 * c[0] + 2 * c[1] + c[2]
        ele = []
        for p in ((0, 1, 2), (0, 2, 1), (1, 0, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0)):
            c = [0, 0, 0]
            t = [nid(c)]
            for ax in p:
                c[ax] += 1
                t.append(nid(c))
            ele.append(t)
        return "tet", nodes, np.array(ele)
    raise ValueError(name)


def exchange_matrix(grid, method="cellhessian", cuda=False):
    """The COO exchange matrix MagTense builds for the grid (A0 uniform)."""
    if grid[0] == "tet":
        nodes, ele = grid[1], grid[2]
        cen = nodes[ele].mean(axis=1)
        ext = nodes.max(axis=0) - nodes.min(axis=0)
        kw = dict(grid_type="tetrahedron", grid_nod=nodes, grid_ele=(ele + 1).T, grid_pts=cen)
    else:
        cen, abc = grid[1], grid[2]
        ext = (cen + abc / 2).max(axis=0) - (cen - abc / 2).min(axis=0)
        kw = dict(grid_type="unstructuredPrisms", grid_pts=cen, grid_abc=abc)
    N = len(cen)
    p = MicromagProblem(res=(N, 1, 1), grid_L=list(ext), m0=1 / np.sqrt(3), Ms=MS, A0=A, K0=0.0,
                        alpha=4000.0, gamma=0.0, solver="dynamic", cuda=cuda, usedemag=False,
                        exch_presize=400, exch_meth=method, **kw)
    p.window_enabled = 0
    r = p.run_simulation(t_end=1e-13, nt=2, fct_h_ext=lambda t: np.zeros((len(t), 3)), nt_h_ext=2)
    nv = int(r[7])
    return np.asarray(r[10][:nv], dtype=float), N


def check(name, value, limit):
    ok = bool(np.isfinite(value) and value < limit)
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}: {value:.3e} (limit < {limit:g})")
    return {"check": name, "value": float(value), "limit": float(limit), "passed": ok}


def in_subprocess(case, method, cuda):
    """Builds the exchange matrix of a mesh in a subprocess, so that a crash is a failed check."""
    args = [sys.executable, __file__, "--case", case, "--method", method] + (["--cuda"] if cuda else [])
    r = subprocess.run(args, capture_output=True, text=True)
    return r.returncode, r.stdout + r.stderr


def refused(case, cuda):
    """True if the cell Hessian operator stopped on the mesh with the message."""
    code, out = in_subprocess(case, "cellhessian", cuda)
    ok = code != 0 and "CASE_RAN" not in out and REFUSAL in out
    if not ok:
        print(f"    exit code {code}, output:\n{out[-2000:]}")
    else:
        line = next((s for s in out.splitlines() if REFUSAL in s), "")
        print(f"    {line.strip()[:200]}...")
    return ok


def ran_finite(case, method, cuda):
    """True if the operator built a finite exchange matrix for the mesh without stopping."""
    code, out = in_subprocess(case, method, cuda)
    ok = code == 0 and "CASE_RAN FINITE" in out
    if not ok:
        print(f"    exit code {code}, output:\n{out[-2000:]}")
    return ok


DEGENERATE = ("two disjoint tetrahedra", "two tetrahedra, one face", "two prisms apart")


def run_test(cuda: bool = False) -> list[dict]:
    checks = []
    for case in DEGENERATE:
        print(f"Cell Hessian on {case}: expected to stop with a message")
        checks.append(check(f"cell Hessian, {case}: stopped with a message (0 = yes)",
                            0.0 if refused(case, cuda) else 1.0, 0.5))

    print("Cell Hessian on one Kuhn cube (6 tetrahedra): expected to run")
    vals, N = exchange_matrix(mesh("one Kuhn cube"), cuda=cuda)
    checks.append(check("cell Hessian, one Kuhn cube: runs with a finite, non-zero matrix (0 = yes)",
                        0.0 if (vals.size > 0 and np.all(np.isfinite(vals)) and np.any(vals != 0)) else 1.0,
                        0.5))

    # The face based operators couple cells through shared faces only, so on these meshes they
    # give a (nearly) zero operator; an exactly zero one used to crash the solver
    for method in ("directlaplacianneumann", "sushi"):
        for case in DEGENERATE:
            print(f"{method} on {case}: expected to run")
            checks.append(check(f"{method}, {case}: runs with a finite matrix (0 = yes)",
                                0.0 if ran_finite(case, method, cuda) else 1.0, 0.5))
    return checks


if __name__ == "__main__":
    if "--case" in sys.argv:
        method = sys.argv[sys.argv.index("--method") + 1] if "--method" in sys.argv else "cellhessian"
        vals, _ = exchange_matrix(mesh(sys.argv[sys.argv.index("--case") + 1]), method=method,
                                  cuda="--cuda" in sys.argv)
        print("CASE_RAN" + (" FINITE" if np.all(np.isfinite(vals)) else ""))
    else:
        results = run_test()
        print("all passed" if all(c["passed"] for c in results) else "FAILED")
