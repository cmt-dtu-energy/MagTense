"""dip-fmm on meshes that are not a lattice of equal cells, against MagTense's dense tensors.

On such meshes dip-fmm stores the exact near-field tensors of the cell pairs (the same prism and
tetrahedron tensors the dense demagnetisation tensor is built from) and takes only the far field
from the multipole expansion. dipfmm_octree_test.py and dipfmm_tetra_test.py cover one small mesh
of each kind; this test goes through more shapes of mesh, and through a relaxation:

  * prisms refined three times towards a point (8 -> 4 -> 2 -> 1 nm cubes),
  * non-cubic prisms (8 x 8 x 4 nm) refined twice towards a line, in a flat box,
  * equal cubes that do not sit on a lattice (jittered positions, gaps between them),
  * tetrahedra filling a ball (a subset of a regular mesh, so the surface is a staircase),
  * flat tetrahedra (8 x 8 x 2 nm cells) in a thin plate,

each with a random magnetisation, the demagnetising field of dip-fmm against the dense tensor on
the uniform and on the adaptive tree, at expansion orders 6 and 10, on the CPU and, when
available, on the GPU. Two hysteresis loops with the energy minimizer, one on refined prisms and
one on tetrahedra, then compare the mean magnetisation at every applied field and the field at
which the magnetisation switches between dip-fmm and the dense tensor.

Usage:
    python dipfmm_nonuniform_test.py            # CPU and, if present, CUDA
    python dipfmm_nonuniform_test.py --cpu-only

``run_test()`` returns a list of checks {'check', 'value', 'limit', 'passed'} like the other tests.
"""

from __future__ import annotations

import argparse
import shutil

import numpy as np

from magtense.micromag import MicromagProblem
from magtense.utils import create_tetra_mesh

MU0 = 4e-7 * np.pi
MS = 8e5
A_EX = 1.3e-11
NM = 1e-9
# relative L2 error of the field against the dense tensor, by expansion order
ORDER_LIMITS = ((6, 2e-3), (10, 1e-4))

_CHILDREN = np.array([[sx, sy, sz] for sz in (-0.25, 0.25) for sy in (-0.25, 0.25) for sx in (-0.25, 0.25)])


#%% Meshes


def refined_prisms(box, base, levels, distance, band) -> tuple[np.ndarray, np.ndarray]:
    """Centres and side lengths of the prisms of a box, centred on the origin, cut into base tiles
    and refined level by level where distance(centres, sizes) <= band[level] (octree refinement)."""
    box = np.asarray(box, dtype=float)
    h0 = box / np.asarray(base)
    axes = [-0.5 * box[a] + (np.arange(base[a]) + 0.5) * h0[a] for a in range(3)]
    X, Y, Z = np.meshgrid(*axes, indexing="ij")
    centres = np.stack([X.ravel(), Y.ravel(), Z.ravel()], axis=1)
    sizes = np.tile(h0, (len(centres), 1))
    kept_c, kept_s = [], []
    for level in range(levels + 1):
        refine = distance(centres, sizes) <= band[level] if level < levels else np.zeros(len(centres), dtype=bool)
        kept_c.append(centres[~refine])
        kept_s.append(sizes[~refine])
        r = np.flatnonzero(refine)
        centres = (centres[r][:, None, :] + _CHILDREN[None] * sizes[r][:, None, :]).reshape(-1, 3)
        sizes = np.repeat(sizes[r] / 2, 8, axis=0)
    return np.concatenate(kept_c), np.concatenate(kept_s)


def point_mesh() -> tuple[np.ndarray, np.ndarray, float]:
    """A 32 nm cube of 8 nm tiles refined three times towards a point near one corner."""
    point = np.array([-13.0, -11.0, -14.0]) * NM

    def distance(c, s):                       # from the point to the nearest point of each tile
        return np.linalg.norm(np.maximum(np.abs(c - point) - 0.5 * s, 0.0), axis=1)

    pts, abc = refined_prisms([32 * NM] * 3, (4, 4, 4), 3, distance, (6 * NM, 3 * NM, 1.5 * NM))
    return pts, abc, 32 * NM


def line_mesh() -> tuple[np.ndarray, np.ndarray, float]:
    """A flat 48 x 32 x 8 nm box of 8 x 8 x 4 nm tiles refined twice towards a line along y."""
    x0, z0 = 5.0 * NM, 1.0 * NM

    def distance(c, s):
        dx = np.maximum(np.abs(c[:, 0] - x0) - 0.5 * s[:, 0], 0.0)
        dz = np.maximum(np.abs(c[:, 2] - z0) - 0.5 * s[:, 2], 0.0)
        return np.hypot(dx, dz)

    pts, abc = refined_prisms([48 * NM, 32 * NM, 8 * NM], (6, 4, 2), 2, distance, (3 * NM, 1.5 * NM))
    return pts, abc, 48 * NM


def jittered_cubes(n: int = 5, pitch: float = 8 * NM, side: float = 6 * NM,
                   jitter: float = 0.9 * NM, seed: int = 3) -> tuple[np.ndarray, np.ndarray, float]:
    """n^3 equal cubes on a lattice of the given pitch, each moved at random by up to jitter along
    every axis, so that they do not overlap and do not sit on any common lattice."""
    g = (np.arange(n) - 0.5 * (n - 1)) * pitch
    X, Y, Z = np.meshgrid(g, g, g, indexing="ij")
    pts = np.stack([X.ravel(), Y.ravel(), Z.ravel()], axis=1)
    pts = pts + np.random.default_rng(seed).uniform(-jitter, jitter, size=pts.shape)
    return pts, np.full((len(pts), 3), side), n * pitch


def tetra_subset(nodes, elements, pts, keep) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """The elements selected by keep, with the nodes they use renumbered (1-based connectivity)."""
    elements = elements[keep]
    used = np.unique(elements)
    new_id = np.zeros(nodes.shape[0] + 1, dtype=elements.dtype)
    new_id[used] = np.arange(1, len(used) + 1)
    return nodes[used - 1], new_id[elements], pts[keep]


def tetra_ball() -> tuple[np.ndarray, np.ndarray, np.ndarray, float]:
    """The tetrahedra of a regular mesh (5 nm cubes cut in six) whose centres lie in a ball."""
    side = 40 * NM
    nodes, elements, pts = create_tetra_mesh([side] * 3, 5 * NM)
    nodes, elements, pts = tetra_subset(nodes, elements, pts, np.linalg.norm(pts, axis=1) < 17.5 * NM)
    return nodes, elements, pts, side


def tetra_plate() -> tuple[np.ndarray, np.ndarray, np.ndarray, float]:
    """A 96 x 64 x 2 nm plate of flat tetrahedra (8 x 8 x 2 nm cells cut in six)."""
    nodes, elements, pts = create_tetra_mesh([96 * NM, 64 * NM, 2 * NM], 8 * NM)
    return nodes, elements, pts, 96 * NM


#%% Problems


def random_m0(n: int, seed: int = 7) -> np.ndarray:
    m = np.random.default_rng(seed).normal(size=(n, 3))
    return m / np.linalg.norm(m, axis=1)[:, None]


def tilted_m0(n: int) -> np.ndarray:
    m = np.tile([0.05, 0.02, 1.0], (n, 1))
    return m / np.linalg.norm(m, axis=1)[:, None]


def prism_problem(pts, abc, side, m0, cuda=False, A0=A_EX, K0=0.0, solver="dynamic", **kw) -> MicromagProblem:
    n = len(pts)
    p = MicromagProblem(res=(n, 1, 1), grid_L=[side] * 3, grid_type="unstructuredPrisms",
                        grid_pts=np.asfortranarray(pts), grid_abc=np.asfortranarray(abc), m0=m0, Ms=MS, A0=A0,
                        K0=K0, alpha=4000.0, gamma=0.0, solver=solver, cuda=cuda, cvode=False, exch_presize=64, **kw)
    p.window_enabled = 0
    return p


def tetra_problem(nodes, elements, pts, side, m0, cuda=False, K0=0.0, solver="dynamic", **kw) -> MicromagProblem:
    p = MicromagProblem(res=(len(pts), 1, 1), grid_L=[side] * 3, grid_type="tetrahedron", grid_nod=nodes,
                        grid_ele=elements.T, grid_pts=pts, m0=m0, Ms=MS, A0=A_EX, K0=K0, alpha=4000.0,
                        gamma=0.0, solver=solver, cuda=cuda, cvode=False, exch_presize=128, **kw)
    p.window_enabled = 0
    return p


def demag_field(problem: MicromagProblem) -> np.ndarray:
    """The demagnetising field of the initial state, one row per cell [A/m]."""
    res = problem.run_simulation(t_end=1e-13, nt=2, fct_h_ext=lambda t: np.zeros((len(t), 3)), nt_h_ext=2)
    return np.asarray(res[5])[0, :, 0, :]


def hysteresis(problem: MicromagProblem, fields_T: np.ndarray) -> np.ndarray:
    """mu0 <Mz> [T] at every applied field of a loop along a slightly tilted z axis."""
    n = len(problem.m0)
    problem.u_ea[:, :] = [0.0, 0.0, 1.0]
    problem.t = np.linspace(0.0, 1e-9, 2)
    problem.nt = 2
    problem.t_conv = np.linspace(0.0, 1e-9, 5)
    problem.nt_conv = 5
    problem.conv_tol = np.repeat(1e-5, 5)
    direction = np.array([0.02, 0.0, 1.0])
    direction /= np.linalg.norm(direction)
    table = np.zeros((len(fields_T), 4))
    table[:, 0] = fields_T
    table[:, 1:4] = (np.asarray(fields_T) / MU0)[:, None] * direction[None, :]
    problem.run_hysteresis(table)
    assert n == len(problem.m0)
    return MU0 * np.asarray(problem.M_avg)[:, 2]


def rel_l2(a: np.ndarray, b: np.ndarray) -> float:
    return float(np.linalg.norm(a - b) / np.linalg.norm(b))


def check(name: str, value: float, limit: float) -> dict:
    ok = bool(np.isfinite(value) and value < limit)
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}: {value:.3e} (limit {limit:.0e})", flush=True)
    return {"check": name, "value": float(value), "limit": float(limit), "passed": ok}


def switching_index(mz: np.ndarray) -> int:
    """Index of the first applied field at which the mean magnetisation has turned negative."""
    negative = np.flatnonzero(mz < 0.0)
    return int(negative[0]) if len(negative) else len(mz)


#%% The test


def field_checks(name: str, make, trees: dict, backends: list, limits=ORDER_LIMITS) -> list[dict]:
    """dip-fmm against the dense tensor on one mesh: make(cuda=..., **dipfmm) builds the problem."""
    checks = []
    dense = demag_field(make())
    for cuda in backends:
        tag = "cuda" if cuda else "cpu"
        for tree, options in trees.items():
            for order, limit in limits:
                fmm = demag_field(make(cuda=cuda, use_cdfmm=True, cdfmm_order=order, **options))
                checks.append(check(f"{name} {tag}: {tree}, order {order} vs dense", rel_l2(fmm, dense), limit))
    return checks


def run_test(cpu_only: bool = False) -> list[dict]:
    checks = []
    backends = [False] + ([] if cpu_only or not shutil.which("nvidia-smi") else [True])

    pts, abc, side = point_mesh()
    sizes, counts = np.unique(np.round(abc[:, 0] / NM, 6), return_counts=True)
    print(f"\nprisms refined towards a point: {len(pts)} cubes, sides [nm] {dict(zip(sizes.tolist(), counts.tolist()))}")
    m0 = random_m0(len(pts))
    root = [0.0, 0.0, 0.0, 0.5 * side]
    checks += field_checks(
        "point-refined prisms", lambda **kw: prism_problem(pts, abc, side, m0, usereturnhall=True, **kw),
        {"uniform tree depth 2": dict(cdfmm_depth=2),
         "adaptive tree (capacity 32)": dict(cdfmm_tree="adaptive", cdfmm_capacity=32, cdfmm_max_depth=6,
                                             cdfmm_root=root)}, backends)

    pts_l, abc_l, side_l = line_mesh()
    shapes, counts = np.unique(np.round(abc_l / NM, 6), axis=0, return_counts=True)
    print(f"\nnon-cubic prisms refined towards a line: {len(pts_l)} prisms, "
          f"{', '.join('%gx%gx%g nm: %d' % (*s, c) for s, c in zip(shapes.tolist(), counts.tolist()))}")
    m0_l = random_m0(len(pts_l), seed=8)
    checks += field_checks(
        "line-refined flat prisms", lambda **kw: prism_problem(pts_l, abc_l, side_l, m0_l, usereturnhall=True, **kw),
        {"adaptive tree (capacity 32)": dict(cdfmm_tree="adaptive", cdfmm_capacity=32, cdfmm_max_depth=6),
         "adaptive tree (capacity 8)": dict(cdfmm_tree="adaptive", cdfmm_capacity=8, cdfmm_max_depth=6)}, backends)

    pts_j, abc_j, side_j = jittered_cubes()
    print(f"\nequal cubes off any lattice: {len(pts_j)} cubes of 6 nm, jittered about an 8 nm pitch, no exchange")
    m0_j = random_m0(len(pts_j), seed=9)
    checks += field_checks(
        "off-lattice equal cubes",
        lambda **kw: prism_problem(pts_j, abc_j, side_j, m0_j, A0=0.0, usereturnhall=True, **kw),
        {"uniform tree depth 1": dict(cdfmm_depth=1),
         "adaptive tree (capacity 16)": dict(cdfmm_tree="adaptive", cdfmm_capacity=16, cdfmm_max_depth=4)}, backends)

    nodes, elements, tpts, side_b = tetra_ball()
    print(f"\ntetrahedra in a ball: {len(tpts)} elements")
    m0_b = random_m0(len(tpts), seed=10)
    root_b = [0.0, 0.0, 0.0, 0.5 * side_b]
    checks += field_checks(
        "tetrahedral ball",
        lambda **kw: tetra_problem(nodes, elements, tpts, side_b, m0_b, usereturnhall=True, **kw),
        {"uniform tree depth 2": dict(cdfmm_depth=2),
         "adaptive tree (capacity 24)": dict(cdfmm_tree="adaptive", cdfmm_capacity=24, cdfmm_max_depth=3,
                                             cdfmm_root=root_b)}, backends)

    nodes_p, elements_p, tpts_p, side_p = tetra_plate()
    print(f"\nflat tetrahedra in a plate: {len(tpts_p)} elements")
    m0_p = random_m0(len(tpts_p), seed=11)
    checks += field_checks(
        "tetrahedral plate",
        lambda **kw: tetra_problem(nodes_p, elements_p, tpts_p, side_p, m0_p, usereturnhall=True, **kw),
        {"adaptive tree (capacity 24)": dict(cdfmm_tree="adaptive", cdfmm_capacity=24, cdfmm_max_depth=4)}, backends)

    # Relaxation: a loop through the switching field with the energy minimizer, dip-fmm against
    # the dense tensor. The state at every field depends on all the fields before it.
    fields = np.array([0.3, 0.1, -0.05, -0.15, -0.2, -0.25, -0.3, -0.35, -0.4, -0.5, -0.7])
    minimizer = dict(solver="explicit", K0=1.0e5, min_tol=1e-5, usereturnhall=False, save_m="last")
    for cuda in backends:
        tag = "cuda" if cuda else "cpu"
        print(f"\nhysteresis loops, {tag}")
        ref = hysteresis(prism_problem(pts, abc, side, tilted_m0(len(pts)), cuda=cuda, **minimizer), fields)
        fmm = hysteresis(prism_problem(pts, abc, side, tilted_m0(len(pts)), cuda=cuda, use_cdfmm=True,
                                       cdfmm_order=10, cdfmm_tree="adaptive", cdfmm_capacity=32,
                                       cdfmm_max_depth=6, cdfmm_root=root, **minimizer), fields)
        print("    mu0 H [T]      " + " ".join("%7.3f" % f for f in fields))
        print("    dense  <Mz> [T]" + " ".join("%7.4f" % v for v in ref))
        print("    dipfmm <Mz> [T]" + " ".join("%7.4f" % v for v in fmm))
        checks.append(check(f"prism loop {tag}: switching step, dip-fmm vs dense (difference in steps)",
                            abs(switching_index(fmm) - switching_index(ref)), 0.5))
        checks.append(check(f"prism loop {tag}: the loop switches inside the field range (0 = yes)",
                            0.0 if 0 < switching_index(ref) < len(fields) else 1.0, 0.5))
        same = switching_index(fmm) == switching_index(ref)
        checks.append(check(f"prism loop {tag}: max |<Mz> dip-fmm - dense| / (mu0 Ms) over the loop",
                            float(np.max(np.abs(fmm - ref)) / (MU0 * MS)) if same else np.inf, 2e-3))

        ref = hysteresis(tetra_problem(nodes, elements, tpts, side_b, tilted_m0(len(tpts)), cuda=cuda,
                                       **minimizer), fields)
        fmm = hysteresis(tetra_problem(nodes, elements, tpts, side_b, tilted_m0(len(tpts)), cuda=cuda,
                                       use_cdfmm=True, cdfmm_order=10, cdfmm_depth=2, **minimizer), fields)
        print("    dense  <Mz> [T]" + " ".join("%7.4f" % v for v in ref))
        print("    dipfmm <Mz> [T]" + " ".join("%7.4f" % v for v in fmm))
        checks.append(check(f"tetra loop {tag}: switching step, dip-fmm vs dense (difference in steps)",
                            abs(switching_index(fmm) - switching_index(ref)), 0.5))
        checks.append(check(f"tetra loop {tag}: the loop switches inside the field range (0 = yes)",
                            0.0 if 0 < switching_index(ref) < len(fields) else 1.0, 0.5))
        same = switching_index(fmm) == switching_index(ref)
        checks.append(check(f"tetra loop {tag}: max |<Mz> dip-fmm - dense| / (mu0 Ms) over the loop",
                            float(np.max(np.abs(fmm - ref)) / (MU0 * MS)) if same else np.inf, 2e-3))
    return checks


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--cpu-only", action="store_true", help="skip the CUDA backend")
    args = parser.parse_args()
    checks = run_test(cpu_only=args.cpu_only)
    passed = sum(c["passed"] for c in checks)
    print(f"\n{passed}/{len(checks)} checks passed")
    return 0 if passed == len(checks) else 1


if __name__ == "__main__":
    raise SystemExit(main())
