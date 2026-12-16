"""
Test of the dip-fmm demagnetization field on uniform grids (use_cdfmm=True), CPU and GPU.

On a uniform grid every cell is the same prism on a lattice. MagTense tells dip-fmm so, and
dip-fmm then keeps one table of the exact prism-prism tensor by cell offset for the near field
and one set of P2M/L2P operators per leaf layout, instead of one tensor per pair of
neighbouring cells and one operator row per cell. The field must not change: it is the
cell-averaged field of the FMM, exact in the near field and truncated at the expansion order in
the far field. With cuda=True the near field and the M2L stage run on the GPU.

The reference is the FFT convolution with the Newell tensor (demag_approx='convolution' on the
CPU, double precision), which is the same cell-averaged field without truncation. For a grid of
cubic cells and a grid of flat cells (1 : 1 : 1/4) the test checks that

1. the error of the dip-fmm field falls with the expansion order and is small at order 10,
2. the field is the same for two tree depths (other leaves, other near field), within the
   truncation error,
3. a grid with empty space in the root (sizes that are no multiple of the leaf) works.

For the small grid the field is also compared with the dense demagnetization tensor.

A voxel shape is the same lattice with empty sites: equal prisms passed as an unstructuredPrisms
grid. MagTense recognises the lattice and asks dip-fmm for the same table. The test takes a ball
of cubes with one cube alone off its surface (a cell that is alone in its box of the tree) and
compares the field with the dense tensor.

Running the file executes the test. ``run_test()`` returns the result as a list of checks, the
contract of the combined suite in testMagTenseFunctions.py. The test needs a MagTense built with
USE_CDFMM=1; without it MagTense falls back to the dense tensor and the first check fails.
"""

import shutil

import numpy as np

from magtense.micromag import MicromagProblem

#%% Settings

Ms0 = 8e5                   # Saturation magnetisation [A/m]
A0 = 1.3e-11                # Exchange constant [J/m]
alpha = 4.42e3              # Damping [m/(A s)]
t_end = 1e-13               # [s] only the field of the initial state is used
nt = 2

# name, cells along x, y and z, side lengths [m], tree depths (the first is the reference depth)
GRIDS = (
    ('cubic cells 24x24x24', [24, 24, 24], [120e-9, 120e-9, 120e-9], (2, 3)),
    ('flat cells 32x32x8', [32, 32, 8], [160e-9, 160e-9, 10e-9], (2, 3)),
    ('odd sizes 20x14x9', [20, 14, 9], [100e-9, 70e-9, 45e-9], (2,)),
)
DENSE_GRID = ('box 12x10x8', [12, 10, 8], [60e-9, 50e-9, 40e-9])

# Relative L2 error of the field against the convolution. Measured values are printed by the
# test; the limits leave about a factor of five.
ORDER_LIMITS = ((6, 2e-3), (10, 5e-5))
depth_tol = 1e-4            # two depths at order 10 against each other
dense_tol = 5e-5            # order 10 against the dense tensor (single precision storage)


#%% The problem


def initial_state(ntot: int) -> np.ndarray:
    """A deterministic, non-uniform initial state without any symmetry."""
    i = np.arange(ntot)
    theta = 0.2 + 1.2 * np.mod(0.618034 * i, 1.0)
    phi = 2.4 * i
    return np.column_stack([np.sin(theta) * np.cos(phi), np.sin(theta) * np.sin(phi), np.cos(theta)])


def demag_field(res: list, grid_L: list, demag_approx: str | None = None, cuda: bool = False,
                **dipfmm) -> np.ndarray:
    """The demagnetization field of the initial state, one row per cell [A/m]."""
    ntot = int(np.prod(res))
    problem = MicromagProblem(
        res=res,
        grid_L=grid_L,
        grid_type='uniform',
        A0=A0,
        Ms=Ms0,
        K0=0,
        alpha=alpha,
        gamma=0,
        m0=initial_state(ntot),
        demag_approx=demag_approx,
        cuda=cuda,
        cvode=False,
        usereturnhall=True,
        solver='dynamic',
        **dipfmm,
    )
    result = problem.run_simulation(
        t_end=t_end, nt=nt,
        fct_h_ext=lambda t: np.zeros((len(t), 3)),
        nt_h_ext=2,
    )
    return np.asarray(result[5])[0, :, 0, :]


def voxel_ball(n: int = 20, cell: float = 5e-9, radius: float = 8.2) -> tuple[np.ndarray, np.ndarray]:
    """Centres and sizes of the cubes of an n^3 lattice inside a ball, plus one cube on its own."""
    i, j, k = np.meshgrid(np.arange(n), np.arange(n), np.arange(n), indexing='ij')
    idx = np.column_stack([i.ravel(), j.ravel(), k.ravel()])
    centre = 0.5 * (n - 1)
    inside = np.sum((idx - centre) ** 2, axis=1) < radius ** 2
    inside |= np.all(idx == n - 2, axis=1)
    pts = (idx[inside] + 0.5) * cell
    return pts, np.full((len(pts), 3), cell)


def voxel_field(pts: np.ndarray, abc: np.ndarray, cuda: bool = False, **dipfmm) -> np.ndarray:
    """The demagnetization field of the initial state on a voxel shape, one row per cube [A/m]."""
    n = len(pts)
    side = float(pts.max() + abc.max())
    problem = MicromagProblem(
        res=(n, 1, 1), grid_L=[side, side, side], grid_type='unstructuredPrisms', grid_pts=pts,
        grid_abc=abc, A0=A0, Ms=Ms0, K0=0, alpha=alpha, gamma=0, m0=initial_state(n), cuda=cuda,
        cvode=False, usereturnhall=True, solver='dynamic', exch_presize=64, **dipfmm,
    )
    result = problem.run_simulation(
        t_end=t_end, nt=nt,
        fct_h_ext=lambda t: np.zeros((len(t), 3)),
        nt_h_ext=2,
    )
    return np.asarray(result[5])[0, :, 0, :]


def rel_l2(a: np.ndarray, b: np.ndarray) -> float:
    a = np.asarray(a, dtype=np.float64)
    b = np.asarray(b, dtype=np.float64)
    if not (np.all(np.isfinite(a)) and np.all(np.isfinite(b))):
        return float('nan')
    return float(np.linalg.norm(a - b) / np.linalg.norm(b))


def check(name: str, value: float, limit: float) -> dict:
    ok = bool(np.isfinite(value) and value < limit)
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}: {value:.3e} (limit {limit:.0e})")
    return {'check': name, 'value': float(value), 'limit': float(limit), 'passed': ok}


#%% Test


def run_test(cuda: bool = False, plotting: bool = False) -> list[dict]:
    backends = [('cpu', False)]
    if cuda and shutil.which('nvidia-smi'):
        backends.append(('cuda', True))
    checks = []
    for name, res, grid_L, depths in GRIDS:
        print(f'\n{name}')
        reference = demag_field(res, grid_L, 'convolution')
        for tag, on_gpu in backends:
            errors = []
            for order, limit in ORDER_LIMITS:
                fmm = demag_field(res, grid_L, cuda=on_gpu, use_cdfmm=True, cdfmm_order=order,
                                  cdfmm_depth=depths[0])
                errors.append(rel_l2(fmm, reference))
                checks.append(check(f'{name} {tag}: dip-fmm order {order}, depth {depths[0]} vs convolution',
                                    errors[-1], limit))
            checks.append(check(f'{name} {tag}: the error falls with the order (order 10 / order 6)',
                                errors[1] / errors[0], 0.2))
            if len(depths) > 1:
                other = demag_field(res, grid_L, cuda=on_gpu, use_cdfmm=True, cdfmm_order=10,
                                    cdfmm_depth=depths[1])
                checks.append(check(f'{name} {tag}: depth {depths[1]} vs depth {depths[0]} at order 10',
                                    rel_l2(other, fmm), depth_tol))
                checks.append(check(f'{name} {tag}: dip-fmm order 10, depth {depths[1]} vs convolution',
                                    rel_l2(other, reference), ORDER_LIMITS[1][1]))

    name, res, grid_L = DENSE_GRID
    print(f'\n{name}, against the dense tensor')
    dense = demag_field(res, grid_L, None)
    for tag, on_gpu in backends:
        fmm = demag_field(res, grid_L, cuda=on_gpu, use_cdfmm=True, cdfmm_order=10, cdfmm_depth=2)
        checks.append(check(f'{name} {tag}: dip-fmm order 10 vs dense tensor', rel_l2(fmm, dense), dense_tol))

    pts, abc = voxel_ball()
    print(f'\nvoxel ball, {len(pts)} cubes of a 20^3 lattice, against the dense tensor')
    dense = voxel_field(pts, abc)
    for tag, on_gpu in backends:
        fmm = voxel_field(pts, abc, cuda=on_gpu, use_cdfmm=True, cdfmm_order=10, cdfmm_depth=2)
        checks.append(check(f'voxel ball {tag}: dip-fmm order 10 vs dense tensor', rel_l2(fmm, dense), dense_tol))
    return checks


def main() -> int:
    checks = run_test(cuda=True)
    failed = [c for c in checks if not c['passed']]
    print(f"\n{len(checks) - len(failed)} of {len(checks)} checks passed")
    return 1 if failed else 0


if __name__ == '__main__':
    raise SystemExit(main())
