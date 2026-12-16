"""
Test of the FFT demag convolution on a voxelised solid (demag_approx='convolution' with
grid_type='unstructuredPrisms').

A grid of unstructured prisms whose cells are all the same axis-aligned box, with centres on one
lattice of that cell size, is a uniform grid with empty cells. Its demagnetization field is the
convolution over the bounding box with M = 0 on the empty sites, which MagTense evaluates by
scattering the cells into the box, convolving and gathering the field back (DemagConvolution.f90
on the CPU, MagTenseCudaDemagConv.cu on the GPU). The exchange, anisotropy and minimizer are those
of the prism grid, unchanged.

For a sphere of cubic cells and a tetrahedron of cells with three different side lengths, both in
a shuffled cell order and off the origin, the test checks that

1. the convolution field of a random magnetization, with a saturation magnetization that varies
   from cell to cell, agrees with the field of the dense, cell-averaged prism tensor of the same
   grid (CPU, and the GPU when cuda is on),
2. it is the field of the uniform grid of the bounding box whose empty cells have Ms = 1e-300,
   i.e. the scatter and gather put every cell on its own site,
3. a box completely filled with prisms gives the same field as the uniform grid it is,
4. a short hysteresis branch relaxed with the energy minimizer gives the same energies and final
   states with the convolution as with the dense tensor (CPU, and the GPU when cuda is on),
5. a prism grid that is not on one lattice is refused (in a subprocess, as the refusal stops).

The field of a random magnetization is a sum of large terms of both signs, so the single
precision of the dense tensor shows: on a uniform grid of 10^3 and 19^3 cubes the convolution and
the dense tensor differ by 1.6e-6 and 4.7e-6 of max|H| for a random state, and the voxelised grids
here by 3e-6 to 3.5e-6, the same on the CPU and the GPU.

Running the file executes the test. ``run_test()`` returns the result as a list of checks, which is
the contract the combined suite in testMagTenseFunctions.py expects.
"""

import os
import shutil
import subprocess
import sys
import textwrap

import numpy as np

from magtense.micromag import MicromagProblem

#%% Settings

Ms0 = 8e5                   # Saturation magnetisation [A/m]
A0 = 1.3e-11                # Exchange constant [J/m]
mu0 = 4e-7 * np.pi

# The dense tensor is the averaged prism tensor of another formula than the Newell kernel of the
# convolution, both stored or computed in single precision. On a uniform grid the GPU convolution
# and the dense tensor agree to 9e-7 (demag_convolution_cuda_test)
dense_tol = 1e-5            # Largest |H_conv - H_dense| / max|H|
# A filled box, or the bounding box with empty cells of no magnetization: the same plan and the same
# arithmetic as the uniform grid (measured: bit-identical)
box_tol = 1e-12             # Largest |H_prisms - H_uniform| / max|H|
# The relaxed states differ only by the demag field error above. The fields of the branch keep
# the sphere close to saturation; at 0.2 T it curls, and the dense tensor and the convolution
# then settle in states rotated about the field axis with the same energy (to 4e-8), so the
# moments of that step are no measure of the field
energy_tol = 1e-5           # Largest |E_conv - E_dense| / max|E| per field step
state_tol = 1e-3            # Largest difference of a moment after relaxation, |m| = 1


#%% Grids


def sphere(h: float, radius_cells: float) -> tuple[np.ndarray, np.ndarray]:
    """Cubes of side h whose centres lie in a sphere of radius_cells * h."""
    n = int(np.ceil(radius_cells))
    i = np.arange(-n, n + 1)
    site = np.stack(np.meshgrid(i, i, i, indexing='ij'), axis=-1).reshape(-1, 3)
    site = site[np.linalg.norm(site, axis=1) <= radius_cells]
    pts = site * h
    return pts, np.tile([h, h, h], (len(pts), 1))


def tetrahedron(h: np.ndarray, edge: float) -> tuple[np.ndarray, np.ndarray]:
    """Boxes of size h whose centres lie in a regular tetrahedron of the given edge length."""
    v = edge / np.sqrt(8) * np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]], dtype=float)
    n = np.ceil(edge / np.sqrt(8) / h).astype(int)
    axes = [np.arange(-n[k], n[k] + 1) for k in range(3)]
    site = np.stack(np.meshgrid(*axes, indexing='ij'), axis=-1).reshape(-1, 3)
    pts = site * h
    inside = np.ones(len(pts), dtype=bool)
    for f in range(4):
        # the face opposite vertex f, with its normal pointing away from that vertex
        a, b, c = v[[k for k in range(4) if k != f]]
        normal = np.cross(b - a, c - a)
        if np.dot(normal, v[f] - a) > 0:
            normal = -normal
        inside &= (pts - a) @ normal <= 0
    pts = pts[inside]
    return pts, np.tile(h, (len(pts), 1))


def shuffled(pts: np.ndarray, abc: np.ndarray, offset: np.ndarray, seed: int):
    """The cells in a random order, moved off the origin."""
    order = np.random.default_rng(seed).permutation(len(pts))
    return pts[order] + offset, abc[order]


def random_state(ntot: int, seed: int) -> tuple[np.ndarray, np.ndarray]:
    """Random unit moments, and a saturation magnetization between 0.5 and 1 times Ms0."""
    rng = np.random.default_rng(seed)
    m = rng.normal(size=(ntot, 3))
    m /= np.linalg.norm(m, axis=1, keepdims=True)
    Ms = Ms0 * (0.5 + 0.5 * rng.random(ntot))
    return m, Ms.reshape(ntot, 1)


#%% The problem


def prism_problem(pts, abc, m0, Ms, demag_approx, cuda, **kwargs) -> MicromagProblem:
    return MicromagProblem(
        res=[len(pts), 1, 1],
        grid_type='unstructuredPrisms',
        grid_pts=pts,
        grid_abc=abc,
        A0=A0,
        Ms=Ms,
        K0=0,
        alpha=4.42e3,
        gamma=0,
        m0=m0,
        demag_approx=demag_approx,
        cuda=cuda,
        cvode=False,
        usereturnhall=True,
        **kwargs,
    )


def bounding_box_field(pts, abc, m0, Ms, cuda) -> np.ndarray:
    """The convolution field of the cells, from the uniform grid of their bounding box with
    Ms = 1e-300 in the empty cells (and no exchange, which such cells would make stiff)."""
    h = abc[0]
    site = np.rint((pts - pts.min(axis=0)) / h).astype(int)
    n = site.max(axis=0) + 1
    box = site[:, 0] + n[0] * (site[:, 1] + n[1] * site[:, 2])
    nbox = int(np.prod(n))
    m_box = np.tile([0.0, 0.0, 1.0], (nbox, 1))
    Ms_box = np.full((nbox, 1), 1e-300)
    m_box[box] = m0
    Ms_box[box] = Ms
    uni = MicromagProblem(res=list(n), grid_L=list(n * h), grid_type='uniform', A0=0, Ms=Ms_box, K0=0,
                          alpha=4.42e3, gamma=0, m0=m_box, demag_approx='convolution', cuda=cuda,
                          cvode=False, usereturnhall=True)
    return initial_field(uni)[box]


def initial_field(problem: MicromagProblem) -> np.ndarray:
    """The demag field of the initial state, from the first output of a very short run."""
    problem.solver = 'dynamic'
    result = problem.run_simulation(t_end=1e-13, nt=2, fct_h_ext=lambda t: np.zeros((len(t), 3)), nt_h_ext=2)
    return np.asarray(result[5])[0, :, 0, :]


def relax_branch(problem: MicromagProblem, H_ext: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Relax at every field of H_ext with the energy minimizer; the energies per field step (J,
    exchange, external, demag, anisotropy, DMI) and the final moments per field step."""
    problem.solver = 'explicit'
    problem.t = np.linspace(0, 1e-10, 2)    # only used by a fallback to the time integration
    problem.nt = 2
    M_out = np.asarray(problem.run_hysteresis(H_ext)[1])
    E = np.asarray(problem.E_out)[-1]       # (field, term)
    return E, M_out[-1]                     # (cell, field, component)


#%% Test


def _max_abs(x: np.ndarray) -> float:
    """Largest absolute value, NaN if any entry is not finite, so that a NaN fails the check."""
    x = np.asarray(x, dtype=np.float64)
    if not np.all(np.isfinite(x)):
        return float('nan')
    return float(np.max(np.abs(x)))


def _check(name: str, value: float, limit: float) -> dict:
    print(f"  {name}: {value:.3e} (limit {limit:.0e})")
    return {'check': name, 'value': value, 'limit': limit, 'passed': bool(value < limit)}


def _refusal_check() -> dict:
    """A prism grid off the lattice must stop with the lattice message, not run."""
    # The subprocess gets the search path of this process, so that it imports the same magtense
    # (the source tree or an installed wheel) and not a copy without the compiled library
    env = dict(os.environ)
    env['PYTHONPATH'] = os.pathsep.join(p for p in sys.path if p)
    code = textwrap.dedent("""
        import numpy as np
        from magtense.micromag import MicromagProblem
        pts = np.array([[0, 0, 0], [5e-9, 0, 0], [12.5e-9, 0, 0]], dtype=float)
        abc = np.full((3, 3), 5e-9)
        p = MicromagProblem(res=[3, 1, 1], grid_type='unstructuredPrisms', grid_pts=pts, grid_abc=abc,
                            A0=1.3e-11, Ms=8e5, K0=0, alpha=4.42e3, gamma=0, m0=np.tile([0, 0, 1.0], (3, 1)),
                            demag_approx='convolution', cuda=False, cvode=False, solver='dynamic')
        p.run_simulation(t_end=1e-13, nt=2, fct_h_ext=lambda t: np.zeros((len(t), 3)), nt_h_ext=2)
        print('RAN_TO_THE_END')
    """)
    out = subprocess.run([sys.executable, '-c', code], capture_output=True, text=True, env=env,
                         timeout=300)
    text = out.stdout + out.stderr
    refused = 'not on one lattice' in text and 'RAN_TO_THE_END' not in text
    print('  refusal output: ' + ' | '.join(line.strip() for line in text.splitlines() if 'lattice' in line))
    if not refused:
        # Without the lattice message the subprocess stopped for another reason: show which
        print('  end of the subprocess output:')
        for line in text.splitlines()[-15:]:
            print('    ' + line)
    return _check('prisms off the lattice are refused (0 = yes)', 0.0 if refused else 1.0, 0.5)


def run_test(cuda: bool = False, plotting: bool = False) -> list[dict]:
    backends = [False]
    if cuda and shutil.which('nvidia-smi'):
        backends.append(True)
    else:
        print('The GPU is not tested (cuda is off or there is no GPU)')

    grids = (
        ('sphere of 5 nm cubes', *shuffled(*sphere(5e-9, 9.0), np.array([3e-9, -7e-9, 11e-9]), 1)),
        ('tetrahedron of 3x4x5 nm cells', *shuffled(*tetrahedron(np.array([3e-9, 4e-9, 5e-9]), 110e-9),
                                                    np.array([-20e-9, 5e-9, 1e-9]), 2)),
    )

    checks = []
    for gi, (name, pts, abc) in enumerate(grids):
        lo = pts.min(axis=0)
        box = np.rint((pts.max(axis=0) - lo) / abc[0]).astype(int) + 1
        print(f"\n{name}: {len(pts)} cells, box {box[0]} x {box[1]} x {box[2]}, fill {len(pts) / box.prod():.3f}")
        m0, Ms = random_state(len(pts), seed=10 + gi)
        dense = initial_field(prism_problem(pts, abc, m0, Ms, None, cuda=False))
        scale = _max_abs(dense)
        for gpu in backends:
            tag = 'GPU' if gpu else 'CPU'
            conv = initial_field(prism_problem(pts, abc, m0, Ms, 'convolution', cuda=gpu))
            checks.append(_check(f'{name}: {tag} convolution field vs dense tensor',
                                 _max_abs(conv - dense) / scale, dense_tol))
            boxed = bounding_box_field(pts, abc, m0, Ms, cuda=gpu)
            checks.append(_check(f'{name}: {tag} convolution field vs uniform bounding box',
                                 _max_abs(conv - boxed) / scale, box_tol))

    # A box filled with prisms is the uniform grid it is
    res, L = [12, 10, 8], np.array([60e-9, 40e-9, 48e-9])
    h = L / res
    ijk = np.stack(np.meshgrid(*[np.arange(n) for n in res], indexing='ij'), axis=-1)
    pts = (-L / 2 + (ijk.transpose(2, 1, 0, 3).reshape(-1, 3) + 0.5) * h)   # x fastest, as the solver
    abc = np.tile(h, (len(pts), 1))
    m0, Ms = random_state(len(pts), seed=5)
    print(f"\nfull box {res[0]} x {res[1]} x {res[2]} as prisms and as a uniform grid")
    for gpu in backends:
        tag = 'GPU' if gpu else 'CPU'
        uni = MicromagProblem(res=res, grid_L=list(L), grid_type='uniform', A0=A0, Ms=Ms, K0=0,
                              alpha=4.42e3, gamma=0, m0=m0, demag_approx='convolution', cuda=gpu,
                              cvode=False, usereturnhall=True)
        H_uni = initial_field(uni)
        H_pri = initial_field(prism_problem(pts, abc, m0, Ms, 'convolution', cuda=gpu))
        checks.append(_check(f'full box: {tag} prism convolution vs uniform grid',
                             _max_abs(H_pri - H_uni) / _max_abs(H_uni), box_tol))

    # A hysteresis branch of the sphere, relaxed by the energy minimizer
    name, pts, abc = grids[0]
    ntot = len(pts)
    direction = np.array([0.3, 0.2, 1.0]) / np.linalg.norm([0.3, 0.2, 1.0])
    B = np.array([0.5, 0.4, 0.3])                         # mu0 H [T]
    H_ext = np.zeros((len(B), 4))
    H_ext[:, 0] = np.arange(len(B))
    H_ext[:, 1:] = np.outer(B / mu0, direction)
    m0 = np.tile([0.0, 0.0, 1.0], (ntot, 1))
    Ms = np.full((ntot, 1), Ms0)
    print(f"\n{name}: energy minimizer at mu0 H = {B} T")
    E_dense, M_dense = relax_branch(prism_problem(pts, abc, m0, Ms, None, cuda=False), H_ext)
    print(f"  dense: total energy per field step {E_dense.sum(axis=1)} J")
    for gpu in backends:
        tag = 'GPU' if gpu else 'CPU'
        E_conv, M_conv = relax_branch(prism_problem(pts, abc, m0, Ms, 'convolution', cuda=gpu), H_ext)
        print(f"  {tag} convolution: total energy per field step {E_conv.sum(axis=1)} J")
        E_scale = np.max(np.abs(E_dense.sum(axis=1)))
        checks.append(_check(f'{name}: {tag} minimizer total energy, convolution vs dense',
                             _max_abs(E_conv.sum(axis=1) - E_dense.sum(axis=1)) / E_scale, energy_tol))
        checks.append(_check(f'{name}: {tag} minimizer demag energy, convolution vs dense',
                             _max_abs(E_conv[:, 2] - E_dense[:, 2]) / np.max(np.abs(E_dense[:, 2])), energy_tol))
        checks.append(_check(f'{name}: {tag} minimizer final moments, convolution vs dense',
                             _max_abs(M_conv - M_dense), state_tol))

    print('\nprisms off the lattice')
    checks.append(_refusal_check())
    return checks


if __name__ == '__main__':
    results = run_test(cuda='--cpu' not in sys.argv)
    print()
    for c in results:
        print(f"{'PASS' if c['passed'] else 'FAIL'}  {c['check']}: {c['value']:.3e} (limit {c['limit']:.0e})")
    print('ALL PASSED' if all(c['passed'] for c in results) else 'FAILED')
