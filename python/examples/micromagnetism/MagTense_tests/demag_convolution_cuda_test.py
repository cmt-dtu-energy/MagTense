"""
Test of the FFT demag convolution on the GPU (demag_approx='convolution' with cuda=True).

On a uniform grid the demagnetization field is a convolution of the magnetization with the
cell-averaged (Newell) tensor. On the CPU it is evaluated with MKL FFTs in double precision
(DemagConvolution.f90), on the GPU with cuFFT in single precision (MagTenseCudaDemagConv.cu).
Both use the same kernel, so the two fields may only differ by single precision round-off.

For a set of grids - a cube, a box with unequal sides and unequal cells, a thin film of one layer,
a single row of cells and a grid with sizes that are not powers of two - the test checks that

1. the GPU field of a non-uniform magnetization, with a saturation magnetization that varies from
   cell to cell, agrees with the CPU convolution,
2. the magnetization after a short relaxation agrees with the CPU convolution.

For the smallest grid the GPU field is also compared with the dense demagnetization tensor.

Running the file executes the test. ``run_test()`` returns the result as a list of checks, which is
the contract the combined suite in testMagTenseFunctions.py expects. The test needs a CUDA build
of MagTense and a GPU; with ``cuda=False``, the default of the combined suite, it is skipped.
"""

import shutil

import numpy as np

from magtense.micromag import MicromagProblem

#%% Settings

Ms0 = 8e5                   # Saturation magnetisation [A/m]
A0 = 1.3e-11                # Exchange constant [J/m]
alpha = 4.42e3              # Damping [m/(A s)]
t_end = 0.2e-9              # [s]
nt = 5                      # Number of time steps returned

# The cuFFT convolution is single precision, with a relative round-off of 6e-8 per operation
# and the measured differences are 2e-7 to 5e-7 for the field and below 3e-7 for the moments
field_tol = 5e-6            # Largest |H_gpu - H_cpu| / max|H|
state_tol = 1e-4            # Largest difference of a moment after the relaxation, |m| = 1
# The dense tensor is the averaged prism tensor of another formula, stored in single precision
# (measured: 9e-7)
dense_tol = 1e-5            # Largest |H_gpu - H_dense| / max|H|

# name, cells along x, y and z, side lengths [m]
GRIDS = (
    ('cube 16x16x16', [16, 16, 16], [80e-9, 80e-9, 80e-9]),
    ('box 20x12x6', [20, 12, 6], [100e-9, 48e-9, 18e-9]),
    ('thin film 32x16x1', [32, 16, 1], [160e-9, 80e-9, 3e-9]),
    ('row 1x1x24', [1, 1, 24], [5e-9, 5e-9, 120e-9]),
    ('odd sizes 13x7x5', [13, 7, 5], [65e-9, 35e-9, 25e-9]),
)
DENSE_GRID = ('box 10x6x4', [10, 6, 4], [50e-9, 30e-9, 20e-9])


#%% The problem


def initial_state(ntot: int) -> np.ndarray:
    """A deterministic, non-uniform initial state.

    Cell i (0-based) points along the polar angle 0.2 + 1.2*frac(0.618034*i) and the azimuth
    2.4*i, so the field has no symmetry that could hide a mixed-up component or axis.
    """
    i = np.arange(ntot)
    theta = 0.2 + 1.2 * np.mod(0.618034 * i, 1.0)
    phi = 2.4 * i
    return np.column_stack([np.sin(theta) * np.cos(phi), np.sin(theta) * np.sin(phi), np.cos(theta)])


def saturation(ntot: int) -> np.ndarray:
    """A saturation magnetization between 0.5 and 1 times Ms0 that differs from cell to cell."""
    i = np.arange(ntot)
    return Ms0 * (0.5 + 0.5 * np.mod(0.754878 * i, 1.0)).reshape(ntot, 1)


def run(res: list, grid_L: list, demag_approx: str | None, cuda: bool) -> dict:
    """Relax the initial state for a short time and return the demag field and the moments."""
    ntot = int(np.prod(res))
    problem = MicromagProblem(
        res=res,
        grid_L=grid_L,
        grid_type='uniform',
        A0=A0,
        Ms=saturation(ntot),
        K0=0,
        alpha=alpha,
        gamma=0,
        m0=initial_state(ntot),
        demag_approx=demag_approx,
        cuda=cuda,
        cvode=False,
        usereturnhall=True,
        solver='dynamic',
    )
    result = problem.run_simulation(
        t_end=t_end, nt=nt,
        fct_h_ext=lambda t: np.zeros((len(t), 3)),
        nt_h_ext=2,
    )
    return {
        'M': np.asarray(result[1])[:, :, 0, :],        # (time, cell, component)
        'H_dem': np.asarray(result[5])[:, :, 0, :],
    }


#%% Test


def _max_abs(x: np.ndarray) -> float:
    """Largest absolute value, NaN if any entry is not finite, so that a NaN fails the check."""
    x = np.asarray(x, dtype=np.float64)
    if not np.all(np.isfinite(x)):
        return float('nan')
    return float(np.max(np.abs(x)))


def run_test(cuda: bool = True, plotting: bool = False) -> list[dict]:
    if not cuda or not shutil.which('nvidia-smi'):
        print('The GPU demag convolution is not tested (cuda is off or there is no GPU)')
        return [{'check': 'GPU demag convolution (skipped: cuda is off or no GPU)', 'value': 0.0,
                 'limit': 0.0, 'passed': True}]

    checks = []
    for name, res, grid_L in GRIDS:
        print(f'\n{name}')
        cpu = run(res, grid_L, 'convolution', cuda=False)
        gpu = run(res, grid_L, 'convolution', cuda=True)

        scale = _max_abs(cpu['H_dem'][0])
        field = _max_abs(gpu['H_dem'][0] - cpu['H_dem'][0]) / scale
        state = _max_abs(gpu['M'][-1] - cpu['M'][-1])
        moved = _max_abs(cpu['M'][-1] - cpu['M'][0])
        print(f'  largest change of a moment over the run: {moved:.3f}')
        print(f'  max |H_gpu - H_cpu| / max|H| at the start: {field:.3e} (limit {field_tol:.0e})')
        print(f'  max |m_gpu - m_cpu| at the end:            {state:.3e} (limit {state_tol:.0e})')
        checks += [
            {'check': f'{name}: GPU demag field matches the CPU convolution',
             'value': field, 'limit': field_tol, 'passed': field < field_tol},
            {'check': f'{name}: relaxation on the GPU matches the CPU convolution',
             'value': state, 'limit': state_tol, 'passed': state < state_tol},
        ]

    name, res, grid_L = DENSE_GRID
    print(f'\n{name}, against the dense tensor')
    dense = run(res, grid_L, None, cuda=False)
    gpu = run(res, grid_L, 'convolution', cuda=True)
    scale = _max_abs(dense['H_dem'][0])
    field = _max_abs(gpu['H_dem'][0] - dense['H_dem'][0]) / scale
    print(f'  max |H_gpu - H_dense| / max|H| at the start: {field:.3e} (limit {dense_tol:.0e})')
    checks.append({'check': f'{name}: GPU demag field matches the dense tensor',
                   'value': field, 'limit': dense_tol, 'passed': field < dense_tol})

    return checks


if __name__ == '__main__':
    results = run_test()
    print()
    for c in results:
        print(f"{'PASS' if c['passed'] else 'FAIL'}  {c['check']}: {c['value']:.3e} (limit {c['limit']:.0e})")
    print('ALL PASSED' if all(c['passed'] for c in results) else 'FAILED')
