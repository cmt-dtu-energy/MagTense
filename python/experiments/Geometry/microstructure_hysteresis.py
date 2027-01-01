"""Hysteresis of a two-phase supercell: inclusions of one phase in a matrix of the other, periodic in x and y.

A uniform grid of cubic cells (default 20 x 20 x 20 of 1 nm) of hard phase containing soft inclusions, or the
reverse with --invert. The inclusions are a box (the default: a 14 x 14 x 20 square rod through the full height),
an ellipsoid or sphere, a pyramid or an octahedron (--shape, --rod-nx/ny/nz), optionally rotated (--rotate-*-deg)
and repeated on a lattice (--array-n). The supercell is periodic in x and y, so it models a film; z is finite
(--no-periodic-xy: an isolated supercell). The easy axes and the applied field are along z by default (each can be
tilted: --hard-easy-axis-deg, --soft-easy-axis-deg, --field-tilt-deg).

Formerly square_rod.py, after its first geometry. square_rod.py is no longer in the repository, so the earlier
sweeps' run scripts that call it no longer run; the old function names are kept at the end of this file.

By default only the descending branch is simulated; the ascending branch is its
point mirror (H, M) -> (-H, -M) and is added when plotting. --ascending simulates
the ascending branch instead (saturated along -z at the start, field swept from
--field-min-t up to --field-max-t), e.g. to check that symmetry directly.
"""

from __future__ import annotations

import argparse
import contextlib
import hashlib
import io
import json
import os
import time
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from pipeline.demag import SAMPLE_SHAPES, demag_tensor_file, rescale_demag_tensor, sample_shape_prism
from pipeline.metrics import coercive_field, max_energy_product
from magtense.micromag import MicromagProblem

MU0 = 4 * np.pi * 1e-7

# Number of repetitions of the unit cell on each side along x and y used for
# the demag tensor (macrogeometry method).
DEFAULT_N_MACRO = 1


def rod_mask(nx: int, ny: int, nz: int, rod_nx: int, rod_ny: int, rod_nz: int) -> np.ndarray:
    """Boolean (nx*ny*nz,) mask of the centred rod cells, in MagTense's cell order.

    Cells are enumerated x fastest, then y, then z (flat index = i + nx*j + nx*ny*k).
    """
    for name, n, rod_n in (("x", nx, rod_nx), ("y", ny, rod_ny), ("z", nz, rod_nz)):
        if not 0 < rod_n <= n:
            raise ValueError(f"Rod size along {name} must be between 1 and {n} cells, got {rod_n}.")
        if (n - rod_n) % 2:
            print(f"Warning: rod size {rod_n} along {name} cannot be centred exactly in {n} cells; "
                  f"it is shifted by half a cell towards -{name}.")

    def centred(n, rod_n):
        start = (n - rod_n) // 2
        index = np.arange(n)
        return (index >= start) & (index < start + rod_n)

    in_x, in_y, in_z = centred(nx, rod_nx), centred(ny, rod_ny), centred(nz, rod_nz)
    # Axis order (z, y, x) so that a C-order ravel gives x fastest
    return (in_z[:, None, None] & in_y[None, :, None] & in_x[None, None, :]).ravel()


def rotated_rod_mask(cell_centers: np.ndarray, cell_size: np.ndarray, rod_n: tuple[int, int, int],
                     rotate_x_deg: float, rotate_y_deg: float = 0.0, rotate_z_deg: float = 0.0,
                     shape: str = "box") -> np.ndarray:
    """Boolean (n_cell,) mask of a box of rod_n cells, rotated about the supercell centre.

    shape="ellipsoid" uses the ellipsoid inscribed in that box instead (axes rod_n cells; a sphere of diameter
    rod_n cells if all three are equal). shape="pyramid" uses the pyramid inscribed in that box: its base of
    rod_n[0] x rod_n[1] cells is the box's bottom face (-z in the box frame) and its apex is the centre of the
    box's top face, so the box's centre lies at half its height. shape="octahedron" uses the octahedron inscribed
    in that box: its six corners are the centres of the box's faces, so unrotated they point along x, y and z and
    the corner-to-corner distances are rod_n cells.

    A cell is soft if its centre lies inside the rotated box (staircase approximation on the grid). The box
    is rotated first by rotate_x_deg about the x axis (right-handed, y towards z), then by rotate_y_deg about
    the fixed y axis (right-handed, z towards x), then by rotate_z_deg about the fixed z axis (right-handed,
    x towards y): rotation matrix R_z @ R_y @ R_x.
    """
    half = 0.5 * np.asarray(rod_n) * cell_size
    x, y, z = cell_centers.T
    # Rotate the cell centres back into the frame of the box: undo the rotations in reverse order (z, y, x)
    if rotate_z_deg:
        g = np.radians(rotate_z_deg)
        x, y = np.cos(g) * x + np.sin(g) * y, -np.sin(g) * x + np.cos(g) * y
    if rotate_y_deg:
        b = np.radians(rotate_y_deg)
        x, z = np.cos(b) * x - np.sin(b) * z, np.sin(b) * x + np.cos(b) * z
    t = np.radians(rotate_x_deg)
    y_box = np.cos(t) * y + np.sin(t) * z
    z_box = -np.sin(t) * y + np.cos(t) * z
    if shape == "ellipsoid":
        return (x / half[0]) ** 2 + (y_box / half[1]) ** 2 + (z_box / half[2]) ** 2 < 1.0
    if shape == "pyramid":
        # Square base at z_box = -half[2], apex at +half[2]; the cross-section shrinks linearly with height
        taper = (half[2] - z_box) / (2 * half[2])   # 1 at the base, 0 at the apex
        return (np.abs(z_box) < half[2]) & (np.abs(x) < half[0] * taper) & (np.abs(y_box) < half[1] * taper)
    if shape == "octahedron":
        # Corners at the centres of the box's six faces, i.e. along the box axes
        return np.abs(x) / half[0] + np.abs(y_box) / half[1] + np.abs(z_box) / half[2] < 1.0
    if shape != "box":
        raise ValueError(f"Unknown inclusion shape {shape!r}; use 'box', 'ellipsoid', 'pyramid' or 'octahedron'.")
    return (np.abs(x) < half[0]) & (np.abs(y_box) < half[1]) & (np.abs(z_box) < half[2])


def easy_axis_vector(theta_deg: float, phi_deg: float) -> np.ndarray:
    """Unit vector theta_deg from z, tilted towards the direction phi_deg from x towards y."""
    th, ph = np.radians(theta_deg), np.radians(phi_deg)
    return np.array([np.sin(th) * np.cos(ph), np.sin(th) * np.sin(ph), np.cos(th)])


def lattice_counts(array_n) -> tuple[int, int, int]:
    """Number of lattice blocks along x, y and z: array_n is one int (the same along every axis) or three."""
    k = np.atleast_1d(np.asarray(array_n, dtype=int))
    if k.size not in (1, 3) or np.any(k < 1):
        raise ValueError(f"array_n must be one positive integer or three, got {array_n!r}.")
    return tuple(int(v) for v in np.broadcast_to(k, (3,)))


def lattice_mask(cell_centers: np.ndarray, L: tuple[float, float, float], n: tuple[int, int, int],
                 rod_n: tuple[int, int, int], array_n, rotate_x_deg: float = 0.0, rotate_y_deg: float = 0.0,
                 rotate_z_deg: float = 0.0, shape: str = "box") -> np.ndarray:
    """Boolean (n_cell,) mask of equal inclusions on a rectangular lattice.

    The supercell is split into kx x ky x kz equal blocks (array_n: one int for all three, or three), and each block
    holds the inclusion of rotated_rod_mask (rod_n cells, shape, rotations) centred in it. With the same k along every
    axis, the soft fraction is that of a single inclusion k times larger, e.g. 8 cubes of 6 cells against one of 12.
    """
    L, n, rod_n = np.asarray(L, float), np.asarray(n), np.asarray(rod_n)
    k = np.array(lattice_counts(array_n))
    if np.any(n % k):
        raise ValueError(f"The grid {tuple(map(int, n))} cannot be split into {tuple(map(int, k))} equal blocks.")
    block_n = n // k
    rotated = rotate_x_deg or rotate_y_deg or rotate_z_deg
    for name, b, r in zip("xyz", block_n, rod_n):
        if not 0 < r <= b:
            raise ValueError(f"Inclusion size along {name} must be between 1 and the block size {b} cells, got {r}.")
        if shape == "box" and not rotated and (b - r) % 2:
            raise ValueError(f"A box of {r} cells cannot be centred exactly in a block of {b} cells along {name}; "
                             f"block minus inclusion size must be even.")
    pitch = L / k
    # Cell centres relative to the centre of their block (no centre lies on a block boundary)
    local = np.mod(cell_centers + L / 2, pitch) - pitch / 2
    if not rotated and shape in ("ellipsoid", "octahedron"):
        # A cell centre exactly on the surface would be in or out by rounding alone, differently in different
        # blocks (e.g. an even diameter in a block of an odd number of cells): refuse rather than build unequal copies
        u = local / (0.5 * rod_n * L / n)
        q = (u ** 2).sum(axis=1) if shape == "ellipsoid" else np.abs(u).sum(axis=1)
        if np.any(np.isclose(q, 1.0, rtol=0, atol=1e-9)):
            raise ValueError(f"Cell centres lie exactly on the surface of the {shape} of {tuple(map(int, rod_n))} cells "
                             f"in blocks of {tuple(map(int, block_n))} cells, so the copies would differ; change the size "
                             f"by one cell.")
    return rotated_rod_mask(local, L / n, tuple(rod_n), rotate_x_deg, rotate_y_deg, rotate_z_deg, shape)


def inclusion_mask(Lx: float, Ly: float, Lz: float, nx: int, ny: int, nz: int, rod_nx: int, rod_ny: int, rod_nz: int,
                   rotate_x_deg: float = 0.0, rotate_y_deg: float = 0.0, rotate_z_deg: float = 0.0,
                   shape: str = "box", invert: bool = False, array_n=1) -> tuple[np.ndarray, np.ndarray]:
    """The (n_cell, 3) cell centres and the (n_cell,) soft mask of a run, in MagTense's cell order.

    The one place the geometry is made: build_problem uses it, and so does any tool that checks a
    configuration before running it.
    """
    xs, ys, zs = (
        (np.arange(n) + 0.5) * (L / n) - L / 2
        for L, n in ((Lx, nx), (Ly, ny), (Lz, nz))
    )
    cell_centers = np.column_stack(
        [np.tile(xs, ny * nz), np.tile(np.repeat(ys, nx), nz), np.repeat(zs, nx * ny)]
    )
    if lattice_counts(array_n) != (1, 1, 1):
        soft = lattice_mask(cell_centers, (Lx, Ly, Lz), (nx, ny, nz), (rod_nx, rod_ny, rod_nz), array_n,
                            rotate_x_deg, rotate_y_deg, rotate_z_deg, shape)
        if not soft.any():
            raise ValueError("The inclusions contain no cell centres; make them larger.")
    elif rotate_x_deg or rotate_y_deg or rotate_z_deg or shape != "box":
        soft = rotated_rod_mask(cell_centers, np.array([Lx / nx, Ly / ny, Lz / nz]), (rod_nx, rod_ny, rod_nz),
                                rotate_x_deg, rotate_y_deg, rotate_z_deg, shape)
        if not soft.any():
            raise ValueError("The rotated rod contains no cell centres; make it larger.")
    else:
        soft = rod_mask(nx, ny, nz, rod_nx, rod_ny, rod_nz)
    if invert:
        soft = ~soft   # the inclusion is the hard phase, the matrix soft
    return cell_centers, soft


DEMAG_METHODS = ("tensor", "fft")   # build_problem's demag


def build_problem(
    Lx: float,
    Ly: float,
    Lz: float,
    nx: int,
    ny: int,
    nz: int,
    rod_nx: int,
    rod_ny: int,
    rod_nz: int,
    Ms_hard: float,
    K0_hard: float,
    A0_hard: float,
    Ms_soft: float,
    K0_soft: float,
    A0_soft: float,
    field_direction: np.ndarray,
    cuda: bool = False,
    cvode: bool = False,
    t_end: float = 15e-9,
    nt: int = 2,
    periodic_xy: bool = True,
    n_macro: int = DEFAULT_N_MACRO,
    hysteresis_solver: str = "adaptive",
    solver: str = "explicit",
    demag_cache_dir: Path | None = None,
    demag_from: Path | None = None,
    rotate_x_deg: float = 0.0,
    rotate_y_deg: float = 0.0,
    rotate_z_deg: float = 0.0,
    shape: str = "box",
    invert: bool = False,
    m0_direction: np.ndarray | None = None,
    array_n=1,
    easy_axis_hard=(0.0, 0.0, 1.0),
    easy_axis_soft=None,
    periodic_z: bool = False,
    sample_shape: str = "copies",
    a_int: float | None = None,
    demag: str = "tensor",
) -> tuple[MicromagProblem, np.ndarray, np.ndarray]:
    """Build the uniform grid with the inclusions (soft in a hard matrix unless invert).

    a_int: exchange stiffness [J/m] across the faces between a hard and a soft cell (with periodic
    exchange also those across the supercell boundary). None: MagTense's default, the harmonic mean
    of the two A0 values. a_int = r * A0 corresponds to Wysocki & Antropov's J_int = r * J_bulk.

    Uses grid_type="uniform", the only grid type for which MagTense applies
    periodic boundary conditions (periodic exchange and periodic-image demag).

    solver="explicit" finds the equilibrium at each field with the energy minimizer,
    solver="explicit_ll" by Landau-Lifshitz time integration over t_end.

    demag_cache_dir: save / reuse the demag tensor there, with the file naming of
    Bilayer_grain_pbc.py. demag_from: a saved Bilayer_grain_pbc.py tensor of the same
    grid and PBC copies; if the rod's tensor is not in the cache yet, it is made from
    this one by rescaling (see rescale_demag_tensor) instead of being computed.

    demag: "tensor" uses the dense demag tensor (computed, or from demag_cache_dir / demag_from).
    "fft" uses MagTense's FFT convolution (demag_approx="convolution"): its kernel depends only on
    the grid and is built in well under a second, so no tensor is stored and demag_cache_dir is not
    used. Only without PBC: MagTense's convolution does not include the periodic copies.

    rotate_x_deg, rotate_y_deg, rotate_z_deg: rotate the rod about the x axis through
    the supercell centre, then about the y axis, then about the z axis; the soft cells
    are then those whose centres lie inside the rotated box.

    shape: "box" (default), "ellipsoid", the ellipsoid inscribed in the box of
    rod_nx x rod_ny x rod_nz cells (a sphere when all three are equal), or "pyramid",
    with a base of rod_nx x rod_ny cells at the bottom of the box and its apex at the
    centre of the top (pointing along +z before any rotation).

    invert: swap the phases, so the inclusion is hard and the matrix soft.

    m0_direction: uniform starting magnetisation; default field_direction.

    array_n: one int k, or (kx, ky, kz): kx * ky * kz equal inclusions of rod_n cells on a
    rectangular lattice instead of one (see lattice_mask).

    easy_axis_hard, easy_axis_soft: the uniaxial easy axis (unit vector) of each phase; default z.
    easy_axis_soft=None: the same as the hard phase.

    periodic_z (needs periodic_xy): also periodic along z, with n_macro copies on each side and periodic exchange:
    3D PBC, an infinite three-dimensional array of supercells. As in Bilayer_grain_pbc.py.

    sample_shape: the mean demag field (pipeline.demag.sample_shape_prism). "copies" (default) keeps the one of
    the block of copies: a flat patch for 2D PBC (the film), a cube for 3D PBC (a cube-shaped sample, N = 1/3).
    "closed-circuit" (3D PBC only) removes it: bulk material in a closed magnetic circuit, so the applied field is
    the internal field. "film" (2D PBC only): an infinite film instead of the finite patch.

    Returns the problem, the (n_cell, 3) cell centers and the (n_cell,) soft mask.
    """
    n_cell = nx * ny * nz
    cell_centers, soft = inclusion_mask(Lx, Ly, Lz, nx, ny, nz, rod_nx, rod_ny, rod_nz, rotate_x_deg, rotate_y_deg,
                                        rotate_z_deg, shape, invert, array_n)

    if periodic_z and not periodic_xy:
        raise ValueError("periodic_z needs periodic_xy: z is only made periodic together with x and y.")
    if demag not in DEMAG_METHODS:
        raise ValueError(f"demag must be one of {DEMAG_METHODS}, got {demag!r}")
    if demag == "fft" and periodic_xy:
        raise ValueError("demag='fft' does not support periodic copies: use it with periodic_xy=False.")
    if demag == "fft" and demag_from is not None:
        raise ValueError("demag='fft' uses no saved tensor: leave out demag_from.")
    if periodic_xy:
        nz_macro = n_macro if periodic_z else 0
        patch = [(2 * n_macro + 1) * Lx, (2 * n_macro + 1) * Ly, (2 * nz_macro + 1) * Lz]
        pbc_kwargs = dict(
            exchPBC=[1, 1, 1 if periodic_z else 0],
            n_macro=np.array([n_macro, n_macro, nz_macro]),
            shiftVec=np.array([Lx, Ly, Lz if periodic_z else 0.0]),
            # macroShape is the block of copies the tensor sums over; MagTense swaps its mean demag field for the one
            # of sampleShape. sampleShape == macroShape ("copies") switches this off while making the backend report
            # the correct volume fraction.
            macroShape=patch,
            sampleShape=sample_shape_prism(sample_shape, patch, periodic_z),
        )
    else:
        if sample_shape != "copies":
            raise ValueError("sample_shape other than 'copies' needs periodic_xy.")
        pbc_kwargs = {}

    cache_kwargs = {}
    if demag == "fft":
        cache_kwargs["demag_approx"] = "convolution"
        print("  demag field: FFT convolution, no demag tensor")
    elif demag_cache_dir is not None:
        # The same setup description as Bilayer_grain_pbc.py, so the file names follow the same rules
        cell_extents = np.tile([Lx / nx, Ly / ny, Lz / nz], (n_cell, 1))
        hard = ~soft
        setup = {
            "grid_type": "uniform", "n": [nx, ny, nz], "L": [Lx, Ly, Lz], "useavgn": True,
            "periodic_xy": periodic_xy, "n_macro": n_macro if periodic_xy else 0,
            "Ms_hard": Ms_hard, "Ms_soft": Ms_soft,
            "hard_cells": hashlib.sha256(np.packbits(hard).tobytes()).hexdigest(),
            "cell_centers": hashlib.sha256(np.round(cell_centers, 15).tobytes()).hexdigest(),
            "cell_extents": hashlib.sha256(np.round(cell_extents, 15).tobytes()).hexdigest(),
        }
        if periodic_z:   # only added when set, as in Bilayer_grain_pbc.py, so the 2D tensor names stay valid
            setup["periodic_z"] = True
        quiet = io.StringIO()
        with contextlib.redirect_stdout(quiet):   # its 'computing' line does not apply when the tensor is rescaled
            path = demag_tensor_file(Path(demag_cache_dir), n_cell, setup)
        if not path.exists() and demag_from is not None:
            start = time.time()
            rescale_demag_tensor(Path(demag_from).resolve(), path, setup,
                                 np.where(soft, Ms_soft, Ms_hard), cell_centers)
            print(f"  demag tensor: made from {Path(demag_from).name} by rescaling ({time.time() - start:.0f} s), "
                  f"saved to {path}")
        print(f"  demag tensor: loading from {path}" if path.exists() else quiet.getvalue().rstrip())
        cache_kwargs["filename"] = str(path)

    problem = MicromagProblem(
        res=(nx, ny, nz),
        grid_L=[Lx, Ly, Lz],
        grid_type="uniform",
        solver=solver,
        hysteresis_solver=hysteresis_solver,
        m0=np.tile(field_direction if m0_direction is None else m0_direction, (n_cell, 1)),
        alpha=4000.0,
        gamma=0.0,
        cuda=cuda,
        cvode=cvode,
        useavgn=True,
        # Always on: running with it off has caused problems before. The adaptive
        # solver also needs it, as it reports its accepted field values through
        # the returned H_ext history.
        usereturnhall=True,
        exch_presize=22,
        **pbc_kwargs,
        **cache_kwargs,
    )

    # MicromagProblem does not set these itself; the hysteresis runs need them.
    # explicit_ll integrates each field step over the full t_end: the backend's early
    # exit on conv_tol is currently disabled, so t_end sets the cost per step. The
    # minimizer only uses t_end if it stalls and falls back to time integration.
    t = np.linspace(0, t_end, nt)
    problem.t = t
    problem.nt = nt
    problem.t_conv = t
    problem.nt_conv = nt

    problem.Ms = np.where(soft, Ms_soft, Ms_hard).reshape(-1, 1)
    problem.K0 = np.where(soft, K0_soft, K0_hard).reshape(-1, 1)
    problem.A0 = np.where(soft, A0_soft, A0_hard).reshape(-1, 1)
    ea_hard = np.asarray(easy_axis_hard, dtype=float)
    ea_soft = ea_hard if easy_axis_soft is None else np.asarray(easy_axis_soft, dtype=float)
    problem.u_ea[:] = np.where(soft[:, None], ea_soft / np.linalg.norm(ea_soft), ea_hard / np.linalg.norm(ea_hard))
    if a_int is not None:
        # Phase 1 = hard, 2 = soft (as in Bilayer_grain_pbc.py); the off-diagonal entry replaces the harmonic
        # mean of A0 on hard/soft faces, the diagonal (-1) keeps the default inside each phase
        problem.set_interface_exchange(np.where(soft, 2, 1), np.array([[-1.0, a_int], [a_int, -1.0]]))

    print(f"  cells: {(~soft).sum()} hard + {soft.sum()} soft "
          f"(soft volume fraction {soft.mean():.3f})")
    if periodic_z:
        print(f"  periodic in x,y,z: {2 * n_macro + 1} x {2 * n_macro + 1} x {2 * n_macro + 1} supercell copies "
              f"for demag, periodic exchange")
    elif periodic_xy:
        print(f"  periodic in x,y: {2 * n_macro + 1} x {2 * n_macro + 1} supercell copies "
              f"for demag, periodic exchange")
    if periodic_xy:
        print(f"  sample shape: {sample_shape} (sampleShape = {np.round(pbc_kwargs['sampleShape'], 12).tolist()} m)")
    print("  interface exchange: " + ("harmonic mean of A0" if a_int is None else f"A_int = {a_int:.3e} J/m"))
    if Ms_hard > 0:
        print(f"  hard phase anisotropy field mu0*H_K = {2.0 * K0_hard / Ms_hard:.3f} T")

    return problem, cell_centers, soft


def simulate_hysteresis(
    *,
    Lx: float = 20e-9,
    Ly: float = 20e-9,
    Lz: float = 20e-9,
    nx: int = 20,
    ny: int = 20,
    nz: int = 20,
    rod_nx: int = 14,
    rod_ny: int = 14,
    rod_nz: int = 20,
    Ms_hard_t: float = 1.0,    # mu0*Ms [T]
    K0_hard: float = 5.0e6,    # J/m^3
    A0_hard: float = 1.0e-11,  # J/m
    Ms_soft_t: float = 2.0,    # mu0*Ms [T]
    K0_soft: float = 0.0,      # J/m^3
    A0_soft: float = 1.0e-11,  # J/m
    field_min_t: float = -3.5,
    field_max_t: float = 3.5,
    adaptive: bool = True,
    dh_initial_t: float = 0.5,  # adaptive: first field step [T]
    dh_max_t: float = 0.2,      # adaptive: largest field step [T]
    dh_min_t: float = 0.01,     # adaptive: smallest field step [T]
    max_steps: int = 400,       # adaptive: cap on the number of accepted field steps
    # adaptive: change in mean unit magnetisation per field step below which the
    # step grows, above which it shrinks, and above which it is rejected and retried
    dm_min: float = 0.01,
    dm_target: float = 0.02,
    dm_reject: float = 0.03,
    field_step_t: float = 0.1,  # fixed field step [T], only used when adaptive=False
    output_dir: Path = Path("results"),
    cuda: bool = False,
    cvode: bool = False,
    plotting: bool = True,
    t_end: float = 15e-9,
    nt: int = 2,
    periodic_xy: bool = True,
    n_macro: int = DEFAULT_N_MACRO,
    solver: str = "explicit",  # "explicit": energy minimizer, "explicit_ll": time integration
    name: str = "microstructure_hysteresis",  # file name (without extension) of the .npz and .png
    demag_cache_dir: Path | None = None,  # save / reuse the demag tensor here
    demag_from: Path | None = None,       # bilayer tensor to rescale when the rod's tensor is not cached yet
    field_tilt_deg: float = 0.0,  # angle of the applied field from the z axis, tilted towards field_tilt_azimuth_deg [deg]
    rotate_x_deg: float = 0.0,    # rotation of the rod about the x axis through the supercell centre [deg]
    rotate_y_deg: float = 0.0,    # then about the y axis [deg]
    rotate_z_deg: float = 0.0,    # then about the z axis [deg]
    shape: str = "box",           # "box", or "ellipsoid" inscribed in the box (a sphere if all sizes are equal)
    invert: bool = False,         # swap the phases: hard inclusion in a soft matrix
    field_tilt_azimuth_deg: float = 0.0,  # direction of the field tilt in the x-y plane, from x towards y [deg]
    ascending: bool = False,      # simulate the ascending branch: start saturated along -field_direction,
                                  # sweep field_min_t -> field_max_t (default: descending, field_max_t -> field_min_t)
    array_n=1,                    # k or (kx, ky, kz): that many inclusions of rod_n cells on a rectangular lattice
    hard_easy_axis_deg=(0.0, 0.0),   # easy axis of the hard phase: (angle from z, azimuth from x towards y) [deg]
    soft_easy_axis_deg=None,         # the same for the soft phase; None: the same as the hard phase
    periodic_z: bool = False,        # 3D PBC: also periodic along z (needs periodic_xy)
    sample_shape: str = "copies",    # mean demag field: "copies", "closed-circuit" (3D PBC), "film" (2D PBC)
    a_int: float | None = None,      # hard/soft interface exchange [J/m]; None: harmonic mean of the A0 values
    demag: str = "tensor",           # "tensor": dense demag tensor; "fft": FFT convolution (no PBC only)
) -> None:
    kx, ky, kz = lattice_counts(array_n)
    if soft_easy_axis_deg is None:
        soft_easy_axis_deg = hard_easy_axis_deg
    hard_easy_axis_deg = tuple(float(v) for v in hard_easy_axis_deg)
    soft_easy_axis_deg = tuple(float(v) for v in soft_easy_axis_deg)
    ea_hard, ea_soft = easy_axis_vector(*hard_easy_axis_deg), easy_axis_vector(*soft_easy_axis_deg)
    # The field (and the saturated starting state) points along this direction, and M is measured
    # along it. A small tilt breaks the symmetry of the perfectly aligned state.
    tilt = np.radians(field_tilt_deg)
    phi = np.radians(field_tilt_azimuth_deg)
    field_direction = np.array([np.sin(tilt) * np.cos(phi), np.sin(tilt) * np.sin(phi), np.cos(tilt)])
    Ms_hard = Ms_hard_t / MU0
    Ms_soft = Ms_soft_t / MU0

    print(f"{'Soft matrix with hard' if invert else 'Hard matrix with soft'} {shape} inclusion: hysteresis experiment")
    print(f"  Lx x Ly x Lz = {Lx:.3e} x {Ly:.3e} x {Lz:.3e} m")
    print(f"  n = {nx} x {ny} x {nz} = {nx*ny*nz} cells, soft rod {rod_nx} x {rod_ny} x {rod_nz} cells")
    print(f"  hard phase: mu0*Ms={Ms_hard_t} T, K0={K0_hard:.3e} J/m^3, A0={A0_hard:.3e} J/m")
    print(f"  soft phase: mu0*Ms={Ms_soft_t} T, K0={K0_soft:.3e} J/m^3, A0={A0_soft:.3e} J/m")
    print(f"  solver = {solver}")
    if hard_easy_axis_deg != (0.0, 0.0) or soft_easy_axis_deg != (0.0, 0.0):
        for phase, (th, ph), u in (("hard", hard_easy_axis_deg, ea_hard), ("soft", soft_easy_axis_deg, ea_soft)):
            print(f"  {phase} phase easy axis {th:g} deg from z, towards {ph:g} deg from x; direction {np.round(u, 6)}")
    if invert:
        print("  phases swapped: the inclusion is HARD, the matrix SOFT")
    if (kx, ky, kz) != (1, 1, 1):
        print(f"  {kx} x {ky} x {kz} = {kx * ky * kz} inclusions on a rectangular lattice, pitch "
              f"{nx // kx} x {ny // ky} x {nz // kz} cells, each centred in its block"
              + (f"; same volume fraction as one inclusion of {kx * rod_nx} x {ky * rod_ny} x {kz * rod_nz} cells"
                 if kx == ky == kz else ""))
    if shape != "box":
        print(f"  inclusion shape: {shape} with axes {rod_nx} x {rod_ny} x {rod_nz} cells "
              f"(staircase approximation: cells with their centre inside)")
    if rotate_x_deg or rotate_y_deg or rotate_z_deg:
        print(f"  rod rotated {rotate_x_deg:g} deg about the x axis, then {rotate_y_deg:g} deg about the y axis, "
              f"then {rotate_z_deg:g} deg about the z axis (staircase approximation: cells with their centre inside)")
    if field_tilt_deg:
        print(f"  applied field tilted {field_tilt_deg:g} deg from z, towards the direction {field_tilt_azimuth_deg:g} deg "
              f"from x towards y; direction {np.round(field_direction, 6)}")
    branch = "ascending" if ascending else "descending"
    h_first, h_last = (field_min_t, field_max_t) if ascending else (field_max_t, field_min_t)
    print(f"  {branch} branch: {h_first:+g} T -> {h_last:+g} T along the field direction, starting saturated along "
          f"{'-' if ascending else '+'}field direction")

    problem, cell_centers, soft = build_problem(
        Lx, Ly, Lz, nx, ny, nz, rod_nx, rod_ny, rod_nz,
        Ms_hard, K0_hard, A0_hard,
        Ms_soft, K0_soft, A0_soft,
        field_direction, cuda=cuda, cvode=cvode,
        t_end=t_end, nt=nt, periodic_xy=periodic_xy, n_macro=n_macro,
        hysteresis_solver="adaptive" if adaptive else "static",
        solver=solver,
        demag_cache_dir=demag_cache_dir,
        demag_from=demag_from,
        rotate_x_deg=rotate_x_deg,
        rotate_y_deg=rotate_y_deg,
        rotate_z_deg=rotate_z_deg,
        shape=shape,
        invert=invert,
        m0_direction=-field_direction if ascending else field_direction,
        array_n=array_n,
        easy_axis_hard=ea_hard,
        easy_axis_soft=ea_soft,
        periodic_z=periodic_z,
        sample_shape=sample_shape,
        a_int=a_int,
        demag=demag,
    )

    # One branch: h_first -> h_last along field_direction.
    start_time = time.time()
    if adaptive:
        print(f"  adaptive field steps: start {dh_initial_t} T, max {dh_max_t} T, "
              f"min {dh_min_t} T, at most {max_steps} steps")
        res = problem.run_hysteresis_adaptive(
            H_start=h_first / MU0 * field_direction,
            H_end=h_last / MU0 * field_direction,
            dH_initial=dh_initial_t / MU0,
            dH_min=dh_min_t / MU0,
            dH_max=dh_max_t / MU0,
            max_steps=max_steps,
            dM_min=dm_min,
            dM_target=dm_target,
            dM_reject=dm_reject,
        )
        # Accepted field values [A/m]: the H_ext history is the only place the
        # backend returns them (uniform, so any cell at the last time point).
        H = res[4][-1, 0] @ field_direction
        if not np.isclose(MU0 * H[-1], h_last, atol=1e-6):
            print(f"Warning: sweep stopped at {MU0 * H[-1]:.4f} T after {len(H)} field points, "
                  f"before reaching {h_last} T; increase max_steps.")
    else:
        n_steps = int(round((field_max_t - field_min_t) / abs(field_step_t))) + 1
        steps_t = np.linspace(h_first, h_last, n_steps)
        H_ext = np.zeros((n_steps, 4))
        H_ext[:, 0] = steps_t
        H_ext[:, 1:4] = (steps_t[:, np.newaxis] / MU0) * field_direction
        res = problem.run_hysteresis(H_ext=H_ext)
        H = steps_t / MU0
    runtime = time.time() - start_time
    print(f"Hysteresis simulation took {runtime:.3f} seconds for {len(H)} field points")

    m_final = res[1][-1]  # (N_cell, N_steps, 3): relaxed state at each field step

    # Volume-averaged magnetisation along the field [A/m]; all cells have equal volume
    M = problem.Ms.ravel() @ (m_final @ field_direction) / m_final.shape[0]

    Hc = coercive_field(H, M)   # first M = 0 crossing: negative on the descending branch, positive on the ascending
    # (BH)max from the second quadrant; the ascending branch is mirrored into it and the point mirrored back
    sign = -1.0 if ascending else 1.0
    try:
        BH_max, H_star, B_star, M_star = max_energy_product(sign * H, sign * M, mu0=MU0)
        H_star, B_star, M_star = sign * H_star, sign * B_star, sign * M_star
    except ValueError:
        BH_max = H_star = B_star = M_star = np.nan

    print(f"Hc      = {Hc:.4e} A/m ({MU0*Hc:.4f} T)" if np.isfinite(Hc) else "Hc      = nan")
    print(f"(BH)max = {BH_max/1e3:.4e} kJ/m^3" if np.isfinite(BH_max) else "(BH)max = nan")

    output_dir.mkdir(parents=True, exist_ok=True)
    stem = name
    res_path = output_dir / f"{stem}.npz"
    # H_array / M_array / m_final hold the simulated branch only (descending unless branch == "ascending").
    np.savez_compressed(
        res_path,
        m_final=m_final.astype(np.float32),
        cell_centers=cell_centers,
        soft_mask=soft,
        H_array=H,
        M_array=M,
        Hc=Hc,
        BH_max=BH_max,
        H_star=H_star,
        B_star=B_star,
        M_star=M_star,
        runtime=runtime,
        adaptive=adaptive,
        Lx=Lx, Ly=Ly, Lz=Lz, nx=nx, ny=ny, nz=nz,
        rod_nx=rod_nx, rod_ny=rod_ny, rod_nz=rod_nz,
        Ms_hard_t=Ms_hard_t, K0_hard=K0_hard, A0_hard=A0_hard,
        Ms_soft_t=Ms_soft_t, K0_soft=K0_soft, A0_soft=A0_soft,
        periodic_xy=periodic_xy, n_macro=n_macro, periodic_z=periodic_z, sample_shape=sample_shape,
        t_end=t_end, solver=solver, soft_fraction=float(soft.mean()),
        field_tilt_deg=field_tilt_deg, field_direction=field_direction, rotate_x_deg=rotate_x_deg,
        rotate_y_deg=rotate_y_deg, rotate_z_deg=rotate_z_deg, field_tilt_azimuth_deg=field_tilt_azimuth_deg,
        shape=shape,
        invert=invert,
        branch=branch,
        # array_n: the common block count when it is the same along every axis (as read by the existing notebooks),
        # else -1; array_nxyz: always the three counts
        array_n=kx if kx == ky == kz else -1,
        array_nxyz=np.array([kx, ky, kz]),
        # easy axes: (angle from z, azimuth from x) [deg] and the unit vectors
        hard_easy_axis_deg=np.array(hard_easy_axis_deg), soft_easy_axis_deg=np.array(soft_easy_axis_deg),
        easy_axis_hard=ea_hard, easy_axis_soft=ea_soft,
        # hard/soft interface exchange [J/m]; NaN: the default, the harmonic mean of the A0 values
        a_int=np.nan if a_int is None else a_int,
        demag=demag,
    )
    print(f"Saved results to: {res_path}")

    if plotting:
        fig, (ax_geo, ax) = plt.subplots(
            1, 2, figsize=(11, 4), gridspec_kw={"width_ratios": [1, 2.4]}
        )

        if shape == "pyramid" and not (rotate_x_deg or rotate_y_deg or rotate_z_deg):
            # Geometry: x-z cross-section through the middle of the supercell, where the pyramid shows
            j_mid = ny // 2
            section = soft.reshape(nz, ny, nx)[:, j_mid, :]
            ax_geo.imshow(section, origin="lower", cmap="Pastel1_r", vmin=0, vmax=1,
                          extent=[-Lx / 2 * 1e9, Lx / 2 * 1e9, -Lz / 2 * 1e9, Lz / 2 * 1e9])
            ax_geo.set_xlabel("x [nm]")
            ax_geo.set_ylabel("z [nm]")
            ax_geo.set_title(f"{'Hard' if invert else 'Soft'} pyramid (y = {cell_centers[j_mid * nx, 1] * 1e9:.1f} nm)")
        elif rotate_x_deg or rotate_y_deg or rotate_z_deg:
            # Geometry: y-z cross-section through the middle of the supercell, where the rotation shows
            i_mid = nx // 2
            section = soft.reshape(nz, ny, nx)[:, :, i_mid]
            ax_geo.imshow(section, origin="lower", cmap="Pastel1_r", vmin=0, vmax=1,
                          extent=[-Ly / 2 * 1e9, Ly / 2 * 1e9, -Lz / 2 * 1e9, Lz / 2 * 1e9])
            ax_geo.set_xlabel("y [nm]")
            ax_geo.set_ylabel("z [nm]")
            ax_geo.set_title(f"Soft rod, rotated {rotate_x_deg:g} / {rotate_y_deg:g} / {rotate_z_deg:g} deg about x / y / z "
                             f"(x = {cell_centers[i_mid, 0] * 1e9:.1f} nm)", fontsize=9)
        else:
            # Geometry: x-y cross-section through the middle of the supercell (with an array of inclusions,
            # through the middle of the lowest layer of them)
            k_mid = (nz // kz) // 2
            section = soft.reshape(nz, ny, nx)[k_mid]
            ax_geo.imshow(section, origin="lower", cmap="Pastel1_r", vmin=0, vmax=1,
                          extent=[-Lx / 2 * 1e9, Lx / 2 * 1e9, -Ly / 2 * 1e9, Ly / 2 * 1e9])
            ax_geo.set_xlabel("x [nm]")
            ax_geo.set_ylabel("y [nm]")
            ax_geo.set_title(f"{'Hard' if invert else 'Soft'} {'rod' if shape == 'box' else shape} "
                             f"(z = {cell_centers[k_mid * nx * ny, 2] * 1e9:.1f} nm)")

        ax.plot(MU0 * H, MU0 * M, ".-k", linewidth=1.5, markersize=4, label=f"{branch} (simulated)")
        ax.plot(-MU0 * H, -MU0 * M, ".-", color="0.6", linewidth=1.0, markersize=2, label="its point mirror")
        if np.isfinite(Hc):
            ax.plot(MU0 * Hc, 0.0, "r*", markersize=10, label=f"Hc={MU0*Hc:.3f} T")
        if np.isfinite(H_star):
            ax.plot(MU0 * H_star, MU0 * M_star, "b*", markersize=10, label="(BH)max point")
        ax.set_xlabel(r"Applied field, $\mu_0 H$ [T]")
        ax.set_ylabel(r"Magnetization, $\mu_0 M$ [T]")
        ax.set_title(f"{'Soft matrix, hard' if invert else 'Hard matrix, soft'} {shape} inclusion")
        ax.grid(True, linestyle=":", alpha=0.6)
        ax.legend(loc="lower right")
        fig.tight_layout()
        fig_path = output_dir / f"{stem}.png"
        fig.savefig(fig_path, dpi=300)
        plt.close(fig)
        print(f"Saved figure to: {fig_path}")


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Hysteresis of a two-phase supercell, inclusions of one phase in a matrix of the other, "
                    "periodic in x and y."
    )
    parser.add_argument("--lx", type=float, default=20e-9, help="Supercell x size [m].")
    parser.add_argument("--ly", type=float, default=20e-9, help="Supercell y size [m].")
    parser.add_argument("--lz", type=float, default=20e-9, help="Supercell z size [m].")
    parser.add_argument("--nx", type=int, default=20)
    parser.add_argument("--ny", type=int, default=20)
    parser.add_argument("--nz", type=int, default=20)
    parser.add_argument("--rod-nx", type=int, default=14, help="Soft rod width along x [cells].")
    parser.add_argument("--rod-ny", type=int, default=14, help="Soft rod width along y [cells].")
    parser.add_argument("--rod-nz", type=int, default=20, help="Soft rod length along z [cells], centred.")
    parser.add_argument("--hard-ms-t", type=float, default=1.0, help="mu0*Ms of hard phase [T].")
    parser.add_argument("--hard-k0", type=float, default=5e6, help="K0 of hard phase [J/m^3].")
    parser.add_argument("--hard-a0", type=float, default=1.0e-11, help="A0 of hard phase [J/m].")
    parser.add_argument("--soft-ms-t", type=float, default=2.0, help="mu0*Ms of soft phase [T].")
    parser.add_argument("--soft-k0", type=float, default=0.0, help="K0 of soft phase [J/m^3].")
    parser.add_argument("--soft-a0", type=float, default=1.0e-11, help="A0 of soft phase [J/m].")
    parser.add_argument("--field-min-t", type=float, default=-3.5, help="End of the descending sweep [T].")
    parser.add_argument("--field-max-t", type=float, default=3.5, help="Start of the descending sweep [T].")
    parser.add_argument("--adaptive", action=argparse.BooleanOptionalAction, default=True,
                        help="Adaptive field steps (--no-adaptive for a fixed --field-step-t).")
    parser.add_argument("--dh-initial-t", type=float, default=0.5, help="Adaptive: first field step [T].")
    parser.add_argument("--dh-max-t", type=float, default=0.2, help="Adaptive: largest field step [T].")
    parser.add_argument("--dh-min-t", type=float, default=0.01, help="Adaptive: smallest field step [T].")
    parser.add_argument("--max-steps", type=int, default=400, help="Adaptive: maximum number of accepted field steps.")
    parser.add_argument("--dm-min", type=float, default=0.01, help="Adaptive: grow the field step when the mean unit magnetisation changes by less than this.")
    parser.add_argument("--dm-target", type=float, default=0.02, help="Adaptive: shrink the field step when it changes by more than this.")
    parser.add_argument("--dm-reject", type=float, default=0.03, help="Adaptive: reject and retry the field step when it changes by more than this.")
    parser.add_argument("--field-step-t", type=float, default=0.1, help="Fixed field step [T], only with --no-adaptive.")
    parser.add_argument("--output-dir", type=Path, default=Path("results"))
    parser.add_argument("--name", default="microstructure_hysteresis", help="File name (without extension) of the .npz and .png.")
    parser.add_argument("--demag-cache-dir", type=Path, default=None,
                        help="Folder to save / reuse the demag tensor in (file naming: pipeline.demag.demag_tensor_file).")
    parser.add_argument("--demag-from", type=Path, default=None,
                        help="A saved Bilayer_grain_pbc.py demag tensor (.bin) with the same grid and PBC copies. If the "
                             "rod's tensor is not in --demag-cache-dir yet, it is made from this one by rescaling "
                             "each cell's Ms (seconds) instead of being computed (hours).")
    parser.add_argument("--field-tilt-deg", type=float, default=0.0,
                        help="Tilt the applied field (and the saturated starting state) this many degrees from z "
                             "towards x (or the direction set by --field-tilt-azimuth-deg); M is measured along the field. Default 0 (field exactly along z).")
    parser.add_argument("--rotate-x-deg", type=float, default=0.0,
                        help="Rotate the rod about the x axis through the supercell centre by this many degrees "
                             "(y towards z). The soft cells are those whose centres lie inside the rotated box. "
                             "Default 0 (axis-aligned rod, exactly as before).")
    parser.add_argument("--rotate-y-deg", type=float, default=0.0,
                        help="Then rotate the rod about the y axis through the supercell centre by this many degrees "
                             "(z towards x). Default 0.")
    parser.add_argument("--invert", action="store_true",
                        help="Swap the phases: the inclusion is hard and the matrix soft.")
    parser.add_argument("--shape", choices=["box", "ellipsoid", "pyramid", "octahedron"], default="box",
                        help="Shape of the soft inclusion: 'box' of --rod-nx x --rod-ny x --rod-nz cells (default), "
                             "'ellipsoid' inscribed in that box, a sphere of that diameter when all three are equal, "
                             "'pyramid' inscribed in that box: square base of --rod-nx x --rod-ny cells at its bottom, "
                             "apex at the centre of its top (pointing along +z), or 'octahedron' inscribed in that box: "
                             "corners at the centres of its faces, so along x, y and z unless rotated. Cells whose "
                             "centres lie inside are soft.")
    parser.add_argument("--ascending", action="store_true",
                        help="Simulate the ascending branch instead of the descending one: start saturated along "
                             "-z (the reversed field direction) and sweep from --field-min-t up to --field-max-t.")
    parser.add_argument("--rotate-z-deg", type=float, default=0.0,
                        help="Then rotate the rod about the z axis through the supercell centre by this many degrees "
                             "(x towards y). Default 0.")
    parser.add_argument("--field-tilt-azimuth-deg", type=float, default=0.0,
                        help="Direction of the field tilt in the x-y plane, in degrees from x towards y. Default 0 "
                             "(tilted towards x, as before).")
    parser.add_argument("--array-n", type=int, nargs="+", default=[1], metavar="K",
                        help="Split the supercell into K x K x K equal blocks (one value) or KX x KY x KZ (three values) "
                             "with one inclusion of --rod-nx x --rod-ny x --rod-nz cells centred in each. With one value, "
                             "K^3 inclusions with the volume fraction of one K times larger. Default 1 (a single "
                             "inclusion, as before).")
    parser.add_argument("--hard-easy-axis-deg", type=float, nargs=2, default=[0.0, 0.0], metavar=("THETA", "PHI"),
                        help="Easy axis of the hard phase: THETA degrees from z, tilted towards PHI degrees from x "
                             "towards y (the convention of the field tilt). Default 0 0 (along z, as before).")
    parser.add_argument("--soft-easy-axis-deg", type=float, nargs=2, default=None, metavar=("THETA", "PHI"),
                        help="Easy axis of the soft phase, as --hard-easy-axis-deg. Default: the same as the hard "
                             "phase. Matters only when --soft-k0 is not 0.")
    parser.add_argument("--cuda", action=argparse.BooleanOptionalAction, default=True, help="Run on GPU via CUDA (--no-cuda for CPU).")
    parser.add_argument("--solver", choices=["explicit", "explicit_ll"], default="explicit",
                        help="'explicit': energy minimizer at each field. 'explicit_ll': Landau-Lifshitz "
                             "time integration over --t-end at each field.")
    parser.add_argument("--cvode", action="store_true")
    parser.add_argument("--no-plot", action="store_true")
    parser.add_argument("--t-end", type=float, default=15e-9, help="Relaxation time per hysteresis step [s] with --solver explicit_ll, where run time scales linearly with it.")
    parser.add_argument("--nt", type=int, default=2, help="Number of time points per hysteresis step.")
    parser.add_argument(
        "--n-macro",
        type=int,
        default=DEFAULT_N_MACRO,
        help="Repetitions of the unit cell on each side along x and y for the demag tensor.",
    )
    parser.add_argument(
        "--no-periodic-xy",
        action="store_true",
        help="Disable in-plane (x,y) periodic boundary conditions and model a single isolated supercell.",
    )
    parser.add_argument("--periodic-z", action="store_true",
                        help="3D PBC: also periodic along z, with --n-macro copies on each side and periodic exchange "
                             "(needs the x,y PBC). The demag tensor for a 20^3 grid with 10 copies takes days to "
                             "compute; use --demag-from with the saved 3D-PBC bilayer tensor.")
    parser.add_argument("--sample-shape", choices=SAMPLE_SHAPES, default="copies",
                        help="Mean demag field. 'copies' (default): that of the block of copies, a flat patch with 2D "
                             "PBC (the film), a cube with 3D PBC (a cube-shaped sample). 'closed-circuit' (3D PBC): "
                             "none, bulk material in a closed circuit. 'film' (2D PBC): an infinite film.")
    parser.add_argument("--a-int", type=float, default=None,
                        help="Exchange stiffness across the faces between a hard and a soft cell [J/m]. Default: the "
                             "harmonic mean of the two A0 values (MagTense's default). E.g. 2e-12 with A0 = 1e-11 is "
                             "Wysocki & Antropov's J_int = 0.2 J_bulk; 0 decouples the phases.")
    parser.add_argument("--demag", choices=DEMAG_METHODS, default="tensor",
                        help="'tensor' (default): the dense demag tensor. 'fft': FFT convolution, which needs no "
                             "tensor file; only with --no-periodic-xy.")
    args = parser.parse_args()

    simulate_hysteresis(
        Lx=args.lx, Ly=args.ly, Lz=args.lz,
        nx=args.nx, ny=args.ny, nz=args.nz,
        rod_nx=args.rod_nx, rod_ny=args.rod_ny, rod_nz=args.rod_nz,
        Ms_hard_t=args.hard_ms_t, K0_hard=args.hard_k0, A0_hard=args.hard_a0,
        Ms_soft_t=args.soft_ms_t, K0_soft=args.soft_k0, A0_soft=args.soft_a0,
        field_min_t=args.field_min_t, field_max_t=args.field_max_t,
        adaptive=args.adaptive, dh_initial_t=args.dh_initial_t, dh_max_t=args.dh_max_t,
        dh_min_t=args.dh_min_t, max_steps=args.max_steps,
        dm_min=args.dm_min, dm_target=args.dm_target, dm_reject=args.dm_reject,
        field_step_t=args.field_step_t,
        output_dir=args.output_dir, cuda=args.cuda, cvode=args.cvode, plotting=not args.no_plot,
        t_end=args.t_end, nt=args.nt,
        periodic_xy=not args.no_periodic_xy,
        n_macro=args.n_macro,
        solver=args.solver,
        name=args.name,
        demag_cache_dir=args.demag_cache_dir,
        demag_from=args.demag_from,
        field_tilt_deg=args.field_tilt_deg,
        rotate_x_deg=args.rotate_x_deg,
        rotate_y_deg=args.rotate_y_deg,
        rotate_z_deg=args.rotate_z_deg,
        shape=args.shape,
        invert=args.invert,
        field_tilt_azimuth_deg=args.field_tilt_azimuth_deg,
        ascending=args.ascending,
        array_n=lattice_counts(args.array_n),
        hard_easy_axis_deg=tuple(args.hard_easy_axis_deg),
        soft_easy_axis_deg=None if args.soft_easy_axis_deg is None else tuple(args.soft_easy_axis_deg),
        periodic_z=args.periodic_z,
        sample_shape=args.sample_shape,
        a_int=args.a_int,
        demag=args.demag,
    )


# The names from when this file was square_rod.py, for the scripts that still use them
build_square_rod_problem = build_problem
run_square_rod_hysteresis = simulate_hysteresis


if __name__ == "__main__":
    main()
