"""Demag tensor cache and sample shape for microstructure_hysteresis.py.

Moved unchanged from Bilayer_grain_pbc.py (now in archive/), so the pipeline depends only on the public
magtense package. The cache file names are computed exactly as before, so existing caches stay valid.
"""
from __future__ import annotations

import hashlib
import json
import os
from pathlib import Path

import magtense
import numpy as np


def demag_tensor_file(cache_dir: Path, n_cell: int, setup: dict) -> Path:
    """Path of the cached demag tensor for this setup, ready to pass as MicromagProblem(filename=...).

    MagTense loads the tensor from that file if it exists, and otherwise computes it and writes it
    there. The stored tensor is already multiplied by each cell's Ms and nothing checks that it
    matches the problem, so the file name is a fingerprint of everything that determines it: the
    `setup` dict (grid, PBC copies, per-cell Ms, ...) and the compiled MagTense module, so a rebuilt
    MagTense never reuses a tensor from the old build. A JSON file next to it lists the setup.
    """
    library = next(Path(magtense.__file__).parent.joinpath("lib").glob("magtensesource*"), None)
    if library is not None:
        stat = library.stat()
        setup = {**setup, "magtense_library": f"{library.name} {stat.st_size} {stat.st_mtime_ns}"}
    key = hashlib.sha256(json.dumps(setup, sort_keys=True).encode()).hexdigest()[:16]

    cache_dir = cache_dir.resolve()
    cache_dir.mkdir(parents=True, exist_ok=True)
    path = cache_dir / f"demag_{key}.bin"
    if len(str(path)) > 250:   # the Fortran side holds the file name in 256 characters
        raise ValueError(f"Demag tensor cache path is too long for MagTense: {path}")

    # Six single-precision (4-byte) n x n matrices. A file of another size is left over from a
    # run that stopped while writing it; delete it so the tensor is computed again.
    expected = 6 * n_cell * n_cell * 4
    if path.exists() and path.stat().st_size != expected:
        print(f"  demag tensor cache {path.name} has the wrong size, recomputing it")
        path.unlink()
    if path.exists():
        print(f"  demag tensor: loading from {path}")
    else:
        print(f"  demag tensor: computing, and saving to {path} ({expected / 1e9:.2f} GB)")
        path.with_suffix(".json").write_text(json.dumps(setup, indent=1, sort_keys=True))
    return path


SAMPLE_SHAPES = ("copies", "film", "closed-circuit")
FILM_ASPECT = 1e4    # in-plane size of the "film" prism relative to the block of copies
TINY_SAMPLE = 1e-15  # side of the "closed-circuit" prism [m]; its field at the cell centres is negligible


def sample_shape_prism(sample_shape: str, patch: list[float], periodic_z: bool) -> list[float]:
    """sampleShape for MagTense: the prism whose mean demag field replaces the one of `patch`.

    MagTense adds (N_sample - N_macro) <M> to the demag field at each cell, where N_macro is the
    tensor of the block of supercell copies (macroShape = patch) and N_sample the one of sampleShape,
    both centred on the supercell.
      copies:         sampleShape = patch, no correction.
      film:           a prism with the same thickness but FILM_ASPECT times wider: an infinite film
                      (N_zz -> 1), instead of the finite patch of copies (2D PBC only).
      closed-circuit: a vanishingly small prism, so N_sample ~ 0 at every cell centre and the mean
                      field of the cube of copies is removed altogether (3D PBC only).
    """
    if sample_shape not in SAMPLE_SHAPES:
        raise ValueError(f"sample_shape must be one of {SAMPLE_SHAPES}, not {sample_shape!r}")
    if sample_shape == "film":
        if periodic_z:
            raise ValueError("sample_shape='film' is for 2D PBC; with periodic_z use 'copies' or 'closed-circuit'.")
        return [FILM_ASPECT * patch[0], FILM_ASPECT * patch[1], patch[2]]
    if sample_shape == "closed-circuit":
        if not periodic_z:
            raise ValueError("sample_shape='closed-circuit' is for 3D PBC (periodic_z).")
        return [TINY_SAMPLE] * 3
    return list(patch)


# Keys of the demag tensor setup that describe the geometry; they must agree for a tensor to be rescaled.
# periodic_z is in the setup only when set (absent = 2D), so a 2D tensor is never rescaled into a 3D one or back.
GEOMETRY_KEYS = ("grid_type", "n", "L", "useavgn", "periodic_xy", "periodic_z", "n_macro", "cell_centers",
                 "cell_extents")
ROWS_PER_CHUNK = 256


def rescale_demag_tensor(source: Path, target: Path, setup: dict, Ms_cells: np.ndarray, centers: np.ndarray) -> None:
    """Write the demag tensor for `setup` by rescaling a saved bilayer tensor of the same geometry.

    MagTense stores the tensor multiplied by each cell's Ms. Read as numpy shape (6, n, n), the Ms of cell i
    multiplies [:, i, :] (checked against tensors MagTense computed itself; see
    'convert demag-tensors/what_we_learned.txt'). So the tensor for another distribution of Ms over the same
    cells is the saved one with [:, i, :] scaled by Ms_new(i) / Ms_old(i). With the factors 1, 2 and 1/2 of a
    1 T / 2 T bilayer that is rearranged (rod, other layer thickness), the result is bit-identical
    to what MagTense would compute.
    """
    info = json.loads(source.with_suffix(".json").read_text())
    info.pop("magtense_library", None)
    differ = [k for k in GEOMETRY_KEYS if info.get(k) != setup.get(k)]
    if differ:
        raise SystemExit(f"{source.name} has another geometry ({', '.join(differ)} differ); it cannot be rescaled.")
    # The source must be a Bilayer_grain_pbc.py tensor: hard cells are those with z < 0
    old_hard = centers[:, 2] < 0.0
    if hashlib.sha256(np.packbits(old_hard).tobytes()).hexdigest() != info["hard_cells"]:
        raise SystemExit(f"{source.name} is not a bilayer tensor (hard = lower half); it cannot be rescaled.")
    Ms_old = np.where(old_hard, info["Ms_hard"], info["Ms_soft"])
    if np.any((Ms_old == 0) & (Ms_cells != 0)):
        raise SystemExit("A cell with Ms = 0 in the source tensor cannot be given a non-zero Ms.")
    factor = np.divide(Ms_cells, Ms_old, out=np.zeros_like(Ms_cells), where=Ms_old != 0).astype(np.float32)

    n = len(Ms_cells)
    if source.stat().st_size != 6 * n * n * 4:
        raise SystemExit(f"{source.name} has the wrong size; it may be incomplete.")
    src = np.memmap(source, dtype=np.float32, mode="r", shape=(6, n, n))
    partial = target.with_name(target.stem + ".partial.bin")
    dst = np.memmap(partial, dtype=np.float32, mode="w+", shape=(6, n, n))
    for start in range(0, n, ROWS_PER_CHUNK):
        stop = min(start + ROWS_PER_CHUNK, n)
        dst[:, start:stop, :] = src[:, start:stop, :] * factor[None, start:stop, None]
    dst.flush()
    del dst, src
    os.replace(partial, target)
