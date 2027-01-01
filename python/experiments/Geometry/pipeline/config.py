"""Run configurations for microstructure_hysteresis.py campaigns.

A RunConfig is one hysteresis run: the inclusion geometry, the field and the materials. Every field has the default
of the recent sweeps, so a campaign only states what it varies. RunConfig.cli_args() gives the
microstructure_hysteresis.py command line, without the output folder, name and demag cache folder, which the queue
sets.
"""
from __future__ import annotations

import hashlib
import json
from dataclasses import asdict, dataclass, field, fields
from pathlib import Path

GRAIN = Path(__file__).resolve().parents[1]
RESULTS = GRAIN / "results"
SIMULATION = GRAIN / "microstructure_hysteresis.py"

# Saved demag tensors that runs are made from by rescaling each cell's Ms (microstructure_hysteresis.py
# --demag-from). A tensor depends only on the grid and the periodic copies, so every geometry on its grid costs
# seconds instead of hours (or days).
# Key: (nx, ny, nz, cell size [nm], n_macro, periodic). film_N: the sample's mean demag factor along z with
# sample_shape "copies", used for the corrected (BH)max; None where it is not known.
BASE_TENSORS = {
    (20, 20, 20, 1.0, 10, "xy"): dict(
        path=RESULTS / "rt_test" / "demag_cache" / "demag_197f80a7ff933618.bin",
        film_N=1.4358 / 1.5,
        note="2D PBC film, 10 layers of copies (the bilayer tensor; all the inclusion sweeps)"),
    (20, 20, 20, 1.0, 10, "xyz"): dict(
        path=RESULTS / "3dpbc test" / "demag_cache" / "demag_7629ca1f3048db5b.bin",
        film_N=1 / 3,   # the 21^3 copies form a cube
        note="3D PBC, 10 copies on each side along x, y and z (the 3D bilayer tensor, about 90 h to compute)"),
    (30, 30, 30, 1.0, 0, "none"): dict(
        path=RESULTS / "nopbc30_base_tensor" / "demag_05994043c757bc5c.bin",
        film_N=None,
        note="isolated 30 nm cube, no PBC (17.5 GB, hours per run)"),
}

SHAPES = ("box", "ellipsoid", "pyramid", "octahedron")
PERIODIC = ("xy", "xyz", "none")
DEMAG = ("tensor", "fft")   # microstructure_hysteresis.py --demag
# Which sample shapes each periodicity allows (microstructure_hysteresis.py --sample-shape)
SAMPLE_SHAPES = {"xy": ("copies", "film"), "xyz": ("copies", "closed-circuit"), "none": ("copies",)}
_SHORT = {"box": "box", "ellipsoid": "ell", "pyramid": "pyr", "octahedron": "octa"}


def sample_demag_factor(base: dict | None, sample_shape: str):
    """Mean demag factor along z of the sample: the tensor's own with "copies", 0 in a closed circuit, 1 for an
    infinite film; None if unknown."""
    if sample_shape == "closed-circuit":
        return 0.0
    if sample_shape == "film":
        return 1.0
    return base["film_N"] if base else None


def _triple(v, what):
    t = tuple(v) if isinstance(v, (tuple, list)) else (v, v, v)
    if len(t) != 3:
        raise ValueError(f"{what} must be one value or three, got {v!r}")
    return t


@dataclass(frozen=True)
class RunConfig:
    # Geometry
    shape: str = "box"
    size: tuple = (8, 8, 8)            # inclusion size in cells: one int or (x, y, z)
    lattice: tuple = (1, 1, 1)         # inclusions per supercell along x, y, z: one int or three (--array-n)
    invert: bool = False               # True: the inclusions are hard and the matrix soft
    rotate_deg: tuple = (0.0, 0.0, 0.0)   # about x, then y, then z
    # Field: 0.1 deg from z towards 22.5 deg from x, which lies in none of the mirror planes of the shapes used here
    tilt_deg: float = 0.1
    azimuth_deg: float = 22.5
    field_max_t: float = 14.0
    field_min_t: float = -14.0
    ascending: bool = False
    # Grid and solver
    grid: tuple = (20, 20, 20)
    cell_nm: float = 1.0
    n_macro: int = 10
    periodic: str = "xy"               # "xy": 2D PBC film; "xyz": 3D PBC; "none": isolated supercell
    # Mean demag field: "copies" (that of the block of copies: the film for 2D PBC, a cube-shaped sample for 3D PBC),
    # "closed-circuit" (3D PBC: none, bulk material in a closed circuit), "film" (2D PBC: an infinite film)
    sample_shape: str = "copies"
    solver: str = "explicit"
    # Demag field: "tensor" (rescaled from a saved tensor in BASE_TENSORS) or "fft" (FFT convolution: no saved tensor,
    # so any grid and cell size, but only with periodic "none")
    demag: str = "tensor"
    # Materials
    hard_ms_t: float = 1.0
    hard_k0: float = 5e6
    hard_a0: float = 1e-11
    soft_ms_t: float = 2.0
    soft_k0: float = 0.0
    soft_a0: float = 1e-11
    # Easy axes: (angle from z, azimuth from x towards y) [deg], the convention of the field tilt.
    # soft_easy_axis_deg None: the same as the hard phase (it matters only when soft_k0 is not 0).
    hard_easy_axis_deg: tuple = (0.0, 0.0)
    soft_easy_axis_deg: tuple | None = None
    # Anything else microstructure_hysteresis.py takes, e.g. ("--dh-max-t", "0.1")
    extra_args: tuple = ()
    # Run name (default: made from the settings) and free labels for the analysis, e.g. {"group": "21.6 %"}
    name: str | None = None
    tags: dict = field(default_factory=dict, compare=False, hash=False)

    def __post_init__(self):
        object.__setattr__(self, "size", tuple(int(v) for v in _triple(self.size, "size")))
        object.__setattr__(self, "lattice", tuple(int(v) for v in _triple(self.lattice, "lattice")))
        object.__setattr__(self, "rotate_deg", tuple(float(v) for v in _triple(self.rotate_deg, "rotate_deg")))
        object.__setattr__(self, "grid", tuple(int(v) for v in _triple(self.grid, "grid")))
        object.__setattr__(self, "extra_args", tuple(str(a) for a in self.extra_args))
        hard_ea = tuple(float(v) for v in self.hard_easy_axis_deg)
        soft_ea = hard_ea if self.soft_easy_axis_deg is None else tuple(float(v) for v in self.soft_easy_axis_deg)
        if len(hard_ea) != 2 or len(soft_ea) != 2:
            raise ValueError("an easy axis is (angle from z, azimuth from x) in degrees")
        object.__setattr__(self, "hard_easy_axis_deg", hard_ea)
        object.__setattr__(self, "soft_easy_axis_deg", soft_ea)   # resolved, so equal runs compare equal
        if self.shape not in SHAPES:
            raise ValueError(f"shape must be one of {SHAPES}, got {self.shape!r}")
        if self.periodic not in PERIODIC:
            raise ValueError(f"periodic must be one of {PERIODIC}, got {self.periodic!r}")
        if self.sample_shape not in SAMPLE_SHAPES[self.periodic]:
            raise ValueError(f"periodic {self.periodic!r} allows sample_shape {SAMPLE_SHAPES[self.periodic]}, "
                             f"got {self.sample_shape!r}")
        if self.demag not in DEMAG:
            raise ValueError(f"demag must be one of {DEMAG}, got {self.demag!r}")
        if self.demag == "fft" and self.periodic != "none":
            raise ValueError("demag 'fft' does not support periodic copies; use it with periodic 'none'")
        if self.name is None:
            object.__setattr__(self, "name", self.auto_name())

    # ---- identity -------------------------------------------------------------------------------------------
    def tensor_key(self):
        return (*self.grid, float(self.cell_nm), self.n_macro if self.periodic != "none" else 0, self.periodic)

    def base_tensor(self):
        """The saved tensor the run is made from; None if there is none for this grid or the run uses the FFT."""
        return None if self.demag == "fft" else BASE_TENSORS.get(self.tensor_key())

    def film_n(self):
        """Mean demag factor along z of the sample, for the corrected (BH)max; None if unknown."""
        return sample_demag_factor(self.base_tensor(), self.sample_shape)

    def physics(self) -> dict:
        """Everything that determines the result (not the name or the tags)."""
        d = asdict(self)
        d.pop("name"), d.pop("tags")
        return d

    @staticmethod
    def with_defaults(saved_physics: dict) -> dict:
        """A physics dict saved before a setting existed, completed with that setting's default (as JSON)."""
        default = json.loads(json.dumps(RunConfig(name="_").physics()))
        return {**default, **saved_physics}

    def uniform(self) -> str | None:
        """"hard" or "soft" if the run is deliberately one phase, else None: a box that fills the whole supercell
        (size = grid, no lattice, no rotation), hard with invert. The planner refuses any other all-one-phase mask."""
        if (self.shape == "box" and self.size == self.grid and self.lattice == (1, 1, 1)
                and self.rotate_deg == (0.0, 0.0, 0.0)):
            return "hard" if self.invert else "soft"
        return None

    def auto_name(self) -> str:
        sx, sy, sz = self.size
        equal = sx == sy == sz
        base = {"box": "cube" if equal else "box", "ellipsoid": "sphere" if equal else "ell"}.get(
            self.shape, _SHORT[self.shape])
        parts = [("hard" if self.invert else "") + base, f"s{sx}" if equal else f"s{sx}x{sy}x{sz}"]
        if self.uniform():
            parts = [f"{self.uniform()}only"]   # e.g. hardonly_pbc3d_cc: no inclusion at all
        kx, ky, kz = self.lattice
        if (kx, ky, kz) != (1, 1, 1):
            parts.append(f"k{kx}" if kx == ky == kz else f"k{kx}x{ky}x{kz}")
        for axis, angle in zip("xyz", self.rotate_deg):
            if angle:
                parts.append(f"r{axis}{angle:g}")
        def axis(prefix, th, ph):
            return f"{prefix}{th:g}" + (f"p{ph:g}" if ph else "")

        if self.hard_easy_axis_deg != (0.0, 0.0):
            parts.append(axis("ea", *self.hard_easy_axis_deg))
        if self.soft_easy_axis_deg != self.hard_easy_axis_deg:
            parts.append(axis("softea", *self.soft_easy_axis_deg))
        if self.ascending:
            parts.append("asc")
        parts += {"xy": [], "xyz": ["pbc3d"], "none": ["nopbc"]}[self.periodic]
        parts += {"copies": [], "closed-circuit": ["cc"], "film": ["inffilm"]}[self.sample_shape]
        parts += {"tensor": [], "fft": ["fft"]}[self.demag]
        # Settings that differ from the defaults but are not in the name above: a short hash keeps names unique
        default = RunConfig(name="_").physics()
        named = {"shape", "size", "lattice", "invert", "rotate_deg", "ascending", "hard_easy_axis_deg",
                 "soft_easy_axis_deg", "periodic", "sample_shape", "demag"}
        other = {k: v for k, v in self.physics().items() if k not in named and v != default[k]}
        if other:
            if set(other) <= {"tilt_deg", "azimuth_deg"}:
                parts.append(f"t{self.tilt_deg:g}a{self.azimuth_deg:g}")
            else:
                parts.append("h" + hashlib.sha1(json.dumps(other, sort_keys=True).encode()).hexdigest()[:6])
        return "_".join(parts)

    # ---- command line ---------------------------------------------------------------------------------------
    def cli_args(self) -> list[str]:
        nx, ny, nz = self.grid
        c = self.cell_nm * 1e-9
        a = ["--shape", self.shape,
             "--rod-nx", str(self.size[0]), "--rod-ny", str(self.size[1]), "--rod-nz", str(self.size[2]),
             "--array-n", *map(str, self.lattice),
             "--nx", str(nx), "--ny", str(ny), "--nz", str(nz),
             "--lx", repr(nx * c), "--ly", repr(ny * c), "--lz", repr(nz * c),
             "--field-tilt-deg", repr(self.tilt_deg), "--field-tilt-azimuth-deg", repr(self.azimuth_deg),
             "--field-max-t", repr(self.field_max_t), "--field-min-t", repr(self.field_min_t),
             "--solver", self.solver, "--adaptive",
             "--hard-ms-t", repr(self.hard_ms_t), "--hard-k0", repr(self.hard_k0), "--hard-a0", repr(self.hard_a0),
             "--soft-ms-t", repr(self.soft_ms_t), "--soft-k0", repr(self.soft_k0), "--soft-a0", repr(self.soft_a0)]
        a += ["--no-periodic-xy"] if self.periodic == "none" else ["--n-macro", str(self.n_macro)]
        if self.periodic == "xyz":
            a.append("--periodic-z")
        if self.sample_shape != "copies":
            a += ["--sample-shape", self.sample_shape]
        for axis, angle in zip("xyz", self.rotate_deg):
            if angle:
                a += [f"--rotate-{axis}-deg", repr(angle)]
        if self.hard_easy_axis_deg != (0.0, 0.0) or self.soft_easy_axis_deg != self.hard_easy_axis_deg:
            a += ["--hard-easy-axis-deg", *map(repr, self.hard_easy_axis_deg),
                  "--soft-easy-axis-deg", *map(repr, self.soft_easy_axis_deg)]
        if self.invert:
            a.append("--invert")
        if self.ascending:
            a.append("--ascending")
        if self.demag != "tensor":
            a += ["--demag", self.demag]
        base = self.base_tensor()
        if base is not None:
            a += ["--demag-from", str(base["path"])]
        return a + list(self.extra_args)

    def mask_kwargs(self) -> dict:
        """Arguments of microstructure_hysteresis.inclusion_mask for this run."""
        nx, ny, nz = self.grid
        c = self.cell_nm * 1e-9
        return dict(Lx=nx * c, Ly=ny * c, Lz=nz * c, nx=nx, ny=ny, nz=nz,
                    rod_nx=self.size[0], rod_ny=self.size[1], rod_nz=self.size[2],
                    rotate_x_deg=self.rotate_deg[0], rotate_y_deg=self.rotate_deg[1], rotate_z_deg=self.rotate_deg[2],
                    shape=self.shape, invert=self.invert, array_n=self.lattice)


def config_columns() -> list[str]:
    return [f.name for f in fields(RunConfig) if f.name not in ("name", "tags")]
