"""Soft spheres in a hard matrix against hard spheres in a soft matrix, with 2D and 3D periodic boundaries.

The same staircase spheres (diameter 4 to 18 nm, centred in the 20 nm supercell) with the phases swapped, so a soft
sphere of diameter d has the soft fraction f and the hard sphere of the same d the hard fraction f.

- 2D PBC: the film of the earlier sweeps (20 nm thick, 10 layers of copies in x and y), the mean demag field of the
  film included ("copies"). These repeat sphere_size_sweep and hard_sphere_size_sweep with the same settings.
- 3D PBC: periodic along x, y and z (10 copies on each side), with the mean demag field removed ("closed-circuit"):
  bulk composite in a closed magnetic circuit, so the applied field is the internal field and the loop is the
  material's own.

Field 0.1 deg from z towards 22.5 deg (in none of the mirror planes of the staircase sphere), +14 -> -14 T.
2 nm is left out (on the grid it is the 2 x 2 x 2 cube); from 20 nm the sphere touches its neighbours.
"""
from pipeline.config import RunConfig

NAME = "sphere_soft_vs_hard"

DIAMETERS = (4, 6, 8, 10, 12, 14, 16, 18)
BOUNDARIES = {"3D": dict(periodic="xyz", sample_shape="closed-circuit"),   # the new runs first
              "2D": dict(periodic="xy", sample_shape="copies")}

RUNS = [RunConfig(shape="ellipsoid", size=d, invert=hard, **settings,
                  tags={"inclusion": "hard" if hard else "soft", "pbc": pbc, "diameter_nm": d})
        for pbc, settings in BOUNDARIES.items() for hard in (False, True) for d in DIAMETERS]
