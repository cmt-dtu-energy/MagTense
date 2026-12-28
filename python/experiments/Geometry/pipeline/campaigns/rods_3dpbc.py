"""Square rods with 3D PBC: the rod counterpart of layers_3dpbc and the 3D cubes of cube_soft_vs_hard.

One square rod of width w per 20 nm supercell, running through the whole supercell, so with 3D PBC it is an infinite
rod. 3D PBC with the mean demag field removed (the material in a closed circuit), as in the other 3D campaigns.
Materials: the defaults (hard 1 T, 5 MJ/m^3, 10 pJ/m; soft 2 T, K = 0, 10 pJ/m). Field 0.1 deg from z.

- Soft rods in a hard matrix and hard rods in a soft matrix (invert).
- Rod axis "z": along the hard easy axis and the field (the 3D version of ../rod_width_sweep, which is a 2D film at
  0 deg tilt). Rod axis "x": across them. Along z the side faces contain M and carry no magnetic charge; along x two
  side faces lie across M and do, so the two orientations separate exchange from magnetostatics, like the layer
  normals x and z in layers_3dpbc.

Widths 2-18 nm in steps of 2 (soft fraction w^2/400: 1-81 %), the widths of ../rod_width_sweep.
"""
from pipeline.config import RunConfig

NAME = "rods_3dpbc"

GRID = 20
WIDTHS = (2, 4, 6, 8, 10, 12, 14, 16, 18)
AXES = {"z": 2, "x": 0}   # rod axis -> axis index


def rod(axis, w, invert):
    size = [w] * 3
    size[AXES[axis]] = GRID
    kind = "hard" if invert else "soft"
    return RunConfig(shape="box", size=tuple(size), invert=invert, periodic="xyz", sample_shape="closed-circuit",
                     name=f"{'hard' if invert else ''}rod_{axis}_w{w}",
                     tags={"axis": axis, "width_nm": w, "inclusion": kind})


RUNS = [rod(a, w, inv) for inv in (False, True) for a in AXES for w in WIDTHS]
