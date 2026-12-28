"""Hard square rods in a soft matrix in the 2D PBC film: the counterpart of ../rod_width_sweep (soft rods).

One square rod of width w per 20 nm supercell, along z (the hard easy axis and the field), running through the whole
film thickness like the soft rods of rod_width_sweep. 2D PBC film (periodic in x and y, 10 layers of copies), as in
the 2D cubes of cube_soft_vs_hard. Materials: the defaults (hard 1 T, 5 MJ/m^3, 10 pJ/m; soft 2 T, K = 0, 10 pJ/m).

Field: the pipeline defaults, 0.1 deg from z and +-14 T, as for the 2D hard cubes. rod_width_sweep was run at 0 deg and
+-12 T; the cube size sweep at both tilts agrees within 1 %.

Widths 2-18 nm in steps of 2 (soft fraction 1 - w^2/400: 99-19 %), the widths of rod_width_sweep. The 3D rods (soft
and hard, along z and x) are in rods_3dpbc.
"""
from pipeline.config import RunConfig

NAME = "rods_2dpbc"

GRID = 20
WIDTHS = (2, 4, 6, 8, 10, 12, 14, 16, 18)

RUNS = [RunConfig(shape="box", size=(w, w, GRID), invert=True, name=f"hardrod_z_w{w}",
                  tags={"axis": "z", "width_nm": w, "inclusion": "hard"})
        for w in WIDTHS]
