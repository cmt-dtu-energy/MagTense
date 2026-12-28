"""Soft cubes in a hard matrix against hard cubes in a soft matrix, in four orientations, with 2D and 3D PBC.

The companion of sphere_soft_vs_hard: the same supercell, materials, field and boundaries, with a staircase cube of
edge a centred in the 20 nm supercell instead of a sphere. The phases are swapped between the two families, so a soft
cube of edge a has the soft fraction f and the hard cube of the same a the hard fraction f.

Orientations (rotation about x, then y, then z):
- "100":       unrotated, faces normal to x, y, z (a cube face towards the easy axis and the field)
- "100_rz45":  45 deg about z: the same face up, turned in the plane, so the neighbours face its edges
- "110":       45 deg about x: a face diagonal [110] along z (an edge on top)
- "111":       a body diagonal [111] along z (a corner on top), as in cube_diag_z_sweep

Edges 4 to 18 nm; the rotated cubes only while they stay clear of the supercell faces (their extent grows by up to
sqrt(3)), so the inclusion is always one isolated cube per supercell. Unlike the spheres, the two families overlap in
composition (soft cubes up to 72.9 % soft, hard cubes from 27.1 % soft), so they also compare at equal soft fraction.

- 2D PBC: the film of the earlier sweeps (20 nm thick, 10 layers of copies in x and y), its mean demag field included.
- 3D PBC: periodic along x, y and z (10 copies on each side), mean demag field removed (closed circuit): the material's
  own loop.

Field 0.1 deg from z towards 22.5 deg, +14 -> -14 T, the same as sphere_soft_vs_hard (some earlier cube sweeps used
azimuth 0, 45 or 90 deg, so only some of them are repeated here).
"""
import math

from pipeline.config import RunConfig

NAME = "cube_soft_vs_hard"

ORIENTATIONS = {
    "100": ((0.0, 0.0, 0.0), (4, 6, 8, 10, 12, 14, 16, 18)),
    "100_rz45": ((0.0, 0.0, 45.0), (4, 6, 8, 10, 12, 14)),
    "110": ((45.0, 0.0, 0.0), (4, 6, 8, 10, 12, 14)),
    "111": ((45.0, -math.degrees(math.atan(1 / math.sqrt(2))), 0.0), (4, 6, 8, 10)),
}
# Largest edges: 18 nm unrotated (2 nm between neighbours); 14 nm rotated by 45 deg (extent 18 nm); 10 nm with [111]
# along z (extent 16 nm; at 12 nm the 20.8 nm body diagonal spans the whole supercell along z, so the cube would
# touch its images in 3D and reach the free surfaces of the film in 2D).
BOUNDARIES = {"3D": dict(periodic="xyz", sample_shape="closed-circuit"),   # the new runs first
              "2D": dict(periodic="xy", sample_shape="copies")}

RUNS = [RunConfig(shape="box", size=a, rotate_deg=rot, invert=hard, **settings,
                  tags={"inclusion": "hard" if hard else "soft", "pbc": pbc, "orientation": orient, "edge_nm": a})
        for pbc, settings in BOUNDARIES.items()
        for orient, (rot, edges) in ORIENTATIONS.items()
        for hard in (False, True) for a in edges]
