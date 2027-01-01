"""Soft spheres in a hard matrix, 2D PBC film: every diameter from 4 to 18 nm.

One staircase sphere centred in the 20 nm supercell. The even diameters repeat the soft 2D runs of sphere_soft_vs_hard
with the same settings; the odd ones fill the gaps between them. All are run on one computer (the DTU workstation), so
neighbouring diameters compare directly.

Materials: the defaults (hard 1 T, 5 MJ/m^3, 10 pJ/m; soft 2 T, K = 0, 10 pJ/m). 2D PBC: the 20 nm film with 10 layers
of copies in x and y, its mean demag field included. Field 0.1 deg from z towards 22.5 deg, +14 -> -14 T.
"""
from pipeline.config import RunConfig

NAME = "soft_spheres_2dpbc"

RUNS = [RunConfig(shape="ellipsoid", size=d, periodic="xy", sample_shape="copies",
                  tags={"inclusion": "soft", "pbc": "2D", "diameter_nm": d})
        for d in range(4, 19)]
