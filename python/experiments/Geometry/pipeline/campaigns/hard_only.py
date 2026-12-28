"""Reference: the hard phase alone, no inclusion, for sphere_soft_vs_hard and cube_soft_vs_hard.

A hard box that fills the whole 20 nm supercell (size = grid, invert), so every cell is hard: mu0 Ms = 1 T,
K = 5 MJ/m^3 (easy axis z), A = 10 pJ/m. The same field (0.1 deg from z towards 22.5 deg, +14 -> -14 T) and the same
two boundaries as those campaigns: 3D PBC in a closed circuit (the material's own loop; close to Stoner-Wohlfarth,
mu0 Hc ~ 2K/Ms = 12.6 T) and the 2D film with its mean demag field.
"""
from pipeline.config import RunConfig

NAME = "hard_only"

RUNS = [RunConfig(shape="box", size=20, invert=True, periodic="xyz", sample_shape="closed-circuit",
                  tags={"inclusion": "none", "pbc": "3D"}),
        RunConfig(shape="box", size=20, invert=True, periodic="xy", sample_shape="copies",
                  tags={"inclusion": "none", "pbc": "2D"})]
