"""Hard/soft multilayers with 3D PBC: a simplified model of a grain boundary between hard grains.

An infinite stack of alternating hard and soft layers. Each layer fills the supercell in two directions and is periodic
along all three (3D PBC, mean demag field removed: the material in a closed circuit, as in the inclusion campaigns).
Materials: the defaults (hard 1 T, 5 MJ/m^3, 10 pJ/m; soft 2 T, K = 0, 10 pJ/m); layers_3dpbc_ndfeb has the NdFeB pair.

Layer normal, relative to the hard easy axis (z) and the field (0.1 deg from z):
- "z": the interfaces lie across the easy axis (a boundary on the basal plane of the grain). M along z crosses the
  interfaces, so a difference in Ms puts magnetic charge on them.
- "x": the interfaces contain the easy axis (a boundary along the side of the grain). No interface charge.

Thicknesses: the stacking period (hard + soft) must divide the 20 nm supercell; with more than one period per supercell
(the lattice option) the soft layer is centred in each block, so it must have the parity of the period. With one period
the position of the layer does not matter (3D PBC), so odd thicknesses are fine (the code shifts the layer half a cell).
The stacks give the soft fractions 20, 40, 60 and 80 % at two or three periods each (and 50 % at 4 and 20 nm), so the
thickness effect at fixed composition is separate from the composition effect.
"""
from pipeline.config import RunConfig

NAME = "layers_3dpbc"

GRID = 20
# (period, soft thickness) in nm; hard thickness = period - soft
STACKS = ([(20, s) for s in (1, 2, 3, 4, 6, 8, 10, 12, 14, 16, 18)]
          + [(10, s) for s in (2, 4, 6, 8)]
          + [(5, 1), (5, 3), (4, 2)])
NORMALS = {"z": 2, "x": 0}   # layer normal -> axis index


def layer(normal, period, soft):
    axis = NORMALS[normal]
    size, lattice = [GRID] * 3, [1] * 3
    size[axis], lattice[axis] = soft, GRID // period
    return RunConfig(shape="box", size=tuple(size), lattice=tuple(lattice), periodic="xyz",
                     sample_shape="closed-circuit", name=f"layers_n{normal}_s{soft}_h{period - soft}",
                     tags={"normal": normal, "soft_nm": soft, "hard_nm": period - soft, "period_nm": period})


RUNS = [layer(n, p, s) for n in NORMALS for p, s in STACKS]
