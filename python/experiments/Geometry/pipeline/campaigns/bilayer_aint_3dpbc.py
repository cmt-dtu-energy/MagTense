"""Bilayers with a weakened hard/soft interface exchange, 3D PBC (closed circuit).

The bilayers of layers_3dpbc (one soft and one hard layer per 20 nm supercell, so with 3D PBC an infinite stack with
two hard/soft interfaces per period) with the exchange stiffness across the hard/soft faces set to
A_int = r * A0 (microstructure_hysteresis.py --a-int; MagTense's set_interface_exchange). r = 1 is the default
coupling (the harmonic mean of the equal A0 values) and reproduces layers_3dpbc; r = 0 decouples the phases.
A_int = r * A0 corresponds to Wysocki & Antropov's J_int = r * J_bulk. Both interfaces of the period get A_int.

Materials: the defaults (hard 1 T, 5 MJ/m^3, 10 pJ/m; soft 2 T, K = 0, 10 pJ/m). Field 0.1 deg from z, +-14 T.
- Soft/hard thickness 10/10 nm (50 % soft) and 4/16 nm (20 % soft, strongly exchange hardened at r = 1).
- Interface normal z (across the field, charged interfaces) and x (along the field, no interface charge).
"""
from pipeline.config import RunConfig

NAME = "bilayer_aint_3dpbc"

GRID = 20
A0 = 1e-11
RATIOS = (1.0, 0.5, 0.2, 0.1, 0.05, 0.02, 0.0)   # A_int / A0
BILAYERS = ((10, 10), (4, 16))                     # (soft, hard) thickness [nm]
NORMALS = {"z": 2, "x": 0}                         # interface normal -> axis index


def bilayer(normal, soft, hard, r):
    size = [GRID] * 3
    size[NORMALS[normal]] = soft
    return RunConfig(shape="box", size=tuple(size), periodic="xyz", sample_shape="closed-circuit",
                     extra_args=("--a-int", f"{r * A0:g}"),
                     name=f"bilayer_n{normal}_s{soft}_h{hard}_r{r:g}",
                     tags={"normal": normal, "soft_nm": soft, "hard_nm": hard, "a_int_ratio": r,
                           "a_int": r * A0})


RUNS = [bilayer(n, s, h, r) for s, h in BILAYERS for n in NORMALS for r in RATIOS]
