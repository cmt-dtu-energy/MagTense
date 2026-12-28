"""Setup check for a new computer: one run on each saved PBC tensor (2D and 3D).

Run it after building MagTense and copying the base tensors (see SETUP.md), then compare
results/campaigns/setup_check/metrics.csv with pipeline/setup_check_reference.csv (made with the
develop build of 2026-12-27 on the RTX 3090). H_c, H_nuc, M_r and BH_max should agree to about 1e-3 or better.
The campaign folder is not tracked in git.
"""
from pipeline.config import RunConfig

NAME = "setup_check"

RUNS = [
    RunConfig(shape="ellipsoid", size=9, tags={"check": "2D PBC tensor"}),
    RunConfig(shape="ellipsoid", size=9, periodic="xyz", tags={"check": "3D PBC tensor"}),
]
