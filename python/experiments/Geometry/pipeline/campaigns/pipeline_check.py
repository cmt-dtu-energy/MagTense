"""Pipeline check: three runs that repeat existing ones (their metrics must agree with the originals), and two of the
uneven lattices that microstructure_hysteresis.py --array-n KX KY KZ now allows."""
from pipeline.config import RunConfig

NAME = "pipeline_check"

RUNS = [
    # Repeats: same settings as the original runs (the cube sweeps tilted the field towards x, azimuth 0)
    RunConfig(shape="box", size=4, lattice=2, azimuth_deg=0.0, tags={"repeats": "cube_array_sweep/cubes_k2_a4"}),
    RunConfig(shape="box", size=8, azimuth_deg=0.0, tags={"repeats": "cube_size_sweep_tilt0.1deg/cube_w8"}),
    RunConfig(shape="ellipsoid", size=9, tags={"repeats": "sphere_array_sweep/sphere_d9"}),
    # New: 4 cubes of 4 nm in one layer (2 x 2 x 1), and 2 stacked through the thickness (1 x 1 x 2)
    RunConfig(shape="box", size=4, lattice=(2, 2, 1), azimuth_deg=0.0),
    RunConfig(shape="box", size=4, lattice=(1, 1, 2), azimuth_deg=0.0),
]
