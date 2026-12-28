"""Check of the easy-axis option: the 8 nm soft cube with the hard phase's easy axis tilted 30 deg and 90 deg from z
(the field stays along z). At 90 deg the field is along the hard axis: a loop with almost no hysteresis is expected.
The run with the easy axis along z is cube_s8 in the earlier sweeps."""
from pipeline.config import RunConfig

NAME = "easy_axis_check"

RUNS = [RunConfig(shape="box", size=8, hard_easy_axis_deg=(theta, 0.0), tags={"ea_theta": theta})
        for theta in (30.0, 90.0)]
