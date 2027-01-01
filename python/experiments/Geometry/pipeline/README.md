# Campaign pipeline for `microstructure_hysteresis.py`

Three steps: **plan** (check every run), **run** (resumable GPU queue), **collect** (one metrics table).

`microstructure_hysteresis.py` was called `square_rod.py` until December 2026. `square_rod.py` is no longer in the
repository, so the earlier sweeps' run scripts that call it no longer run; their results and notebooks are kept.

Setting up another computer: see [`../SETUP.md`](../SETUP.md).

## 1. Write a campaign

A campaign is a Python file in `campaigns/` that defines `NAME` (its folder, `results/campaigns/<NAME>`) and `RUNS`, a
list of `RunConfig`. Every field has the default of the recent sweeps, so a run only states what it varies:

```python
from pipeline.config import RunConfig

NAME = "cube_lattices"
RUNS = [RunConfig(shape="box", size=a, lattice=k, tags={"family": "cubes"})
        for a in (2, 4, 6, 8) for k in (1, 2, (2, 2, 1), (1, 1, 2))]
```

| field | default | meaning |
|---|---|---|
| `shape` | `"box"` | `box`, `ellipsoid`, `pyramid`, `octahedron` |
| `size` | `8` | inclusion size in cells, one value or `(x, y, z)` |
| `lattice` | `1` | inclusions per supercell along x, y, z (`--array-n`), one value or three |
| `invert` | `False` | hard inclusions in a soft matrix |
| `rotate_deg` | `(0, 0, 0)` | about x, then y, then z |
| `tilt_deg`, `azimuth_deg` | `0.1`, `22.5` | field direction (the cube sweeps before the pipeline used azimuth 0) |
| `field_max_t`, `field_min_t`, `ascending` | `14`, `-14`, `False` | the branch |
| `grid`, `cell_nm`, `n_macro`, `periodic` | `20`, `1.0`, `10`, `"xy"` | must match a saved tensor in `config.BASE_TENSORS`; `periodic` is `"xy"` (2D PBC film), `"xyz"` (3D PBC) or `"none"` |
| `sample_shape` | `"copies"` | the mean demag field: `"copies"` keeps that of the block of copies (the film for 2D PBC, a cube-shaped sample with N = 1/3 for 3D PBC), `"closed-circuit"` (3D only) removes it (bulk in a closed circuit), `"film"` (2D only) an infinite film |
| `demag` | `"tensor"` | `"tensor"`: rescaled from a saved tensor; `"fft"`: FFT convolution, which needs no saved tensor, so any `grid` and `cell_nm` work, but only with `periodic="none"`. Names get `_fft` |
| materials | hard 1 T / 5 MJ/m³ / 10 pJ/m; soft 2 T / 0 / 10 pJ/m | `hard_ms_t`, `hard_k0`, `hard_a0`, `soft_ms_t`, ... |
| `hard_easy_axis_deg` | `(0, 0)` | easy axis of the hard phase: (angle from z, azimuth from x towards y), like the field tilt |
| `soft_easy_axis_deg` | `None` | the same for the soft phase; `None` follows the hard phase (matters only if `soft_k0` ≠ 0) |
| `extra_args` | `()` | any other `microstructure_hysteresis.py` option, e.g. `("--dh-max-t", "0.1")` |
| `name`, `tags` | made from the settings, `{}` | tags become `tag_<key>` columns in the metrics |

Names are made from the settings (`cube_s4_k2x2x1`, `sphere_s9`, `hardocta_s12_rz45`, `cube_s8_ea30p45` for an easy
axis 30° from z towards 45°, `softea…` when the soft phase's differs, `_pbc3d` for 3D PBC, `_cc` for the closed
circuit). Settings that differ from the
defaults appear as `t<tilt>a<azimuth>` or a short hash, so different runs never share a name.

## 2. Plan: `plan_campaign.bat campaigns\<file>.py`

This runs nothing. It builds every run's mask with `microstructure_hysteresis.inclusion_mask`, the function the run itself uses, and
writes `plan.txt` and `manifest.csv`. It refuses a run if:
- the geometry is impossible (an inclusion that can't be centred, cell centres exactly on a surface, ...);
- the supercell would be all one phase, unless that is deliberate: a box as large as the supercell (`size` = `grid`, no
  lattice, no rotation) is a single-phase reference, hard with `invert=True` (named `hardonly`, see
  `campaigns/hard_only.py`), soft without;
- there is no saved demag tensor for its grid (computing one takes hours to days);
- it duplicates another run's mask and settings (e.g. a 2 nm "sphere" is the 2 × 2 × 2 cube);
- a finished run of the same name exists with different settings.

Inclusions that touch and merge are allowed but flagged.

## 3. Run: `run_campaign.bat results\campaigns\<NAME> [jobs]`

This runs every run that isn't done yet, so you can restart it at any time. Each run gets its own tensor folder,
deleted when it ends. Progress is in `queue.log` and `status.jsonl`. To stop, create a file named `STOP` in the
campaign folder: running jobs finish and no new ones start. When the queue is empty it writes `metrics.csv`.

Use **1 job** (the default). One 20³ run already saturates the RTX 3090: two at once each took about twice as long,
so throughput was the same.

To keep it running after the terminal closes (PowerShell):

```powershell
$c = "<MagTense folder>\python\experiments\Geometry\results\campaigns\<NAME>"
Invoke-CimMethod -ClassName Win32_Process -MethodName Create -Arguments @{ CommandLine = "cmd /c `"`"$c\..\..\..\pipeline\run_campaign.bat`" `"$c`" > `"$c\queue_console.log`" 2>&1`"" }
```

## 4. Collect: `python -m pipeline.collect <folders...> --out <file>.csv`

This reads any `microstructure_hysteresis.py` results, including the sweeps from before the pipeline, into one CSV with one row per
run. Each row has the settings, the inclusion geometry (count, cells each, soft fraction, mask hash), the loop metrics
(`M_r`, `H_nuc`, `H_c`, `H_sw`, `BH_max`, `BH_int` corrected, `BH_ideal`) and the minimizer diagnostics. `BH_int` is
the (BH)max against the internal field H − `film_N` M, with `film_N` the sample's mean demag factor: 0.957 for the 2D
film, 1/3 for the 3D cube of copies, 0 in the closed circuit (where `BH_int` = `BH_max`). Ascending
branches are mirrored so they compare directly with descending ones. It needs only numpy and scipy, so it runs in any
environment. `results/all_runs_metrics.csv` holds every run so far.

## Files

- `config.py`: `RunConfig`, the saved-tensor registry `BASE_TENSORS`
- `plan.py`, `run_queue.py`, `collect.py`: the three steps
- `maskstats.py`: inclusion counting (periodic in x and y), mask hash
- `metrics.py`: loop metrics, the same definitions as the result notebooks
- `campaigns/pipeline_check.py`: the check campaign (3 repeats of earlier runs, 2 uneven lattices)
- `campaigns/hard_only.py`: the hard phase alone (no inclusion) in 2D and 3D PBC, the reference for the inclusion
  campaigns
