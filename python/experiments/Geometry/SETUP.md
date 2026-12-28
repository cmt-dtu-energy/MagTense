# Setting up another computer for the Geometry simulations

This is a step-by-step guide for Claude Code (or a person) on a second computer that should run
`microstructure_hysteresis.py` campaigns alongside the main computer. Do the steps in order and report back
after each section. The main computer is the reference: Windows 11, RTX 3090, conda env `magtense-env-314`,
MagTense built from branch `Emma` (develop merged 2026-12-27).

## 0. Rules

- Work on branch `Emma`. Never commit to or push `develop` or `master`. Commit or push only when the user asks,
  and `git pull --rebase` before any push: the main computer also commits to `Emma`.
- `usereturnhall=True` always (team rule; `microstructure_hysteresis.py` sets it, do not add an option to turn it off).
- Ask before installing anything system-wide (Visual Studio, Intel oneAPI, GPU drivers, conda itself).
- Do not compute demag tensors from scratch without asking: the saved base tensors took hours (2D PBC) to days
  (3D PBC). Copy them from the main computer instead (section 5).
- Never run the same campaign folder on both computers at once. Give campaigns run here their own `NAME`, or agree
  with the user which campaign runs where.
- Only code is in git: `microstructure_hysteresis.py`, `pipeline/` and this file (see `.gitignore`). Results,
  notebooks, figures and run records stay on each computer and must not be committed. A new code file outside
  `pipeline/` has to be added to the list in `.gitignore` before git sees it.
- Do not edit or delete results in `results/`, including ones copied from the main computer.

## 1. Check the machine

- `nvidia-smi`: an NVIDIA GPU, and "CUDA Version" in its header 13.0 or higher (the build uses CUDA 13.3).
  If it is lower, the driver needs updating: ask the user.
- Free disk space: about 10 GB for the environment and build, 3 GB for the base tensors, plus the results
  (a 20³ run writes about 8–30 MB).
- Windows: Visual Studio 2022 with "Desktop development with C++" (`vcvars64.bat` exists, usually under
  `C:\Program Files\Microsoft Visual Studio\2022\<edition>\VC\Auxiliary\Build\`), and Intel oneAPI with the
  C++ and Fortran compilers (the main computer has oneAPI 2025.3).
- Linux: follow the Linux part of [`python/README.md`](../../README.md) for the prerequisites.
- Conda (Miniconda or Anaconda).

## 2. Get the code

```
git clone https://github.com/cmt-dtu-energy/MagTense.git
cd MagTense
git checkout Emma
```

If the repository is already cloned: `git fetch origin` then `git checkout Emma` and `git pull`.
Nothing in the code depends on where the folder is.

## 3. Conda environment

Windows (from the MagTense folder):

```
conda env create -n magtense-env-314 -f python/.build/env-314-win.yml
conda activate magtense-env-314
python -m pip install scipy matplotlib ipykernel
```

Linux: the same with `python/.build/env-314-linux.yml`.

The name `magtense-env-314` is what `pipeline/activate_env.bat` looks for. If another name is used, set
`MAGTENSE_ENV` to it. If conda is installed somewhere unusual, set `CONDA_ROOT` to the folder that holds
`Scripts\activate.bat`. The environment file includes cuFFT (`libcufft`, `libcufft-dev`), which the build needs.
Main computer versions for reference: numpy 2.3.2, scipy 1.18.1, matplotlib 3.11.2.

## 4. Build MagTense

Windows, in `cmd` (not PowerShell), from the MagTense folder. Adjust the Visual Studio path to the installed edition:

```
call "C:\Program Files\Microsoft Visual Studio\2022\Community\VC\Auxiliary\Build\vcvars64.bat"
conda activate magtense-env-314
make cuda
make auxmt magnetostatic micromagnetism USE_CUDA=1 USE_CVODE=0 USE_MATLAB=0
make python-win USE_CUDA=1 USE_CVODE=0 USE_MATLAB=0
python -m pip install -e ./python
```

If `conda activate` does not work in `cmd`, use `call <conda folder>\Scripts\activate.bat magtense-env-314`.

Linux: `LD_LIBRARY_PATH="$CONDA_PREFIX/lib:$LD_LIBRARY_PATH" make python USE_CUDA=1 USE_CVODE=0 USE_MATLAB=0`,
then `python -m pip install -e ./python` (see [`python/README.md`](../../README.md)).

Notes:
- CVODE is not needed (the campaigns use the explicit solver).
- The FMM library (dip-fmm, `USE_CDFMM=1`) is not needed and is not public; leave it out.
- `USE_FMM3D` no longer exists; do not pass it.
- The CUDA code is compiled for RTX 20 to RTX 50 series GPUs (sm_75 to sm_120).

Check: `python -c "import magtense; print(magtense.__file__)"` prints a path inside this clone's `python/src`.

## 5. Copy the base demag tensors from the main computer

The runs are made by rescaling saved demag tensors (`pipeline/config.py`, `BASE_TENSORS`). They are too large for
git, so copy them from the main computer (USB drive, network share, ...) to the same paths under
`python/experiments/Geometry/`. Copy each `.bin` together with its `.json`:

| tensor | files | size |
|---|---|---|
| 2D PBC (film), 20³ cells of 1 nm, 10 layers of copies | `results/rt_test/demag_cache/demag_197f80a7ff933618.bin` and `.json` | 1.5 GB |
| 3D PBC, 20³ cells of 1 nm, 10 copies each side | `results/3dpbc test/demag_cache/demag_7629ca1f3048db5b.bin` and `.json` | 1.5 GB |
| no PBC, 30³ cells (only for `periodic="none"` campaigns) | `results/nopbc30_base_tensor/demag_05994043c757bc5c.bin` and `.json` | 17.5 GB |

Note the space in the folder name `3dpbc test`. Check that each `.bin` is exactly 1,536,000,000 bytes (the 20³ ones).
The other files in those `demag_cache` folders are not needed.

## 6. Setup check

From `python/experiments/Geometry`, in `cmd`:

```
pipeline\plan_campaign.bat pipeline\campaigns\setup_check.py
pipeline\run_campaign.bat results\campaigns\setup_check
```

Linux: activate the environment, `cd python/experiments/Geometry`, then
`python -m pipeline.plan pipeline/campaigns/setup_check.py` and
`python -m pipeline.run_queue results/campaigns/setup_check`.

Two runs, about 1 minute each on an RTX 3090. Then compare `results/campaigns/setup_check/metrics.csv` with
`pipeline/setup_check_reference.csv` (made on the main computer): `M_r`, `H_nuc`, `H_c`, `H_sw` and `BH_max`
should agree to about 1e-3 relative or better. Report the comparison to the user. If they differ more, stop and
report: the build or the tensors are not the same as on the main computer.

## 7. Running campaigns

See [`pipeline/README.md`](pipeline/README.md): write a campaign file in `pipeline/campaigns/`, plan it, run it.
On Windows use `pipeline\plan_campaign.bat` and `pipeline\run_campaign.bat`; on Linux the `python -m` commands
of section 6. Use 1 job per GPU: one 20³ run already fills an RTX 3090.

## 8. Bringing results back

Nothing in `results/` is in git. To analyse runs on the main computer, copy the whole campaign folder
`results/campaigns/<NAME>` there (the `.npz` results, logs, `metrics.csv`, `manifest.csv`, `plan.txt`,
`status.jsonl` and `*.args.json`). Because each campaign has its own folder, folders from the two computers do not
overlap. Campaign files (`pipeline/campaigns/<file>.py`) are code: commit those, so both computers have them.
