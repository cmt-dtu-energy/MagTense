# Setting up another computer for the Geometry simulations

This is a step-by-step guide for Claude Code (or a person) on a second computer that should run
`microstructure_hysteresis.py` campaigns alongside the main computer. It is written for a Linux workstation with an
NVIDIA GPU; the Windows steps are in section 9. Do the steps in order and report to the user after each section.

The main computer is the reference: Windows 11, RTX 3090, conda env `magtense-env-314`, MagTense built from branch
`Emma` (develop merged 2026-12-27). The Linux build follows the Linux part of
[`python/README.md`](../../README.md) but has not been tried for this project yet, so check each step's output.

## 0. Rules

- Work on branch `Emma`. Never commit to or push `develop` or `master`. Commit or push only when the user asks,
  and `git pull --rebase` before any push: the main computer also commits to `Emma`.
- `usereturnhall=True` always (team rule; `microstructure_hysteresis.py` sets it, do not add an option to turn it off).
- Ask before anything that needs `sudo` (system packages, GPU drivers). Installing Miniconda in the home folder
  needs no `sudo`; say so before doing it.
- Do not compute demag tensors from scratch: copy them from the main computer (section 5). The saved base tensors
  took hours (2D PBC) to days (3D PBC), and the script that made them is not in the repository.
- Never run the same campaign folder on both computers at once. Give campaigns run here their own `NAME`, or agree
  with the user which campaign runs where.
- Only code is in git: `microstructure_hysteresis.py`, `pipeline/` and this file (see `.gitignore`). Results,
  notebooks, figures and run records stay on each computer and must not be committed. A new code file outside
  `pipeline/` has to be added to the list in `.gitignore` before git sees it.
- Do not edit or delete results in `results/`, including ones copied from the main computer.

## 1. Check the machine

- `nvidia-smi`: an NVIDIA GPU, and "CUDA Version" in its header 13.0 or higher (the build uses CUDA 13.3).
  If it is lower, or `nvidia-smi` is missing, the driver needs installing or updating: ask the user.
- `git --version` and `make --version` work. If not: ask the user to install them (e.g. `sudo apt install git make`).
  Compilers are not needed from the system: the conda environment brings gcc, Intel Fortran/C and CUDA.
- `conda --version` works. If not: install Miniconda in the home folder (https://docs.conda.io/en/latest/miniconda.html).
- Free disk space: about 10 GB for the environment and build, 3 GB for the base tensors, plus the results
  (a 20³ run writes about 8–30 MB).
- `tmux` (or `screen`) for runs that continue after logging out; `nohup` works too (section 7).

## 2. Get the code

```bash
git clone https://github.com/cmt-dtu-energy/MagTense.git
cd MagTense
git checkout Emma
```

If the repository is already cloned: `git fetch origin`, `git checkout Emma`, `git pull`.
Nothing in the code depends on where the folder is.

## 3. Conda environment

From the MagTense folder:

```bash
conda env create -n magtense-env-314 -f python/.build/env-314-linux.yml
conda activate magtense-env-314
python -m pip install scipy matplotlib ipykernel
```

The environment includes CUDA 13.3, cuFFT (`libcufft`, `libcufft-dev`, which the build needs) and the Intel
compilers. Main computer versions for reference: numpy 2.3.2, scipy 1.18.1, matplotlib 3.11.2.

## 4. Build MagTense

In the activated environment, from the MagTense folder:

```bash
LD_LIBRARY_PATH="$CONDA_PREFIX/lib:$LD_LIBRARY_PATH" make python USE_CUDA=1 USE_CVODE=0 USE_MATLAB=0
python -m pip install -e ./python
```

`make python` builds everything, including the CUDA part. Notes:
- CVODE is not needed (the campaigns use the explicit solver).
- The FMM library (dip-fmm, `USE_CDFMM=1`) is not needed and is not public; leave it out.
- `USE_FMM3D` no longer exists; do not pass it.
- The CUDA code is compiled for RTX 20 to RTX 50 series GPUs (sm_75 to sm_120).
- If the CUDA libraries are not found when building or importing, also put
  `$CONDA_PREFIX/targets/x86_64-linux/lib` on `LD_LIBRARY_PATH` (as `python/README.md` does). If importing
  needs `LD_LIBRARY_PATH`, make it permanent for the environment with
  `conda env config vars set LD_LIBRARY_PATH=...` and reactivate.

Check, from a folder outside the repository: `python -c "import magtense; print(magtense.__file__)"` prints a path
inside this clone's `python/src`.

## 5. Copy the base demag tensors from the main computer

The runs are made by rescaling saved demag tensors (`pipeline/config.py`, `BASE_TENSORS`). They are too large for
git, so the user copies them from the main computer (USB drive, `scp`, network share). The files are plain binary
and work on Linux unchanged. Copy each `.bin` together with its `.json` to the same path under
`python/experiments/Geometry/`. Create the folders first:

```bash
cd python/experiments/Geometry
mkdir -p results/rt_test/demag_cache "results/3dpbc test/demag_cache"
```

| tensor | files | size |
|---|---|---|
| 2D PBC (film), 20³ cells of 1 nm, 10 layers of copies | `results/rt_test/demag_cache/demag_197f80a7ff933618.bin` and `.json` | 1.5 GB |
| 3D PBC, 20³ cells of 1 nm, 10 copies each side | `results/3dpbc test/demag_cache/demag_7629ca1f3048db5b.bin` and `.json` | 1.5 GB |

Note the space in the folder name `3dpbc test` (quote it). The other files in those folders on the main computer
are not needed. A third tensor (no PBC, 30³ cells, 17.5 GB, `results/nopbc30_base_tensor/`) is only needed for
`periodic="none"` campaigns; do not copy it unless the user asks.

Check the copies with `sha256sum`; they must match:

```
1dec9f25fb3579be127abdf4b9f7e47a21fc6237f4add2761ec3205804c67bfe  results/rt_test/demag_cache/demag_197f80a7ff933618.bin
4864cb8607a33e7a215bec5cb3d74ea83010501125684f0895974e5e206c6b77  results/rt_test/demag_cache/demag_197f80a7ff933618.json
e6297f97d229993cda823692f3387389412faecbd3e100b991631cf9566a7739  results/3dpbc test/demag_cache/demag_7629ca1f3048db5b.bin
0342b2887172a2d2f467d97e7589d82f4293e83eb7fe3f82e23c8164a04fee97  results/3dpbc test/demag_cache/demag_7629ca1f3048db5b.json
```

## 6. Setup check

In the activated environment, from `python/experiments/Geometry`:

```bash
python -m pipeline.plan pipeline/campaigns/setup_check.py
python -m pipeline.run_queue results/campaigns/setup_check
```

Two runs, about 1 minute each on an RTX 3090. Then compare `results/campaigns/setup_check/metrics.csv` with
`pipeline/setup_check_reference.csv` (made on the main computer) run by run: `M_r`, `H_nuc`, `H_c`, `H_sw` and
`BH_max` should agree to about 1e-3 relative or better (the `source` column differs: `/` against `\`). Report the
comparison to the user. If they differ more, stop and report: the build or the tensors differ from the main
computer's.

## 7. Running campaigns

See [`pipeline/README.md`](pipeline/README.md): write a campaign file in `pipeline/campaigns/`, plan it, run it.
The README shows the Windows `.bat` launchers; on Linux use the `python -m` commands of section 6 in the activated
environment. Use 1 job per GPU (the default): one 20³ run already fills an RTX 3090.

A campaign runs for hours to days, so start it so that it survives logging out, e.g. in `tmux`:

```bash
tmux new -s <NAME>
conda activate magtense-env-314
cd <MagTense>/python/experiments/Geometry
python -m pipeline.run_queue results/campaigns/<NAME>
# detach with Ctrl-b d; reattach with: tmux attach -t <NAME>
```

or with `nohup python -m pipeline.run_queue results/campaigns/<NAME> > results/campaigns/<NAME>/queue_console.log 2>&1 &`.
Progress is in `queue.log` and `status.jsonl` in the campaign folder. To stop after the running job, create a file
named `STOP` there. The queue is resumable: start it again to continue.

## 8. Bringing results back

Nothing in `results/` is in git. To analyse runs on the main computer, copy the whole campaign folder
`results/campaigns/<NAME>` there (the `.npz` results, logs, `metrics.csv`, `manifest.csv`, `plan.txt`,
`status.jsonl` and `*.args.json`), e.g. with `scp -r` or a USB drive. Because each campaign has its own folder,
folders from the two computers do not overlap. Campaign files (`pipeline/campaigns/<file>.py`) are code: commit
those, so both computers have them.

## 9. Windows instead of Linux

- Needs Visual Studio 2022 with "Desktop development with C++" and Intel oneAPI with the C++ and Fortran compilers
  (the main computer has oneAPI 2025.3), plus Miniconda or Anaconda.
- Environment: `conda env create -n magtense-env-314 -f python/.build/env-314-win.yml`, then
  `python -m pip install scipy matplotlib ipykernel`.
- Build in `cmd` (not PowerShell), from the MagTense folder, adjusting the Visual Studio path to the edition:

  ```
  call "C:\Program Files\Microsoft Visual Studio\2022\Community\VC\Auxiliary\Build\vcvars64.bat"
  conda activate magtense-env-314
  make cuda
  make auxmt magnetostatic micromagnetism USE_CUDA=1 USE_CVODE=0 USE_MATLAB=0
  make python-win USE_CUDA=1 USE_CVODE=0 USE_MATLAB=0
  python -m pip install -e ./python
  ```

  If `conda activate` does not work in `cmd`, use `call <conda folder>\Scripts\activate.bat magtense-env-314`.
- Run campaigns with `pipeline\plan_campaign.bat <campaign file>` and `pipeline\run_campaign.bat <campaign folder>`.
  They find conda and the environment themselves; set `MAGTENSE_ENV` if the environment has another name, and
  `CONDA_ROOT` to the folder holding `Scripts\activate.bat` if conda is somewhere unusual.
