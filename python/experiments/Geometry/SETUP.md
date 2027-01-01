# Setting up another computer for the Geometry simulations

This is a step-by-step guide for Claude Code (or a person) on a second computer that should run
`microstructure_hysteresis.py` campaigns alongside the main computer. It is written for a Linux workstation with an
NVIDIA GPU; the Windows steps are in section 9. Do the steps in order and report to the user after each section.

The main computer is the reference: Windows 11, RTX 3090, conda env `magtense-env-314`, MagTense built from branch
`Emma` (develop merged 2026-12-27). The Linux steps were first done on 2027-01-01 on a shared DTU workstation
(Ubuntu 26.04, RTX 4090, 128 threads, no `sudo`, reached through ThinLinc); the setup check passed there. The notes
below come from that setup. Check each step's output all the same.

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
- On a machine shared with other users: never reboot it or stop other users' processes, even when a reboot would fix
  something (tell the user instead). Run builds and campaigns with `nice -n 19`, and limit the CPU threads of
  campaigns (section 7). Before starting a long campaign, check who else is logged in (`who`) and what runs
  (`top`, and `nvidia-smi` if it works), and tell the user if the GPU is in use.

## 1. Check the machine

- `nvidia-smi`: an NVIDIA GPU, and "CUDA Version" in its header 13.0 or higher (the build uses CUDA 13.3; a 13.2
  driver works). If it is lower, or there is no NVIDIA driver, ask the user.
  `nvidia-smi` can fail with "Failed to initialize NVML: Driver/library version mismatch" after an automatic driver
  update that waits for a reboot. The GPU usually still works: test it with
  `python3 -c "import ctypes; l=ctypes.CDLL('libcuda.so.1'); print(l.cuInit(0))"` (prints 0 if CUDA works).
  MagTense only checks that the `nvidia-smi` program exists, not that it runs; if it is missing altogether, MagTense
  falls back to the CPU with a warning ("No GPU available").
- `git --version` and `make --version` work. If not: ask the user to install them (e.g. `sudo apt install git make`).
  Compilers are not needed from the system: the conda environment brings gcc, Intel Fortran/C and CUDA.
- `conda --version` works. If not: install Miniconda in the home folder (section 3).
- `curl` may be missing; `wget` does the same downloads.
- Free disk space: about 10 GB for the environment and build, 3 GB for the base tensors, plus the results
  (a 20³ run writes about 8–30 MB).
- `tmux` or `screen` for runs that continue after logging out; `nohup` works too (section 7). The DTU workstation
  had `screen` but not `tmux`.

## 2. Get the code

```bash
git clone https://github.com/cmt-dtu-energy/MagTense.git
cd MagTense
git checkout Emma
```

If the repository is already cloned: `git fetch origin`, `git checkout Emma`, `git pull`.
Nothing in the code depends on where the folder is.

## 3. Conda environment

If conda is missing, install Miniconda in the home folder, without changing the shell startup files. Compare the
installer's `sha256sum` with the checksum listed on https://repo.anaconda.com/miniconda/ first:

```bash
wget https://repo.anaconda.com/miniconda/Miniconda3-latest-Linux-x86_64.sh
sha256sum Miniconda3-latest-Linux-x86_64.sh
bash Miniconda3-latest-Linux-x86_64.sh -b -p ~/miniconda3
```

Anaconda's own channels (`defaults`, i.e. `repo.anaconda.com/pkgs/main` and `pkgs/r`) need their terms of service
accepted, which is the user's decision, not Claude's. They are not needed: every package of the environment comes
from conda-forge, Intel and NVIDIA at the pinned versions. So take them out of this Miniconda's configuration and
of a copy of the environment file:

```bash
~/miniconda3/bin/conda config --system --add channels conda-forge
~/miniconda3/bin/conda config --system --remove channels defaults
sed -e 's#- https://repo.anaconda.com/pkgs/main#- nodefaults#' -e '/repo.anaconda.com\/pkgs\/r/d' \
    python/.build/env-314-linux.yml > ~/env-314-linux-nodefaults.yml
```

Then, from the MagTense folder:

```bash
source ~/miniconda3/etc/profile.d/conda.sh
conda env create -n magtense-env-314 -f ~/env-314-linux-nodefaults.yml
conda activate magtense-env-314
python -m pip install scipy matplotlib ipykernel
```

`conda activate` needs the `source ~/miniconda3/etc/profile.d/conda.sh` line first in every new terminal (the
installer did not edit the startup files). The environment takes about 7 GB and includes CUDA 13.3, cuFFT
(`libcufft`, `libcufft-dev`, which the build needs) and the Intel compilers. Versions for reference (both computers):
numpy 2.3.2, scipy 1.18.1, matplotlib 3.11.2.

## 4. Build MagTense

In the activated environment, from the MagTense folder:

```bash
LD_LIBRARY_PATH="$CONDA_PREFIX/lib:$LD_LIBRARY_PATH" nice -n 19 make python USE_CUDA=1 USE_CVODE=0 USE_MATLAB=0
python -m pip install -e ./python
```

`make python` builds everything, including the CUDA part (a few minutes). On the DTU workstation, importing
`magtense` afterwards worked without `LD_LIBRARY_PATH`. Notes:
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

What worked for the DTU workstation: the user ran `scp` in PowerShell on the main computer (Windows has it built
in; it asks for the password, so the user runs it, not Claude), copying the four files into one folder
`~/tensors_incoming` on the workstation, which avoids the space in a remote path. Claude then checked and moved them
into place. ThinLinc's drive sharing (`~/thindrives`) did not show up there.

Check the copies with `sha256sum`; they must match. From `python/experiments/Geometry`,
`sed -n '/^1dec9f25/,/^0342b288/p' SETUP.md | sha256sum -c -` checks all four against this list:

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
OMP_NUM_THREADS=16 nice -n 19 python -m pipeline.run_queue results/campaigns/setup_check
```

(`OMP_NUM_THREADS` and `nice`: see section 7; on a machine of your own they can be left out.)

Two runs, about 1 minute each. Then compare `results/campaigns/setup_check/metrics.csv` with
`pipeline/setup_check_reference.csv` (made on the main computer) run by run (the `source` column differs: `/`
against `\`). Report the comparison to the user. Expected agreement:
- `M_r`, `H_nuc` and `BH_max`: 1e-5 relative or better.
- `H_c` and `H_sw`: within about 0.01 T (about 1e-3 relative). Near switching the adaptive field steps shrink to
  about 0.01 T and the magnetisation flips between two steps, so these are only defined to one field step, on any
  computer. Small numerical differences between the computers move where the last steps fall. It is not the thread
  count: on the DTU workstation, repeats with and without `OMP_NUM_THREADS=16` gave identical switching fields, so
  the cause is something that differs between the computers (GPU, compiler, operating system).

If they differ more, stop and report: the build or the tensors differ from the main computer's.

Result on the DTU workstation (RTX 4090), relative to the reference:

| metric | `sphere_s9` (2D PBC) | `sphere_s9_pbc3d` (3D PBC) |
|---|---|---|
| `M_r` | 8e-10 | 1e-10 |
| `H_nuc` | 2e-6 | 5e-6 |
| `H_c`, `H_sw` | 1.4e-4 (0.0009 T) | 9.4e-4 (0.006 T) |
| `BH_max` | 6e-10 | 2e-9 |

Based on these two runs (one geometry, a 9 nm sphere, with 2D and 3D PBC), results from the two computers can be
combined, but switching-field differences below about 0.01 T between them mean nothing. On one computer, repeat runs
gave identical switching fields, so for the finest comparisons between closely spaced variants, run the whole set
on one computer.

## 7. Running campaigns

See [`pipeline/README.md`](pipeline/README.md): write a campaign file in `pipeline/campaigns/`, plan it, run it.
The README shows the Windows `.bat` launchers; on Linux use the `python -m` commands of section 6 in the activated
environment. Use 1 job per GPU (the default): one 20³ run already fills an RTX 3090.

On a shared machine, run at low priority and limit the CPU threads (MagTense uses OpenMP, by default on every
thread of the machine; the runs themselves are on the GPU). `OMP_NUM_THREADS` is passed on to every run the queue
starts. 16 threads was tested on the DTU workstation while another user's job kept about 40 of its 128 threads
busy: 0.66 min of computing per setup-check run against 0.80 min with no limit (one run of each case, so roughly
17 % faster), with identical results. Without a limit, all threads compete with the other user's job.

A campaign runs for hours to days, so start it so that it survives logging out, in `screen` (or `tmux`):

```bash
screen -S <NAME>
source ~/miniconda3/etc/profile.d/conda.sh
conda activate magtense-env-314
cd ~/MagTense/python/experiments/Geometry
python -m pipeline.plan pipeline/campaigns/<file>.py
OMP_NUM_THREADS=16 nice -n 19 python -m pipeline.run_queue results/campaigns/<NAME>
# detach with Ctrl-a d; reattach with: screen -r <NAME>   (tmux: Ctrl-b d, tmux attach -t <NAME>)
```

or, after `python -m pipeline.plan pipeline/campaigns/<file>.py` (which creates the campaign folder the log goes
into), with `OMP_NUM_THREADS=16 nohup nice -n 19 python -m pipeline.run_queue results/campaigns/<NAME> > results/campaigns/<NAME>/queue_console.log 2>&1 &`.
Progress is in `queue.log` and `status.jsonl` in the campaign folder. To stop after the running job, create a file
named `STOP` there. The queue is resumable: start it again to continue, e.g. after a reboot (a pending reboot
stops everything running; ask the user whether one is planned before a campaign of several days).

## 8. Bringing results back

Nothing in `results/` is in git. To analyse runs on the main computer, copy the whole campaign folder
`results/campaigns/<NAME>` there (the `.npz` results, logs, `metrics.csv`, `manifest.csv`, `plan.txt`,
`status.jsonl` and `*.args.json`). From the main computer's PowerShell, as for the tensors:
`scp -r <user>@<host>:MagTense/python/experiments/Geometry/results/campaigns/<NAME> <main computer's Geometry folder>\results\campaigns\`
(the user runs it, as it asks for the password). Because each campaign has its own folder,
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
