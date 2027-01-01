"""Check a campaign and write its manifest; runs nothing.

    python -m pipeline.plan pipeline/campaigns/<file>.py

The campaign file defines NAME (its folder under results/campaigns) and RUNS, a list of RunConfig. Each run's mask is
built with microstructure_hysteresis.inclusion_mask, the function the run itself uses, so a run that passes here gets exactly this
geometry. A run is refused if:
- its geometry is impossible (microstructure_hysteresis raises: no cells, an inclusion that cannot be centred, cell centres on a
  surface, ...);
- no saved demag tensor exists for its grid (it would be computed from scratch: hours to days), unless it uses the FFT
  (demag="fft"), which needs none;
- another run of the campaign has the same name, or the same mask and settings (a duplicate);
- a finished run of the same name exists with different settings (rename one of them).
The table it prints is also written to plan.txt in the campaign folder, and the accepted runs to manifest.csv.
Must run in the MagTense environment (microstructure_hysteresis imports magtense).
"""
from __future__ import annotations

import argparse
import csv
import importlib.util
import json
import sys
from pathlib import Path

from pipeline.config import GRAIN, RESULTS, RunConfig
from pipeline.maskstats import mask_stats

sys.path.insert(0, str(GRAIN))
import microstructure_hysteresis  # noqa: E402  (the geometry the runs use)

CAMPAIGNS = RESULTS / "campaigns"
MANIFEST_COLUMNS = ["name", "args", "physics", "tags", "tensor", "film_N"]


def load_campaign(path: Path):
    spec = importlib.util.spec_from_file_location(f"campaign_{path.stem}", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    runs = mod.runs() if callable(getattr(mod, "runs", None)) else mod.RUNS
    return mod.NAME, list(runs)


def run_done(folder: Path, name: str) -> bool:
    log = folder / f"{name}.log"
    return (folder / f"{name}.npz").exists() and log.exists() and "Saved results to" in log.read_text(errors="replace")


def check(cfg: RunConfig, folder: Path) -> tuple[dict, str | None]:
    """Mask statistics of a run, and the reason to refuse it (None if fine)."""
    base = cfg.base_tensor()
    if cfg.demag == "tensor" and base is None:
        return {}, f"no saved demag tensor for grid {cfg.tensor_key()}"
    if base is not None and not Path(base["path"]).exists():
        return {}, f"demag tensor missing: {base['path']}"
    try:
        _, soft = microstructure_hysteresis.inclusion_mask(**cfg.mask_kwargs())
    except ValueError as e:
        return {}, str(e)
    nx, ny, nz = cfg.grid
    stats = mask_stats(soft, (nz, ny, nx), cfg.invert, cfg.periodic != "none", cfg.periodic == "xyz")
    if stats["soft_cells"] in (0, soft.size) and not cfg.uniform():
        return stats, "the supercell is all one phase (the inclusions fill their blocks completely)"
    saved = folder / f"{cfg.name}.args.json"
    if saved.exists() and run_done(folder, cfg.name):
        saved_physics = RunConfig.with_defaults(json.loads(saved.read_text())["physics"])
        if saved_physics != json.loads(json.dumps(cfg.physics())):
            return stats, "a finished run of this name has different settings; rename one of them"
    return stats, None


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("campaign", type=Path, help="campaign file defining NAME and RUNS")
    args = ap.parse_args()

    name, runs = load_campaign(args.campaign)
    folder = CAMPAIGNS / name
    folder.mkdir(parents=True, exist_ok=True)

    lines, accepted, seen_names, seen_physics = [], [], {}, {}
    header = (f"{'run':32s}{'status':>10s}{'incl.':>7s}{'cells each':>12s}{'soft':>8s}{'at surface':>12s}  note")
    lines += [f"campaign {name}: {len(runs)} runs -> {folder}", header]
    geometry = {"shape", "size", "lattice", "rotate_deg", "invert"}   # all captured by the mask
    for cfg in runs:
        stats, problem = check(cfg, folder)
        # Two runs are the same if their masks and all other settings agree, whatever shape names made the masks
        # (e.g. a 2 nm "sphere" is the 2 x 2 x 2 cube)
        key = json.dumps({**{k: v for k, v in cfg.physics().items() if k not in geometry},
                          "mask": stats.get("mask_hash")}, sort_keys=True, default=str)
        if problem is None and cfg.name in seen_names:
            problem = f"name used twice (also {seen_names[cfg.name]})"
        if problem is None and key in seen_physics:
            problem = f"duplicate of {seen_physics[key]}"
        if problem is None:
            seen_names[cfg.name] = cfg.name
            seen_physics[key] = cfg.name
            status = "done" if run_done(folder, cfg.name) else "to run"
            base, film_n = cfg.base_tensor(), cfg.film_n()
            accepted.append({"name": cfg.name, "args": json.dumps(cfg.cli_args()),
                             "physics": json.dumps(cfg.physics(), default=str), "tags": json.dumps(cfg.tags),
                             "tensor": "" if base is None else str(base["path"]), "film_N": "" if film_n is None else film_n})
        else:
            status = "REFUSED"
        each = (f"{stats['incl_cells_min']}" if stats.get("incl_cells_min") == stats.get("incl_cells_max")
                else f"{stats.get('incl_cells_min')}-{stats.get('incl_cells_max')}") if stats else ""
        soft = f"{100 * stats['soft_fraction']:.2f}%" if stats else ""
        note = problem or ""
        n_blocks = cfg.lattice[0] * cfg.lattice[1] * cfg.lattice[2]
        if not problem and stats and stats["n_incl"] != n_blocks:
            note = f"note: {stats['n_incl']} separate inclusions for {n_blocks} blocks (they touch)"
        lines.append(f"{cfg.name:32s}{status:>10s}{stats.get('n_incl', ''):>7}{each:>12s}{soft:>8s}"
                     f"{str(stats.get('incl_at_surface', '')):>12s}  {note}")
    n_todo = sum(not run_done(folder, r["name"]) for r in accepted)
    lines.append(f"{len(accepted)} accepted ({n_todo} to run), {len(runs) - len(accepted)} refused")

    with open(folder / "manifest.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=MANIFEST_COLUMNS)
        w.writeheader()
        w.writerows(accepted)
    (folder / "plan.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))
    print(f"manifest: {folder / 'manifest.csv'}")


if __name__ == "__main__":
    main()
