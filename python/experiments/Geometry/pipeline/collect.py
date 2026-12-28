"""Collect the settings, inclusion geometry and loop metrics of finished runs into one CSV.

    python -m pipeline.collect results/campaigns/<name>
        -> results/campaigns/<name>/metrics.csv
    python -m pipeline.collect results/cube_size_sweep_tilt0.1deg results/sphere_size_sweep ... --out <file>.csv

Reads every microstructure_hysteresis.py result in the given folders (an .npz with soft_mask, rod_nx and H_array), including the
sweeps made before the pipeline, so old and new runs land in one table. Tags from a campaign's manifest.csv become
tag_<key> columns. Fields and magnetisation in tesla, (BH)max in kJ/m^3. Needs only numpy and scipy.
"""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

import numpy as np

from pipeline.config import BASE_TENSORS, RESULTS, sample_demag_factor
from pipeline.maskstats import mask_stats
from pipeline.metrics import MU0, loop_metrics


def _get(d, key, default):
    return d[key].item() if key in d.files else default


def row_for(path: Path, tags: dict | None = None) -> dict | None:
    path = Path(path).resolve()
    with np.load(path) as d:
        if not {"soft_mask", "rod_nx", "H_array", "M_array"} <= set(d.files):
            return None
        nx, ny, nz = int(d["nx"]), int(d["ny"]), int(d["nz"])
        cell_nm = round(float(d["Lx"]) / nx * 1e9, 6)
        periodic = ("xyz" if bool(_get(d, "periodic_z", False)) else "xy") if bool(_get(d, "periodic_xy", True)) \
            else "none"
        sample_shape = str(_get(d, "sample_shape", "copies"))
        n_macro = int(_get(d, "n_macro", 0)) if periodic != "none" else 0
        lattice = tuple(int(v) for v in d["array_nxyz"]) if "array_nxyz" in d.files else (int(_get(d, "array_n", 1)),) * 3
        invert = bool(_get(d, "invert", False))
        branch = str(_get(d, "branch", "descending"))
        f = float(d["soft_fraction"])
        ms_soft, ms_hard = float(d["Ms_soft_t"]), float(d["Ms_hard_t"])
        M_sat = f * ms_soft + (1 - f) * ms_hard
        film_N = sample_demag_factor(BASE_TENSORS.get((nx, ny, nz, cell_nm, n_macro, periodic)), sample_shape)
        H, M = MU0 * d["H_array"], MU0 * d["M_array"]
        row = {
            "source": str(path.parent.relative_to(RESULTS)) if path.is_relative_to(RESULTS) else str(path.parent),
            "name": path.stem,
            "shape": str(_get(d, "shape", "box")),
            "size_x": int(d["rod_nx"]), "size_y": int(d["rod_ny"]), "size_z": int(d["rod_nz"]),
            "lattice_x": lattice[0], "lattice_y": lattice[1], "lattice_z": lattice[2],
            "n_lattice": lattice[0] * lattice[1] * lattice[2],
            "invert": invert,
            "rotate_x_deg": float(_get(d, "rotate_x_deg", 0.0)), "rotate_y_deg": float(_get(d, "rotate_y_deg", 0.0)),
            "rotate_z_deg": float(_get(d, "rotate_z_deg", 0.0)),
            "tilt_deg": float(_get(d, "field_tilt_deg", 0.0)), "azimuth_deg": float(_get(d, "field_tilt_azimuth_deg", 0.0)),
            "branch": branch,
            "grid": f"{nx}x{ny}x{nz}", "cell_nm": cell_nm, "periodic": periodic, "n_macro": n_macro,
            "sample_shape": sample_shape,
            "hard_ms_t": ms_hard, "hard_k0": float(d["K0_hard"]), "hard_a0": float(d["A0_hard"]),
            "soft_ms_t": ms_soft, "soft_k0": float(d["K0_soft"]), "soft_a0": float(d["A0_soft"]),
            # easy axes (angle from z, azimuth from x) [deg]; runs from before the option had them along z
            **{f"{p}_ea_{k}_deg": float(v)
               for p in ("hard", "soft")
               for k, v in zip(("theta", "phi"), d[f"{p}_easy_axis_deg"] if f"{p}_easy_axis_deg" in d.files
                               else (0.0, 0.0))},
            **mask_stats(d["soft_mask"], (nz, ny, nx), invert, periodic != "none", periodic == "xyz"),
            "M_sat": M_sat,
            **loop_metrics(H, M, M_sat, film_N, ascending=branch == "ascending"),
            "film_N": film_N if film_N is not None else np.nan,
            "steps": len(H),
            "runtime_min": float(d["runtime"]) / 60 if "runtime" in d.files else np.nan,
        }
    log = path.with_suffix(".log")
    text = log.read_text(errors="replace") if log.exists() else ""
    row["fallbacks"] = text.count("Falling back to LL")
    row["not_converged"] = text.count("Minimizer NOT converged")
    for k, v in (tags or {}).items():
        row[f"tag_{k}"] = v
    return row


def collect(folders, out: Path) -> int:
    rows = []
    for folder in folders:
        folder = Path(folder)
        tags = {}
        manifest = folder / "manifest.csv"
        if manifest.exists():
            with open(manifest, encoding="utf-8") as f:
                tags = {r["name"]: json.loads(r["tags"]) for r in csv.DictReader(f)}
        for p in sorted(folder.glob("*.npz")):
            try:
                row = row_for(p, tags.get(p.stem))
            except Exception as e:   # a damaged or foreign file must not stop the collection
                print(f"skipped {p}: {type(e).__name__}: {e}")
                continue
            if row is not None:
                rows.append(row)
    columns = list(dict.fromkeys(k for r in rows for k in r))
    with open(out, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=columns)
        w.writeheader()
        w.writerows(rows)
    return len(rows)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("folders", type=Path, nargs="+")
    ap.add_argument("--out", type=Path, default=None, help="default: metrics.csv in the (single) folder")
    args = ap.parse_args()
    if args.out is None:
        if len(args.folders) != 1:
            ap.error("give --out when collecting more than one folder")
        args.out = args.folders[0] / "metrics.csv"
    n = collect(args.folders, args.out)
    print(f"{n} runs -> {args.out}")


if __name__ == "__main__":
    main()
