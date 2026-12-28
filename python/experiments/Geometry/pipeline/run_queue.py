"""Run a campaign's pending runs, resumably, optionally several at a time on the GPU.

    python -m pipeline.run_queue results/campaigns/<name> [--jobs N] [--limit N]

Reads manifest.csv (written by pipeline.plan) and starts every run that is not done yet. A run is done when its .npz
exists and its log says "Saved results to"; anything else (never started, crashed, interrupted) is run again, so the
queue can be stopped and restarted at any time.

- Each run gets its own demag cache folder, _tensors/<name>, deleted when the run ends: concurrent runs never touch
  each other's tensor, and only running jobs hold one (1.5 GB each on the 20^3 grid).
- Progress: queue.log (one line per start and end) and status.jsonl (one record per finished run).
- To stop: create a file named STOP in the campaign folder. Running jobs finish, no new ones start.
- A second queue on the same folder is refused while queue.lock exists (delete it after a crash).
- When the queue is empty, metrics.csv is written (pipeline.collect).
Must run in the MagTense environment: the runs use this Python.
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import shutil
import subprocess
import sys
import time
from collections import deque
from datetime import datetime
from pathlib import Path

from pipeline.config import SIMULATION
from pipeline.plan import run_done


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("folder", type=Path, help="campaign folder with manifest.csv")
    ap.add_argument("--jobs", type=int, default=1, help="runs at the same time (default 1)")
    ap.add_argument("--limit", type=int, default=None, help="start at most this many runs")
    args = ap.parse_args()
    folder = args.folder.resolve()

    def log(msg):
        line = f"{datetime.now():%Y-%m-%d %H:%M:%S}  {msg}"
        print(line, flush=True)
        with open(folder / "queue.log", "a", encoding="utf-8") as f:
            f.write(line + "\n")

    lock = folder / "queue.lock"
    if lock.exists():
        sys.exit(f"{lock} exists: another queue is running on this folder (delete the file if it crashed)")
    lock.write_text(f"pid {os.getpid()} since {datetime.now():%Y-%m-%d %H:%M:%S}\n")
    try:
        with open(folder / "manifest.csv", encoding="utf-8") as f:
            rows = list(csv.DictReader(f))
        pending = deque(r for r in rows if not run_done(folder, r["name"]))
        if args.limit is not None:
            pending = deque(list(pending)[:args.limit])
        log(f"{len(pending)} of {len(rows)} runs to do, {args.jobs} at a time")
        running = {}
        stop_logged = False
        while pending or running:
            stop = (folder / "STOP").exists()
            if stop and not stop_logged and pending:
                log(f"STOP found: finishing {len(running)} running, {len(pending)} not started")
                stop_logged = True
            while pending and len(running) < args.jobs and not stop:
                r = pending.popleft()
                name = r["name"]
                cache = folder / "_tensors" / name
                cache.mkdir(parents=True, exist_ok=True)
                (folder / f"{name}.args.json").write_text(json.dumps(
                    {"args": json.loads(r["args"]), "physics": json.loads(r["physics"]), "tags": json.loads(r["tags"])},
                    indent=1), encoding="utf-8")
                cmd = [sys.executable, str(SIMULATION), *json.loads(r["args"]),
                       "--demag-cache-dir", str(cache), "--output-dir", str(folder), "--name", name]
                out = open(folder / f"{name}.log", "w", encoding="utf-8")
                proc = subprocess.Popen(cmd, stdout=out, stderr=subprocess.STDOUT, cwd=folder)
                running[name] = (proc, time.time(), out, cache)
                log(f"start {name}")
            for name, (proc, t0, out, cache) in list(running.items()):
                if proc.poll() is None:
                    continue
                out.close()
                shutil.rmtree(cache, ignore_errors=True)
                ok = proc.returncode == 0 and run_done(folder, name)
                minutes = (time.time() - t0) / 60
                with open(folder / "status.jsonl", "a", encoding="utf-8") as f:
                    f.write(json.dumps({"name": name, "ok": ok, "exit": proc.returncode, "minutes": round(minutes, 2),
                                        "finished": f"{datetime.now():%Y-%m-%d %H:%M:%S}"}) + "\n")
                log(f"{'done' if ok else 'FAILED'} {name} ({minutes:.1f} min, exit {proc.returncode})")
                del running[name]
            if stop and not running:
                break
            time.sleep(2)
        shutil.rmtree(folder / "_tensors", ignore_errors=True)
        left = sum(not run_done(folder, r["name"]) for r in rows)
        log(f"queue finished: {len(rows) - left} of {len(rows)} runs done")
        from pipeline.collect import collect
        n = collect([folder], folder / "metrics.csv")
        log(f"metrics.csv written ({n} runs)")
    finally:
        lock.unlink(missing_ok=True)


if __name__ == "__main__":
    main()
