"""Run a reduced, fixed-physics SST budget comparison on the PR solver."""

import argparse
import csv
import os
import re
import subprocess
import time
from pathlib import Path


def measure(binary, out, level, budget, damping, sweeps, limit=3000, post=False):
    tag = f"n{level}-b{budget}-d{damping}-s{sweeps}-i{limit}"
    if post:
        tag += "-post"
    path = out / (tag + ".log")
    cmd = [
        str(binary.resolve()),
        str(level),
        "tvd",
        "1",
        "0.2",
        "0.003",
        "10",
        str(limit),
        "0.15",
        str(damping),
        str(budget),
        str(sweeps),
    ]
    env = dict(os.environ, CFDX_TIMING="summary")
    for key in ("BFS_GRADED", "BFS_FULL_MESH", "BFS_CERT_POST"):
        env.pop(key, None)
    if post:
        env["BFS_CERT_POST"] = "1"
    with path.open("w") as log:
        start = time.perf_counter()
        try:
            status = subprocess.run(
                cmd,
                check=False,
                stdout=log,
                stderr=subprocess.STDOUT,
                env=env,
                timeout=60 if limit == 1 else 1200,
            ).returncode
        except subprocess.TimeoutExpired:
            status = 124
        elapsed = time.perf_counter() - start
    return summarize(path.read_text(), tag, elapsed, status)


def summarize(log, tag, elapsed, status):
    row = {"case": tag, "seconds": round(elapsed, 3), "status": status}
    for phase in (
        "scalar_assembly",
        "scalar_linear",
        "pressure_assembly",
        "pressure_linear",
    ):
        pattern = rf"TIMING_BATCH kind={phase} calls=(\d+) elapsed_us=(\d+)"
        data = re.findall(pattern, log)
        row[phase + "_calls"] = sum(int(a) for a, _ in data)
        row[phase + "_s"] = sum(int(b) for _, b in data) / 1e6
    row["fallbacks"] = log.count("fallback=provisional")
    row.update(iterations=None, continuity=None, Lr_over_step=None)
    if status == 0:
        if "SST converged=1 " not in log or not row["scalar_assembly_calls"]:
            raise ValueError(f"{tag}: missing convergence or timing evidence")
        line = next(s for s in log.splitlines() if s.startswith("BFS_SST "))
        data = dict(item.split("=") for item in line.split()[1:])
        for key in ("iterations", "continuity", "Lr_over_step"):
            row[key] = data[key]
    return row


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("--out", type=Path, default=Path("build/bfs_budget"))
    parser.add_argument("--level", type=int, default=4)
    parser.add_argument(
        "--certification",
        action="store_true",
        help="Compare certification triggers with a fixed SST budget",
    )
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    failed = False
    with (args.out / "results.csv").open("w", newline="") as stream:
        cases = [
            (20, 200, 1, False),
            (20, 1, 1, False),
            (20, 1, 3000, False),
            (2, 1, 3000, False),
        ]
        if args.certification:
            cases = [(2, 1, 3000, post) for post in (False, True)]
        for index, (budget, sweeps, limit, post) in enumerate(cases):
            row = measure(
                args.binary, args.out, args.level, budget, 0.5, sweeps, limit, post
            )
            if index == 0:
                writer = csv.DictWriter(stream, fieldnames=row.keys())
                writer.writeheader()
            writer.writerow(row)
            stream.flush()
            print(row, flush=True)
            failed |= row["status"] != 0 and not (limit == 1 and row["status"] == 4)
    raise SystemExit(int(failed))
