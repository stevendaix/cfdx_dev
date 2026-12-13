"""Summarize opt-in BFS wall timings, including rejected linear attempts.

These diagnostic phases are nested: linear scopes include setup/refresh
and SST/pressure outer phases include assembly and solves. Never add all
columns to infer total time. The executable wall clock is authoritative.
"""

from __future__ import annotations

import argparse
import json
import re
from collections import Counter
from pathlib import Path

DETAIL = re.compile(r"TIMING_DETAIL kind=(\w+) elapsed_us=(\d+)")
BATCH = re.compile(r"TIMING_BATCH kind=(\w+) calls=([1-9]\d*) elapsed_us=(\d+)")
OUTER = re.compile(
    r"TIMING iter=(\d+) total_us=(\d+) mom_us=(\d+) pres_us=(\d+) "
    r"sst_us=(\d+) audit_us=(\d+) attempts=(\d+)"
)
PHASES = (
    "scalar_assembly",
    "pressure_assembly",
    "scalar_linear",
    "pressure_linear",
    "preconditioner_setup",
    "preconditioner_refresh",
)


def summarize(
    log: str,
    wall_seconds: float,
    physical_qualified: bool,
    *,
    nonlinear_certified: bool = False,
) -> dict:
    if not 0 <= wall_seconds < float("inf"):
        raise ValueError("Invalid measured wall time")
    calls: Counter[str] = Counter()
    micros: Counter[str] = Counter()
    outer = {}
    for line in log.splitlines():
        if line.startswith("TIMING_DETAIL "):
            match = DETAIL.fullmatch(line)
            if match is None or match[1] not in PHASES:
                raise ValueError(f"Malformed timing detail: {line}")
            calls[match[1]] += 1
            micros[match[1]] += int(match[2])
        elif line.startswith("TIMING_BATCH "):
            match = BATCH.fullmatch(line)
            if match is None or match[1] not in PHASES:
                raise ValueError(f"Malformed timing batch: {line}")
            calls[match[1]] += int(match[2])
            micros[match[1]] += int(match[3])
        elif line.startswith("TIMING iter="):
            match = OUTER.fullmatch(line)
            if match is None:
                raise ValueError(f"Malformed outer timing: {line}")
            values = tuple(map(int, match.groups()))
            if values[0] in outer:
                raise ValueError("Duplicate committed iteration timing")
            outer[values[0]] = values[1:]
    names = ("total", "momentum", "pressure", "sst", "audit", "attempts")
    committed = {
        name: sum(row[i] for row in outer.values()) for i, name in enumerate(names)
    }
    return {
        "schema": "CFDX-TH03-TIMING/1",
        "wall_seconds": wall_seconds,
        "physical_qualified": physical_qualified,
        "nonlinear_v8_certified": nonlinear_certified,
        "time_to_nonlinear_convergence_seconds": wall_seconds
        if nonlinear_certified
        else None,
        "time_to_qualified_solution_seconds": wall_seconds
        if physical_qualified
        else None,
        "committed_outer_iterations_observed": len(outer) if outer else None,
        "committed_outer_timing_us": {name: committed[name] for name in names[:-1]}
        if outer
        else None,
        "attempts_in_committed_iterations": committed["attempts"] if outer else None,
        "detail": {
            phase: {"calls": calls[phase], "seconds": micros[phase] / 1e6}
            if calls[phase]
            else None
            for phase in PHASES
        },
        "scope": (
            "Detail includes completed scopes in rejected attempts. Outer timing "
            "includes retries only for committed iterations; incomplete terminal "
            "attempts may be missing. Setup/refresh is nested in linear scopes; "
            "assembly and solves can be nested in SST and pressure outer phases. "
            "Pressure assembly ends at first solve dispatch; other work and direct "
            "paths may be uninstrumented. Do not sum overlapping phases."
        ),
    }


def main() -> int:
    argparser = argparse.ArgumentParser(description=__doc__)
    argparser.add_argument("out", type=Path)
    out = argparser.parse_args().out
    comparison = json.loads((out / "comparison.json").read_text())
    physical_path = out / "physical-evidence.json"
    physical = json.loads(physical_path.read_text()) if physical_path.exists() else {}
    qualified = (
        comparison["cfdx_exit_code"] == 0
        and comparison["physical_gate_exit_code"] == 0
        and physical.get("physical_validation") == "QUALIFIED"
    )
    report = summarize(
        (out / "cfdx.log").read_text(errors="replace"),
        float(comparison["cfdx_wall_seconds_raw"]),
        qualified,
        nonlinear_certified=(
            comparison["cfdx_exit_code"] == 0
            and physical.get("v8_nonlinear_certificate_passed") is True
        ),
    )
    (out / "timing-summary.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
