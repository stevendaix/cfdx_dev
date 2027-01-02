"""Fail-closed three-grid TH-03 pressure campaign; never guesses Cf, Cp or xr/h.

Controls are validated before anything is created (exact types, finite
bounded values, distinct known grids, an executable regular-file solver).
Campaign artifacts are evidence: a pre-existing case, log, solver output
directory or ``campaign.json`` refuses the run before any write, and the
log/summary are created exclusively, never following a symlink or
hardlink.  Solver output is capped, decoded lossily instead of crashing,
and its pressure records must be canonical finite numbers or the campaign
refuses to summarise them; the summary JSON is strict.  A timeout kills
the solver's whole process group so no orphan keeps writing evidence.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import re
import select
import shutil
import signal
import stat
import subprocess
import sys
import time
import unicodedata
from pathlib import Path, PosixPath, WindowsPath

from audit_th03_case_contract_v10 import audit as audit_input_contract
from generate_th03_openfoam_blockmesh import make_structured_mesh, write_case

MAX_PATH_CHARS = 4096
MAX_LOG_BYTES = 16 << 20
MAX_TIMEOUT_SECONDS = 86400.0
MAX_COUNT = 10_000_000
_GRIDS = ("smoke", "coarse", "medium", "full")
_PATH_TYPES = (Path, PosixPath, WindowsPath)
# Broad captures on purpose: a malformed record must be detected and
# refused, not silently skipped or coerced by float()/int().
_RESIDUAL = re.compile(
    r"pressure-correction solve did not converge .*?"
    r"iterations=([^\s,]+), residual=([^\s,]+), relative=([^\s,)]+)"
)
_ACCEPTED = re.compile(
    r"INCOMPRESSIBLE_ITER iter=([^\s]+).*?"
    r"pressure_linear_iterations=([^\s]+) pressure_relative_residual=([^\s]+)"
)
_COUNT_TOKEN = re.compile(r"(?:0|[1-9][0-9]{0,9})")
_RESIDUAL_TOKEN = re.compile(r"(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?")
_CLI_NUMBER = re.compile(r"[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?")


def _path_text(value: object, label: str) -> str:
    if type(value) is str:
        text = value
    elif type(value) in _PATH_TYPES:
        text = str(value)
    else:
        raise ValueError(f"invalid {label} path")
    if (
        not text
        or len(text) > MAX_PATH_CHARS
        or text != text.strip()
        or text in (".", "..", "/")
        or text.startswith("//")
        or text.endswith("/")
        or any(
            unicodedata.category(char) in {"Cc", "Cf", "Cs", "Zl", "Zp"}
            for char in text
        )
        or any(len(part.encode("utf-8")) > 255 for part in text.split("/"))
    ):
        raise ValueError(f"invalid {label} path")
    return text


def _checked_solver(value: object) -> str:
    text = _path_text(value, "solver")
    if "/" not in text:
        found = shutil.which(text)
        if found is None:
            raise ValueError("solver executable not found")
        text = found
    try:
        info = os.stat(text)  # a solver symlink to a regular file is fine
    except OSError as exc:
        raise ValueError("solver executable not found") from exc
    if not stat.S_ISREG(info.st_mode) or not os.access(text, os.X_OK):
        raise ValueError("solver must be an executable regular file")
    return text


def _checked_number(value: object, label: str, high: float) -> float:
    if type(value) not in (int, float):
        raise ValueError(f"invalid {label}")
    try:
        result = float(value)
    except OverflowError as exc:
        raise ValueError(f"invalid {label}") from exc
    if not math.isfinite(result) or not 0.0 < result <= high:
        raise ValueError(f"invalid {label}")
    return result


def _checked_grids(value: object) -> tuple[str, ...]:
    if type(value) not in (tuple, list) or not value:
        raise ValueError("invalid grids: a non-empty tuple/list is required")
    if any(type(grid) is not str or grid not in _GRIDS for grid in value):
        raise ValueError(f"invalid grids: expected values from {_GRIDS}")
    if len(set(value)) != len(value):
        raise ValueError("invalid grids: duplicates are not a grid campaign")
    return tuple(value)


def _artifact_names(grids: tuple[str, ...]) -> tuple[str, ...]:
    names = ["campaign.json"]
    for grid in grids:
        names += [f"th03_{grid}.cfdx.h5", f"{grid}.log", f"out_{grid}"]
    return tuple(names)


def _refuse_existing_artifacts(output: str, grids: tuple[str, ...]) -> None:
    for name in _artifact_names(grids):
        if os.path.lexists(os.path.join(output, name)):
            raise ValueError(
                f"campaign artifact already exists: {name}; "
                "refusing to overwrite TH-03 campaign evidence"
            )


def _prepare_output(value: object, grids: tuple[str, ...]) -> str:
    text = _path_text(value, "output")
    if os.path.lexists(text):
        # lstat: an output symlink (even to a directory) is refused, so
        # evidence is never redirected through a planted link.
        if not stat.S_ISDIR(os.lstat(text).st_mode):
            raise ValueError("output must be a directory")
        _refuse_existing_artifacts(text, grids)
    else:
        try:
            os.makedirs(text)
        except OSError as exc:
            raise ValueError("output directory cannot be created") from exc
        _refuse_existing_artifacts(text, grids)
    return text


def _write_exclusive(path: str, payload: bytes, label: str) -> None:
    """Create a brand-new evidence file; never truncate or follow a link."""
    try:
        descriptor = os.open(
            path, os.O_WRONLY | os.O_CREAT | os.O_EXCL | os.O_NONBLOCK, 0o644
        )
    except FileExistsError as exc:
        raise ValueError(
            f"{label} already exists; refusing to overwrite TH-03 campaign evidence"
        ) from exc
    except OSError as exc:
        raise ValueError(f"{label} cannot be created") from exc
    created = os.fstat(descriptor)
    try:
        with os.fdopen(descriptor, "wb") as stream:
            stream.write(payload)
            stream.flush()
            os.fsync(stream.fileno())
    except BaseException:
        try:
            current = os.stat(path)
            if (created.st_dev, created.st_ino) == (current.st_dev, current.st_ino):
                os.unlink(path)
        except OSError:
            pass
        raise


def _kill_group(process: subprocess.Popen) -> None:
    try:
        os.killpg(process.pid, signal.SIGKILL)
    except (ProcessLookupError, PermissionError, OSError):
        try:
            process.kill()
        except OSError:
            pass


def _run_solver(
    command: list[str], timeout: float
) -> tuple[int | None, bytes, bool, bool]:
    """Run the solver with a capped log; return (code, log, timed_out, capped)."""
    try:
        process = subprocess.Popen(
            command,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            start_new_session=True,
        )
    except OSError as exc:
        raise ValueError("solver cannot be executed") from exc
    assert process.stdout is not None
    descriptor = process.stdout.fileno()
    os.set_blocking(descriptor, False)
    deadline = time.monotonic() + timeout
    log = bytearray()
    timed_out = False
    capped = False
    eof = False
    while not eof:
        remaining = deadline - time.monotonic()
        if remaining <= 0:
            timed_out = True
            _kill_group(process)
            break
        readable, _, _ = select.select([descriptor], [], [], min(remaining, 0.05))
        if not readable:
            if process.poll() is not None:
                # Solver exited but a descendant holds the pipe open; the
                # deadline above still bounds the wait for its output.
                continue
            continue
        try:
            chunk = os.read(descriptor, 65536)
        except BlockingIOError:
            continue
        except OSError:
            break
        if not chunk:
            eof = True
            break
        room = MAX_LOG_BYTES - len(log)
        if len(chunk) > room:
            log += chunk[:room]
            capped = True
            _kill_group(process)
            break
        log += chunk
    if eof and not timed_out and not capped:
        try:
            process.wait(timeout=max(0.0, deadline - time.monotonic()))
        except subprocess.TimeoutExpired:
            timed_out = True
            _kill_group(process)
    try:
        process.wait(timeout=10)
    except subprocess.TimeoutExpired:
        _kill_group(process)
        process.wait()
    process.stdout.close()
    code = None if timed_out else process.returncode
    return code, bytes(log), timed_out, capped


def _checked_count(token: str) -> int:
    if _COUNT_TOKEN.fullmatch(token) is None:
        raise ValueError("solver log contains a malformed iteration count")
    value = int(token)
    if value > MAX_COUNT:
        raise ValueError("solver log contains an implausible iteration count")
    return value


def _checked_residual(token: str) -> float:
    if len(token) > 64 or _RESIDUAL_TOKEN.fullmatch(token) is None:
        raise ValueError("solver log contains a malformed residual")
    value = float(token)
    if not math.isfinite(value) or value < 0.0:
        raise ValueError("solver log contains a non-finite residual")
    return value


def _pressure_records(log: str) -> tuple[dict | None, dict | None]:
    failures = [
        {
            "iterations": _checked_count(iterations),
            "absolute_residual": _checked_residual(absolute),
            "relative_residual": _checked_residual(relative),
        }
        for iterations, absolute, relative in _RESIDUAL.findall(log)
    ]
    accepted = [
        {
            "outer_iteration": _checked_count(outer),
            "linear_iterations": _checked_count(linear),
            "relative_residual": _checked_residual(relative),
        }
        for outer, linear, relative in _ACCEPTED.findall(log)
    ]
    return (failures[-1] if failures else None, accepted[-1] if accepted else None)


def _checked_contract(contract: object, grid: str) -> dict:
    if type(contract) is not dict:
        raise ValueError("invalid input contract")
    checks = contract.get("checks")
    physics = contract.get("physics")
    ratio = physics.get("inlet_nut_over_nu") if type(physics) is dict else None
    if (
        contract.get("mesh_status") not in ("SURROGATE_GEOMETRY_ONLY", "FAIL_GEOMETRY")
        or type(checks) is not dict
        or not checks
        or any(
            type(key) is not str or type(value) is not bool
            for key, value in checks.items()
        )
        or type(ratio) not in (int, float)
        or not math.isfinite(ratio)
        or ratio <= 0
        or type(contract.get("experimental_comparability")) is not str
        or not contract["experimental_comparability"]
    ):
        raise ValueError("invalid input contract")
    if contract["mesh_status"] == "FAIL_GEOMETRY":
        raise ValueError(f"TH-03 mesh geometry invalid on {grid}")
    return contract


def campaign(
    solver: Path, output: Path, timeout: float, tolerance: float, grids: tuple[str, ...]
) -> dict:
    # Validate every control before creating anything, so a refused
    # campaign leaves no partial evidence behind.
    solver_text = _checked_solver(solver)
    checked_timeout = _checked_number(timeout, "timeout", MAX_TIMEOUT_SECONDS)
    checked_tolerance = _checked_number(tolerance, "pressure tolerance", 1.0)
    checked_grids = _checked_grids(grids)
    output_text = _prepare_output(output, checked_grids)

    results = []
    for grid in checked_grids:
        mesh = make_structured_mesh(grid)
        cells = mesh.get("n_cells") if type(mesh) is dict else None
        if type(cells) is not int or not 1 <= cells <= 100_000_000:
            raise ValueError("invalid TH-03 mesh cell count")
        case = os.path.join(output_text, f"th03_{grid}.cfdx.h5")
        write_case(
            Path(case),
            mesh,
            mesh_source=f"OpenFOAM six-block reconstruction ({grid}); not exact blockMesh",
            max_iterations=2,
            pressure_krylov="cg",
            pressure_preconditioner="native_amg",
            pressure_tolerance=checked_tolerance,
        )
        input_contract = _checked_contract(audit_input_contract(Path(case)), grid)
        solver_output = os.path.join(output_text, f"out_{grid}")
        try:
            # Pre-create the solver output directory exclusively (the
            # production solver's create_directories accepts an existing
            # directory), so a planted symlink cannot redirect its output.
            os.mkdir(solver_output)
        except OSError as exc:
            raise ValueError(
                "solver output directory cannot be created exclusively"
            ) from exc
        code, raw_log, timed_out, capped = _run_solver(
            [
                solver_text,
                "--mesh",
                case,
                "--output-dir",
                solver_output,
                "--iterations",
                "2",
                "--experimental-sst",
                "--benchmark-export",
            ],
            checked_timeout,
        )
        log = raw_log.decode("utf-8", errors="replace")
        _write_exclusive(
            os.path.join(output_text, f"{grid}.log"),
            log.encode("utf-8"),
            "campaign log",
        )
        if capped:
            raise ValueError(
                f"solver log exceeds {MAX_LOG_BYTES} bytes; refusing to summarise"
            )
        last_failure, last_accepted = _pressure_records(log)
        results.append(
            {
                "grid": grid,
                "cells": cells,
                "timeout": timed_out,
                "input_contract_checks": input_contract["checks"],
                "inlet_eddy_viscosity_ratio": input_contract["physics"][
                    "inlet_nut_over_nu"
                ],
                "experimental_input_comparability": input_contract[
                    "experimental_comparability"
                ],
                "return_code": code,
                "last_pressure_failure": last_failure,
                "last_accepted_pressure_iteration": last_accepted,
                "physical_qualification": "NOT_QUALIFIED",
                "log": f"{grid}.log",
            }
        )
    summary = {
        "benchmark": "TH-03",
        "input_lineage": "OpenFOAM v2606 six-block reconstruction, not exact native blockMesh",
        "pressure_target": checked_tolerance,
        "results": results,
        "spatial_convergence": "NOT_AVAILABLE",
        "cf_cp_reattachment": "NOT_QUALIFIED",
        "reason": "No accepted SST/2nd-order/multi-grid physically converged fields or matched inlet profiles",
    }
    payload = (json.dumps(summary, indent=2, allow_nan=False) + "\n").encode("utf-8")
    _write_exclusive(
        os.path.join(output_text, "campaign.json"), payload, "campaign summary"
    )
    return summary


def _cli_number(text: str, label: str) -> float:
    if len(text) > 64 or _CLI_NUMBER.fullmatch(text) is None:
        raise ValueError(f"invalid {label}: canonical decimal required")
    value = float(text)
    if not math.isfinite(value):
        raise ValueError(f"invalid {label}")
    return value


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--solver", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--timeout", default="90")
    parser.add_argument("--pressure-tolerance", default="1e-11")
    parser.add_argument(
        "--grids",
        nargs="+",
        choices=list(_GRIDS),
        default=["smoke", "coarse", "full"],
    )
    args = parser.parse_args(argv)
    try:
        data = campaign(
            args.solver,
            args.output,
            _cli_number(args.timeout, "timeout"),
            _cli_number(args.pressure_tolerance, "pressure tolerance"),
            tuple(args.grids),
        )
        print(json.dumps(data, indent=2, allow_nan=False))
    except (ArithmeticError, OSError, ValueError) as exc:
        print(f"TH-03 pressure campaign ERROR: {exc}", file=sys.stderr)
        return 2
    return 2  # No physically qualified three-grid campaign exists in this patch.


if __name__ == "__main__":
    raise SystemExit(main())
