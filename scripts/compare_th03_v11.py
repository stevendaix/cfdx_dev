"""Reproducible A/B for dimensionless SST gates. No physical-qualification claim.

Fail-closed like the rest of the TH-03 family: controls are validated
before anything is created (exact types, bounded values, an executable
regular-file solver; the SST inner budget follows the production
solver's [10, 2000] contract).  Comparison artifacts are evidence: a
pre-existing case, log, solver output directory or ``results.json``
refuses the run before any write, and logs/results are created
exclusively, never following a symlink or hardlink.  Solver output is
capped, decoded lossily, and its failure records must be canonical
finite numbers or the comparison refuses to summarise them; the
results JSON is strict.  A timeout kills the solver's whole process
group so no orphan keeps writing evidence.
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

import h5py
from generate_th03_openfoam_blockmesh import make_structured_mesh, write_case

MAX_PATH_CHARS = 4096
MAX_LOG_BYTES = 16 << 20
MAX_SETUP_CHARS = 16 << 20
MAX_TIMEOUT_SECONDS = 86400.0
MAX_ITERATIONS = 100_000  # same bound as write_case's max_iterations
MIN_INNER_BUDGET = 10  # production solver contract for the SST budget
MAX_INNER_BUDGET = 2000
MAX_COUNT = 10_000_000
_VARIANTS = (
    ("legacy_diagnostic", False, 1.0e-9),
    ("relative_diagnostic", True, 1.0e-9),
    ("relative_strict_pressure", True, 1.0e-11),
)
_PATH_TYPES = (Path, PosixPath, WindowsPath)
# Broad captures on purpose: a malformed record must be detected and
# refused, not silently skipped or coerced by float()/int().
_PFAIL = re.compile(
    r"pressure-correction solve did not converge .*?relative=([^\s,)]+)"
)
_SFAIL = re.compile(
    r"SST update rejected:.*?iterations=([^\s,]+).*?"
    r"k_residual=([^\s,]+), omega_residual=([^\s,)]+)"
)
_COUNT_TOKEN = re.compile(r"(?:0|[1-9][0-9]{0,9})")
_RESIDUAL_TOKEN = re.compile(r"(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?")
_CLI_INT = re.compile(r"[+-]?[0-9]{1,18}")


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
    if "/" not in text and not os.path.lexists(text):
        # A bare name used to resolve against the working directory;
        # keep that, and fall back to PATH like the campaign script.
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
    return os.path.abspath(text)


def _checked_timeout(value: object) -> float:
    if type(value) not in (int, float):
        raise ValueError("invalid timeout")
    try:
        result = float(value)
    except OverflowError as exc:
        raise ValueError("invalid timeout") from exc
    if not math.isfinite(result) or not 0.0 < result <= MAX_TIMEOUT_SECONDS:
        raise ValueError("invalid timeout")
    return result


def _checked_count(value: object, label: str, low: int, high: int) -> int:
    if type(value) is not int or not low <= value <= high:
        raise ValueError(f"invalid {label}: expected an integer in [{low}, {high}]")
    return value


def _artifact_names() -> tuple[str, ...]:
    names = ["results.json"]
    for label, _mode, _target in _VARIANTS:
        names += [f"{label}.cfdx.h5", f"{label}.log", f"out_{label}"]
    return tuple(names)


def _refuse_existing_artifacts(output: str) -> None:
    for name in _artifact_names():
        if os.path.lexists(os.path.join(output, name)):
            raise ValueError(
                f"comparison artifact already exists: {name}; "
                "refusing to overwrite TH-03 comparison evidence"
            )


def _prepare_output(value: object) -> str:
    text = _path_text(value, "output")
    if os.path.lexists(text):
        # lstat: an output symlink (even to a directory) is refused, so
        # evidence is never redirected through a planted link.
        if not stat.S_ISDIR(os.lstat(text).st_mode):
            raise ValueError("output must be a directory")
    else:
        try:
            os.makedirs(text)
        except OSError as exc:
            raise ValueError("output directory cannot be created") from exc
    _refuse_existing_artifacts(text)
    return text


def _write_exclusive(path: str, payload: bytes, label: str) -> None:
    """Create a brand-new evidence file; never truncate or follow a link."""
    try:
        descriptor = os.open(
            path, os.O_WRONLY | os.O_CREAT | os.O_EXCL | os.O_NONBLOCK, 0o644
        )
    except FileExistsError as exc:
        raise ValueError(
            f"{label} already exists; refusing to overwrite TH-03 comparison evidence"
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


def _strict_object(pairs: list) -> dict:
    result = {}
    for key, value in pairs:
        if key in result:
            raise ValueError("invalid case setup: duplicate JSON key")
        result[key] = value
    return result


def _reject_constant(token: str) -> None:
    raise ValueError(f"invalid case setup: non-strict JSON constant {token}")


def _patch_case_setup(case: str, inner: int, mode: bool) -> None:
    """Rewrite the SST raw settings of the just-written case, strictly.

    The persisted setup is re-read before mutation: it must be strict
    JSON (no duplicates, no NaN/Infinity) with a ``raw_settings``
    mapping of strings, exactly the schema the solver consumes.
    """
    try:
        descriptor = os.open(case, os.O_RDWR | os.O_NONBLOCK)
    except OSError as exc:
        raise ValueError("case setup cannot be reopened") from exc
    try:
        if not stat.S_ISREG(os.fstat(descriptor).st_mode):
            raise ValueError("case setup is not a regular file")
        with os.fdopen(descriptor, "r+b") as stream:
            descriptor = -1
            with h5py.File(stream, "r+") as handle:
                raw = handle.attrs.get("case_setup_json")
                if isinstance(raw, bytes):
                    try:
                        raw = raw.decode("utf-8")
                    except UnicodeDecodeError as exc:
                        raise ValueError("invalid case setup encoding") from exc
                if type(raw) is not str or len(raw) > MAX_SETUP_CHARS:
                    raise ValueError("invalid case setup attribute")
                try:
                    setup = json.loads(
                        raw,
                        object_pairs_hook=_strict_object,
                        parse_constant=_reject_constant,
                    )
                except ValueError as exc:
                    if str(exc).startswith("invalid case setup"):
                        raise
                    raise ValueError("invalid case setup JSON") from exc
                numerics = setup.get("numerics") if type(setup) is dict else None
                settings = (
                    numerics.get("raw_settings") if type(numerics) is dict else None
                )
                if type(settings) is not dict or any(
                    type(key) is not str or type(value) is not str
                    for key, value in settings.items()
                ):
                    raise ValueError(
                        "invalid case setup: raw_settings must map strings to strings"
                    )
                settings["sst_transport_max_iterations"] = str(inner)
                settings["sst_picard_damping"] = "0.2"
                settings["sst_scale_aware_convergence"] = "true" if mode else "false"
                settings["pressure_face_interpolation"] = "projected"
                handle.attrs["case_setup_json"] = json.dumps(setup, allow_nan=False)
    except ValueError:
        raise
    except (OSError, RuntimeError) as exc:
        raise ValueError("case setup cannot be patched") from exc
    finally:
        if descriptor >= 0:
            os.close(descriptor)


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
            env={**os.environ, "CFDX_SST_DIAGNOSTICS": "1"},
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


def _checked_log_count(token: str) -> int:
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


def _failure_records(log: str) -> tuple[float | None, dict | None]:
    pressure = [_checked_residual(token) for token in _PFAIL.findall(log)]
    sst = [
        {
            "inner_iterations": _checked_log_count(iterations),
            "k_raw_residual": _checked_residual(k_residual),
            "omega_raw_residual": _checked_residual(omega_residual),
        }
        for iterations, k_residual, omega_residual in _SFAIL.findall(log)
    ]
    return (pressure[-1] if pressure else None, sst[-1] if sst else None)


def run(solver: Path, output: Path, timeout: int, iterations: int, inner: int):
    # Validate every control before creating anything, so a refused
    # comparison leaves no partial evidence behind.
    solver_text = _checked_solver(solver)
    checked_timeout = _checked_timeout(timeout)
    checked_iterations = _checked_count(iterations, "iterations", 1, MAX_ITERATIONS)
    checked_inner = _checked_count(
        inner, "sst inner budget", MIN_INNER_BUDGET, MAX_INNER_BUDGET
    )
    output_text = _prepare_output(output)

    results = []
    for label, mode, pressure_target in _VARIANTS:
        case = os.path.join(output_text, f"{label}.cfdx.h5")
        write_case(
            Path(case),
            make_structured_mesh("smoke"),
            mesh_source="OpenFOAM six-block reconstruction (smoke); not benchmark-qualified",
            max_iterations=checked_iterations,
            pressure_krylov="cg",
            pressure_preconditioner="native_amg",
            pressure_tolerance=pressure_target,
        )
        _patch_case_setup(case, checked_inner, mode)
        solver_output = os.path.join(output_text, f"out_{label}")
        try:
            # Pre-create the solver output directory exclusively (the
            # production solver's create_directories accepts an existing
            # directory), so a planted symlink cannot redirect its output.
            os.mkdir(solver_output)
        except OSError as exc:
            raise ValueError(
                "solver output directory cannot be created exclusively"
            ) from exc
        start = time.monotonic()
        exit_code, raw_log, timed_out, capped = _run_solver(
            [
                solver_text,
                "--mesh",
                case,
                "--output-dir",
                solver_output,
                "--iterations",
                str(checked_iterations),
                "--experimental-sst",
                "--benchmark-export",
            ],
            checked_timeout,
        )
        elapsed = time.monotonic() - start
        log = raw_log.decode("utf-8", errors="replace")
        _write_exclusive(
            os.path.join(output_text, f"{label}.log"),
            log.encode("utf-8"),
            "comparison log",
        )
        if capped:
            raise ValueError(
                f"solver log exceeds {MAX_LOG_BYTES} bytes; refusing to summarise"
            )
        last_pressure_failure, last_sst_failure = _failure_records(log)
        results.append(
            {
                "variant": label,
                "pressure_target": pressure_target,
                "dimensionless_sst": mode,
                "sst_inner_budget": checked_inner,
                "return_code": exit_code,
                "timeout": timed_out,
                "elapsed_seconds": round(elapsed, 3),
                "last_pressure_relative_failure": last_pressure_failure,
                "last_sst_failure": last_sst_failure,
                "physical_validation": "NOT_QUALIFIED",
                "cf_cp_xr": None,
            }
        )
    payload = (json.dumps(results, indent=2, allow_nan=False) + "\n").encode("utf-8")
    _write_exclusive(
        os.path.join(output_text, "results.json"), payload, "comparison results"
    )
    return results


def _cli_int(text: str, label: str) -> int:
    if _CLI_INT.fullmatch(text) is None:
        raise ValueError(f"invalid {label}: canonical decimal integer required")
    return int(text)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--solver", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--timeout", default="45")
    parser.add_argument("--iterations", default="2")
    parser.add_argument("--sst-inner-budget", default="100")
    args = parser.parse_args(argv)
    try:
        results = run(
            args.solver,
            args.output,
            _cli_int(args.timeout, "timeout"),
            _cli_int(args.iterations, "iterations"),
            _cli_int(args.sst_inner_budget, "sst inner budget"),
        )
        print(json.dumps(results, indent=2, allow_nan=False))
    except (ArithmeticError, OSError, ValueError) as exc:
        print(f"compare_th03_v11 ERROR: {exc}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
