"""Reproduce V64 read-only 2x2 momentum/SST attribution on the SAME BFS input.

Runs one native C++ baseline (V51 only) and one V64 C++ diagnostic (V51+V64).
The post-SST nonlinear solver remains unchanged. Non-convergence exit code is
recorded, not turned into a physical PASS. Complete input SHA and original
committed nonlinear evidence must match; partial/timeout runs fail closed.

Fail-closed contract:
- solver and case are regular non-symlink files (solver executable, never
  the same file), hashed before, between and after the two runs, so a
  mutated input or binary is refused instead of credited as same-input;
- the output directory is fresh, under real (non-symlink) ancestors, and
  ``result.json`` is published atomically without overwriting anything a
  solver run may have planted there;
- inherited ``CFDX_*`` environment is scrubbed entirely, so the only
  difference between the runs is ``CFDX_FPHYS_CAUSAL_V64=1``;
- each run is wall-clock bounded, killed as a process group on timeout,
  and its combined log is capped while streaming;
- exactly the nine producer traces of the bounded one-iteration replay
  must be present, producer-shaped and identical in both runs (four
  BFS_PHASE_V10 phases, FPHYS V51 closed, POST_SST_MOMENTUM,
  INCOMPRESSIBLE_ITER, GLOBAL_NONLINEAR_V8 and its COMMITTED V13 twin);
  causal records appear only in the diagnostic run, at iteration 1;
- exit codes follow the production semantics (0 converged, 1 completed
  without convergence, 2 execution error): equal in both runs, never a
  signal death, and 0 only with a converged committed certificate.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import re
import selectors
import signal
import stat
import subprocess
import sys
import time
from pathlib import Path
from typing import Any

if __package__ == "scripts":
    from scripts.analyze_bfs_causal_v64 import parse
else:
    from analyze_bfs_causal_v64 import parse

AUDITED_PREFIXES = (
    "BFS_PHASE_V10 ",
    "FPHYS_CANDIDATE_V51 ",
    "POST_SST_MOMENTUM ",
    "INCOMPRESSIBLE_ITER ",
    "GLOBAL_NONLINEAR_V8 ",
    "GLOBAL_NONLINEAR_COMMITTED_V13 ",
)
_MAX_LOG_BYTES = 64 * 1024 * 1024
_MAX_LINE_CHARS = 1024 * 1024
_MAX_PATH_CHARS = 4096
_MAX_TIMEOUT = 3600.0
_INTEGER = re.compile(r"(?:0|[1-9][0-9]*)")
# C++ stream default/scientific formatting of a finite double; inf and nan
# tokens are never producer-shaped evidence here.
_NUMBER = re.compile(r"-?(?:0|[1-9][0-9]*)(?:\.[0-9]+)?(?:[eE][+-]?[0-9]+)?")
_TOKEN = re.compile(r"[A-Za-z0-9_.\-]+")
_TIMEOUT_TOKEN = re.compile(r"(?:0|[1-9][0-9]*)(?:\.[0-9]+)?(?:[eE][+-]?[0-9]+)?")


def _clean_path(text: object, label: str) -> Path:
    if not isinstance(text, str) or not text or len(text) > _MAX_PATH_CHARS:
        raise ValueError(f"{label}: invalid path")
    if any(ord(char) < 32 or ord(char) == 127 for char in text):
        raise ValueError(f"{label}: invalid path")
    return Path(text)


def _require_regular(path: Path, label: str, executable: bool = False) -> Path:
    try:
        info = path.lstat()
    except OSError as exc:
        raise ValueError(f"{label}: missing or unreadable file") from exc
    if stat.S_ISLNK(info.st_mode) or not stat.S_ISREG(info.st_mode):
        raise ValueError(f"{label}: must be a regular non-symlink file")
    if not info.st_size:
        raise ValueError(f"{label}: empty file")
    if executable and not os.access(path, os.X_OK):
        raise ValueError(f"{label}: not executable")
    return path


def sha256(path: Path) -> str:
    """SHA-256 of a regular non-symlink file, via a no-follow descriptor."""
    _require_regular(path, "hashed file")
    info = path.lstat()
    descriptor = os.open(path, os.O_RDONLY | os.O_NOFOLLOW | os.O_NONBLOCK)
    digest = hashlib.sha256()
    try:
        opened = os.fstat(descriptor)
        if not stat.S_ISREG(opened.st_mode) or (opened.st_dev, opened.st_ino) != (
            info.st_dev,
            info.st_ino,
        ):
            raise ValueError("hashed file: must be a regular non-symlink file")
        while True:
            chunk = os.read(descriptor, 1024 * 1024)
            if not chunk:
                break
            digest.update(chunk)
    finally:
        os.close(descriptor)
    return digest.hexdigest()


def _check_ancestors(path: Path, label: str) -> None:
    absolute = path if path.is_absolute() else Path.cwd() / path
    current = Path(absolute.anchor)
    for part in absolute.parts[1:-1]:
        current = current / part
        try:
            info = current.lstat()
        except FileNotFoundError:
            return
        except OSError as exc:
            raise ValueError(f"{label}: ancestor is not accessible") from exc
        if stat.S_ISLNK(info.st_mode) or not stat.S_ISDIR(info.st_mode):
            raise ValueError(f"{label}: ancestor must be a real directory")


def _prepare_output(out: Path) -> Path:
    if os.path.lexists(out):
        raise ValueError("refusing existing evidence output directory")
    _check_ancestors(out, "output")
    try:
        out.mkdir(parents=True)
    except OSError as exc:
        raise ValueError("output: cannot create directory") from exc
    _check_ancestors(out, "output")
    info = out.lstat()
    if stat.S_ISLNK(info.st_mode) or not stat.S_ISDIR(info.st_mode):
        raise ValueError("output: must be a real directory")
    return out


def _stop(child: subprocess.Popen) -> None:
    if child.poll() is None:
        for sig, grace in ((signal.SIGTERM, 2.0), (signal.SIGKILL, 5.0)):
            try:
                os.killpg(child.pid, sig)
            except (ProcessLookupError, PermissionError):
                break
            try:
                child.wait(timeout=grace)
                break
            except subprocess.TimeoutExpired:
                continue
    child.wait()


def run(
    solver: Path,
    case: Path,
    folder: Path,
    diagnostic: bool,
    timeout: float,
) -> dict[str, Any]:
    folder.mkdir(parents=False, exist_ok=False)
    log = folder / "solver.log"
    env = {k: v for k, v in os.environ.items() if not k.startswith("CFDX_")}
    env["CFDX_FPHYS_CANDIDATE_V51"] = "1"
    env["CFDX_BFS_STAGE_TRACE"] = "1"
    if diagnostic:
        env["CFDX_FPHYS_CAUSAL_V64"] = "1"
    cmd = [
        str(solver),
        "--mesh",
        str(case),
        "--iterations",
        "1",
        "--experimental-sst",
        "--output-dir",
        str(folder / "run"),
    ]
    deadline = time.monotonic() + timeout
    chunks: list[bytes] = []
    total = 0
    failure: str | None = None
    descriptor = os.open(
        log, os.O_WRONLY | os.O_CREAT | os.O_EXCL | os.O_NOFOLLOW, 0o644
    )
    with os.fdopen(descriptor, "wb") as sink:
        try:
            child = subprocess.Popen(
                cmd,
                env=env,
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                start_new_session=True,
            )
        except OSError as exc:
            raise ValueError(f"cannot launch solver: {exc}") from exc
        selector = selectors.DefaultSelector()
        assert child.stdout is not None
        selector.register(child.stdout, selectors.EVENT_READ)
        try:
            while selector.get_map():
                remaining = deadline - time.monotonic()
                if remaining <= 0:
                    failure = "solver run timed out"
                    break
                events = selector.select(timeout=min(0.25, remaining))
                if not events:
                    if child.poll() is not None:
                        break
                    continue
                for key, _ in events:
                    chunk = os.read(key.fd, 65536)
                    if not chunk:
                        selector.unregister(key.fileobj)
                        continue
                    total += len(chunk)
                    if total > _MAX_LOG_BYTES:
                        failure = "solver log exceeds the size bound"
                        break
                    chunks.append(chunk)
                    sink.write(chunk)
                if failure is not None:
                    break
        finally:
            if failure is not None or child.poll() is None:
                if failure is None and time.monotonic() > deadline:
                    failure = "solver run timed out"
                _stop(child)
            else:
                child.wait()
            selector.close()
            child.stdout.close()
        sink.flush()
        os.fsync(sink.fileno())
    if failure is not None:
        raise ValueError(failure)
    raw = b"".join(chunks)
    # The file on disk must be exactly the stream that was validated; a
    # solver appending to its own log through the output path is refused.
    info = log.lstat()
    if (
        stat.S_ISLNK(info.st_mode)
        or not stat.S_ISREG(info.st_mode)
        or info.st_size != total
        or (total and sha256(log) != hashlib.sha256(raw).hexdigest())
    ):
        raise ValueError("solver log was altered during the run")
    try:
        text = raw.decode("utf-8")
    except UnicodeDecodeError as exc:
        raise ValueError("solver log is not UTF-8 text") from exc
    if "\x00" in text or "\r" in text:
        raise ValueError("solver log holds NUL/CR bytes")
    if any(len(line) > _MAX_LINE_CHARS for line in text.split("\n")):
        raise ValueError("solver log holds an overlong line")
    return {
        "exit_code": child.returncode,
        "log": str(log),
        "log_sha256": hashlib.sha256(raw).hexdigest(),
        "cmd": cmd,
        "text": text,
    }


def _record(line: str, marker: str, keys: tuple[str, ...]) -> dict[str, str]:
    parts = line.split(" ")
    if len(parts) != len(keys) + 1 or parts[0] != marker:
        raise ValueError(f"incomplete {marker} evidence record")
    raw: dict[str, str] = {}
    for piece, key in zip(parts[1:], keys, strict=True):
        name, separator, value = piece.partition("=")
        if separator != "=" or name != key or not value or "=" in value:
            raise ValueError(f"malformed {marker} evidence record")
        raw[key] = value
    return raw


def _int(token: str, field: str, low: int, high: int = 10**12) -> int:
    if len(token) > 19 or _INTEGER.fullmatch(token) is None:
        raise ValueError(f"invalid integer evidence: {field}")
    value = int(token)
    if not low <= value <= high:
        raise ValueError(f"invalid integer evidence: {field}")
    return value


def _num(token: str, field: str, low: float = 0.0) -> float:
    if _NUMBER.fullmatch(token) is None:
        raise ValueError(f"invalid numeric evidence: {field}")
    value = float(token)
    if not math.isfinite(value) or value < low:
        raise ValueError(f"invalid numeric evidence: {field}")
    return value


def _flag(token: str, field: str) -> bool:
    if token not in ("0", "1"):
        raise ValueError(f"invalid flag evidence: {field}")
    return token == "1"


def _audited(text: str, diagnostic: bool) -> tuple[list[str], int, bool]:
    """Validate the nine producer traces; return (lines, cells, converged)."""
    lines = text.split("\n")
    markers = tuple(prefix.rstrip() for prefix in AUDITED_PREFIXES)
    for line in lines:
        if "qualified=1" in line.split():
            raise ValueError("solver log falsely claims qualification")
        if not diagnostic and "BFS_CAUSAL" in line:
            raise ValueError("causal records leaked into the baseline run")
        for marker in markers:
            if (marker + " ") in line and not line.startswith(marker + " "):
                raise ValueError(f"unanchored {marker} evidence")
    audited = [line for line in lines if line.startswith(AUDITED_PREFIXES)]
    if len(audited) != 9:
        raise ValueError(f"expected the nine producer traces, found {len(audited)}")
    by_marker: dict[str, list[str]] = {}
    for line in audited:
        by_marker.setdefault(line.split(" ", 1)[0], []).append(line)
    expected_counts = {
        "BFS_PHASE_V10": 4,
        "FPHYS_CANDIDATE_V51": 1,
        "POST_SST_MOMENTUM": 1,
        "INCOMPRESSIBLE_ITER": 1,
        "GLOBAL_NONLINEAR_V8": 1,
        "GLOBAL_NONLINEAR_COMMITTED_V13": 1,
    }
    if {k: len(v) for k, v in by_marker.items()} != expected_counts:
        raise ValueError("producer trace counts do not match the bounded replay")
    sequence = [
        line.split(" ", 1)[0]
        for line in audited
        if not line.startswith("INCOMPRESSIBLE_ITER ")
    ]
    if sequence != [
        "BFS_PHASE_V10",
        "BFS_PHASE_V10",
        "BFS_PHASE_V10",
        "BFS_PHASE_V10",
        "FPHYS_CANDIDATE_V51",
        "POST_SST_MOMENTUM",
        "GLOBAL_NONLINEAR_V8",
        "GLOBAL_NONLINEAR_COMMITTED_V13",
    ]:
        raise ValueError("producer traces out of order")

    phases = by_marker["BFS_PHASE_V10"]
    begin = _record(phases[0], "BFS_PHASE_V10", ("iteration", "phase"))
    if begin != {"iteration": "1", "phase": "COUPLED_LINEAR_BEGIN"}:
        raise ValueError("coupled phase begin is not the bounded first step")
    coupled = _record(
        phases[1],
        "BFS_PHASE_V10",
        (
            "iteration",
            "phase",
            "status",
            "iterations",
            "true_relative",
            "actual_krylov",
            "actual_preconditioner",
            "resolved_schur",
        ),
    )
    if coupled["iteration"] != "1" or coupled["phase"] != "COUPLED_LINEAR_END":
        raise ValueError("coupled phase end is not the bounded first step")
    _int(coupled["status"], "status", 0, 1000)
    _int(coupled["iterations"], "iterations", 0, 10_000_000)
    _num(coupled["true_relative"], "true_relative")
    for key in ("actual_krylov", "actual_preconditioner", "resolved_schur"):
        if _TOKEN.fullmatch(coupled[key]) is None:
            raise ValueError(f"invalid token evidence: {key}")
    sst_begin = _record(
        phases[2], "BFS_PHASE_V10", ("iteration", "phase", "budget", "target")
    )
    if sst_begin["iteration"] != "1" or sst_begin["phase"] != "SST_TRANSPORT_BEGIN":
        raise ValueError("SST phase begin is not the bounded first step")
    budget = _int(sst_begin["budget"], "budget", 1, 10_000_000)
    if _num(sst_begin["target"], "target") <= 0.0:
        raise ValueError("SST transport target must be positive")
    sst_end = _record(
        phases[3],
        "BFS_PHASE_V10",
        (
            "iteration",
            "phase",
            "committed",
            "converged",
            "iterations",
            "k_residual",
            "omega_residual",
            "k_floor_events",
            "omega_floor_events",
        ),
    )
    if sst_end["iteration"] != "1" or sst_end["phase"] != "SST_TRANSPORT_END":
        raise ValueError("SST phase end is not the bounded first step")
    if sst_end["committed"] != "1":
        raise ValueError("SST transport was not committed")
    _flag(sst_end["converged"], "converged")
    _int(sst_end["iterations"], "iterations", 1, budget)
    _num(sst_end["k_residual"], "k_residual")
    _num(sst_end["omega_residual"], "omega_residual")
    _int(sst_end["k_floor_events"], "k_floor_events", 0)
    _int(sst_end["omega_floor_events"], "omega_floor_events", 0)

    fphys = _record(
        by_marker["FPHYS_CANDIDATE_V51"][0],
        "FPHYS_CANDIDATE_V51",
        (
            "iteration",
            "retry",
            "cells",
            "entries",
            "closed",
            "replay_identical",
            "flux_defect",
            "merit",
            "continuity",
            "k",
            "omega",
            "raw_u",
            "raw_k",
            "raw_omega",
            "fingerprint",
            "qualified",
            "committed",
        ),
    )
    if (
        fphys["iteration"] != "1"
        or fphys["retry"] != "0"
        or fphys["closed"] != "1"
        or fphys["replay_identical"] != "1"
        or fphys["qualified"] != "0"
        or fphys["committed"] != "0"
    ):
        raise ValueError("FPHYS candidate is not the closed bounded evaluation")
    cells = _int(fphys["cells"], "cells", 1, 152)
    if _int(fphys["entries"], "entries", 1) != 6 * cells:
        raise ValueError("FPHYS entries do not match the cell count")
    for key in (
        "flux_defect",
        "merit",
        "continuity",
        "k",
        "omega",
        "raw_u",
        "raw_k",
        "raw_omega",
    ):
        _num(fphys[key], key)
    _int(fphys["fingerprint"], "fingerprint", 0, 2**64 - 1)

    post = _record(
        by_marker["POST_SST_MOMENTUM"][0],
        "POST_SST_MOMENTUM",
        (
            "iteration",
            "old_nut_operator",
            "refreshed_nut_operator",
            "relative_nut_change",
            "qualified",
        ),
    )
    if post["iteration"] != "1" or post["qualified"] != "0":
        raise ValueError("post-SST momentum is not the bounded first step")
    for key in ("old_nut_operator", "refreshed_nut_operator", "relative_nut_change"):
        _num(post[key], key)

    history = _record(
        by_marker["INCOMPRESSIBLE_ITER"][0],
        "INCOMPRESSIBLE_ITER",
        (
            "iter",
            "momentum_residual_rhs_relative",
            "momentum_residual_reference_relative",
            "momentum_residual_raw",
            "momentum_rhs_scale",
            "momentum_residual_reference",
            "momentum_active_component_residual_max",
            "momentum_rhs_scale_components",
            "momentum_rhs_relative_components",
            "continuity_normalized",
            "velocity_change_inf",
            "pressure_change_inf",
            "alpha_u",
            "alpha_p",
            "pressure_linear_iterations",
            "pressure_relative_residual",
            "momentum_linear_iterations",
            "flux_velocity_mismatch_linf",
            "worst_momentum_cell",
            "worst_momentum_patch",
            "high_order_fraction",
            "full_order_eligible",
        ),
    )
    if history["iter"] != "1":
        raise ValueError("history trace is not the bounded first step")
    for key in (
        "momentum_residual_rhs_relative",
        "momentum_residual_reference_relative",
        "momentum_residual_raw",
        "momentum_rhs_scale",
        "momentum_residual_reference",
        "momentum_active_component_residual_max",
        "continuity_normalized",
        "velocity_change_inf",
        "pressure_change_inf",
        "pressure_relative_residual",
        "flux_velocity_mismatch_linf",
    ):
        _num(history[key], key)
    for key in ("momentum_rhs_scale_components", "momentum_rhs_relative_components"):
        token = history[key]
        if not (token.startswith("(") and token.endswith(")")):
            raise ValueError(f"invalid component evidence: {key}")
        components = token[1:-1].split(",")
        if len(components) != 3:
            raise ValueError(f"invalid component evidence: {key}")
        for component in components:
            _num(component, key)
    for key in ("alpha_u", "alpha_p"):
        if not 0.0 < _num(history[key], key) <= 10.0:
            raise ValueError(f"invalid relaxation evidence: {key}")
    _int(history["pressure_linear_iterations"], "pressure_linear_iterations", 0)
    if history["momentum_linear_iterations"] != "0":
        raise ValueError("COUPLED history must report no momentum iterations")
    _int(history["worst_momentum_cell"], "worst_momentum_cell", 0, cells - 1)
    _int(history["worst_momentum_patch"], "worst_momentum_patch", 0)
    if _num(history["high_order_fraction"], "high_order_fraction") > 1.0:
        raise ValueError("high-order fraction exceeds one")
    _flag(history["full_order_eligible"], "full_order_eligible")

    certificate_keys = ("U", "p_continuity", "k", "omega", "nut_closure", "merit")
    global_v8 = _record(
        by_marker["GLOBAL_NONLINEAR_V8"][0],
        "GLOBAL_NONLINEAR_V8",
        ("iteration", "schur", "method", *certificate_keys, "accepted", "qualified"),
    )
    if global_v8["iteration"] != "1" or global_v8["qualified"] != "0":
        raise ValueError("global certificate is not the bounded first step")
    if _TOKEN.fullmatch(global_v8["schur"]) is None:
        raise ValueError("invalid token evidence: schur")
    _int(global_v8["method"], "method", 0, 1000)
    accepted = _flag(global_v8["accepted"], "accepted")
    committed = _record(
        by_marker["GLOBAL_NONLINEAR_COMMITTED_V13"][0],
        "GLOBAL_NONLINEAR_COMMITTED_V13",
        ("iteration", *certificate_keys, "converged", "qualified"),
    )
    if committed["iteration"] != "1" or committed["qualified"] != "0":
        raise ValueError("committed certificate is not the bounded first step")
    converged = _flag(committed["converged"], "converged")
    if converged != accepted:
        raise ValueError("committed convergence contradicts the V8 certificate")
    for key in certificate_keys:
        first = _num(global_v8[key], key)
        second = _num(committed[key], key)
        if abs(first - second) > 1e-9 * max(first, second, 1e-300):
            raise ValueError(f"committed {key} contradicts the V8 certificate")
    return audited, cells, converged


def _write_result(out: Path, inputs: list[Path], payload: str) -> None:
    result = out / "result.json"
    for input_path in inputs:
        if os.path.lexists(result) and os.path.samefile(result, input_path):
            raise ValueError("result must not overwrite an input file")
    if os.path.lexists(result):
        raise ValueError("result already exists; refusing to overwrite")
    temporary = out / f".result.json.tmp-{os.getpid()}"
    descriptor = os.open(
        temporary, os.O_WRONLY | os.O_CREAT | os.O_EXCL | os.O_NOFOLLOW, 0o644
    )
    try:
        with os.fdopen(descriptor, "w", encoding="utf-8") as stream:
            stream.write(payload)
            stream.flush()
            os.fsync(stream.fileno())
        os.link(temporary, result, follow_symlinks=False)
    finally:
        try:
            temporary.unlink()
        except OSError:
            pass


class _Parser(argparse.ArgumentParser):
    def error(self, message: str) -> None:
        raise ValueError(message)


def main(argv: list[str] | tuple[str, ...] | None = None) -> int:
    if argv is not None and (
        type(argv) not in (list, tuple) or not all(type(item) is str for item in argv)
    ):
        print("V64_CAUSAL_REPLAY_REJECTED: invalid argument list", file=sys.stderr)
        return 2
    tokens = list(sys.argv[1:] if argv is None else argv)
    parser = _Parser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--solver", required=True)
    parser.add_argument("--case", required=True)
    parser.add_argument("--out", required=True)
    parser.add_argument("--iterations", default="1")
    parser.add_argument("--wall-timeout", default="90")
    try:
        seen: set[str] = set()
        for token in tokens:
            name = token.split("=", 1)[0]
            if name.startswith("--"):
                if name in seen:
                    raise ValueError(f"duplicate option {name}")
                seen.add(name)
        args = parser.parse_args(tokens)
        if args.iterations != "1":
            raise ValueError(
                "bounded common-input parity comparison requires exactly one iteration"
            )
        if _TIMEOUT_TOKEN.fullmatch(args.wall_timeout) is None:
            raise ValueError("wall timeout must be a canonical number")
        timeout = float(args.wall_timeout)
        if not math.isfinite(timeout) or not 0.0 < timeout <= _MAX_TIMEOUT:
            raise ValueError(f"wall timeout must be in (0, {_MAX_TIMEOUT:g}] seconds")
        solver = _require_regular(
            _clean_path(args.solver, "solver"), "solver", executable=True
        )
        case = _require_regular(_clean_path(args.case, "case"), "case")
        if os.path.samefile(solver, case):
            raise ValueError("solver and case must be different files")
        solver = solver.absolute()
        case = case.absolute()
        out = _prepare_output(_clean_path(args.out, "out"))
        solver_sha = sha256(solver)
        case_sha = sha256(case)
        base = run(solver, case, out / "baseline", False, timeout)
        if sha256(solver) != solver_sha or sha256(case) != case_sha:
            raise ValueError("solver or case changed during the baseline run")
        trial = run(solver, case, out / "causal", True, timeout)
        if sha256(solver) != solver_sha or sha256(case) != case_sha:
            raise ValueError("solver or case changed during the causal run")
        base_lines, base_cells, base_converged = _audited(base["text"], False)
        trial_lines, trial_cells, trial_converged = _audited(trial["text"], True)
        if base_lines != trial_lines:
            raise ValueError("baseline physics was changed by the diagnostic")
        if base_cells != trial_cells or base_converged != trial_converged:
            raise ValueError("baseline physics was changed by the diagnostic")
        if base["exit_code"] != trial["exit_code"]:
            raise ValueError("solver exit codes differ between the runs")
        if base["exit_code"] not in (0, 1):
            raise ValueError("solver exit code is an execution error or signal death")
        if base["exit_code"] == 0 and not base_converged:
            raise ValueError("solver claims success without convergence")
        causal = parse(trial["text"])
        if len(causal["iterations"]) != 1:
            raise ValueError("V64 expected one diagnostic iteration")
        report = causal["iterations"][0]
        if report["iteration"] != 1 or report["cells"] != trial_cells:
            raise ValueError("V64 diagnostic does not match the bounded replay")
        manifest = {
            "schema": "CFDX-BFS-CAUSAL-REPLAY/V64",
            "same_physical_case_sha256": case_sha,
            "base_binary_sha256": solver_sha,
            "baseline_physical_trace_identical": True,
            "baseline_solver_exit": base["exit_code"],
            "trial_solver_exit": trial["exit_code"],
            "baseline_log_sha256": base["log_sha256"],
            "trial_log_sha256": trial["log_sha256"],
            "physical_convergence_proven": False,
            "diagnostic": causal,
        }
        payload = json.dumps(manifest, indent=2, sort_keys=True, allow_nan=False) + "\n"
        _write_result(out, [solver, case], payload)
    except SystemExit as exc:  # --help
        return int(exc.code or 0)
    except (ValueError, OSError) as exc:
        print(f"V64_CAUSAL_REPLAY_REJECTED: {exc}", file=sys.stderr)
        return 2
    print("V64_REPLAY_PARITY_VERIFIED diagnostic_only=1 physical_converged=0")
    return 0


if __name__ == "__main__":
    sys.exit(main())
