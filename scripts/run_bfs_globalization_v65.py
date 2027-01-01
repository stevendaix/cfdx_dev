"""Prepare (or explicitly execute) V65 BFS152 three-way comparison.

Three executions share one HDF5 geometry/physics/BC/SST setup. The only
experimental changes are V13/V14/V47 and the V65 state-only merit. This is a
DIAGNOSTIC campaign, never an assertion of NASA/OpenFOAM qualification.

Fail-closed contract:
- the base case is a regular non-symlink HDF5 file, size-bounded, whose
  BFS152 topology attributes, strict-JSON setup, coupled pressure-velocity
  selection, explicit SST model and absence of V48 are verified before any
  output directory is created; the prepared baseline/V47 cases are re-read
  and must differ only by the V13/V14/V47 flags and share the step budget;
- inherited ``CFDX_*`` environment is scrubbed entirely, so the only
  differences between the runs are the prepared case flags and, for the
  third run, ``CFDX_FPHYS_CANDIDATE_V51=1`` plus
  ``CFDX_FPHYS_V65_SAME_OPERATOR=1``;
- solver, base case and both prepared cases are hashed before, between and
  after the runs, so a mutated input or binary is refused instead of being
  credited as the same comparison;
- each run is wall-clock bounded, killed as a process group on timeout,
  and its combined log is capped while streaming;
- exit codes follow the production semantics (0 converged, 1 completed
  without convergence, 2 execution error) and must cohere with the
  committed-row counts and the terminal ``Converged`` line of each log;
  a timeout is recorded as 124 only for an explicitly partial diagnostic
  or as an incomplete campaign, never as a pass;
- ``audit.json`` is published atomically without overwriting anything a
  solver run may have planted in the fresh output directory.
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

if __package__ == "scripts":
    from scripts.audit_bfs_globalization_v65 import (
        audit,
        physical_rows,
        physical_setup_equal,
    )
else:
    from audit_bfs_globalization_v65 import audit, physical_rows, physical_setup_equal

FLAGS = {
    "v13_joint_globalization": "true",
    "v14_monotone_global_merit": "true",
    "coupled_composite_backtracking_v47_experimental": "true",
    "coupled_composite_backtracking_retries_v47": "10",
}

_MAX_CASE_BYTES = 256 * 1024 * 1024
_MAX_LOG_BYTES = 64 * 1024 * 1024
_MAX_SETUP_JSON_CHARS = 16 * 1024 * 1024
_MAX_PATH_CHARS = 4096
_MAX_TIMEOUT = 3600.0
_INTEGER = re.compile(r"(?:0|[1-9][0-9]*)")
_TIMEOUT_TOKEN = re.compile(r"(?:0|[1-9][0-9]*)(?:\.[0-9]+)?(?:[eE][+-]?[0-9]+)?")
_TERMINAL = re.compile(r"Converged (YES|NO) Iterations (0|[1-9][0-9]*)")
_CONVERGED_TOKEN = re.compile(r"(?<![A-Za-z0-9_])Converged(?![A-Za-z0-9_])")
_EVIDENCE_PREFIXES = (
    "GLOBAL_SAME_OPERATOR_TRIAL_V65 ",
    "GLOBAL_SAME_OPERATOR_COMMITTED_V65 ",
    "GLOBAL_NONLINEAR_COMMITTED_V13 ",
)


def _clean_path(text: object, label: str) -> Path:
    if not isinstance(text, str) or not text or len(text) > _MAX_PATH_CHARS:
        raise ValueError(f"{label}: invalid path")
    if any(ord(char) < 32 or ord(char) == 127 for char in text):
        raise ValueError(f"{label}: invalid path")
    return Path(text)


def _require_regular(
    path: Path, label: str, executable: bool = False, max_bytes: int | None = None
) -> Path:
    try:
        info = path.lstat()
    except OSError as exc:
        raise ValueError(f"{label}: missing or unreadable file") from exc
    if stat.S_ISLNK(info.st_mode) or not stat.S_ISREG(info.st_mode):
        raise ValueError(f"{label}: must be a regular non-symlink file")
    if not info.st_size:
        raise ValueError(f"{label}: empty file")
    if max_bytes is not None and info.st_size > max_bytes:
        raise ValueError(f"{label}: exceeds the size bound")
    if executable and not os.access(path, os.X_OK):
        raise ValueError(f"{label}: not executable")
    return path


def _sha256(path: Path, label: str = "hashed file") -> str:
    _require_regular(path, label)
    info = path.lstat()
    descriptor = os.open(path, os.O_RDONLY | os.O_NOFOLLOW | os.O_NONBLOCK)
    digest = hashlib.sha256()
    try:
        opened = os.fstat(descriptor)
        if not stat.S_ISREG(opened.st_mode) or (opened.st_dev, opened.st_ino) != (
            info.st_dev,
            info.st_ino,
        ):
            raise ValueError(f"{label}: must be a regular non-symlink file")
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


def _strict_json(text: str):
    def no_duplicates(pairs):
        result = {}
        for key, value in pairs:
            if key in result:
                raise ValueError("duplicate key in case setup")
            result[key] = value
        return result

    def no_constant(name):
        raise ValueError(f"non-finite constant in case setup: {name}")

    def finite_float(token):
        value = float(token)
        if not math.isfinite(value):
            raise ValueError("non-finite number in case setup")
        return value

    return json.loads(
        text,
        object_pairs_hook=no_duplicates,
        parse_constant=no_constant,
        parse_float=finite_float,
    )


def _check_finite(value: object, depth: int = 0) -> None:
    if depth > 64:
        raise ValueError("case setup is nested too deeply")
    if isinstance(value, float) and not math.isfinite(value):
        raise ValueError("non-finite number in case setup")
    if isinstance(value, dict):
        for item in value.values():
            _check_finite(item, depth + 1)
    elif isinstance(value, list):
        for item in value:
            _check_finite(item, depth + 1)


def _attr_text(value: object, label: str) -> str:
    if isinstance(value, bytes):
        try:
            value = value.decode("utf-8")
        except UnicodeDecodeError as exc:
            raise ValueError(f"case attribute {label} is not UTF-8 text") from exc
    if not isinstance(value, str) or not value or len(value) > _MAX_SETUP_JSON_CHARS:
        raise ValueError(f"case attribute {label} is not bounded text")
    if any(ord(char) < 32 and char not in "\t\n" for char in value):
        raise ValueError(f"case attribute {label} holds control characters")
    return value


def _attr_count(value: object, label: str, expected: int) -> None:
    # case_write_attr_str stores scalar fixed-length H5T_C_S1 strings.
    # h5py exposes them as numpy.bytes_ (a bytes subclass); compare the
    # canonical ASCII representation exactly, without numeric coercion.
    # An exact scalar integer is the only other producer shape.
    if isinstance(value, bool) or getattr(value, "shape", ()) != ():
        raise ValueError(f"case attribute {label} is not an exact count")
    if isinstance(value, bytes):
        if value != str(expected).encode("ascii"):
            raise ValueError("V65 currently only qualified for BFS152 topology")
        return
    if isinstance(value, str):
        if value != str(expected):
            raise ValueError("V65 currently only qualified for BFS152 topology")
        return
    item = getattr(value, "item", None)
    number = item() if callable(item) else value
    if type(number) is not int or number != expected:
        raise ValueError("V65 currently only qualified for BFS152 topology")


def _read_case(path: Path) -> dict:
    """Validate one BFS152 case and return its parsed setup."""
    _require_regular(path, "base case", max_bytes=_MAX_CASE_BYTES)
    try:
        import h5py
    except ImportError as exc:
        raise ValueError("V65 requires h5py for a reproducible HDF5 case") from exc
    try:
        with h5py.File(path, "r") as handle:
            attrs = {}
            for name in (
                "n_cells",
                "n_faces",
                "mesh_hash",
                "topology_hash",
                "geometry_hash",
                "case_setup_json",
            ):
                if name not in handle.attrs:
                    raise ValueError(f"case is missing {name}")
                attrs[name] = handle.attrs[name]
    except ValueError:
        raise
    except Exception as exc:
        raise ValueError(f"unreadable case file: {path}") from exc
    _attr_count(attrs["n_cells"], "n_cells", 152)
    _attr_count(attrs["n_faces"], "n_faces", 634)
    for name in ("mesh_hash", "topology_hash", "geometry_hash"):
        if len(_attr_text(attrs[name], name)) > 4096:
            raise ValueError(f"case attribute {name} is too long")
    raw_setup = _attr_text(attrs["case_setup_json"], "case_setup_json")
    try:
        setup = _strict_json(raw_setup)
    except (ValueError, RecursionError) as exc:
        raise ValueError("case setup is not strict JSON") from exc
    _check_finite(setup)
    if not isinstance(setup, dict):
        raise ValueError("case setup is not an object")  # noqa: TRY004
    turbulence = setup.get("turbulence_model")
    if not isinstance(turbulence, str):
        raise ValueError("case setup has no turbulence_model")  # noqa: TRY004
    normalized = "".join(char for char in turbulence.lower() if char.isalnum())
    if normalized not in ("sst", "komegasst"):
        raise ValueError("--experimental-sst requires an explicit k-omega SST case")
    numerics = setup.get("numerics")
    if not isinstance(numerics, dict):
        raise ValueError("case setup has no numerics object")  # noqa: TRY004
    raw = numerics.get("raw_settings")
    if not isinstance(raw, dict):
        raise ValueError("case setup has no raw_settings object")  # noqa: TRY004
    for key, value in raw.items():
        if (
            not isinstance(key, str)
            or not key
            or len(key) > 256
            or any(ord(char) < 33 or ord(char) == 127 for char in key)
            or not isinstance(value, str)
            or len(value) > 4096
        ):
            raise ValueError("case raw_settings must map names to bounded text")
    if raw.get("coupled_flux_homotopy_v48_experimental") == "true":
        raise ValueError("V65 same-state merit requires no V48 homotopy")
    selection = numerics.get("selection")
    if not isinstance(selection, dict):
        raise ValueError("case setup has no numerics.selection")  # noqa: TRY004
    entries = selection.get("entries")
    if not isinstance(entries, list) or not 1 <= len(entries) <= 64:
        raise ValueError("case numerics.selection has no bounded entries")
    families = []
    pressure_velocity = []
    for entry in entries:
        if not isinstance(entry, dict):
            raise ValueError("case numerics.selection entry is not an object")  # noqa: TRY004
        family = entry.get("family")
        key = entry.get("configuration_key")
        if not isinstance(family, str) or not isinstance(key, str):
            raise ValueError("case numerics.selection entry is malformed")  # noqa: TRY004
        families.append(family)
        if family == "pressure_velocity":
            pressure_velocity.append(key)
    if len(set(families)) != len(families):
        raise ValueError("case numerics.selection repeats a family")
    if pressure_velocity != ["pressure_velocity.coupled"]:
        raise ValueError("V65 comparison requires the COUPLED selection")
    return setup


def prepare_case(src: Path, dest: Path, steps: int, enable_v47: bool):
    if type(steps) is not int or not 1 <= steps <= 200:
        raise ValueError("bounded BFS152 campaign requires 1..200 steps")
    if type(enable_v47) is not bool:
        raise ValueError("enable_v47 must be a boolean")
    if not isinstance(src, Path) or not isinstance(dest, Path):
        raise ValueError("case paths must be Path objects")  # noqa: TRY004
    _read_case(src)
    if os.path.lexists(dest):
        raise ValueError("refusing to overwrite a prepared case")
    _check_ancestors(dest, "prepared case")
    parent = dest.parent if str(dest.parent) else Path(".")
    try:
        parent_info = parent.lstat()
    except OSError as exc:
        raise ValueError("prepared case: parent directory is missing") from exc
    if stat.S_ISLNK(parent_info.st_mode) or not stat.S_ISDIR(parent_info.st_mode):
        raise ValueError("prepared case: parent must be a real directory")
    source_sha = _sha256(src, "base case")
    descriptor = os.open(
        dest, os.O_WRONLY | os.O_CREAT | os.O_EXCL | os.O_NOFOLLOW, 0o644
    )
    created = True
    try:
        source = os.open(src, os.O_RDONLY | os.O_NOFOLLOW | os.O_NONBLOCK)
        try:
            if not stat.S_ISREG(os.fstat(source).st_mode):
                raise ValueError("base case: must be a regular non-symlink file")
            total = 0
            while True:
                chunk = os.read(source, 1024 * 1024)
                if not chunk:
                    break
                total += len(chunk)
                if total > _MAX_CASE_BYTES:
                    raise ValueError("base case: exceeds the size bound")
                view = memoryview(chunk)
                while view:
                    written = os.write(descriptor, view)
                    view = view[written:]
        finally:
            os.close(source)
        os.fsync(descriptor)
        os.close(descriptor)
        descriptor = -1
        if (
            _sha256(src, "base case") != source_sha
            or _sha256(dest, "prepared case") != source_sha
        ):
            raise ValueError("base case changed while it was copied")
        setup = _read_case(dest)
        setup["numerics"]["max_iterations"] = steps
        raw = setup["numerics"]["raw_settings"]
        for flag in FLAGS:
            raw.pop(flag, None)
        if enable_v47:
            raw.update(FLAGS)
        import h5py

        with h5py.File(dest, "r+") as handle:
            handle.attrs["case_setup_json"] = json.dumps(
                setup, separators=(",", ":"), allow_nan=False
            )
        prepared = _read_case(dest)
        if prepared["numerics"].get("max_iterations") != steps:
            raise ValueError("prepared case step budget was not recorded")
        prepared_raw = prepared["numerics"]["raw_settings"]
        for flag, value in FLAGS.items():
            if enable_v47 and prepared_raw.get(flag) != value:
                raise ValueError("prepared V47 case is missing a V13/V14/V47 flag")
            if not enable_v47 and flag in prepared_raw:
                raise ValueError("prepared baseline still carries a V47 flag")
    except BaseException:
        if descriptor >= 0:
            os.close(descriptor)
        if created:
            try:
                dest.unlink()
            except OSError:
                pass
        raise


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


def _run_one(
    solver: Path, case: Path, dest: Path, deadline: float, v65: bool
) -> tuple[int, bool]:
    if type(v65) is not bool:
        raise ValueError("v65 must be a boolean")
    if (
        isinstance(deadline, bool)
        or not isinstance(deadline, (int, float))
        or not math.isfinite(deadline)
        or not 0.0 < deadline <= _MAX_TIMEOUT
    ):
        raise ValueError(f"wall timeout must be in (0, {_MAX_TIMEOUT:g}] seconds")
    _require_regular(solver, "solver", executable=True)
    _require_regular(case, "case", max_bytes=_MAX_CASE_BYTES)
    if os.path.lexists(dest):
        raise ValueError("refusing existing solver run directory")
    _check_ancestors(dest, "solver run")
    try:
        dest.mkdir(parents=False)
    except OSError as exc:
        raise ValueError("solver run: cannot create directory") from exc
    info = dest.lstat()
    if stat.S_ISLNK(info.st_mode) or not stat.S_ISDIR(info.st_mode):
        raise ValueError("solver run: must be a real directory")
    env = {k: v for k, v in os.environ.items() if not k.startswith("CFDX_")}
    if v65:
        env["CFDX_FPHYS_CANDIDATE_V51"] = "1"
        env["CFDX_FPHYS_V65_SAME_OPERATOR"] = "1"
    env["CFDX_BFS_STAGE_TRACE"] = "1"
    args = [
        str(solver.absolute()),
        "--mesh",
        str(case.absolute()),
        "--experimental-sst",
        "--output-dir",
        str((dest / "result").absolute()),
    ]
    log = dest / "solver.log"
    descriptor = os.open(
        log, os.O_WRONLY | os.O_CREAT | os.O_EXCL | os.O_NOFOLLOW, 0o644
    )
    total = 0
    failure: str | None = None
    timed_out = False
    with os.fdopen(descriptor, "wb") as sink:
        try:
            child = subprocess.Popen(
                args,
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
        limit = time.monotonic() + deadline
        try:
            while selector.get_map():
                remaining = limit - time.monotonic()
                if remaining <= 0:
                    timed_out = True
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
                    if total + len(chunk) > _MAX_LOG_BYTES:
                        chunk = chunk[: _MAX_LOG_BYTES - total]
                        if chunk:
                            sink.write(chunk)
                            total += len(chunk)
                        failure = "solver log exceeds the size bound"
                        break
                    total += len(chunk)
                    sink.write(chunk)
                if failure is not None:
                    break
        finally:
            if failure is not None or timed_out or child.poll() is None:
                if failure is None and not timed_out and time.monotonic() > limit:
                    timed_out = True
                _stop(child)
            else:
                child.wait()
            selector.close()
            child.stdout.close()
        sink.flush()
        os.fsync(sink.fileno())
    if failure is not None:
        raise ValueError(failure)
    info = log.lstat()
    if (
        stat.S_ISLNK(info.st_mode)
        or not stat.S_ISREG(info.st_mode)
        or info.st_size != total
    ):
        raise ValueError("solver log was altered during the run")
    return (124 if timed_out else child.returncode), timed_out


def run_one(solver: Path, case: Path, dest: Path, deadline: float, v65: bool):
    code, _ = _run_one(solver, case, dest, deadline, v65)
    return code


def _read_log(path: Path) -> str:
    _require_regular(path, "solver log", max_bytes=_MAX_LOG_BYTES)
    descriptor = os.open(path, os.O_RDONLY | os.O_NOFOLLOW | os.O_NONBLOCK)
    try:
        if not stat.S_ISREG(os.fstat(descriptor).st_mode):
            raise ValueError("solver log: must be a regular non-symlink file")
        chunks = []
        total = 0
        while True:
            chunk = os.read(descriptor, 1024 * 1024)
            if not chunk:
                break
            total += len(chunk)
            if total > _MAX_LOG_BYTES:
                raise ValueError("solver log exceeds the size bound")
            chunks.append(chunk)
    finally:
        os.close(descriptor)
    try:
        text = b"".join(chunks).decode("utf-8")
    except UnicodeDecodeError as exc:
        raise ValueError("solver log is not UTF-8 text") from exc
    if "\x00" in text:
        raise ValueError("solver log holds NUL bytes")
    return text


def _terminal(text: str, label: str) -> tuple[bool, int] | None:
    found = None
    last_evidence = -1
    for index, line in enumerate(text.split("\n")):
        if line.startswith(_EVIDENCE_PREFIXES):
            last_evidence = index
        if _CONVERGED_TOKEN.search(line) is None:
            continue
        match = _TERMINAL.fullmatch(line.removesuffix("\r"))
        if match is None or found is not None:
            raise ValueError(f"{label} log holds a malformed terminal line")
        found = (match.group(1) == "YES", int(match.group(2)), index)
    if found is None:
        return None
    if found[2] < last_evidence:
        raise ValueError(f"{label} terminal line precedes its evidence")
    return found[0], found[1]


def _check_run(
    label: str,
    code: int,
    timed_out: bool,
    rows: int,
    steps: int,
    terminal: tuple[bool, int] | None,
    last_converged: bool,
) -> None:
    if not 1 <= rows <= steps:
        raise ValueError(f"{label} committed rows contradict the step budget")
    if timed_out:
        if terminal is not None:
            raise ValueError(f"{label} timed out after a terminal line")
        return
    if code == 0:
        if terminal != (True, rows) or not last_converged:
            raise ValueError(f"{label} claims success without convergence")
    elif code == 1:
        if terminal != (False, rows) or rows != steps or last_converged:
            raise ValueError(f"{label} completed without convergence before its budget")
    elif code == 2:
        if terminal is not None or rows >= steps:
            raise ValueError(f"{label} execution error contradicts its evidence")
    else:
        raise ValueError(f"{label} exit code is an execution error or signal death")


def _write_audit(out: Path, payload: str) -> None:
    result = out / "audit.json"
    if os.path.lexists(result):
        raise ValueError("audit.json already exists; refusing to overwrite")
    temporary = out / f".audit.json.tmp-{os.getpid()}"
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
        print("V65_RUN_REJECTED: invalid argument list", file=sys.stderr)
        return 2
    tokens = list(sys.argv[1:] if argv is None else argv)
    parser = _Parser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--base-case", required=True)
    parser.add_argument("--out", required=True)
    parser.add_argument("--solver")
    parser.add_argument("--iterations", default="40")
    parser.add_argument("--wall-timeout", default="900")
    parser.add_argument(
        "--execute", action="store_true", help="Opt-in three long native solver runs"
    )
    parser.add_argument(
        "--allow-partial",
        action="store_true",
        help="Only for an explicitly incomplete diagnostic",
    )
    try:
        seen: set[str] = set()
        for token in tokens:
            name = token.split("=", 1)[0]
            if name.startswith("--"):
                if name in seen:
                    raise ValueError(f"duplicate option {name}")
                seen.add(name)
        args = parser.parse_args(tokens)
        if _INTEGER.fullmatch(args.iterations) is None:
            raise ValueError("iterations must be a canonical integer")
        iterations = int(args.iterations)
        if not 1 <= iterations <= 200:
            raise ValueError("bounded BFS152 campaign requires 1..200 steps")
        if _TIMEOUT_TOKEN.fullmatch(args.wall_timeout) is None:
            raise ValueError("wall timeout must be a canonical number")
        timeout = float(args.wall_timeout)
        if not math.isfinite(timeout) or not 0.0 < timeout <= _MAX_TIMEOUT:
            raise ValueError(f"wall timeout must be in (0, {_MAX_TIMEOUT:g}] seconds")
        if args.execute and not args.solver:
            raise ValueError("--execute requires --solver")
        if not args.execute and args.solver:
            raise ValueError("--solver requires --execute")
        if not args.execute and args.allow_partial:
            raise ValueError("--allow-partial requires --execute")
        if args.execute and not args.allow_partial and iterations != 40:
            raise ValueError(
                "a complete V65 campaign is the 40-iteration comparison; "
                "use --allow-partial for another budget"
            )
        original = _clean_path(args.base_case, "base case")
        _read_case(original)
        solver = None
        if args.execute:
            solver = _require_regular(
                _clean_path(args.solver, "solver"), "solver", executable=True
            )
            if os.path.samefile(solver, original):
                raise ValueError("solver and base case must be different files")
        out = _clean_path(args.out, "out")
        if os.path.lexists(out):
            raise ValueError("refusing to overwrite evidence directory")
        _check_ancestors(out, "output")
        # Everything above is validated before the evidence directory
        # exists, so a rejected invocation can simply be corrected.
        out = _prepare_output(out)
        baseline = out / "bfs152_baseline.cfdx.h5"
        v47 = out / "bfs152_v47.cfdx.h5"
        prepare_case(original, baseline, iterations, False)
        prepare_case(original, v47, iterations, True)
        physical_setup_equal(baseline, v47)
        print("V65_CASES_PREPARED identical_physics=1 cells=152 steps=", iterations)
        if not args.execute:
            return 0
        assert solver is not None
        watched = {
            "base case": original,
            "solver": solver,
            "baseline case": baseline,
            "V47 case": v47,
        }
        hashes = {label: _sha256(path, label) for label, path in watched.items()}
        results: dict[str, int] = {}
        timed_out: dict[str, bool] = {}
        for name, case, v65 in [
            ("coupled", baseline, False),
            ("v47_old", v47, False),
            ("v47_v65", v47, True),
        ]:
            code, expired = _run_one(solver, case, out / name, timeout, v65)
            results[name] = code
            timed_out[name] = expired
            for label, path in watched.items():
                if _sha256(path, label) != hashes[label]:
                    raise ValueError(f"{label} changed during the {name} run")
        logs = {
            name: _read_log(out / name / "solver.log")
            for name in ("coupled", "v47_old", "v47_v65")
        }
        result = audit(logs["v47_v65"], logs["coupled"], logs["v47_old"])
        coupled_rows = physical_rows(logs["coupled"])
        v47_rows = physical_rows(logs["v47_old"])
        _check_run(
            "coupled",
            results["coupled"],
            timed_out["coupled"],
            len(coupled_rows),
            iterations,
            _terminal(logs["coupled"], "coupled"),
            bool(coupled_rows[max(coupled_rows)]["converged"]),
        )
        _check_run(
            "V47-old",
            results["v47_old"],
            timed_out["v47_old"],
            len(v47_rows),
            iterations,
            _terminal(logs["v47_old"], "V47-old"),
            bool(v47_rows[max(v47_rows)]["converged"]),
        )
        _check_run(
            "V47+V65",
            results["v47_v65"],
            timed_out["v47_v65"],
            result["iterations_committed"],
            iterations,
            _terminal(logs["v47_v65"], "V47+V65"),
            bool(result["certified_convergence"]),
        )
        result["cases"] = {"coupled": str(baseline), "v47": str(v47)}
        result["exit_codes"] = results
        result["solver_sha256"] = hashes["solver"]
        payload = json.dumps(result, sort_keys=True, indent=2, allow_nan=False) + "\n"
        _write_audit(out, payload)
        complete = (
            result["complete_40_iteration_run"]
            and len(coupled_rows) == 40
            and not any(timed_out.values())
        )
        if not complete and not args.allow_partial:
            print(
                "V65_RUN_REJECTED: V65 long campaign incomplete: "
                "see audit.json, never a PASS",
                file=sys.stderr,
            )
            return 2
    except SystemExit as exc:  # --help
        return int(exc.code or 0)
    except (ValueError, OSError, TypeError) as exc:
        print(f"V65_RUN_REJECTED: {exc}", file=sys.stderr)
        return 2
    print(
        "V65_COMPARISON_RECORDED steps=", result["iterations_committed"], " qualified=0"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
