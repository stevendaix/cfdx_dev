"""Fail-closed accepted-state ledger for BFS U,p,k,omega.

A V13 committed record is useful diagnostic evidence, but *does not* certify
same-operator contraction: only the V14 ledger carries that contract. Neither
ledger certifies a physically correct solution or agreement with NASA.

Only the exact producer records are accepted
(steady_incompressible_solver.h):
  GLOBAL_NONLINEAR_COMMITTED_V13 iteration=<iter> U=<> p_continuity=<> k=<>
      omega=<> nut_closure=<> merit=<> converged=<0|1> qualified=0
  GLOBAL_CONTRACTION_COMMITTED_V14 iteration=<iter> committed=<n>
      contractions=<n> merit=<> converged=<0|1> qualified=0
When both ledgers are present they describe the same committed states, so
contraction/convergence credit requires them to agree state by state
(iteration, merit, converged); a V14 ledger without matching V13 states is
not credited.
"""

from __future__ import annotations

import argparse
import itertools
import json
import math
import os
import re
import stat
import sys
from pathlib import Path

try:
    from qualify_bfs_global_contraction_v14 import QualificationError, certify
except ImportError:
    from scripts.qualify_bfs_global_contraction_v14 import QualificationError, certify

SCHEMA = "CFDX-BFS-COMMITTED-STATES/v17"

MAX_LOG_BYTES = 512 * 1024 * 1024
MAX_LINE_CHARS = 1024 * 1024
MAX_RECORDS = 1_000_000
MAX_PATH_CHARS = 4096
MAX_ITERATION = 10_000_000

_MARKER = "GLOBAL_NONLINEAR_COMMITTED_V13"
_KEYS = (
    "iteration",
    "U",
    "p_continuity",
    "k",
    "omega",
    "nut_closure",
    "merit",
    "converged",
    "qualified",
)
_FIELDS = _KEYS[1:7]
_INT_RE = re.compile(r"(?:0|[1-9][0-9]*)\Z")
_FLOAT_RE = re.compile(r"-?(?:0|[1-9][0-9]*)(?:\.[0-9]+)?(?:[eE][+-]?[0-9]+)?\Z")


def _log_lines(log: object) -> list[str]:
    if type(log) is not str:
        raise ValueError("log must be text")
    if len(log) > MAX_LOG_BYTES or "\x00" in log:
        raise ValueError("log exceeds the size bound or holds NUL bytes")
    lines = log.splitlines()
    if len(lines) > MAX_RECORDS:
        raise ValueError("log holds too many lines")
    if any(len(line) > MAX_LINE_CHARS for line in lines):
        raise ValueError("log holds an overlong line")
    return lines


def _exact_fields(line: str) -> dict:
    parts = line.split(" ")
    if len(parts) != len(_KEYS) + 1 or parts[0] != _MARKER:
        raise ValueError("malformed accepted-state certificate")
    fields = {}
    for piece, key in zip(parts[1:], _KEYS, strict=True):
        name, separator, value = piece.partition("=")
        if separator != "=" or name != key or not value or "=" in value:
            raise ValueError("malformed accepted-state certificate")
        fields[key] = value
    return fields


def _int_token(token: str, key: str, low: int, high: int) -> int:
    if len(token) > 16 or _INT_RE.fullmatch(token) is None:
        raise ValueError(f"invalid {key} in accepted-state certificate")
    value = int(token)
    if not low <= value <= high:
        raise ValueError(f"invalid {key} in accepted-state certificate")
    return value


def _float_token(token: str, key: str) -> float:
    if token.lstrip("+-").lower() in ("nan", "inf", "infinity"):
        raise ValueError(f"nonfinite {key} in accepted-state certificate")
    if len(token) > 40 or _FLOAT_RE.fullmatch(token) is None:
        raise ValueError(f"invalid {key} in accepted-state certificate")
    value = float(token)
    if not math.isfinite(value):
        raise ValueError(f"nonfinite {key} in accepted-state certificate")
    if value == 0.0 and any(char in "123456789" for char in token):
        raise ValueError(f"underflowing {key} in accepted-state certificate")
    if value < 0 or (value == 0.0 and token.startswith("-")):
        raise ValueError(f"invalid {key} in accepted-state certificate")
    return value + 0.0


def _parse(line: str) -> dict:
    fields = _exact_fields(line)
    residuals = {name: _float_token(fields[name], name) for name in _FIELDS}
    if residuals["merit"] + 1e-12 < (1 - 1e-8) * max(
        residuals[k] for k in _FIELDS if k != "merit"
    ):
        raise ValueError("global merit hides a physical component")
    if fields["qualified"] != "0":
        raise ValueError("unsupported qualified state")
    return {
        "iteration": _int_token(fields["iteration"], "iteration", 1, MAX_ITERATION),
        **residuals,
        "converged": bool(_int_token(fields["converged"], "converged", 0, 1)),
    }


def audit(text: str) -> dict:
    states = []
    for line in _log_lines(text):
        stripped = line.lstrip(" \t")
        if not (
            stripped == _MARKER or stripped.startswith((_MARKER + " ", _MARKER + "\t"))
        ):
            continue
        if stripped != line:
            raise ValueError("unanchored accepted-state certificate")
        states.append(_parse(line))
        if len(states) > MAX_RECORDS:
            raise ValueError("too many committed states")
    if any(
        next_state["iteration"] <= state["iteration"]
        for state, next_state in itertools.pairwise(states)
    ):
        raise ValueError("out-of-order or duplicate committed iterations")
    record = {
        "schema": SCHEMA,
        "committed_states": len(states),
        "last_committed": states[-1] if states else None,
        "three_states_observed": len(states) >= 3,
        "strict_same_operator_contraction": False,
        "fully_converged": False,
        "physical_qualified": False,
        "reference_comparison_permitted": False,
        "status": "NOT_QUALIFIED",
        "states": states,
    }
    try:
        v14 = certify(text, minimum_commits=3)
    except QualificationError as exc:
        record["contraction_reason"] = str(exc)
    else:
        # An opt-in V14 ledger, not simply decreasing V13 merits, is necessary
        # to demonstrate three accepted contractions with one operator. It
        # must describe exactly the V13 committed states audited here.
        v14_states = v14["states"]
        if len(v14_states) != len(states) or any(
            v14_state["iteration"] != state["iteration"]
            or not math.isclose(
                v14_state["merit"], state["merit"], rel_tol=1e-8, abs_tol=1e-12
            )
            or bool(v14_state["converged"]) != state["converged"]
            for v14_state, state in zip(v14_states, states, strict=True)
        ):
            record["contraction_reason"] = (
                "V14 contraction ledger does not match the V13 committed states"
            )
        else:
            record["strict_same_operator_contraction"] = bool(
                v14["strict_contraction_proved"]
            )
            record["fully_converged"] = bool(v14["physical_converged"])
            record["contraction_certificate"] = v14
            # Even a numerically converged V14 ledger does NOT certify physical
            # accuracy without independent NASA, wall, and mesh studies.
    if not states:
        record["first_blocker"] = "NO_COMMITTED_U_P_K_OMEGA_STATE"
    elif len(states) < 3:
        record["first_blocker"] = "FEWER_THAN_THREE_COMMITTED_STATES"
    elif not record["strict_same_operator_contraction"]:
        record["first_blocker"] = "SAME_OPERATOR_CONTRACTION_LEDGER_MISSING_OR_FAILED"
    elif not record["fully_converged"]:
        record["first_blocker"] = "NONLINEAR_PHYSICAL_RESIDUAL_NOT_CLOSED"
    else:
        record["first_blocker"] = "NASA_WALL_MESH_QUALIFICATION_MISSING"
    return record


def _clean_path(value: object, label: str) -> Path:
    if type(value) is not str or not value or len(value) > MAX_PATH_CHARS:
        raise ValueError(f"{label}: invalid path")
    if any(ord(char) < 32 or ord(char) == 127 for char in value):
        raise ValueError(f"{label}: invalid path")
    return Path(value)


def _read_log(path: Path) -> str:
    try:
        info = path.lstat()
    except OSError as exc:
        raise QualificationError(f"log is missing or not accessible: {path}") from exc
    if stat.S_ISLNK(info.st_mode) or not stat.S_ISREG(info.st_mode):
        raise QualificationError(f"log must be a regular file, not a link: {path}")
    if info.st_size > MAX_LOG_BYTES:
        raise QualificationError(f"log exceeds the {MAX_LOG_BYTES}-byte bound: {path}")
    try:
        descriptor = os.open(path, os.O_RDONLY | os.O_NOFOLLOW | os.O_NONBLOCK)
    except OSError as exc:
        raise QualificationError(f"log cannot be opened: {path}") from exc
    chunks = []
    total = 0
    try:
        opened = os.fstat(descriptor)
        if not stat.S_ISREG(opened.st_mode) or opened.st_size > MAX_LOG_BYTES:
            raise QualificationError(f"log must be a bounded regular file: {path}")
        while True:
            chunk = os.read(descriptor, min(1024 * 1024, MAX_LOG_BYTES + 1 - total))
            if not chunk:
                break
            total += len(chunk)
            if total > MAX_LOG_BYTES:
                raise QualificationError("log exceeds the size bound")
            chunks.append(chunk)
    finally:
        os.close(descriptor)
    try:
        return b"".join(chunks).decode("utf-8")
    except UnicodeDecodeError as exc:
        raise QualificationError("log is not UTF-8 text") from exc


def _check_ancestors(path: Path, label: str) -> None:
    """Refuse a symlinked ancestor for the evidence output."""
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


def _write_output(path: Path, log_path: Path, payload: dict) -> None:
    if os.path.abspath(path) == os.path.abspath(log_path):
        raise ValueError("output must not overwrite the log")
    _check_ancestors(path, "output")
    if os.path.lexists(path):
        info = path.lstat()
        if stat.S_ISLNK(info.st_mode) or not stat.S_ISREG(info.st_mode):
            raise ValueError("output must be a regular file, not a link")
        try:
            log_info = log_path.lstat()
        except OSError:
            log_info = None
        if log_info is not None and (info.st_dev, info.st_ino) == (
            log_info.st_dev,
            log_info.st_ino,
        ):
            raise ValueError("output must not overwrite the log")
    path.parent.mkdir(parents=True, exist_ok=True)
    _check_ancestors(path, "output")
    temporary = path.parent / f".{path.name}.tmp-{os.getpid()}"
    descriptor = os.open(
        temporary, os.O_WRONLY | os.O_CREAT | os.O_EXCL | os.O_NOFOLLOW, 0o644
    )
    try:
        with os.fdopen(descriptor, "w", encoding="utf-8") as stream:
            stream.write(json.dumps(payload, indent=2, allow_nan=False) + "\n")
            stream.flush()
            os.fsync(stream.fileno())
        os.replace(temporary, path)
    except BaseException:
        try:
            temporary.unlink()
        except OSError:
            pass
        raise


class _Parser(argparse.ArgumentParser):
    def error(self, message):
        raise ValueError(message)


def main(argv=None) -> int:
    if argv is not None and (
        type(argv) not in (list, tuple) or not all(type(item) is str for item in argv)
    ):
        print("BFS_COMMITS_V17_ERROR: invalid argument list", file=sys.stderr)
        return 2
    tokens = list(sys.argv[1:] if argv is None else argv)
    parser = _Parser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--log", required=True)
    parser.add_argument("--output", required=True)
    try:
        seen = set()
        for token in tokens:
            name = token.split("=", 1)[0]
            if name.startswith("--"):
                if name in seen:
                    raise ValueError(f"duplicate option {name}")
                seen.add(name)
        args = parser.parse_args(tokens)
        log_path = _clean_path(args.log, "log")
        output_path = _clean_path(args.output, "output")
        if os.path.abspath(output_path) == os.path.abspath(log_path):
            raise ValueError("output must not overwrite the log")
        try:
            result = audit(_read_log(log_path))
            code = (
                0
                if result["strict_same_operator_contraction"]
                and result["fully_converged"]
                else 3
            )
        except (OSError, ValueError) as exc:
            result = {
                "schema": SCHEMA,
                "status": "INVALID_EVIDENCE",
                "first_blocker": str(exc),
                "physical_qualified": False,
                "reference_comparison_permitted": False,
            }
            code = 3
        _write_output(output_path, log_path, result)
        return code
    except (ValueError, OSError) as exc:
        print(f"BFS_COMMITS_V17_ERROR: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
