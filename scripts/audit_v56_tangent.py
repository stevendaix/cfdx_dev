"""Fail-closed evidence gate for a local convection tangent (NOT global JFNK).

Producer contract (``tests/unit/test_bfs152_face_tangent_v56.cpp``):
exactly one ``V56_BFS152_FACE_AUDIT:`` line, fields in emission order,
counts as plain ``std::size_t`` decimals, error maxima in default float
format with ``std::setprecision(12)`` (``0`` or scientific with trailing
zeros stripped). The producer prints only after checking
``verified > 1000`` and its strict error limits, every maximum is a max
of absolute values, and ``verified + nonsmooth`` counts each of the
6 schemes x 634 faces once. Anything else -- duplicate fields resolved
last-wins, junk or unknown tokens, a marker cited in other text,
coerced numbers (``3_804``, ``6.0``, ``0.0``, underflow ``1e-999``),
negative maxima, a global-qualification claim in any assignment form,
symlinked or aliased evidence -- fails closed instead of being
reinterpreted or credited.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import re
import stat
import sys
import tempfile
from pathlib import Path

_MAX_LOG_BYTES = 2 * 1024**3
_MAX_LINE_CHARS = 65536

_MARKER = "V56_BFS152_FACE_AUDIT:"
_FIELDS = (
    "schemes",
    "faces",
    "verified",
    "nonsmooth",
    "max_primal_error",
    "max_tangent_error",
    "max_cell_parity",
    "max_cell_tangent_error",
    "max_additivity",
    "kink_face_id",
    "kink_detected",
)
_COUNTS = ("schemes", "faces", "verified", "nonsmooth", "kink_face_id", "kink_detected")
# Strict producer limits; the tangent bound is the audit's own.
_LIMITS = {
    "max_primal_error": 5e-12,
    "max_tangent_error": 2e-7,
    "max_cell_parity": 1e-10,
    "max_cell_tangent_error": 2e-6,
    "max_additivity": 1e-11,
}

_INTEGER = re.compile(r"(?:0|[1-9][0-9]*)")
# A local face proof must never be read as a global qualification,
# whatever assignment spelling the claim uses.
_CLAIM = re.compile(
    r"(?i)(?:qualified_global_jv|global_six_field_jv_qualified|"
    r"six_schur_qualified|six_schur_global_newton_qualified|"
    r"bfs_physically_converged)[\"']?\s*[:=]\s*[\"']?"
    r"(?:true|yes|0*1(?:\.0+)?)\b"
)


def _count(row: dict[str, str], field: str) -> int:
    token = row[field]
    if len(token) > 19 or _INTEGER.fullmatch(token) is None:
        raise ValueError(f"invalid integer evidence: {field}")
    return int(token)


def _maximum(row: dict[str, str], field: str) -> float:
    token = row[field]
    try:
        value = float(token)
    except ValueError:
        raise ValueError(f"invalid numeric evidence: {field}") from None
    # Canonical producer form only: reformatting the parsed value with
    # 12 significant digits (the defaultfloat/setprecision(12) rule)
    # must reproduce the token exactly. This rejects signs, fixed
    # notation below 1e-4, trailing zeros, extra digits and underflow
    # to zero; inf/nan never reformat to their token either.
    if (
        len(token) > 64
        or token[:1] in ("+", "-")
        or not math.isfinite(value)
        or value < 0
        or format(value, ".12g") != token
    ):
        raise ValueError(f"invalid numeric evidence: {field}")
    return value


def audit(log: str) -> dict:
    if not isinstance(log, str):
        raise TypeError("V56 evidence must be log text")
    if "\x00" in log:
        raise ValueError("malformed V56 evidence")
    rows = []
    for line in log.split("\n"):
        line = line.removesuffix("\r")
        if len(line) > _MAX_LINE_CHARS:
            raise ValueError("malformed V56 evidence line")
        if _MARKER not in line:
            continue
        tokens = line.split(" ")
        if tokens[0] != _MARKER or len(tokens) != len(_FIELDS) + 1:
            raise ValueError("malformed V56 face audit evidence")
        row = {}
        for token, name in zip(tokens[1:], _FIELDS, strict=True):
            key, separator, value = token.partition("=")
            if separator != "=" or key != name or not value:
                raise ValueError("malformed V56 face audit evidence")
            row[name] = value
        rows.append(row)
    if len(rows) != 1:
        raise ValueError("V56 evidence must contain exactly one actual face audit")
    row = rows[0]
    counts = {field: _count(row, field) for field in _COUNTS}
    maxima = {field: _maximum(row, field) for field in _LIMITS}
    if not (
        counts["schemes"] == 6
        and counts["faces"] == 634
        and counts["verified"] > 1000
        and counts["verified"] + counts["nonsmooth"] == 6 * 634
        and counts["kink_detected"] == 1
        and 0 <= counts["kink_face_id"] < counts["faces"]
        and all(maxima[field] < limit for field, limit in _LIMITS.items())
    ):
        raise ValueError("V56 local face tangent proof fails strict audit limits")
    if _CLAIM.search(log):
        raise ValueError("V56 local face proof cannot qualify global Newton or BFS")
    return {
        "status": "LOCAL_CONVECTION_TANGENT_VERIFIED",
        "local_face_tangent_verified": True,
        "mesh_topology": "real_BFS152_V54_HDF5",
        "fields": "synthetic_controls_not_BFS_solution",
        "global_six_field_jv_qualified": False,
        "six_schur_global_newton_qualified": False,
        "bfs_physically_converged": False,
        # Metrics stay floats, as the nominal JSON has always emitted.
        "metrics": {field: float(row[field]) for field in _FIELDS},
    }


def _read_log(path: Path) -> str:
    """Read one regular, non-symlink log file, bounded, as UTF-8."""
    try:
        fd = os.open(
            path,
            os.O_RDONLY | getattr(os, "O_NOFOLLOW", 0) | getattr(os, "O_NONBLOCK", 0),
        )
    except OSError as exc:
        raise ValueError(f"missing or unreadable log: {path}") from exc
    info = os.fstat(fd)
    if not stat.S_ISREG(info.st_mode):
        os.close(fd)
        raise ValueError(f"not a regular file log: {path}")
    if info.st_size > _MAX_LOG_BYTES:
        os.close(fd)
        raise ValueError(f"log exceeds the size cap: {path}")
    with os.fdopen(fd, "rb") as stream:
        payload = stream.read(_MAX_LOG_BYTES + 1)
    if len(payload) > _MAX_LOG_BYTES:
        raise ValueError(f"log exceeds the size cap: {path}")
    try:
        return payload.decode("utf-8")
    except UnicodeDecodeError as exc:
        raise ValueError("log is not UTF-8 text") from exc


def _check_output(source: Path, output: Path) -> None:
    if output.is_symlink():
        raise ValueError("output must not be a symlink")
    if source.resolve() == output.resolve():
        raise ValueError("output must not overwrite the V56 evidence")
    if output.exists() and source.exists() and os.path.samefile(source, output):
        raise ValueError("output must not overwrite the V56 evidence")


def _write_atomic(output: Path, payload: str) -> None:
    output.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp_name = tempfile.mkstemp(
        dir=output.parent, prefix=output.name + ".", suffix=".partial"
    )
    try:
        os.fchmod(fd, 0o644)
        with os.fdopen(fd, "w", encoding="utf-8") as stream:
            stream.write(payload)
        os.replace(tmp_name, output)
    except BaseException:
        Path(tmp_name).unlink(missing_ok=True)
        raise


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--log", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args(argv)
    try:
        _check_output(args.log, args.output)
        result = audit(_read_log(args.log))
        serialized = (
            json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n"
        )
        _write_atomic(args.output, serialized)
    except (OSError, ValueError, TypeError) as error:
        print(f"V56 tangent proof invalid: {error}", file=sys.stderr)
        return 3
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
