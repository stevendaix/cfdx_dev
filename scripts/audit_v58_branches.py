"""Fail-closed proof check for V58 face-sided differentiation.

Never treats a local flux derivative as a Newton/BFS physical qualification.

Producer contracts (``steady_incompressible_solver.h`` /
``convective_branch_oracle_v58.h``): per iteration (from 1, increasing),
components 0, 1, 2 in order, each ``FPHYS_BRANCH_V58`` group in exact
field order (``roundoff_limited`` before ``flux_crossings``) immediately
followed by its ``min(3, faces)`` top ``FPHYS_BRANCH_FACE_V58`` lines
sorted by |right-left| descending, doubles in scientific notation with
12 decimals. Anything else -- duplicate fields resolved last-wins, junk
or unknown tokens, a marker cited in other text, coerced numbers
(``1_0``, ``+1``, ``0.4``, underflow ``1e-999``), counts/flags/formulae
contradicting the producer definitions, symlinked or aliased evidence --
fails closed instead of being reinterpreted or credited.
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

_KINK_LIMIT = 1e-2  # producer kink_relative for the branch audit
_MAX_LOG_BYTES = 2 * 1024**3
_MAX_LINE_CHARS = 65536

# Canonical producer numbers: unsigned integers without leading zeros and
# std::scientific<<setprecision(12) doubles (one digit, 12 decimals,
# signed exponent of at least two digits, no extra leading zero).
# inf/nan never match.
_INTEGER = re.compile(r"(?:0|[1-9][0-9]*)")
_SCIENTIFIC = re.compile(r"-?(?:0|[1-9])\.[0-9]{12}e[+-](?:[0-9]{2}|[1-9][0-9]{2,})")

_GROUP = "FPHYS_BRANCH_V58"
_FACE = "FPHYS_BRANCH_FACE_V58"
_MARKERS = (_GROUP, _FACE)

_FIELDS = {
    _GROUP: (
        "iteration",
        "component",
        "faces",
        "ambiguous",
        "effective_kinks",
        "unresolved",
        "inert",
        "roundoff_limited",
        "flux_crossings",
        "sided",
        "halving",
        "certifiable",
        "native_rc_reclosure_at_offsets",
        "physical_qualified",
        "committed",
    ),
    _FACE: (
        "iteration",
        "component",
        "face",
        "owner",
        "neighbour",
        "phi",
        "dphi",
        "right",
        "left",
        "sided",
        "halving",
        "kink",
        "unresolved",
        "native_rc_reclosure_at_offsets",
        "physical_qualified",
        "committed",
    ),
}


def _integer(row: dict[str, str], field: str) -> int:
    token = row[field]
    if len(token) > 19 or _INTEGER.fullmatch(token) is None:
        raise ValueError(f"invalid integer evidence: {field}")
    return int(token)


def _number(row: dict[str, str], field: str) -> float:
    token = row[field]
    if len(token) > 64 or _SCIENTIFIC.fullmatch(token) is None:
        raise ValueError(f"invalid numeric evidence: {field}")
    value = float(token)
    mantissa, exponent = token.split("e", 1)
    unsigned = mantissa.removeprefix("-")
    if (
        not math.isfinite(value)
        or exponent == "-00"
        or (value == 0.0 and any(char in "123456789" for char in mantissa))
        # std::scientific normalizes: a leading 0 only for exact zero.
        or (unsigned.startswith("0.") and unsigned != "0.000000000000")
        or (unsigned == "0.000000000000" and exponent != "+00")
    ):
        raise ValueError(f"invalid numeric evidence: {field}")
    return value


def _ratio(row: dict[str, str], field: str) -> float:
    # sided/halving are absolute ratios: never signed, not even -0.
    if row[field].startswith("-"):
        raise ValueError(f"invalid numeric evidence: {field}")
    return _number(row, field)


def _close(actual: float, expected: float) -> bool:
    # Printed setprecision(12) rounding only.
    return abs(actual - expected) <= 2e-12 * max(1.0, abs(actual), abs(expected))


def _records(lines: list[str]) -> list[tuple[str, dict[str, str]]]:
    """Return the evidence records in exact producer form, in log order."""
    records = []
    for line in lines:
        if not any(marker in line for marker in _MARKERS):
            continue
        tokens = line.split(" ")
        fields = _FIELDS.get(tokens[0])
        if fields is None or len(tokens) != len(fields) + 1:
            raise ValueError("malformed V58 branch evidence")
        row = {}
        for token, name in zip(tokens[1:], fields, strict=True):
            key, separator, value = token.partition("=")
            if separator != "=" or key != name or not value:
                raise ValueError("malformed V58 branch evidence")
            row[name] = value
        records.append((tokens[0], row))
    return records


def parse_lines(lines):
    if not isinstance(lines, (list, tuple)):
        raise TypeError("V58 evidence must be a list of log lines")
    clean = []
    for line in lines:
        if not isinstance(line, str) or "\x00" in line or len(line) > _MAX_LINE_CHARS:
            raise ValueError("malformed V58 evidence line")
        clean.append(line.removesuffix("\r"))
    records = _records(clean)
    if not records:
        raise ValueError("V58 no native face audits found")

    position = 0

    def take(marker: str) -> dict[str, str]:
        nonlocal position
        if position >= len(records) or records[position][0] != marker:
            raise ValueError("truncated or shuffled V58 proof")
        row = records[position][1]
        position += 1
        return row

    iterations: list[int] = []
    faces_total = None
    effective_kinks = 0
    unresolved_total = 0
    while position < len(records):
        iteration = None
        for component in range(3):
            group = take(_GROUP)
            if iteration is None:
                iteration = _integer(group, "iteration")
                if iteration < 1 or (iterations and iteration <= iterations[-1]):
                    raise ValueError("V58 iterations not increasing from 1")
                iterations.append(iteration)
            faces = _integer(group, "faces")
            if faces_total is None:
                faces_total = faces
            if (
                _integer(group, "iteration") != iteration
                or _integer(group, "component") != component
                or faces <= 0
                or faces != faces_total
                or group["native_rc_reclosure_at_offsets"] != "0"
                or group["physical_qualified"] != "0"
                or group["committed"] != "0"
                or group["certifiable"] not in ("0", "1")
            ):
                raise ValueError("invalid or shuffled V58 face group")
            counts = {
                name: _integer(group, name)
                for name in (
                    "ambiguous",
                    "effective_kinks",
                    "unresolved",
                    "inert",
                    "roundoff_limited",
                    "flux_crossings",
                )
            }
            if any(count > faces for count in counts.values()):
                raise ValueError("V58 branch count exceeds faces")
            suspects = counts["effective_kinks"] + counts["unresolved"]
            # Producer definitions: kink and unresolved are disjoint per
            # face; inert faces are the ambiguous ones that are neither,
            # so ambiguous lies between inert and inert+suspects;
            # roundoff-limited faces are neither kink nor unresolved.
            if (
                suspects > faces
                or not counts["inert"]
                <= counts["ambiguous"]
                <= counts["inert"] + suspects
                or counts["roundoff_limited"] + suspects > faces
            ):
                raise ValueError("V58 counts contradict the producer definitions")
            sided, halving = _ratio(group, "sided"), _ratio(group, "halving")
            # sided/halving are ratios of norms: nonnegative, and sided
            # is at most sqrt(2) since (r-l)^2 <= 2(r^2+l^2) per face.
            if sided < 0 or halving < 0 or sided > math.sqrt(2.0) + 2e-12:
                raise ValueError("V58 global metric outside producer bounds")
            # bilateral_certifiable is an equivalence in the producer;
            # only the printed rounding band around the limit is ambiguous.
            clearly_over = sided > _KINK_LIMIT * (
                1 + 2e-12
            ) or halving > _KINK_LIMIT * (1 + 2e-12)
            clearly_within = sided < _KINK_LIMIT * (
                1 - 2e-12
            ) and halving < _KINK_LIMIT * (1 - 2e-12)
            if group["certifiable"] == "1" and (suspects or clearly_over):
                raise ValueError("false V58 bilateral certification")
            if group["certifiable"] == "0" and not suspects and clearly_within:
                raise ValueError("false V58 bilateral non-certification")
            effective_kinks += counts["effective_kinks"]
            unresolved_total += counts["unresolved"]

            # The producer emits the top faces by |right-left| descending
            # (ties by face id on the exact values).
            seen_faces = set()
            previous_span = None
            kink_flags = 0
            unresolved_flags = 0
            for _ in range(min(3, faces)):
                face = take(_FACE)
                face_id = _integer(face, "face")
                owner = _integer(face, "owner")
                neighbour_token = face["neighbour"]
                neighbour = (
                    -1 if neighbour_token == "-1" else _integer(face, "neighbour")
                )
                if (
                    _integer(face, "iteration") != iteration
                    or _integer(face, "component") != component
                    or not 0 <= face_id < faces
                    or face_id in seen_faces
                    or neighbour == owner
                    or face["kink"] not in ("0", "1")
                    or face["unresolved"] not in ("0", "1")
                    or face["native_rc_reclosure_at_offsets"] != "0"
                    or face["physical_qualified"] != "0"
                    or face["committed"] != "0"
                ):
                    raise ValueError("invalid V58 face evidence")
                seen_faces.add(face_id)
                _number(face, "phi")
                _number(face, "dphi")
                right, left = _number(face, "right"), _number(face, "left")
                face_sided = _ratio(face, "sided")
                face_halving = _ratio(face, "halving")
                span = abs(right - left)
                if (
                    previous_span is not None
                    and span > previous_span
                    and not _close(span, previous_span)
                ):
                    raise ValueError("V58 top faces not in producer order")
                previous_span = span
                expected_sided = span / max(abs(right), abs(left), 1e-12)
                if not _close(face_sided, expected_sided) or face_halving < 0:
                    raise ValueError("V58 face metric contradicts its slopes")
                kink = face["kink"] == "1"
                unresolved = face["unresolved"] == "1"
                # A kink needs sided above the producer threshold and an
                # unresolved face halving above it; the two are disjoint.
                if (
                    (kink and unresolved)
                    or (kink and face_sided < _KINK_LIMIT * (1 - 2e-12))
                    or (unresolved and face_halving < _KINK_LIMIT * (1 - 2e-12))
                ):
                    raise ValueError("V58 face flags contradict their metrics")
                kink_flags += kink
                unresolved_flags += unresolved
            if (
                kink_flags > counts["effective_kinks"]
                or unresolved_flags > counts["unresolved"]
                or (
                    faces <= 3
                    and (
                        kink_flags != counts["effective_kinks"]
                        or unresolved_flags != counts["unresolved"]
                    )
                )
            ):
                raise ValueError("V58 face flags contradict the group counters")

    return {
        "status": "BLOCKED_GLOBAL_JV_NOT_AUDITED",
        "iterations": iterations,
        "audited_components": 3 * len(iterations),
        "effective_kinks": effective_kinks,
        "unresolved": unresolved_total,
        "global_newton_qualified": False,
        "native_rc_reclosure_at_offsets": False,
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
        raise ValueError("output must not overwrite the V58 evidence")
    if output.exists() and source.exists() and os.path.samefile(source, output):
        raise ValueError("output must not overwrite the V58 evidence")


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
    parser.add_argument("--json", type=Path)
    args = parser.parse_args(argv)
    try:
        if args.json is not None:
            _check_output(args.log, args.json)
        result = parse_lines(_read_log(args.log).split("\n"))
        serialized = (
            json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n"
        )
        if args.json is not None:
            _write_atomic(args.json, serialized)
    except (OSError, ValueError, TypeError) as error:
        print(f"V58 branch proof invalid: {error}", file=sys.stderr)
        return 3
    print(serialized, end="")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
