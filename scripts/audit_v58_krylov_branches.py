"""Audit fail-closed d'une campagne V58 de 6 directions Krylov sur BFS.

Le diagnostic des pentes de flux utilise phi +/- h dphi a rAU fige. Ce n'est
pas une reevaluation du flux Rhie-Chow couple a l'etat perturbe et il ne
constitue pas une qualification de Newton.

Producer contracts (``steady_incompressible_solver.h`` /
``convective_branch_oracle_v58.h``): 18 branch samples in emitted order,
each followed by its suspect-face/limiter pairs and exactly two gap
pairs, then the 6 ``FPHYS_KRYLOV_TRUTH_V57`` snapshots and the single
``FPHYS_JFNK_V52`` summary, all in exact field order with canonical
numbers. Anything else -- duplicate fields resolved last-wins, junk or
unknown tokens, a marker cited in other text, coerced numbers (``1_0``,
``+1.0``, underflow ``1e-999``), counts/flags/formulae contradicting the
producer definitions, summary maxima contradicting the snapshots,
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

_FACES = 634  # captured BFS152 topology
_SAMPLES = 18
_DIRECTIONS = 6
_KINK_LIMIT = 1e-2  # producer kink_relative for the branch audit
_KRYLOV_LIMIT = 1e-6  # producer v57_krylov_consistency_tolerance
_CONVECTIVE_LIMIT = 1e-3  # producer v57_convective_fidelity_tolerance
_MAX_LOG_BYTES = 2 * 1024**3
_MAX_LINE_CHARS = 65536

# Canonical C++ stream numbers: no plus sign, no underscores, no leading
# zeros, exponent always signed with at least two digits. inf/nan never
# match (the summary merit_after=inf is not a validated field).
_NUMBER = re.compile(r"-?(?:0|[1-9][0-9]*)(?:\.[0-9]+)?(?:e[+-][0-9]{2,})?")
_INTEGER = re.compile(r"(?:0|[1-9][0-9]*)")
_KEY = re.compile(r"[a-z][a-z0-9_]*")

_BRANCH = "FPHYS_KRYLOV_BRANCH_V58"
_FACE = "FPHYS_KRYLOV_FACE_V58"
_LIMITER = "FPHYS_LIMITER_STATE_V58"
_FACE_GAP = "FPHYS_KRYLOV_FACE_GAP_V58"
_GAP_STATE = "FPHYS_GAP_STATE_V58"
_TRUTH = "FPHYS_KRYLOV_TRUTH_V57"
_JFNK = "FPHYS_JFNK_V52"
_MARKERS = (_BRANCH, _FACE, _LIMITER, _FACE_GAP, _GAP_STATE, _TRUTH, _JFNK)

_FIELDS = {
    _BRANCH: (
        "iteration",
        "sample",
        "component",
        "faces",
        "ambiguous",
        "effective_kinks",
        "unresolved",
        "inert",
        "roundoff_limited",
        "sided",
        "halving",
        "certifiable",
        "native_rc_reclosure_at_offsets",
        "physical_qualified",
        "committed",
    ),
    _FACE: (
        "iteration",
        "sample",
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
        "physical_qualified",
        "committed",
    ),
    _LIMITER: (
        "iteration",
        "sample",
        "component",
        "face",
        "scheme",
        "up_cell",
        "down_cell",
        "up",
        "down",
        "increment",
        "full",
        "lower",
        "upper",
        "reconstructed",
        "small_delta_fallback",
        "physical_qualified",
        "committed",
    ),
    _FACE_GAP: (
        "iteration",
        "sample",
        "component",
        "face",
        "phi",
        "right",
        "left",
        "tangent",
        "central",
        "absolute_gap",
        "kink",
        "unresolved",
        "physical_qualified",
        "committed",
    ),
    _GAP_STATE: (
        "iteration",
        "sample",
        "component",
        "face",
        "up",
        "down",
        "increment",
        "full",
        "reconstructed",
        "lower",
        "upper",
        "physical_qualified",
        "committed",
    ),
    _TRUTH: (
        "iteration",
        "step",
        "direction",
        "arnoldi",
        "true",
        "nonadditivity",
        "gap",
        "consistency_limit",
        "qualified",
        "production_committed",
    ),
}

# With the hybrid gate down, the producer stops at that gate (the
# V60/V61 remainder gates are checked just before it); any invented
# reason contradicts the recorded flags.
_KNOWN_REASONS = frozenset(
    {
        "V57 active-set convection differs from freshly reassembled FV derivative",
        "V60 freshly reassembled blocks/RC/convection fail Krylov additivity",
        "V61 three-scale freshly reassembled momentum/RC/SST additivity failed",
    }
)


def _number(row: dict[str, str], field: str) -> float:
    token = row[field]
    if len(token) > 64 or _NUMBER.fullmatch(token) is None:
        raise ValueError(f"invalid numeric evidence: {field}")
    value = float(token)
    mantissa = token.split("e", 1)[0]
    if not math.isfinite(value) or (
        value == 0.0 and any(char in "123456789" for char in mantissa)
    ):
        raise ValueError(f"invalid numeric evidence: {field}")
    return value


def _integer(row: dict[str, str], field: str) -> int:
    token = row[field]
    if len(token) > 19 or _INTEGER.fullmatch(token) is None:
        raise ValueError(f"invalid integer evidence: {field}")
    return int(token)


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
        marker = tokens[0]
        if marker == _JFNK:
            records.append((marker, _summary(tokens)))
            continue
        fields = _FIELDS.get(marker)
        if fields is None or len(tokens) != len(fields) + 1:
            raise ValueError("malformed Krylov branch evidence")
        row = {}
        for token, name in zip(tokens[1:], fields, strict=True):
            key, separator, value = token.partition("=")
            if separator != "=" or key != name or not value:
                raise ValueError("malformed Krylov branch evidence")
            row[name] = value
        records.append((marker, row))
    return records


def _summary(tokens: list[str]) -> dict[str, str]:
    """Return the FPHYS_JFNK_V52 record as unique key=value fields."""
    fields: dict[str, str] = {}
    for index, token in enumerate(tokens[1:], 1):
        key, separator, value = token.partition("=")
        if (
            separator != "="
            or _KEY.fullmatch(key) is None
            or (not value and key != "reason")
        ):
            raise ValueError("malformed FPHYS_JFNK_V52 evidence")
        if key == "reason":
            if any("=" in tail for tail in tokens[index + 1 :]):
                raise ValueError("malformed FPHYS_JFNK_V52 evidence")
            fields[key] = " ".join([value, *tokens[index + 1 :]])
            break
        if key in fields:
            raise ValueError(f"duplicate FPHYS_JFNK_V52 field {key}")
        fields[key] = value
    if list(fields)[:2] != ["iteration", "step"] or "reason" not in fields:
        raise ValueError("malformed FPHYS_JFNK_V52 evidence")
    return fields


def _check_state(row: dict[str, str], up: float, down: float) -> None:
    """SOU limiter state: bounds are min/max(up, down), value inside."""
    lower, upper = _number(row, "lower"), _number(row, "upper")
    reconstructed = _number(row, "reconstructed")
    if not _close(lower, min(up, down)) or not _close(upper, max(up, down)):
        raise ValueError("limiter bounds contradict the up/down state")
    tolerance = 2e-12 * max(1.0, abs(lower), abs(upper))
    if not lower - tolerance <= reconstructed <= upper + tolerance:
        raise ValueError("reconstructed value outside the limiter bounds")
    _number(row, "increment")
    _number(row, "full")


def parse_lines(lines):
    if not isinstance(lines, (list, tuple)):
        raise TypeError("Krylov evidence must be a list of log lines")
    clean = []
    for line in lines:
        if not isinstance(line, str) or "\x00" in line or len(line) > _MAX_LINE_CHARS:
            raise ValueError("malformed Krylov evidence line")
        clean.append(line.removesuffix("\r"))
    records = _records(clean)

    position = 0

    def take(marker: str) -> dict[str, str]:
        nonlocal position
        if position >= len(records) or records[position][0] != marker:
            raise ValueError("truncated or shuffled Krylov proof")
        row = records[position][1]
        position += 1
        return row

    iteration = None
    root_faces: list[int] = []
    root_gap_faces: list[int] = []
    for sample in range(_SAMPLES):
        branch = take(_BRANCH)
        if iteration is None:
            iteration = _integer(branch, "iteration")
        component = sample % 3
        if (
            _integer(branch, "iteration") != iteration
            or _integer(branch, "sample") != sample
            or _integer(branch, "component") != component
            or _integer(branch, "faces") != _FACES
            or branch["native_rc_reclosure_at_offsets"] != "0"
            or branch["physical_qualified"] != "0"
            or branch["committed"] != "0"
        ):
            raise ValueError("invalid or shuffled Krylov sample")
        counts = {
            name: _integer(branch, name)
            for name in (
                "ambiguous",
                "effective_kinks",
                "unresolved",
                "inert",
                "roundoff_limited",
            )
        }
        if any(count > _FACES for count in counts.values()):
            raise ValueError("invalid branch count")
        suspects = counts["effective_kinks"] + counts["unresolved"]
        # Producer: inert = ambiguous faces that are neither kink nor
        # unresolved, so ambiguous lies between inert and inert+suspects.
        if suspects > _FACES or not (
            counts["inert"] <= counts["ambiguous"] <= counts["inert"] + suspects
        ):
            raise ValueError("branch counts contradict the producer definitions")
        sided, halving = _number(branch, "sided"), _number(branch, "halving")
        if sided < 0 or halving < 0:
            raise ValueError("negative branch metric")
        certifiable = (
            counts["effective_kinks"] == 0
            and counts["unresolved"] == 0
            and sided <= _KINK_LIMIT
            and halving <= _KINK_LIMIT
        )
        if branch["certifiable"] != str(int(certifiable)):
            raise ValueError("false bilateral certification flag")
        if sample == 0 and counts["effective_kinks"] != 2:
            raise ValueError("wrong effective kink count")

        # The producer emits the top suspect faces, sorted by
        # |right-left| descending, each with its limiter state.
        seen_faces = set()
        previous_span = None
        for _ in range(min(2, suspects)):
            face = take(_FACE)
            limiter = take(_LIMITER)
            face_id = _integer(face, "face")
            owner, neighbour = _integer(face, "owner"), _integer(face, "neighbour")
            if (
                _integer(face, "iteration") != iteration
                or _integer(face, "sample") != sample
                or _integer(face, "component") != component
                or not 0 <= face_id < _FACES
                or face_id in seen_faces
                or owner == neighbour
                or face["physical_qualified"] != "0"
                or face["committed"] != "0"
                or (face["kink"], face["unresolved"]) not in (("1", "0"), ("0", "1"))
            ):
                raise ValueError("invalid suspect face evidence")
            seen_faces.add(face_id)
            phi = _number(face, "phi")
            _number(face, "dphi")
            right, left = _number(face, "right"), _number(face, "left")
            span = abs(right - left)
            if (
                previous_span is not None
                and span > previous_span
                and not _close(span, previous_span)
            ):
                raise ValueError("suspect faces not in producer order")
            previous_span = span
            expected_sided = span / max(abs(right), abs(left), 1e-12)
            if not _close(_number(face, "sided"), expected_sided):
                raise ValueError("face sided metric contradicts its slopes")
            if _number(face, "halving") < 0:
                raise ValueError("negative face metric")
            if sample == 0:
                root_faces.append(face_id)
                if phi <= 0:
                    raise ValueError("face mass-flux signs not preserved")
            up_cell, down_cell = (owner, neighbour) if phi >= 0 else (neighbour, owner)
            if (
                _integer(limiter, "iteration") != iteration
                or _integer(limiter, "sample") != sample
                or _integer(limiter, "component") != component
                or _integer(limiter, "face") != face_id
                or limiter["scheme"] != "1"  # captured SECOND_ORDER_UPWIND
                or _integer(limiter, "up_cell") != up_cell
                or _integer(limiter, "down_cell") != down_cell
                or limiter["small_delta_fallback"] != "0"
                or limiter["physical_qualified"] != "0"
                or limiter["committed"] != "0"
            ):
                raise ValueError("misaligned limiter evidence")
            _check_state(limiter, _number(limiter, "up"), _number(limiter, "down"))

        # Then exactly two parity-gap faces, each with its gap state.
        seen_gap_faces = set()
        for _ in range(2):
            gap = take(_FACE_GAP)
            state = take(_GAP_STATE)
            face_id = _integer(gap, "face")
            if (
                _integer(gap, "iteration") != iteration
                or _integer(gap, "sample") != sample
                or _integer(gap, "component") != component
                or not 0 <= face_id < _FACES
                or face_id in seen_gap_faces
                or gap["physical_qualified"] != "0"
                or gap["committed"] != "0"
                or (gap["kink"], gap["unresolved"])
                not in (("0", "0"), ("1", "0"), ("0", "1"))
            ):
                raise ValueError("invalid gap face evidence")
            seen_gap_faces.add(face_id)
            _number(gap, "phi")
            right, left = _number(gap, "right"), _number(gap, "left")
            tangent = _number(gap, "tangent")
            central = 0.5 * (right + left)
            if not _close(_number(gap, "central"), central) or not _close(
                _number(gap, "absolute_gap"), abs(tangent - central)
            ):
                raise ValueError("gap metrics contradict the producer formulae")
            if (
                _integer(state, "iteration") != iteration
                or _integer(state, "sample") != sample
                or _integer(state, "component") != component
                or _integer(state, "face") != face_id
                or state["physical_qualified"] != "0"
                or state["committed"] != "0"
            ):
                raise ValueError("misaligned gap evidence")
            up, down = _number(state, "up"), _number(state, "down")
            _check_state(state, up, down)
            if sample == 0:
                root_gap_faces.append(face_id)
                if abs(up - down) > 1e-8:
                    raise ValueError("not a uniform-velocity limiter equality")
                if abs(_number(state, "increment")) > 1e-10:
                    raise ValueError("not a near-zero SOU increment")

    if root_faces != [5, 65]:
        raise ValueError("root cause faces 5 and 65 not evidenced")
    if root_gap_faces != [10, 593]:
        raise ValueError("missing multiple limiter equality cases")

    krylov = []
    step = None
    for direction in range(1, _DIRECTIONS + 1):
        row = take(_TRUTH)
        if step is None:
            step = _integer(row, "step")
        values = {
            name: _number(row, name)
            for name in ("arnoldi", "true", "nonadditivity", "gap")
        }
        if (
            _integer(row, "iteration") != iteration
            or _integer(row, "step") != step
            or _integer(row, "direction") != direction
            or row["production_committed"] != "0"
            or _number(row, "consistency_limit") != _KRYLOV_LIMIT
            or any(value < 0 for value in values.values())
        ):
            raise ValueError("invalid Krylov direction evidence")
        if not _close(values["gap"], abs(values["true"] - values["arnoldi"])):
            raise ValueError("inconsistent Arnoldi gap")
        certified = (
            values["gap"] <= _KRYLOV_LIMIT and values["nonadditivity"] <= _KRYLOV_LIMIT
        )
        if row["qualified"] != str(int(certified)):
            raise ValueError("false intermediate direction certification")
        krylov.append(values)

    summary = take(_JFNK)
    if position != len(records):
        raise ValueError("extra Krylov evidence after the summary")
    for key, value in (
        ("selected_schur", "bfbt"),
        ("central_jv", "1"),
        ("frozen_prestep", "1"),
        ("v53_global_block", "1"),
        ("v58_generalized_sou", "1"),
        ("private_accepted", "0"),
        ("production_committed", "0"),
        ("qualified", "0"),
        ("v57_krylov_consistent", "0"),
        ("v57_hybrid_consistent", "0"),
    ):
        if summary.get(key) != value:
            raise ValueError("not the captured BFBt Krylov experiment")
    if summary.get("reason") not in _KNOWN_REASONS:
        raise ValueError("summary reason contradicts the recorded gates")
    required = (
        "linear_true_relative",
        "arnoldi_relative",
        "jv_linearity",
        "merit_before",
        "v57_max_arnoldi_gap",
        "v57_max_nonadditivity",
        "v57_hybrid_convection_gap",
    )
    if any(key not in summary for key in required):
        raise ValueError("incomplete Krylov summary")
    numbers = {key: _number(summary, key) for key in required}
    if any(value < 0 for value in numbers.values()) or numbers["merit_before"] <= 0:
        raise ValueError("invalid Krylov summary metric")
    if (
        _integer(summary, "iteration") != iteration
        or _integer(summary, "step") != step
        or _integer(summary, "v57_true_krylov_checks") != _DIRECTIONS
        or _integer(summary, "v57_hybrid_jv_calls") < 1
    ):
        raise ValueError("summary does not reproduce the Krylov snapshots")
    max_nonadditivity = max(row["nonadditivity"] for row in krylov)
    if (
        numbers["v57_max_nonadditivity"] != max_nonadditivity
        or numbers["v57_max_arnoldi_gap"] != max(row["gap"] for row in krylov)
        or numbers["arnoldi_relative"] != krylov[-1]["arnoldi"]
    ):
        raise ValueError("summary maxima contradict the snapshots")
    # A down hybrid gate means the hybrid action actually ran and found
    # nonsmooth faces or a convective discrepancy beyond tolerance.
    if (
        _integer(summary, "v57_hybrid_nonsmooth_faces") == 0
        and numbers["v57_hybrid_convection_gap"] <= _CONVECTIVE_LIMIT
    ):
        raise ValueError("expected branch proof not present")

    true_final = krylov[-1]["true"]
    if not (max_nonadditivity > _KRYLOV_LIMIT and true_final > 0.3):
        raise ValueError("this measured failed Krylov result has been falsified")
    if abs(true_final - numbers["linear_true_relative"]) > 1e-9:
        raise ValueError("inconsistent final linear residual")
    return {
        "status": "BLOCKED_KRYLOV_NONADDITIVE",
        "global_newton_qualified": False,
        "face_ids_root": [5, 65],
        "near_triple_tie_face_ids": [10, 593],
        "base_mass_flux_nonzero": True,
        "krylov_directions": _DIRECTIONS,
        "max_nonadditivity": max_nonadditivity,
        "linear_truth_final": true_final,
        "linear_target_experimental": 0.3,
        "native_rc_reclosure_at_face_offsets": False,
        "production_committed": False,
    }


def _read_log(path: Path) -> str:
    """Read one regular, non-symlink log file, bounded, as UTF-8."""
    try:
        fd = os.open(path, os.O_RDONLY | getattr(os, "O_NOFOLLOW", 0))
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
        raise ValueError("output must not overwrite the Krylov evidence")
    if output.exists() and source.exists() and os.path.samefile(source, output):
        raise ValueError("output must not overwrite the Krylov evidence")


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
        print(f"V58 Krylov proof invalid: {error}", file=sys.stderr)
        return 3
    print(serialized, end="")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
