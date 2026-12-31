"""V54 fail-closed forensic gate: frozen 6N Amat versus physical F(X).

This only inspects a recorded diagnostic; it cannot certify a physical BFS or
promote PCD after a fallback. Schur runs must not be called qualified unless
ALL basis checks (and the trial's true residual/physical gates) pass.

Producer contract: the single ``FPHYS_JFNK_V52`` record emitted by
``steady_incompressible_solver.h`` (opens with ``iteration``/``step``, unique
``key=value`` fields, canonical C++ numbers, per-block fidelity evidence,
free-text ``reason=`` tail from ``global_physical_newton_v52.h``). Anything
else -- a marker cited in other text, junk tokens, duplicate fields resolved
last-wins, coerced numbers (``1_0``, ``+1.0``, underflow ``1e-999``), a
reason contradicting the fidelity flag, block evidence missing or bad while
the global metric looks fine, symlinked or aliased evidence files -- fails
closed instead of being reinterpreted or credited.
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

REQUIRED = (
    "iteration",
    "step",
    "v54_frozen_amat",
    "v54_jacobian_evaluations",
    "v54_basis_audits",
    "v54_fidelity",
    "v54_halving",
    "v54_fidelity_ok",
    "v54_sided_nonsmooth",
    "v54_fidelity_blocks",
    "v54_sided_blocks",
    "v54_centered_columns",
    "v54_one_sided_columns",
    "private_accepted",
    "production_committed",
    "qualified",
    "linear_true_relative",
    "arnoldi_relative",
    "reason",
    "common_state_fingerprint",
)

_MAX_LOG_BYTES = 2 * 1024**3
_UINT64_MAX = 2**64 - 1
# Canonical C++ stream numbers for the non-negative quantities in this
# record: no sign, no underscores, no leading zeros, exponent always signed
# with at least two digits. inf/nan never match.
_NUMBER = re.compile(r"(?:0|[1-9][0-9]*)(?:\.[0-9]+)?(?:e[+-][0-9]{2,})?")
_INTEGER = re.compile(r"(?:0|[1-9][0-9]*)")
_KEY = re.compile(r"[a-z][a-z0-9_]*")

# Exact producer reasons (global_physical_newton_v52.h). With basis audits
# recorded and the fidelity flag down, only the gates checked before or at
# the V54 decision can have ended the step.
_FIDELITY_FAILURE_REASONS = frozenset(
    {
        "V61 three-scale freshly reassembled momentum/RC/SST additivity failed",
        "V60 freshly reassembled blocks/RC/convection fail Krylov additivity",
        "V57 active-set convection differs from freshly reassembled FV derivative",
        "V57 true residual / Arnoldi mismatch at an intermediate Krylov direction",
        "V54 physical derivative fidelity failed for at least one Krylov direction",
        "V54 final Newton direction disagrees with independent Fphys derivative",
    }
)
_V54_FAILURE_REASONS = frozenset(
    {
        "V54 physical derivative fidelity failed for at least one Krylov direction",
        "V54 final Newton direction disagrees with independent Fphys derivative",
    }
)
_ACCEPTED_REASON = "fresh physical merit contracted (private state)"
_KNOWN_REASONS = _FIDELITY_FAILURE_REASONS | {
    _ACCEPTED_REASON,
    "unqualified true Jv-Krylov residual",
    "nonadditive matrix-free Jv reconstruction: false Arnoldi contraction",
    "no candidate satisfies original physical merit decrease",
}


def _integer(token: str, field: str) -> int:
    # A uint64 fingerprint prints with up to 20 digits; every other
    # count in this record stays well below that.
    limit = 20 if field == "common_state_fingerprint" else 19
    if len(token) > limit or _INTEGER.fullmatch(token) is None:
        raise ValueError(f"invalid integer evidence: {field}")
    return int(token)


def _number(token: str, field: str) -> float:
    if len(token) > 64 or _NUMBER.fullmatch(token) is None:
        raise ValueError(f"invalid numeric evidence: {field}")
    value = float(token)
    mantissa = token.split("e", 1)[0]
    if not math.isfinite(value) or (
        value == 0.0 and any(char in "123456789" for char in mantissa)
    ):
        raise ValueError(f"invalid numeric evidence: {field}")
    return value


def _residual(token: str, field: str) -> float:
    # Producer residual ratios are non-negative or +inf when the linear
    # solve never produced a usable direction; -inf/nan are incoherent.
    if token == "inf":
        return math.inf
    return _number(token, field)


def _blocks(token: str, field: str) -> list[float]:
    if not (token.startswith("(") and token.endswith(")")):
        raise ValueError(f"invalid block evidence: {field}")
    parts = token[1:-1].split(",")
    if len(parts) != 6:
        raise ValueError(f"invalid block evidence: {field}")
    return [_number(part, field) for part in parts]


def _record(text: str) -> dict[str, str]:
    records = []
    for line in text.split("\n"):
        if "FPHYS_JFNK_V52" not in line:
            continue
        if not line.startswith("FPHYS_JFNK_V52 "):
            raise ValueError("malformed FPHYS_JFNK_V52 evidence")
        records.append(line)
    if len(records) != 1:
        raise ValueError(f"expected one FPHYS_JFNK_V52 record, got {len(records)}")
    tokens = records[0].split(" ")[1:]
    fields: dict[str, str] = {}
    for index, token in enumerate(tokens):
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
    if list(fields)[:2] != ["iteration", "step"]:
        raise ValueError("malformed FPHYS_JFNK_V52 evidence")
    return fields


def audit(
    text: str, *, expected_cells: int = 152, fidelity_limit: float = 0.05
) -> dict:
    if not isinstance(text, str):
        raise TypeError("V54 log must be text")
    if "\x00" in text:
        raise ValueError("log contains NUL bytes")
    if (
        isinstance(expected_cells, bool)
        or not isinstance(expected_cells, int)
        or not 1 <= expected_cells <= 1_000_000
    ):
        raise ValueError("invalid expected cell count")
    if (
        isinstance(fidelity_limit, bool)
        or not isinstance(fidelity_limit, (int, float))
        or not (math.isfinite(fidelity_limit) and 0 < fidelity_limit <= 0.5)
    ):
        raise ValueError("invalid new fidelity gate")
    fields = _record(text)
    for key in REQUIRED:
        if key not in fields:
            raise ValueError(f"missing {key}")
    reason = fields["reason"]
    if reason not in _KNOWN_REASONS:
        raise ValueError("unknown producer rejection reason")

    integer = {
        name: _integer(fields[name], name)
        for name in (
            "iteration",
            "step",
            "v54_frozen_amat",
            "v54_jacobian_evaluations",
            "v54_basis_audits",
            "v54_centered_columns",
            "v54_one_sided_columns",
            "v54_fidelity_ok",
            "private_accepted",
            "production_committed",
            "qualified",
            "common_state_fingerprint",
        )
    }
    if integer["common_state_fingerprint"] > _UINT64_MAX:
        raise ValueError("common_state_fingerprint is not a uint64")
    if not integer["common_state_fingerprint"]:
        raise ValueError("missing common-state fingerprint")
    for flag in (
        "v54_frozen_amat",
        "v54_fidelity_ok",
        "private_accepted",
        "production_committed",
        "qualified",
    ):
        if integer[flag] not in (0, 1):
            raise ValueError(f"invalid flag {flag}")
    if integer["v54_frozen_amat"] != 1 or integer["v54_basis_audits"] < 1:
        raise ValueError("frozen Jacobian missing or basis not audited")
    centered = integer["v54_centered_columns"]
    one_sided = integer["v54_one_sided_columns"]
    if centered + one_sided != 6 * expected_cells:
        raise ValueError("incorrect column provenance")
    # Each centered column evaluated both probes, each one-sided column
    # exactly one (frozen_physical_jacobian_v54.h); anchor/Richardson
    # probes only add evaluations.
    if integer["v54_jacobian_evaluations"] < 2 * centered + one_sided:
        raise ValueError("not all Jacobian columns evaluated")
    if integer["production_committed"] or integer["qualified"]:
        raise ValueError("unqualified private Newton promoted to production")

    fidelity = _number(fields["v54_fidelity"], "v54_fidelity")
    halving = _number(fields["v54_halving"], "v54_halving")
    sided = _number(fields["v54_sided_nonsmooth"], "v54_sided_nonsmooth")
    fidelity_blocks = _blocks(fields["v54_fidelity_blocks"], "v54_fidelity_blocks")
    sided_blocks = _blocks(fields["v54_sided_blocks"], "v54_sided_blocks")
    global_valid = (
        fidelity <= fidelity_limit
        and halving <= fidelity_limit
        and sided <= fidelity_limit
    )
    # A good whole-vector error does not excuse a bad block.
    blocks_valid = all(
        value <= fidelity_limit for value in (*fidelity_blocks, *sided_blocks)
    )
    valid = global_valid and blocks_valid
    flag = integer["v54_fidelity_ok"]
    if flag and not global_valid:
        raise ValueError("fidelity flag contradicts physical derivative checks")
    if (
        not flag
        and global_valid
        and all(value <= fidelity_limit for value in fidelity_blocks)
    ):
        raise ValueError("fidelity flag contradicts physical derivative checks")
    linear_true = _residual(fields["linear_true_relative"], "linear_true_relative")
    arnoldi = _residual(fields["arnoldi_relative"], "arnoldi_relative")
    if not valid and integer["private_accepted"]:
        raise ValueError("Newton step accepted despite unfaithful Jv")
    if not flag and reason not in _FIDELITY_FAILURE_REASONS:
        raise ValueError("wrong rejection reason for derivative failure")
    if flag and reason in _V54_FAILURE_REASONS:
        raise ValueError("rejection reason contradicts fidelity flag")
    if integer["private_accepted"]:
        if reason != _ACCEPTED_REASON or not (
            math.isfinite(linear_true) and math.isfinite(arnoldi)
        ):
            raise ValueError("private acceptance contradicts producer record")
    elif reason == _ACCEPTED_REASON:
        raise ValueError("private acceptance contradicts producer record")
    return {
        "status": "BLOCKED_JV_FIDELITY" if not valid else "JACOBIAN_FIDELITY_ONLY",
        "qualified": False,
        "global_newton_committed": False,
        "six_schur_6N_requalified": False,
        "cells": expected_cells,
        "frozen_jacobian_rows": 6 * expected_cells,
        "jacobian_evaluations": integer["v54_jacobian_evaluations"],
        "krylov_basis_audits": integer["v54_basis_audits"],
        "fidelity": fidelity,
        "halving": halving,
        "sided_nonsmoothness": sided,
        "fidelity_block_max": max(fidelity_blocks),
        "sided_block_max": max(sided_blocks),
        "new_fidelity_limit": fidelity_limit,
        "linear_true_relative": linear_true if math.isfinite(linear_true) else None,
        "common_state_fingerprint": fields["common_state_fingerprint"],
    }


def _read_log(path: Path) -> str:
    """Read one regular, non-symlink log file, bounded, strict UTF-8."""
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
        raise ValueError(f"log is not UTF-8 text: {path}") from exc


def _check_output(source: Path, output: Path) -> None:
    if output.is_symlink():
        raise ValueError("output must not be a symlink")
    if source.resolve() == output.resolve():
        raise ValueError("output must not overwrite the V54 evidence")
    if output.exists() and source.exists() and os.path.samefile(source, output):
        raise ValueError("output must not overwrite the V54 evidence")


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
    parser.add_argument("--log", required=True, type=Path)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--cells", type=int, default=152)
    args = parser.parse_args(argv)
    try:
        if args.output is not None:
            _check_output(args.log, args.output)
        result = audit(_read_log(args.log), expected_cells=args.cells)
        serialized = (
            json.dumps(result, indent=2, allow_nan=False, sort_keys=True) + "\n"
        )
        if args.output is not None:
            _write_atomic(args.output, serialized)
    except (OSError, ValueError, TypeError) as error:
        print(f"V54 Krylov fidelity proof invalid: {error}", file=sys.stderr)
        return 3
    print(serialized, end="")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
