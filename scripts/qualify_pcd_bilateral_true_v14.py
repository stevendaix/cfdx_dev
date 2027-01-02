"""Fail-closed consistency audit of real V14 nested PCD/Fp applications.

An accepted projected PRECONDITIONER action does NOT certify outer COUPLED,
SST, or Driver-Seegmiller physics. The original incompatible RHS is retained.

The producer (``steady_incompressible_solver.h``) emits one
``COUPLED_NESTED_PCD_FP`` record per nested Fp action with a fixed field
order. Bilateral deflation requires the anchored preconditioner, so a real
V14 record always reports ``bilateral_deflation=1``,
``auxiliary_operator=deflated``, ``auxiliary_anchored=0`` and
``preconditioner_anchored=1``; the auxiliary and projected true residuals
must both meet the inner tolerance and the original true residual must not
grow. Corrupt or forged evidence is refused instead of reinterpreted:
duplicate, missing, extra or reordered fields, coerced numbers
(underscores, leading ``+``, underflow to zero), producer-incoherent flags,
an original residual that hides the left-incompatible floor, and
arithmetic the producer cannot emit (final L2 above initial L2, Linf above
L2, a relative-to-initial ratio that does not match its operands) are not
a qualification. Every record in the log must qualify: a single rejected
or non-bilateral action fails the audit rather than being skipped.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import re
import secrets
import stat
import sys
from pathlib import Path

_MAX_LOG_BYTES = 2 * 1024**3
_MAX_PATH_CHARS = 4096
_MAX_ACTIONS = 1_000_000
_MAX_TOKEN_CHARS = 64
# Printed values carry at least six significant digits, so producer
# arithmetic rechecked from the printed operands agrees to ~1.5e-5
# relative; 3e-5 leaves margin without hiding a forged ratio.
_ROUNDING_RTOL = 3e-5

_MARKER = "COUPLED_NESTED_PCD_FP"
_FIELDS = (
    "status",
    "iterations",
    "reported_residual",
    "reported_relative",
    "original_initial_l2",
    "original_true_l2",
    "original_true_relative_rhs",
    "original_true_relative_initial",
    "original_true_linf",
    "bilateral_deflation",
    "full_rank_action",
    "left_incompatible_floor",
    "projected_original_true_relative",
    "auxiliary_operator",
    "auxiliary_anchored",
    "preconditioner_anchored",
    "auxiliary_true_relative_rhs",
    "auxiliary_anchors",
    "accepted",
)
# Canonical C++ stream numbers for the non-negative quantities in this
# record: no sign, no underscores, no bare fraction, exponent always
# signed with at least two digits. Precision/format state on std::cerr
# varies with earlier diagnostics, so digit count is not pinned.
_NUMBER = re.compile(r"(?:0|[1-9][0-9]*)(?:\.[0-9]+)?(?:e[+-][0-9]{2,})?")
_INTEGER = re.compile(r"(?:0|[1-9][0-9]*)")


class PcdProofError(ValueError):
    pass


def _number(token: str, field: str) -> float:
    if len(token) > _MAX_TOKEN_CHARS or not _NUMBER.fullmatch(token):
        raise PcdProofError(f"invalid numeric Fp evidence: {field}")
    value = float(token)
    mantissa = token.split("e", 1)[0]
    if not math.isfinite(value) or (
        value == 0.0 and any(c in "123456789" for c in mantissa)
    ):
        raise PcdProofError(f"invalid numeric Fp evidence: {field}")
    return value


def _integer(token: str, field: str) -> int:
    if len(token) > 19 or not _INTEGER.fullmatch(token):
        raise PcdProofError(f"invalid numeric Fp evidence: {field}")
    return int(token)


def _parse_record(line: str) -> dict[str, str]:
    tokens = line.split(" ")
    if len(tokens) != len(_FIELDS) + 1 or tokens[0] != _MARKER:
        raise PcdProofError("incomplete Fp action certificate")
    fields: dict[str, str] = {}
    for token, name in zip(tokens[1:], _FIELDS, strict=True):
        key, separator, value = token.partition("=")
        if separator != "=" or key != name or not value:
            raise PcdProofError("incomplete Fp action certificate")
        fields[name] = value
    return fields


def _certify_action(f: dict[str, str], tolerance: float) -> dict:
    if (
        f["bilateral_deflation"] != "1"
        or f["auxiliary_operator"] != "deflated"
        or f["auxiliary_anchored"] != "0"
        or f["preconditioner_anchored"] != "1"
        or f["full_rank_action"] not in ("0", "1")
    ):
        raise PcdProofError(
            "the actual Fp operator/preconditioner does not match bilateral deflation"
        )
    status = _integer(f["status"], "status")
    iterations = _integer(f["iterations"], "iterations")
    _integer(f["auxiliary_anchors"], "auxiliary_anchors")
    _number(f["reported_residual"], "reported_residual")
    _number(f["reported_relative"], "reported_relative")
    initial_l2 = _number(f["original_initial_l2"], "original_initial_l2")
    final_l2 = _number(f["original_true_l2"], "original_true_l2")
    original = _number(f["original_true_relative_rhs"], "original_true_relative_rhs")
    relative_initial = _number(
        f["original_true_relative_initial"], "original_true_relative_initial"
    )
    final_linf = _number(f["original_true_linf"], "original_true_linf")
    floor = _number(f["left_incompatible_floor"], "left_incompatible_floor")
    projected = _number(
        f["projected_original_true_relative"], "projected_original_true_relative"
    )
    aux = _number(f["auxiliary_true_relative_rhs"], "auxiliary_true_relative_rhs")
    if (
        status != 0
        or f["accepted"] != "1"
        or aux > tolerance
        or projected > tolerance
        or floor > 1
    ):
        raise PcdProofError("nonconverged or nonfinite bilateral Fp action")
    # Producer arithmetic: acceptance requires the original true residual
    # not to grow, Linf never exceeds L2, and the relative-to-initial
    # ratio is final / (initial or 1) by construction.
    expected_relative = final_l2 / (initial_l2 if initial_l2 > 0 else 1.0)
    if (
        final_l2 > initial_l2 * (1.0 + _ROUNDING_RTOL)
        or final_linf > final_l2 * (1.0 + _ROUNDING_RTOL)
        or abs(relative_initial - expected_relative)
        > _ROUNDING_RTOL * max(relative_initial, expected_relative)
    ):
        raise PcdProofError("original Fp residual evidence is incoherent")
    # Orthogonality: the discarded LEFT-null component remains measurable
    # on the physical/original Fp, so the original relative residual is
    # at least the floor and matches the Pythagorean sum. Roundoff-safe
    # since logs print at least 6 significant digits.
    predicted = math.hypot(floor, projected * math.sqrt(max(0.0, 1.0 - floor * floor)))
    if floor - original > _ROUNDING_RTOL * max(floor, original) or abs(
        original - predicted
    ) > 2e-5 * max(1.0, original):
        raise PcdProofError("true ORIGINAL residual hides incompatible component")
    return {
        "iterations": iterations,
        "auxiliary_true": aux,
        "projected_true": projected,
        "left_incompatible_floor": floor,
        "original_true": original,
    }


def certify(log: str, *, minimum_actions: int = 10, tolerance: float = 1e-8) -> dict:
    try:
        tolerance_value = float(tolerance) if type(tolerance) in (int, float) else 0.0
    except OverflowError:
        tolerance_value = 0.0
    if (
        type(minimum_actions) is not int
        or not 1 <= minimum_actions <= _MAX_ACTIONS
        or type(tolerance) not in (int, float)
        or not math.isfinite(tolerance_value)
        or tolerance_value <= 0
    ):
        raise PcdProofError("invalid proof controls")
    if type(log) is not str or "\x00" in log:
        raise PcdProofError("log evidence must be clean text")
    runs = []
    for line in log.splitlines():
        if line != _MARKER and not line.startswith(_MARKER + " "):
            continue
        if len(line) > _MAX_PATH_CHARS:
            raise PcdProofError("incomplete Fp action certificate")
        if len(runs) >= _MAX_ACTIONS:
            raise PcdProofError("too many Fp action records")
        runs.append(_certify_action(_parse_record(line), tolerance_value))
    if len(runs) < minimum_actions:
        raise PcdProofError(
            f"only {len(runs)} accepted Fp applications; require {minimum_actions}"
        )
    return {
        "schema": "CFDX-PCD-BILATERAL-TRUE-V14",
        "actions": len(runs),
        "max_auxiliary_true": max(r["auxiliary_true"] for r in runs),
        "max_projected_true": max(r["projected_true"] for r in runs),
        "max_original_true": max(r["original_true"] for r in runs),
        "max_incompatible_floor": max(r["left_incompatible_floor"] for r in runs),
        "projected_preconditioner_qualified": True,
        "outer_coupled_converged": False,
        "driver_seegmiller_qualified": False,
    }


def _checked_path(path: object) -> str:
    if isinstance(path, (str, os.PathLike)):
        text = os.fspath(path)
        if type(text) is not str:
            raise ValueError("path must be a text path")
    else:
        raise TypeError("path must be a path")
    if not text or len(text) > _MAX_PATH_CHARS or "\x00" in text:
        raise ValueError("path must be a bounded non-empty path")
    if any(ord(char) < 0x20 or ord(char) == 0x7F for char in text):
        raise ValueError("path must not contain control characters")
    return text


def _read_bounded(path: str) -> bytes:
    try:
        fd = os.open(path, os.O_RDONLY | getattr(os, "O_NONBLOCK", 0))
    except OSError as exc:
        raise ValueError(f"cannot open {path}: {exc.strerror or exc}") from None
    try:
        info = os.fstat(fd)
        if not stat.S_ISREG(info.st_mode):
            raise ValueError(f"{path} is not a regular file")
        if info.st_size > _MAX_LOG_BYTES:
            raise ValueError(f"{path} exceeds the {_MAX_LOG_BYTES}-byte cap")
        chunks: list[bytes] = []
        remaining = _MAX_LOG_BYTES + 1
        while remaining > 0:
            chunk = os.read(fd, min(1024 * 1024, remaining))
            if not chunk:
                break
            chunks.append(chunk)
            remaining -= len(chunk)
        data = b"".join(chunks)
        if len(data) > _MAX_LOG_BYTES:
            raise ValueError(f"{path} exceeds the {_MAX_LOG_BYTES}-byte cap")
        return data
    finally:
        os.close(fd)


def _check_output_target(log_path: str, output_path: str) -> None:
    if os.path.abspath(log_path) == os.path.abspath(output_path):
        raise ValueError("output must not overwrite the log evidence")
    try:
        info = os.lstat(output_path)
    except FileNotFoundError:
        return
    if stat.S_ISLNK(info.st_mode):
        raise ValueError("output must not be a symlink")
    if not stat.S_ISREG(info.st_mode):
        raise ValueError("output must be a regular file")
    try:
        if os.path.samefile(log_path, output_path):
            raise ValueError("output must not overwrite the log evidence")
    except FileNotFoundError:
        pass


def _write_atomic(output_path: str, payload: str) -> None:
    parent = os.path.dirname(os.path.abspath(output_path))
    Path(parent).mkdir(parents=True, exist_ok=True)
    mode = 0o644
    try:
        mode = stat.S_IMODE(os.lstat(output_path).st_mode)
    except FileNotFoundError:
        pass
    temporary = os.path.join(
        parent, f".{os.path.basename(output_path)}.{secrets.token_hex(8)}.tmp"
    )
    fd = os.open(
        temporary,
        os.O_WRONLY | os.O_CREAT | os.O_EXCL | getattr(os, "O_NOFOLLOW", 0),
        mode,
    )
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as stream:
            stream.write(payload)
            stream.flush()
            os.fsync(stream.fileno())
        os.replace(temporary, output_path)
    except BaseException:
        try:
            os.unlink(temporary)
        except OSError:
            pass
        raise
    try:
        dir_fd = os.open(parent, os.O_RDONLY)
        try:
            os.fsync(dir_fd)
        finally:
            os.close(dir_fd)
    except OSError:
        pass


def _cli_minimum_actions(token: str) -> int:
    if len(token) > 19 or not re.fullmatch(r"[0-9]+", token):
        raise argparse.ArgumentTypeError(
            "minimum-actions must be a canonical positive integer"
        )
    value = int(token)
    if not 1 <= value <= _MAX_ACTIONS:
        raise argparse.ArgumentTypeError(
            "minimum-actions must be a canonical positive integer"
        )
    return value


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--log", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--minimum-actions", type=_cli_minimum_actions, default=10)
    arguments = list(sys.argv[1:] if argv is None else argv)
    seen: set[str] = set()
    for token in arguments:
        if token == "--":
            break
        name = token.split("=", 1)[0]
        if name in ("--log", "--output", "--minimum-actions"):
            if name in seen:
                parser.print_usage(sys.stderr)
                print(f"error: duplicate option {name}", file=sys.stderr)
                return 2
            seen.add(name)
    try:
        ns = parser.parse_args(arguments)
    except SystemExit as exc:  # argparse already printed usage/help
        return exc.code if type(exc.code) is int else 2
    try:
        log_path = _checked_path(ns.log)
        output_path = _checked_path(ns.output)
        _check_output_target(log_path, output_path)
    except (TypeError, ValueError, OSError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    try:
        log = _read_bounded(log_path).decode("utf-8")
        output = certify(log, minimum_actions=ns.minimum_actions)
        status = 0
    except UnicodeDecodeError:
        output = {
            "schema": "CFDX-PCD-BILATERAL-TRUE-V14",
            "projected_preconditioner_qualified": False,
            "outer_coupled_converged": False,
            "driver_seegmiller_qualified": False,
            "reason": "log is not valid UTF-8",
        }
        status = 3
    except (OSError, ValueError) as exc:
        output = {
            "schema": "CFDX-PCD-BILATERAL-TRUE-V14",
            "projected_preconditioner_qualified": False,
            "outer_coupled_converged": False,
            "driver_seegmiller_qualified": False,
            "reason": str(exc),
        }
        status = 3
    try:
        _write_atomic(output_path, json.dumps(output, indent=2, allow_nan=False) + "\n")
    except (OSError, ValueError) as exc:
        print(f"error: cannot write output: {exc}", file=sys.stderr)
        return 2
    return status


if __name__ == "__main__":
    raise SystemExit(main())
