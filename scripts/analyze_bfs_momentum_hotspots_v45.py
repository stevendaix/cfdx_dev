"""Fail-closed post-SST momentum row audit for committed BFS production states.

The solver emits each row from the actual reassembled FV operator before the
transaction commits. This tool matches those tentative rows to the subsequent
COMMITTED_V13 record, never to an unaccepted trial. 2-D BFS has active Ux, Uy;
Uz is intentionally excluded from merit even if its tiny RHS has a large
relative-to-tiny-scale value. No physical convergence is certified here.

Inputs are parsed strictly and fail-closed: only the producer forms are
accepted. Per iteration the producer emits exactly three
POST_SST_MOMENTUM_ROW_V45 lines (component 0, 1, 2 in order) followed by
one GLOBAL_NONLINEAR_COMMITTED_V13 line, each with a fixed field order,
then a single final ``Converged NO Iterations N`` line. Unknown, missing,
duplicated or reordered fields, non-canonical numeric tokens, duplicated
or interleaved rows and forged invariants (including any COMMITTED field
above the reported merit, which is the producer max() over them) are
rejected, never credited. Reconstruction sums and the compensated
roundoff are evaluated exactly, so extreme-but-finite terms cannot
overflow into a spurious pass or an invalid JSON Infinity. The log is
read once as a bounded regular non-symlink file and the JSON output is
written atomically, never through a symlink or over the log.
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
from collections import Counter
from fractions import Fraction
from pathlib import Path

_MAX_FILE_BYTES = 512 * 1024**2
_MAX_MARKER_LINES = 1_000_000
_MAX_PATH_CHARS = 4096
_MAX_TOKEN_CHARS = 64
_RHS_SCALE_FLOOR = Fraction(1, 10**300)
# Canonical numeric tokens: C++ default formatting (``0.08``, ``1e-05``,
# ``1e+20``) or plain decimal fixtures (``0.03``, ``2``). A leading ``+``,
# underscores, leading zeros, ``.5``, ``1.``, ``-0`` and nan/inf spellings
# are not accepted.
_FLOAT_TOKEN = re.compile(r"-?(?:0|[1-9]\d*)(?:\.\d+)?(?:[eE][+-]?\d+)?\Z")
_INT_TOKEN = re.compile(r"(?:0|[1-9]\d*)\Z")
_FINAL = re.compile(r"Converged (YES|NO) Iterations (0|[1-9]\d*)\Z")

_ROW_MARKER = "POST_SST_MOMENTUM_ROW_V45"
_COMMITTED_MARKER = "GLOBAL_NONLINEAR_COMMITTED_V13"
_ROW_FIELDS = (
    "iteration",
    "component",
    "cell",
    "original_signed",
    "original_abs",
    "rhs_scale",
    "rhs_relative",
    "diagonal_term",
    "off_diagonal_terms",
    "rhs",
    "compensated_signed",
    "pressure_source_integral",
    "body_source_integral",
    "pressure_body_rhs_remainder",
    "nu_t",
    "k",
    "omega",
    "committed",
    "qualified",
)
_COMMITTED_FIELDS = (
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
_ROW_FLOATS = _ROW_FIELDS[3:17]
_COMMITTED_FLOATS = _COMMITTED_FIELDS[1:7]


def _parse_float(token: str, label: str) -> float:
    if len(token) > _MAX_TOKEN_CHARS or not _FLOAT_TOKEN.match(token):
        if token.lstrip("-+").lower() in ("nan", "inf", "infinity"):
            raise ValueError(f"nonfinite {label}: {token!r}")
        raise ValueError(f"invalid {label} token: {token!r}")
    value = float(token)
    if not math.isfinite(value):
        raise ValueError(f"nonfinite {label}: {token!r}")
    if value == 0.0 and (
        token.startswith("-") or any(char in "123456789" for char in token)
    ):
        raise ValueError(f"{label} token is not a canonical zero: {token!r}")
    return value


def _parse_int(token: str, label: str) -> int:
    if len(token) > _MAX_TOKEN_CHARS or not _INT_TOKEN.match(token):
        raise ValueError(f"invalid {label} token: {token!r}")
    value = int(token)
    if value > 2**63 - 1:
        raise ValueError(f"{label} token out of range: {token!r}")
    return value


def _parse_fields(marker: str, line: str, expected: tuple) -> dict:
    tokens = line.split(" ")
    if tokens[0] != marker or any(not token for token in tokens):
        raise ValueError(f"malformed {marker} line")
    fields = {}
    order = []
    for token in tokens[1:]:
        key, sep, value = token.partition("=")
        if not sep or not key or not value or key in fields:
            raise ValueError(f"malformed or duplicate field in {marker} line")
        fields[key] = value
        order.append(key)
    if order != list(expected):
        raise ValueError(f"missing, unknown or out-of-order field in {marker} line")
    return fields


def _close(
    actual: Fraction, expected: Fraction, rel_tol: Fraction, abs_tol: Fraction
) -> bool:
    """Exact-arithmetic analogue of math.isclose for finite float inputs."""
    return abs(actual - expected) <= max(
        rel_tol * max(abs(actual), abs(expected)), abs_tol
    )


def _checked_components(active_components) -> tuple:
    if (
        type(active_components) is not tuple
        or not active_components
        or any(type(item) is not int for item in active_components)
        or list(active_components) != sorted(set(active_components))
        or any(item not in (0, 1, 2) for item in active_components)
    ):
        raise ValueError("invalid active momentum components")
    return active_components


def _checked_sample(sample) -> tuple:
    if (
        type(sample) is not tuple
        or any(type(item) is not int or item < 1 for item in sample)
        or len(set(sample)) != len(sample)
    ):
        raise ValueError("invalid sample iterations")
    return sample


def analyze(
    log: str, *, active_components=(0, 1), sample=(58, 59, 60, 61, 62, 63, 64, 65)
) -> dict:
    active_components = _checked_components(active_components)
    sample = _checked_sample(sample)
    if type(log) is not str:
        raise ValueError("log must be text")
    if len(log) > _MAX_FILE_BYTES:
        raise ValueError(f"log exceeds the {_MAX_FILE_BYTES}-byte cap")
    if any(
        (ord(char) < 0x20 and char not in "\n\t")
        or ord(char) == 0x7F
        or 0xD800 <= ord(char) <= 0xDFFF
        for char in log
    ):
        raise ValueError("log contains control or surrogate characters")

    audited = {}
    pending = {}
    expected_iteration = 1
    expected_component = 0
    maximum_roundoff = Fraction(0)
    marker_lines = 0
    final_iterations = None
    for line in log.split("\n"):
        if final_iterations is not None:
            if line:
                raise ValueError("content after the final physical status")
            continue
        if line.startswith(_ROW_MARKER + " "):
            marker_lines += 1
            if marker_lines > _MAX_MARKER_LINES:
                raise ValueError("too many V45 marker lines")
            data = _parse_fields(_ROW_MARKER, line, _ROW_FIELDS)
            iteration = _parse_int(data["iteration"], "iteration")
            component = _parse_int(data["component"], "component")
            cell = _parse_int(data["cell"], "cell")
            if data["committed"] != "0" or data["qualified"] != "0":
                raise ValueError("tentative row incorrectly claims certification")
            if iteration != expected_iteration or component != expected_component:
                if iteration == expected_iteration and component > expected_component:
                    raise ValueError("committed row lacks reassembled momentum proof")
                raise ValueError(
                    "momentum rows out of producer sequence "
                    f"(expected iteration {expected_iteration} "
                    f"component {expected_component})"
                )
            values = {key: _parse_float(data[key], key) for key in _ROW_FLOATS}
            exact = {key: Fraction(value) for key, value in values.items()}
            if (
                exact["rhs_scale"] < _RHS_SCALE_FLOOR
                or values["original_abs"] < 0
                or values["rhs_relative"] < 0
                or values["k"] < 0
                or values["omega"] <= 0
                or values["nu_t"] < 0
            ):
                raise ValueError("nonphysical or zero scale forensic")
            if not _close(
                exact["original_abs"],
                abs(exact["original_signed"]),
                Fraction(1, 10**10),
                Fraction(1, 10**14),
            ):
                raise ValueError("momentum row signed and absolute mismatch")
            if not _close(
                exact["rhs_relative"],
                exact["original_abs"] / exact["rhs_scale"],
                Fraction(1, 10**9),
                Fraction(1, 10**14),
            ):
                raise ValueError("momentum row relative scale mismatch")
            # Reevaluate the independent long-double sum from its recorded
            # terms, exactly, so finite extremes cannot overflow.
            reconstruction = (
                exact["diagonal_term"] + exact["off_diagonal_terms"] - exact["rhs"]
            )
            if not _close(
                reconstruction,
                exact["compensated_signed"],
                Fraction(1, 10**8),
                Fraction(1, 10**12),
            ):
                raise ValueError("independent CSR residual not balanced")
            if not _close(
                exact["rhs"],
                exact["pressure_source_integral"]
                + exact["body_source_integral"]
                + exact["pressure_body_rhs_remainder"],
                Fraction(1, 10**8),
                Fraction(1, 10**12),
            ):
                raise ValueError("pressure and body source breakdown mismatch")
            roundoff = abs(exact["compensated_signed"] - exact["original_signed"])
            maximum_roundoff = max(maximum_roundoff, roundoff)
            pending[component] = dict(component=component, cell=cell, **values)
            expected_component += 1
        elif line.startswith(_COMMITTED_MARKER + " "):
            marker_lines += 1
            if marker_lines > _MAX_MARKER_LINES:
                raise ValueError("too many V45 marker lines")
            data = _parse_fields(_COMMITTED_MARKER, line, _COMMITTED_FIELDS)
            iteration = _parse_int(data["iteration"], "iteration")
            if data["qualified"] != "0" or data["converged"] != "0":
                raise ValueError("unverified physical convergence claimed")
            if iteration != expected_iteration:
                raise ValueError(
                    "committed record out of producer sequence "
                    f"(expected iteration {expected_iteration})"
                )
            if expected_component != 3 or any(
                component not in pending for component in active_components
            ):
                raise ValueError("committed row lacks reassembled momentum proof")
            committed_values = {
                key: _parse_float(data[key], key) for key in _COMMITTED_FLOATS
            }
            if any(value < 0 for value in committed_values.values()):
                raise ValueError("invalid committed physical merit")
            merit = committed_values["U"]
            global_merit = committed_values["merit"]
            # The producer merit is a max() over every printed field (and
            # the unprinted global_relative term), so it must dominate
            # each of them but may exceed all of them.
            exact_merit = Fraction(global_merit)
            merit_ceiling = exact_merit * (1 + Fraction(1, 10**9)) + Fraction(1, 10**13)
            for key in _COMMITTED_FLOATS[1:-1]:
                if Fraction(committed_values[key]) > merit_ceiling:
                    raise ValueError(
                        f"committed {key} larger than reported global merit"
                    )
            selected = max(
                (pending[component] for component in active_components),
                key=lambda item: item["rhs_relative"],
            )
            if not _close(
                Fraction(merit),
                Fraction(selected["rhs_relative"]),
                Fraction(1, 10**9),
                Fraction(1, 10**12),
            ):
                raise ValueError(
                    "row hot spot does not reproduce COMMITTED momentum gate"
                )
            if Fraction(merit) > merit_ceiling:
                raise ValueError("physical momentum larger than reported global merit")
            audited[iteration] = {
                "merit": global_merit,
                "U": merit,
                "dominant_component": selected["component"],
                "dominant_cell": selected["cell"],
                "original_signed": selected["original_signed"],
                "compensated_signed": selected["compensated_signed"],
                "rhs_relative": selected["rhs_relative"],
                "pressure_source_integral": selected["pressure_source_integral"],
                "body_source_integral": selected["body_source_integral"],
                "rhs": selected["rhs"],
                "nu_t": selected["nu_t"],
                "k": selected["k"],
                "omega": selected["omega"],
            }
            pending = {}
            expected_iteration += 1
            expected_component = 0
        elif _ROW_MARKER in line or _COMMITTED_MARKER in line:
            raise ValueError("malformed or indented V45 marker line")
        elif line.startswith("Converged") or "Converged" in line:
            match = _FINAL.match(line)
            if match is None or match.group(1) != "NO":
                raise ValueError("missing or falsely successful final physical status")
            final_iterations = int(match.group(2))
            if (
                final_iterations < 1
                or expected_component != 0
                or pending
                or len(audited) != final_iterations
                or expected_iteration != final_iterations + 1
            ):
                raise ValueError("missing contiguous committed-state row evidence")
        # Any other line is unrelated solver output before the final line.
    if final_iterations is None:
        raise ValueError("missing or falsely successful final physical status")
    try:
        roundoff_value = float(maximum_roundoff)
    except OverflowError:
        raise ValueError(
            "compensated roundoff exceeds the finite report range"
        ) from None
    if not math.isfinite(roundoff_value):
        raise ValueError("compensated roundoff exceeds the finite report range")
    top = Counter(
        (item["dominant_component"], item["dominant_cell"]) for item in audited.values()
    )
    return {
        "status": "INCOMPLETE_UNQUALIFIED",
        "physical_converged": False,
        "iterations": final_iterations,
        "committed_rows": len(audited),
        "max_absolute_compensated_fp64_difference": roundoff_value,
        "hotspot_counts": [
            {"component": component, "cell": cell, "states": count}
            for (component, cell), count in top.most_common(12)
        ],
        "samples": {
            str(number): audited[number] for number in sample if number in audited
        },
    }


def _checked_path(path: object) -> str:
    if isinstance(path, (str, os.PathLike)):
        text = os.fspath(path)
        if type(text) is not str:
            raise ValueError("path must be a text path")
    else:
        raise ValueError("path must be a path")  # noqa: TRY004 - uniform contract
    if not text or len(text) > _MAX_PATH_CHARS or "\x00" in text:
        raise ValueError("path must be a bounded non-empty path")
    if any(ord(char) < 0x20 or ord(char) == 0x7F for char in text):
        raise ValueError("path must not contain control characters")
    return text


def _read_bounded(path: str) -> tuple[bytes, tuple[int, int]]:
    """Read one bounded regular non-symlink file once; return bytes+identity."""
    flags = os.O_RDONLY | getattr(os, "O_NONBLOCK", 0) | getattr(os, "O_NOFOLLOW", 0)
    try:
        fd = os.open(path, flags)
    except OSError as exc:
        raise ValueError(f"cannot open {path}: {exc.strerror or exc}") from None
    try:
        info = os.fstat(fd)
        if not stat.S_ISREG(info.st_mode):
            raise ValueError(f"{path} is not a regular file")
        if info.st_size > _MAX_FILE_BYTES:
            raise ValueError(f"{path} exceeds the {_MAX_FILE_BYTES}-byte cap")
        chunks = []
        remaining = _MAX_FILE_BYTES + 1
        while remaining > 0:
            chunk = os.read(fd, min(1024 * 1024, remaining))
            if not chunk:
                break
            chunks.append(chunk)
            remaining -= len(chunk)
        data = b"".join(chunks)
        if len(data) > _MAX_FILE_BYTES:
            raise ValueError(f"{path} exceeds the {_MAX_FILE_BYTES}-byte cap")
        return data, (info.st_dev, info.st_ino)
    finally:
        os.close(fd)


def _check_output_target(target: Path, protected: set) -> None:
    if target.is_symlink():
        raise ValueError(f"output must not be a symlink: {target}")
    if target.exists():
        info = target.stat()
        if not stat.S_ISREG(info.st_mode):
            raise ValueError(f"output is not a regular file: {target}")
        if (info.st_dev, info.st_ino) in protected:
            raise ValueError("output must not overwrite the log file")
    if str(target.resolve()) in protected:
        raise ValueError("output must not overwrite the log file")
    if not target.parent.is_dir():
        raise ValueError(f"output directory does not exist: {target.parent}")


def _atomic_write(target: Path, payload: bytes) -> None:
    fd, tmp_name = tempfile.mkstemp(
        dir=target.parent, prefix=target.name + ".", suffix=".partial"
    )
    try:
        os.fchmod(fd, 0o644)
        with os.fdopen(fd, "wb") as stream:
            stream.write(payload)
        os.replace(tmp_name, target)
    except BaseException:
        Path(tmp_name).unlink(missing_ok=True)
        raise


def main(argv=None) -> int:
    argv = list(sys.argv[1:] if argv is None else argv)
    seen = [token.split("=", 1)[0] for token in argv if token.startswith("--")]
    if len(seen) != len(set(seen)):
        print("error: duplicate option", file=sys.stderr)
        return 2
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--log", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--active-components", choices=("xy", "xyz"), default="xy")
    try:
        args = parser.parse_args(argv)
    except SystemExit as exc:
        return int(exc.code or 0)
    try:
        log_path = _checked_path(args.log)
        _checked_path(args.output)
        protected = {str(Path(log_path).resolve())}
        try:
            info = os.stat(log_path)
        except OSError:
            info = None
        if info is not None:
            protected.add((info.st_dev, info.st_ino))
        _check_output_target(args.output, protected)
        data, identity = _read_bounded(log_path)
        protected.add(identity)
        try:
            text = data.decode("utf-8")
        except UnicodeDecodeError:
            raise ValueError("log must be UTF-8") from None
        report = analyze(
            text,
            active_components=(0, 1) if args.active_components == "xy" else (0, 1, 2),
        )
        content = json.dumps(report, indent=2, sort_keys=True, allow_nan=False) + "\n"
        _check_output_target(args.output, protected)
        _atomic_write(args.output, content.encode("utf-8"))
    except (ValueError, OSError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    print(
        "V45_ROW_EVIDENCE status="
        + report["status"]
        + " committed="
        + str(report["committed_rows"])
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
