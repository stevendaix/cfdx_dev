"""Fail-closed accounting for live production BFS pressure high/low diagnostics.

This is *not* a CFD qualification. It measures whether the rounded CSR and
physical implicit-face operators agree and are both solved, and NEVER promotes
an algebraic certificate to full Rhie-Chow/velocity/SST convergence.

Producer contract (``steady_incompressible_solver.h``): the opt-in diagnostic
runs only at ``iter=1 corrector=0`` and emits, in order, at most one
``PRESSURE_HILO_RHIE_CHOW_BRIDGE`` row, one ``PRESSURE_HILO_FACES_LIVE`` row
and one ``PRESSURE_HILO_LIVE`` row, each with a fixed field order and
``scientific<<setprecision(16)`` doubles -- or a ``SETUP_REJECTED`` /
``DIAGNOSTIC_REJECTED`` row instead.  Anything else carrying a
``PRESSURE_HILO_`` marker is rejected rather than coerced.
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

# A solver log carrying one diagnostic triple cannot plausibly exceed this;
# the bound keeps a hostile or accidental huge file out of memory.
_MAX_LOG_BYTES = 64 * 1024 * 1024
_MAX_CELLS = 100_000_000
_MAX_FACES = 100_000_000
# The producer calls both refinements with at most two passes.
_MAX_ACCEPTED_REFINEMENTS = 2

# Canonical C++ scientific<<setprecision(16) spelling of a double: one digit,
# sixteen decimals, signed exponent of at least two digits without a
# superfluous leading zero.  inf/nan never match.
_SCIENTIFIC = re.compile(r"-?[0-9]\.[0-9]{16}e[+-](?:[0-9]{2}|[1-9][0-9]{2,})\Z")
_INTEGER = re.compile(r"(?:0|[1-9][0-9]*)\Z")
# User-supplied CLI threshold: plain decimal spelling only, so spellings
# float() would silently coerce (``1_0``, unicode digits, ``nan``) fail.
_THRESHOLD = re.compile(r"(?:0|[1-9][0-9]*)(?:\.[0-9]+)?(?:[eE][+-]?[0-9]+)?\Z")

# Fixed producer field order per row.  Kinds: ``pin:<value>`` exact token,
# ``bool`` 0/1, ``count:<cap>`` canonical integer in [0, cap], ``cells``
# canonical integer in [1, _MAX_CELLS], ``residual`` non-negative scientific,
# ``coordinate`` finite scientific.
_BRIDGE_FIELDS = (
    ("iter", "pin:1"),
    ("corrector", "pin:0"),
    ("rhs_base_flux_relative", "residual"),
    ("implicit_linearized_continuity_relative", "residual"),
    ("implicit_operator_relative", "residual"),
    ("full_rc_compensated_continuity_relative", "residual"),
    ("full_rc_fp64_continuity_relative", "residual"),
    ("deferred_divergence_relative", "residual"),
    ("deferred_face_l2_over_rhs", "residual"),
    ("worst_deferred_face", f"count:{_MAX_FACES}"),
    ("worst_deferred_cell", f"count:{_MAX_CELLS}"),
    ("worst_full_divergence_cell", f"count:{_MAX_CELLS}"),
    ("worst_full_divergence_x", "coordinate"),
    ("worst_full_divergence_y", "coordinate"),
    ("worst_full_divergence_z", "coordinate"),
    ("full_rc_face_rounding_l2_over_rhs", "residual"),
    ("rhs_base_contract_pass", "bool"),
    ("full_rc_qualified", "pin:0"),
    ("pressure_state_unchanged", "pin:1"),
)
_BRIDGE_UNSUPPORTED_FIELDS = (
    ("iter", "pin:1"),
    ("corrector", "pin:0"),
    ("status", "pin:UNSUPPORTED_ALGORITHM_OR_SKEW"),
    ("full_rc_qualified", "pin:0"),
    ("pressure_state_unchanged", "pin:1"),
)
_FACES_FIELDS = (
    ("iter", "pin:1"),
    ("corrector", "pin:0"),
    ("active_faces", f"count:{_MAX_FACES}"),
    ("before_relative", "residual"),
    ("after_relative", "residual"),
    ("original_csr_after_relative", "residual"),
    ("accepted_refinements", f"count:{_MAX_ACCEPTED_REFINEMENTS}"),
    ("implicit_face_converged", "bool"),
    ("original_csr_converged", "bool"),
    ("full_rhie_chow_qualified", "pin:0"),
    ("original_status_unchanged", "pin:1"),
)
_LIVE_FIELDS = (
    ("iter", "pin:1"),
    ("corrector", "pin:0"),
    ("n", "cells"),
    ("original_double_relative", "residual"),
    ("initial_split_relative", "residual"),
    ("final_split_relative", "residual"),
    ("final_fp64_relative", "residual"),
    ("accepted_refinements", f"count:{_MAX_ACCEPTED_REFINEMENTS}"),
    ("algebraic_converged", "bool"),
    ("physical_fv_qualified", "pin:0"),
    ("original_status_unchanged", "pin:1"),
)


def _parse_row(marker: str, tokens: list[str], fields) -> dict:
    """Parse one diagnostic row in exact producer field order."""
    if len(tokens) != len(fields):
        raise ValueError(
            f"malformed {marker} row: expected {len(fields)} fields, got {len(tokens)}"
        )
    row: dict[str, object] = {}
    for token, (name, kind) in zip(tokens, fields):
        key, separator, value = token.partition("=")
        if not separator or key != name or not value:
            raise ValueError(
                f"malformed {marker} row: expected {name}=<value>, got {token!r}"
            )
        if kind.startswith("pin:"):
            if value != kind[4:]:
                if name in ("iter", "corrector"):
                    raise ValueError(
                        "CSR and face diagnostics refer to different FV states: "
                        f"{marker} {name}={value}, producer emits only "
                        "iter=1 corrector=0"
                    )
                if "qualified" in name:
                    raise ValueError(
                        "unexpected physical qualification in algebraic "
                        f"diagnostic: {marker} {name}={value}; the bridge "
                        "cannot qualify or modify physical state"
                    )
                raise ValueError(f"malformed {marker} row: {name}={value}")
            row[name] = value
        elif kind == "bool":
            if value not in ("0", "1"):
                raise ValueError(f"malformed {marker} row: {name}={value}")
            row[name] = value == "1"
        elif kind in ("cells",) or kind.startswith("count:"):
            cap = _MAX_CELLS if kind == "cells" else int(kind[6:])
            if not _INTEGER.fullmatch(value) or len(value) > 15:
                raise ValueError(f"malformed {marker} row: {name}={value}")
            number = int(value)
            if number > cap or (kind == "cells" and number < 1):
                raise ValueError(f"malformed {marker} row: {name}={value}")
            row[name] = number
        else:  # residual / coordinate
            label = (
                "nonfinite/missing residual"
                if kind == "residual"
                else "nonfinite/missing spatial bridge field"
            )
            if not _SCIENTIFIC.fullmatch(value):
                raise ValueError(f"{label} {name}: {value!r}")
            number = float(value)
            if not math.isfinite(number) or (kind == "residual" and number < 0):
                raise ValueError(f"{label} {name}: {value!r}")
            row[name] = number
    return row


def parse_log(log: str, threshold: float = 1e-11) -> dict:
    if not isinstance(log, str):
        raise TypeError("log must be text")
    if len(log) > _MAX_LOG_BYTES:
        raise ValueError(f"log exceeds the {_MAX_LOG_BYTES}-byte audit bound")
    if isinstance(threshold, bool) or not isinstance(threshold, (int, float)):
        raise TypeError("pressure threshold must be a real number")
    try:
        threshold = float(threshold)
    except OverflowError as exc:
        raise ValueError("pressure threshold must be finite and positive") from exc
    if not math.isfinite(threshold) or threshold <= 0:
        raise ValueError("pressure threshold must be finite and positive")

    rows: dict[str, dict | None] = {
        "PRESSURE_HILO_RHIE_CHOW_BRIDGE": None,
        "PRESSURE_HILO_FACES_LIVE": None,
        "PRESSURE_HILO_LIVE": None,
    }
    order = list(rows)
    stage = 0  # next row kind allowed, in producer emission order
    for line in log.splitlines():
        if not line.startswith("PRESSURE_HILO_"):
            continue
        tokens = line.split(" ")
        marker = tokens[0]
        if marker not in rows:
            raise ValueError(f"unknown pressure hilo diagnostic row: {marker}")
        if (
            marker == "PRESSURE_HILO_LIVE"
            and len(tokens) > 1
            and tokens[1]
            in (
                "status=SETUP_REJECTED",
                "status=DIAGNOSTIC_REJECTED",
            )
        ):
            raise ValueError(
                f"producer diagnostic {tokens[1].split('=', 1)[1]}: "
                "no live pressure hilo observation was produced"
            )
        index = order.index(marker)
        if index < stage:
            raise ValueError(
                f"duplicated or out-of-order {marker} row: the producer "
                "emits bridge, faces, live at most once each"
            )
        stage = index + 1
        fields = {
            "PRESSURE_HILO_FACES_LIVE": _FACES_FIELDS,
            "PRESSURE_HILO_LIVE": _LIVE_FIELDS,
        }.get(marker)
        if marker == "PRESSURE_HILO_RHIE_CHOW_BRIDGE":
            unsupported = len(tokens) > 3 and tokens[3] == (
                "status=UNSUPPORTED_ALGORITHM_OR_SKEW"
            )
            fields = _BRIDGE_UNSUPPORTED_FIELDS if unsupported else _BRIDGE_FIELDS
        rows[marker] = _parse_row(marker, tokens[1:], fields)

    bridge = rows["PRESSURE_HILO_RHIE_CHOW_BRIDGE"]
    faces = rows["PRESSURE_HILO_FACES_LIVE"]
    live = rows["PRESSURE_HILO_LIVE"]
    if faces is None or live is None:
        raise ValueError("missing or unpaired live CSR/face diagnostics")
    if bridge is not None and "rhs_base_flux_relative" in bridge:
        for cell in ("worst_deferred_cell", "worst_full_divergence_cell"):
            if bridge[cell] >= live["n"]:
                raise ValueError(
                    f"nonfinite/missing spatial bridge field {cell}: "
                    f"{bridge[cell]} outside n={live['n']} cells"
                )
        extra = {
            "available": True,
            "status": "DIAGNOSTIC_ONLY",
            "rhs_base_flux_relative": bridge["rhs_base_flux_relative"],
            "implicit_linearized_continuity_relative": bridge[
                "implicit_linearized_continuity_relative"
            ],
            "full_rc_compensated_continuity_relative": bridge[
                "full_rc_compensated_continuity_relative"
            ],
            "full_rc_fp64_continuity_relative": bridge[
                "full_rc_fp64_continuity_relative"
            ],
            "rhs_base_contract_pass": bridge["rhs_base_contract_pass"],
            "deferred_divergence_relative": bridge["deferred_divergence_relative"],
            "deferred_face_l2_over_rhs": bridge["deferred_face_l2_over_rhs"],
            "worst_deferred_face": bridge["worst_deferred_face"],
            "worst_deferred_cell": bridge["worst_deferred_cell"],
            "worst_full_divergence_cell": bridge["worst_full_divergence_cell"],
            "worst_full_divergence_x": bridge["worst_full_divergence_x"],
            "worst_full_divergence_y": bridge["worst_full_divergence_y"],
            "worst_full_divergence_z": bridge["worst_full_divergence_z"],
        }
    elif bridge is not None:
        extra = {"available": False, "status": "UNSUPPORTED_ALGORITHM_OR_SKEW"}
    else:
        extra = {"available": False, "status": "MISSING"}

    csr_error = faces["original_csr_after_relative"]
    face_error = faces["after_relative"]
    comparison = {
        "iteration": 1,
        "corrector": 0,
        "rhie_chow_bridge": extra,
        "csr_split_relative": live["final_split_relative"],
        "face_implicit_relative": face_error,
        "csr_after_face_refinement_relative": csr_error,
        "csr_split_pass": live["final_split_relative"] <= threshold,
        "face_implicit_pass": face_error <= threshold,
        "both_face_and_csr_after_face_refinement_pass": max(csr_error, face_error)
        <= threshold,
        "production_fp64_pass": live["original_double_relative"] <= threshold,
    }
    return {
        "schema": "cfdx-bfs-pressure-hilo-live/v1",
        "threshold": threshold,
        "n_observations": 1,
        "comparisons": [comparison],
        "n_rhie_chow_bridge_diagnostics": 1 if bridge is not None else 0,
        "physical_FV_Rhie_Chow_qualified": False,
        "SST_yplus_Cf_reattachment_qualified": False,
        "status": "DIAGNOSTIC_ONLY_NOT_QUALIFIED",
        "complete_flux_gate": False,
    }


def _read_regular(path: Path, label: str, cap: int) -> bytes:
    """Read a bounded regular file exactly once; never symlink/FIFO/device."""
    try:
        before = path.lstat()
    except OSError as exc:
        raise OSError(f"cannot inspect {label}: {path}") from exc
    if stat.S_ISLNK(before.st_mode) or not stat.S_ISREG(before.st_mode):
        raise ValueError(f"{label} must be a regular file, not a symlink: {path}")
    if before.st_size > cap:
        raise ValueError(f"{label} exceeds the {cap}-byte audit bound: {path}")
    flags = os.O_RDONLY | getattr(os, "O_NOFOLLOW", 0) | getattr(os, "O_NONBLOCK", 0)
    try:
        fd = os.open(path, flags)
    except OSError as exc:
        raise OSError(f"cannot open {label}: {path}") from exc
    try:
        opened = os.fstat(fd)
        if (opened.st_dev, opened.st_ino) != (before.st_dev, before.st_ino) or not (
            stat.S_ISREG(opened.st_mode)
        ):
            raise ValueError(f"{label} changed while opening it: {path}")
        chunks = []
        remaining = cap + 1
        while remaining > 0:
            block = os.read(fd, min(1024 * 1024, remaining))
            if not block:
                break
            chunks.append(block)
            remaining -= len(block)
    finally:
        os.close(fd)
    payload = b"".join(chunks)
    if len(payload) > cap:
        raise ValueError(f"{label} exceeds the {cap}-byte audit bound: {path}")
    return payload


def _publish(path: Path, payload: str, sources: tuple[Path, ...]) -> None:
    """Atomically publish *payload*, refusing symlink/alias outputs."""
    if path.is_symlink() or (path.exists() and not path.is_file()):
        raise ValueError(f"output must not be a symlink or special file: {path}")
    for source in sources:
        if path.exists() and source.exists() and os.path.samefile(path, source):
            raise ValueError("output must not alias an input file")
    parent = path.absolute().parent
    for ancestor in (parent, *parent.parents):
        if ancestor.is_symlink():
            raise ValueError(f"output directory must not be a symlink: {ancestor}")
    parent.mkdir(parents=True, exist_ok=True)
    if not stat.S_ISDIR(parent.stat().st_mode):
        raise ValueError(f"output directory is not a directory: {parent}")
    fd, temporary = tempfile.mkstemp(dir=parent, prefix=".pressure-hilo-live-")
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as handle:
            handle.write(payload)
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(temporary, parent / path.name)
    except BaseException:
        try:
            os.unlink(temporary)
        except OSError:
            pass
        raise


def _threshold_arg(token: str) -> float:
    if len(token) > 32 or not _THRESHOLD.fullmatch(token):
        raise argparse.ArgumentTypeError(f"invalid threshold: {token!r}")
    value = float(token)
    if not math.isfinite(value) or value <= 0:
        raise argparse.ArgumentTypeError(
            f"threshold must be finite and positive: {token!r}"
        )
    return value


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--log", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--threshold", type=_threshold_arg, default=1e-11)
    args_list = list(sys.argv[1:] if argv is None else argv)
    if not all(isinstance(token, str) for token in args_list):
        parser.error("arguments must be strings")
    seen = set()
    for token in args_list:
        if token.startswith("--"):
            option = token.split("=", 1)[0]
            if option in seen:
                parser.error(f"duplicate option: {option}")
            seen.add(option)
    args = parser.parse_args(args_list)
    try:
        payload = _read_regular(args.log, "log", _MAX_LOG_BYTES)
        report = parse_log(payload.decode("utf-8"), args.threshold)
    except (OSError, ValueError) as exc:
        report = {
            "schema": "cfdx-bfs-pressure-hilo-live/v1",
            "status": "INCOMPLETE",
            "error": str(exc),
            "physical_FV_Rhie_Chow_qualified": False,
        }
    try:
        _publish(
            args.output,
            json.dumps(report, indent=2, sort_keys=True, allow_nan=False) + "\n",
            (args.log,),
        )
    except (OSError, ValueError) as exc:
        print(f"error: {exc}", file=sys.stderr)
    return 2  # Diagnostic data can never certify a full CFD simulation.


if __name__ == "__main__":
    raise SystemExit(main())
