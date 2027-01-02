"""Fail-closed V33 SST row forensics. A diagnostic, NEVER a convergence certificate.

Sample: CFDX_SST_ROW_TRACE_V33=341,329 CFDX_SST_DIAGNOSTICS=1 <solver>
  python scripts/analyze_sst_rows_v33.py solver.log --cells 341,329 --output report.json

A valid report proves row trace completeness only. It cannot qualify OpenFOAM,
BFS, nonlinear convergence or one of the production Schur variants.

Inputs are parsed strictly and fail-closed: only the producer form is
accepted. Per inner iteration the producer (``sst_solver.h`` V33 block)
emits, for each traced cell in ``CFDX_SST_ROW_TRACE_V33`` order, exactly two
``SST_ROW_TRACE_V33`` lines (field ``k`` then ``omega``) with a fixed
36-field order, ``std::scientific``/16-fractional-digit doubles and plain
decimal integers/flags. Unknown, missing, duplicated or reordered fields,
non-canonical numeric tokens, shared-field mismatches between the k/omega
pair, forged branch flags or frozen-source derivatives, broken budget
reconstruction and out-of-sequence rows are rejected, never credited.
Reconstruction and volume scaling are evaluated exactly (``Fraction``), so
extreme-but-finite terms cannot overflow into a spurious pass. The log is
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
from fractions import Fraction
from pathlib import Path

_MAX_FILE_BYTES = 512 * 1024**2
_MAX_MARKER_LINES = 1_000_000
_MAX_PATH_CHARS = 4096
# Producer limits (sst_row_trace_v33.h): at most 8 traced cells on a mesh of
# at most 4096 cells, so every traced cell ID is at most 4095.
_MAX_CELLS = 8
_MAX_CELL = 4095

_MARKER = "SST_ROW_TRACE_V33"
_FIELDS = (
    "iteration",
    "cell",
    "field",
    "k",
    "omega",
    "f1",
    "f2",
    "convection",
    "diffusion",
    "production",
    "destruction",
    "cross",
    "full_residual",
    "local_relative",
    "closure_error",
    "source_identity_error",
    "flux_divergence",
    "owner_constraint",
    "omega_viscosity_branch",
    "production_limited",
    "wall_g_branch",
    "k_floor",
    "omega_floor",
    "viscosity_switch_near",
    "production_switch_near",
    "branch_changed",
    "frozen_source_derivative_valid",
    "dRk_dlogk_source",
    "dRk_dlogomega_source",
    "source_units",
    "cell_volume",
    "dRk_dlogk_fv_source",
    "dRk_dlogomega_fv_source",
    "winner_accepted",
    "stalls",
    "qualified",
)
_FLOAT_FIELDS = (
    "k",
    "omega",
    "f1",
    "f2",
    "convection",
    "diffusion",
    "production",
    "destruction",
    "cross",
    "full_residual",
    "local_relative",
    "closure_error",
    "source_identity_error",
    "flux_divergence",
    "dRk_dlogk_source",
    "dRk_dlogomega_source",
    "cell_volume",
    "dRk_dlogk_fv_source",
    "dRk_dlogomega_fv_source",
)
_FLAG_FIELDS = (
    "owner_constraint",
    "omega_viscosity_branch",
    "production_limited",
    "wall_g_branch",
    "k_floor",
    "omega_floor",
    "viscosity_switch_near",
    "production_switch_near",
    "branch_changed",
    "frozen_source_derivative_valid",
    "winner_accepted",
)
# Fields computed once per (iteration, cell) and printed identically on the
# k and omega lines; winner_accepted/stalls are shared by the whole
# iteration, and flux_divergence is the same continuity sum in both budgets.
_SHARED_FIELDS = (
    "k",
    "omega",
    "f1",
    "f2",
    "flux_divergence",
    "omega_viscosity_branch",
    "production_limited",
    "wall_g_branch",
    "k_floor",
    "omega_floor",
    "viscosity_switch_near",
    "production_switch_near",
    "branch_changed",
    "frozen_source_derivative_valid",
    "dRk_dlogk_source",
    "dRk_dlogomega_source",
    "source_units",
    "cell_volume",
    "dRk_dlogk_fv_source",
    "dRk_dlogomega_fv_source",
    "winner_accepted",
    "stalls",
    "qualified",
)
_BRANCH_FLAGS = (
    "omega_viscosity_branch",
    "production_limited",
    "wall_g_branch",
    "k_floor",
    "omega_floor",
)
# std::scientific << std::setprecision(16): one leading digit, exactly 16
# fractional digits, exponent with sign and at least two digits (never
# zero-padded beyond two). Zero is printed with exponent +00.
_SCI_TOKEN = re.compile(
    r"-?(?:0\.0000000000000000e\+00|[1-9]\.\d{16}e[+-](?:0\d|[1-9]\d+))\Z"
)
_INT_TOKEN = re.compile(r"(?:0|[1-9]\d*)\Z")
_CELLS_TOKEN = re.compile(r"(?:0|[1-9]\d*)(?:,(?:0|[1-9]\d*))*\Z")
# Fields that cannot be negative zero in the producer: nonnegative state,
# blending factors, absolute local residual, positive volume, destruction
# products of nonnegative factors, the convection/flux sums (which start at
# +0 and can never accumulate to -0) and the frozen-source derivatives
# (exactly +0 when invalid, destruction-minus-production otherwise).
_NO_NEGATIVE_ZERO = frozenset(
    {
        "k",
        "omega",
        "f1",
        "f2",
        "convection",
        "destruction",
        "local_relative",
        "flux_divergence",
        "dRk_dlogk_source",
        "dRk_dlogomega_source",
        "cell_volume",
    }
)


def _parse_float(token: str, name: str) -> float:
    if token.lstrip("-+").lower() in ("nan", "inf", "infinity"):
        raise ValueError("Non-finite or negative residual diagnostic")
    if not _SCI_TOKEN.match(token):
        raise ValueError(f"Non-canonical numeric token for {name}: {token!r}")
    value = float(token)
    if not math.isfinite(value):
        raise ValueError("Non-finite or negative residual diagnostic")
    # The producer prints a double with 17 significant digits; only the
    # correctly rounded spelling of a finite double can occur. This rejects
    # underflowing tokens (1.0000000000000000e-999) and mantissas no double
    # prints as.
    if f"{value:.16e}" != token:
        raise ValueError(f"Non-canonical numeric token for {name}: {token!r}")
    if value == 0.0 and token.startswith("-") and name in _NO_NEGATIVE_ZERO:
        raise ValueError(f"Non-canonical numeric token for {name}: {token!r}")
    return value


def _parse_int(token: str, name: str) -> int:
    if len(token) > 20 or not _INT_TOKEN.match(token):
        raise ValueError("Invalid trace iteration, cell or field")
    value = int(token)
    if value > 2**64 - 1:
        raise ValueError("Invalid trace iteration, cell or field")
    return value


def _parse_fields(line: str) -> dict:
    tokens = line.split(" ")
    if tokens[0] != _MARKER or any(not token for token in tokens):
        raise ValueError("Malformed row trace token")
    data = {}
    order = []
    for token in tokens[1:]:
        name, sep, value = token.partition("=")
        if not sep or not name or not value:
            raise ValueError("Malformed row trace token")
        if name in data:
            raise ValueError("Duplicate field in row trace")
        data[name] = value
        order.append(name)
    if order != list(_FIELDS):
        if not set(_FIELDS).issubset(data):
            raise ValueError("Truncated row trace; missing fields")
        raise ValueError("Unknown or out-of-order field in row trace")
    return data


def _checked_cells(cells) -> list:
    if type(cells) not in (list, tuple):
        raise ValueError("Trace cells must be distinct zero-based IDs")
    cells = list(cells)
    if (
        not cells
        or len(cells) > _MAX_CELLS
        or len(set(cells)) != len(cells)
        or any(type(cell) is not int or cell < 0 or cell > _MAX_CELL for cell in cells)
    ):
        raise ValueError("Trace cells must be distinct zero-based IDs")
    return cells


def _validate_row(data: dict, cells: list) -> dict:
    """Validate one producer line; return parsed values keyed by field."""
    if data["qualified"] != "0":
        raise ValueError("Row diagnostic cannot certify a physical solution")
    iteration = _parse_int(data["iteration"], "iteration")
    cell = _parse_int(data["cell"], "cell")
    stalls = _parse_int(data["stalls"], "stalls")
    field = data["field"]
    if iteration <= 0 or cell not in cells or field not in {"k", "omega"}:
        raise ValueError("Invalid trace iteration, cell or field")
    if data["source_units"] != "per_unit_volume":
        raise ValueError("Source derivative units are missing or ambiguous")
    for name in _FLAG_FIELDS:
        if data[name] not in ("0", "1"):
            raise ValueError("Invalid branch diagnostic flag")
    values = {name: _parse_float(data[name], name) for name in _FLOAT_FIELDS}
    exact = {name: Fraction(value) for name, value in values.items()}

    # Producer sign/range guarantees: blending requires k>=0, omega>0 and
    # returns F1/F2 in [0,1]; production is the negated nonnegative source,
    # destruction a product of nonnegative factors, local_relative an
    # absolute value over a positive normalization.
    if (
        values["k"] < 0
        or values["omega"] <= 0
        or not 0.0 <= values["f1"] <= 1.0
        or not 0.0 <= values["f2"] <= 1.0
        or values["production"] > 0
        or values["destruction"] < 0
        or values["local_relative"] < 0
        or values["cell_volume"] <= 0
    ):
        raise ValueError("Non-finite or negative residual diagnostic")
    if field == "k":
        # The k budget has no cross-diffusion term and is never replaced by
        # an owner constraint.
        if data["cross"] != "0.0000000000000000e+00":
            raise ValueError("k row carries a cross-diffusion term")
        if data["owner_constraint"] != "0":
            raise ValueError("k row cannot be an owner constraint")
    elif data["owner_constraint"] == "1":
        # Replaced omega row: no PDE budget decomposition is claimed, the
        # owner cell is a wall cell, and local_relative is
        # |omega-target|/max(omega_min,|omega|,|target|) <= 2.
        for name in (
            "convection",
            "diffusion",
            "production",
            "destruction",
            "cross",
            "closure_error",
            "source_identity_error",
        ):
            if data[name] != "0.0000000000000000e+00":
                raise ValueError("Owner-constraint row carries a PDE budget")
        if data["wall_g_branch"] != "1":
            raise ValueError("Owner-constraint row is not a wall cell")
        if values["local_relative"] > 2.0:
            raise ValueError("Owner-constraint local residual above producer bound")
    if values["full_residual"] == 0.0 and values["local_relative"] != 0.0:
        raise ValueError("Zero full residual with nonzero local residual")

    # Budget reconstruction, exactly: full = convection + diffusion +
    # production + destruction + cross + source_identity + closure, by the
    # producer definitions of closure_error and source_identity_error. The
    # owner-constraint row is exempt: its equation is replaced, the physical
    # split is zeroed and full_residual is omega minus the owner target.
    terms = (
        "convection",
        "diffusion",
        "production",
        "destruction",
        "cross",
        "source_identity_error",
        "closure_error",
    )
    reconstructed = sum((exact[name] for name in terms), Fraction(0))
    scale = sum((abs(exact[name]) for name in terms), Fraction(0))
    if data["owner_constraint"] != "1" and abs(
        exact["full_residual"] - reconstructed
    ) > scale / 10**10 + Fraction(1, 10**290):
        raise ValueError("Row budget does not reconstruct the full residual")

    # Frozen-source derivative validity is exactly the absence of floors and
    # near-switch states; invalid derivatives are printed as exact zeros.
    valid = data["frozen_source_derivative_valid"] == "1"
    blocked = any(
        data[name] == "1"
        for name in (
            "k_floor",
            "omega_floor",
            "viscosity_switch_near",
            "production_switch_near",
        )
    )
    if valid == blocked:
        raise ValueError("Frozen-source derivative validity is inconsistent")
    if not valid:
        for name in (
            "dRk_dlogk_source",
            "dRk_dlogomega_source",
            "dRk_dlogk_fv_source",
            "dRk_dlogomega_fv_source",
        ):
            if data[name] != "0.0000000000000000e+00":
                raise ValueError("Invalid frozen-source derivative is nonzero")

    # Volume scaling of the source derivatives, exactly, with the inherited
    # tolerance; Fraction arithmetic cannot overflow to inf.
    volume = exact["cell_volume"]
    for derivative in ("dRk_dlogk", "dRk_dlogomega"):
        physical = exact[f"{derivative}_fv_source"]
        expected = exact[f"{derivative}_source"] * volume
        tolerance = max(
            Fraction(5, 10**12) * max(abs(physical), abs(expected)),
            Fraction(1, 10**27),
        )
        if abs(physical - expected) > tolerance:
            raise ValueError("Source derivative volume scaling is inconsistent")

    return {
        "iteration": iteration,
        "cell": cell,
        "field": field,
        "stalls": stalls,
        "tokens": data,
        "values": values,
        "exact": exact,
    }


def _validate_pair(k_row: dict, omega_row: dict) -> None:
    """Cross-checks between the k/omega lines of one cell and iteration."""
    for name in _SHARED_FIELDS:
        if k_row["tokens"][name] != omega_row["tokens"][name]:
            raise ValueError(f"Shared field {name} differs between k/omega rows")
    if k_row["tokens"]["frozen_source_derivative_valid"] != "1":
        return
    # With a valid frozen derivative, k/omega are above their floors, so the
    # k budget exposes D = destruction/volume (density*beta_star*k*omega)
    # and P = -production/volume (the limited production, up to the
    # producer's 1e-11 source-audit gap). The printed derivatives are then
    # fixed by the branch flags.
    volume = k_row["exact"]["cell_volume"]
    destruction = k_row["exact"]["destruction"] / volume
    production = -k_row["exact"]["production"] / volume
    tokens = k_row["tokens"]
    if tokens["production_limited"] == "1":
        expected = (destruction - production, destruction - production)
    elif tokens["wall_g_branch"] == "1":
        expected = (destruction, destruction)
    elif tokens["omega_viscosity_branch"] == "1":
        expected = (destruction - production, destruction + production)
    else:
        expected = (destruction - production, destruction)
    slack = (
        max(Fraction(1), abs(production)) / 10**10
        + (abs(destruction) + abs(production)) / 10**12
    )
    for name, want in zip(
        ("dRk_dlogk_source", "dRk_dlogomega_source"), expected, strict=True
    ):
        if abs(k_row["exact"][name] - want) > slack:
            raise ValueError("Frozen-source derivative contradicts the k budget")


def parse_log(content: str, cells: list[int], *, first_attempt: bool = False) -> dict:
    cells = _checked_cells(cells)
    if type(first_attempt) is not bool:
        raise ValueError("first_attempt must be a boolean")
    if type(content) is not str:
        raise ValueError("log must be text")
    if len(content) > _MAX_FILE_BYTES:
        raise ValueError(f"log exceeds the {_MAX_FILE_BYTES}-byte cap")
    if any(
        (ord(char) < 0x20 and char not in "\n\t")
        or ord(char) == 0x7F
        or 0xD800 <= ord(char) <= 0xDFFF
        for char in content
    ):
        raise ValueError("log contains control or surrogate characters")

    rows = {}
    sequence = []
    marker_lines = 0
    for line in content.split("\n"):
        if line.startswith(_MARKER + " "):
            marker_lines += 1
            if marker_lines > _MAX_MARKER_LINES:
                raise ValueError("too many V33 marker lines")
            row = _validate_row(_parse_fields(line), cells)
            key = (row["iteration"], row["cell"], row["field"])
            # An outer rollback can restart SST iteration numbering at 1.
            # Only an explicit --first-attempt request may segment the log.
            if (
                first_attempt
                and row["iteration"] == 1
                and key in rows
                and any(previous[0] > 1 for previous in rows)
            ):
                break
            if key in rows:
                raise ValueError("Duplicate row trace; ambiguous nonlinear iteration")
            rows[key] = row
            sequence.append(key)
        elif _MARKER in line:
            raise ValueError("Malformed or indented row trace marker line")
        # Any other line is unrelated solver output.
    if not rows:
        raise ValueError("No V33 row traces found")
    iterations = sorted({item[0] for item in rows})
    if iterations != list(range(1, iterations[-1] + 1)):
        raise ValueError("Missing inner SST iterations")
    for iteration in iterations:
        for cell in cells:
            for field in ("k", "omega"):
                if (iteration, cell, field) not in rows:
                    raise ValueError("Missing SST field or cell in an iteration")
    # Producer emission order: iteration ascending, traced cells in request
    # order, k before omega. A complete but interleaved log is forged.
    expected_sequence = [
        (iteration, cell, field)
        for iteration in iterations
        for cell in cells
        for field in ("k", "omega")
    ]
    if sequence != expected_sequence:
        raise ValueError("Row traces out of producer sequence")

    volumes = {}
    previous_branches = {}
    for iteration in iterations:
        iteration_rows = [
            rows[(iteration, cell, field)] for cell in cells for field in ("k", "omega")
        ]
        # winner_accepted/stalls describe the whole inner iteration.
        first = iteration_rows[0]["tokens"]
        for row in iteration_rows[1:]:
            if (
                row["tokens"]["winner_accepted"] != first["winner_accepted"]
                or row["tokens"]["stalls"] != first["stalls"]
            ):
                raise ValueError("Iteration flags differ between rows")
        for cell in cells:
            k_row = rows[(iteration, cell, "k")]
            omega_row = rows[(iteration, cell, "omega")]
            _validate_pair(k_row, omega_row)
            # The mesh is fixed: a cell volume cannot change over time.
            volume = k_row["tokens"]["cell_volume"]
            if volumes.setdefault(cell, volume) != volume:
                raise ValueError("Cell volume changes between iterations")
            # branch_changed compares the five branch flags with the same
            # cell at the previous iteration; it is 0 at iteration 1.
            branches = tuple(k_row["tokens"][name] for name in _BRANCH_FLAGS)
            changed = iteration > 1 and previous_branches[cell] != branches
            if k_row["tokens"]["branch_changed"] != ("1" if changed else "0"):
                raise ValueError("branch_changed contradicts the branch flags")
            previous_branches[cell] = branches

    summaries = {}
    for cell in cells:
        k_rows = [rows[(i, cell, "k")] for i in iterations]
        omega_rows = [rows[(i, cell, "omega")] for i in iterations]
        summaries[str(cell)] = {
            "k_final_residual": k_rows[-1]["values"]["full_residual"],
            "omega_final_residual": omega_rows[-1]["values"]["full_residual"],
            "k_max_relative": max(row["values"]["local_relative"] for row in k_rows),
            "omega_max_relative": max(
                row["values"]["local_relative"] for row in omega_rows
            ),
            "k_final_source_dR_dlogomega_per_volume": k_rows[-1]["values"][
                "dRk_dlogomega_source"
            ],
            "k_final_source_dR_dlogomega_fv": k_rows[-1]["values"][
                "dRk_dlogomega_fv_source"
            ],
            "cell_volume": k_rows[-1]["values"]["cell_volume"],
            "k_source_derivative_valid_final": k_rows[-1]["tokens"][
                "frozen_source_derivative_valid"
            ]
            == "1",
            "branch_switch_iterations": [
                i
                for i, row in zip(iterations, k_rows, strict=True)
                if row["tokens"]["branch_changed"] == "1"
            ],
        }
    return {
        "status": "DIAGNOSTIC_ONLY_NOT_QUALIFIED",
        "complete_inner_iterations": len(iterations),
        "cells": summaries,
        "outer_commits": "NOT_ESTABLISHED_FROM_ROW_TRACE",
        "native_openfoam_equivalence": "NOT_TESTED",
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
    if any(type(token) is not str for token in argv):
        print("error: arguments must be text", file=sys.stderr)
        return 2
    seen = [token.split("=", 1)[0] for token in argv if token.startswith("--")]
    if len(seen) != len(set(seen)):
        print("error: duplicate option", file=sys.stderr)
        return 2
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("log", type=Path)
    parser.add_argument("--cells", required=True)
    parser.add_argument(
        "--first-attempt",
        action="store_true",
        help="Stop at first SST iteration-number restart after a rejected outer step",
    )
    parser.add_argument("--output", type=Path)
    try:
        args = parser.parse_args(argv)
    except SystemExit as exc:
        return int(exc.code or 0)
    try:
        if not _CELLS_TOKEN.match(args.cells):
            raise ValueError("Trace cells must be distinct zero-based IDs")
        cells = [int(value) for value in args.cells.split(",")]
        log_path = _checked_path(args.log)
        if args.output is not None:
            _checked_path(args.output)
        protected = {str(Path(log_path).resolve())}
        try:
            info = os.stat(log_path)
        except OSError:
            info = None
        if info is not None:
            protected.add((info.st_dev, info.st_ino))
        if args.output is not None:
            _check_output_target(args.output, protected)
        data, identity = _read_bounded(log_path)
        protected.add(identity)
        try:
            text = data.decode("utf-8")
        except UnicodeDecodeError:
            raise ValueError("log must be UTF-8") from None
        result = parse_log(text, cells, first_attempt=args.first_attempt)
        payload = json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n"
        if args.output is not None:
            _check_output_target(args.output, protected)
            _atomic_write(args.output, payload.encode("utf-8"))
        else:
            print(payload, end="")
    except (ValueError, OSError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
