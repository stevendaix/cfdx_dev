#!/usr/bin/env python3
"""Audit *signed* SST row balances on returned iterates (not a convergence certificate).

Rejects incomplete/non-finite samples and checks that convection + diffusion
- explicit source - implicit source reproduces the production A*x-b row.

The producer (``sst_solver.h``) emits each ``SST_CELL_BUDGET`` sample as a
``k`` row followed by an ``omega`` row for the same iteration and cell, with
exactly the emitted fields and a trailing ``qualified=0``; the ``k`` row's
``physical_cross`` is structurally zero, ``decomposition_error`` is the
residual-minus-recomposed closure error, and ``source_identity_error`` is
the explicit-plus-implicit source minus the physical source split.
``SST_CERTIFIED_INNER`` rows carry the full inner-residual record ending in
``physical_qualification=NOT_QUALIFIED``, and the production solver prints
one anchored ``Converged YES|NO Iterations N`` terminal line. Corrupt or
forged evidence is refused instead of reinterpreted: duplicate keys must
not let a later value hide an earlier claim, an unpaired or mispaired row
is an incomplete sample, coerced numbers (underscores, ``01`` counts,
underflow of an error term to zero) are not evidence, and a second or
suffixed terminal line does not override the first.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import re
import stat
import sys
from pathlib import Path

try:
    from diagnose_bfs_sst_v26 import kv
except ImportError:  # imported as scripts.diagnose_sst_cell_budget_v16
    from scripts.diagnose_bfs_sst_v26 import kv

TAG = "SST_CELL_BUDGET "

_MAX_LOG_BYTES = 2 * 1024**3
_MAX_PATH_CHARS = 4096
_MAX_ROWS = 1_000_000
_MAX_ITERATION = 10_000_000
_MAX_CELL = 100_000_000
_MAX_WALL_FACES = 1_000_000
_MAX_OUTER_ITERATIONS = 100_000_000

_MARKER = "SST_CELL_BUDGET"
_CERTIFIED = "SST_CERTIFIED_INNER"
_MARKERS = (_MARKER, _CERTIFIED)
_NUMBER = re.compile(r"-?(?:0|[1-9][0-9]*)(?:\.[0-9]+)?(?:[eE][+-]?[0-9]+)?")
_INTEGER = re.compile(r"(?:0|[1-9][0-9]*)")
_CONVERGED = re.compile(r"Converged (YES|NO) Iterations (0|[1-9][0-9]*)")
_FIELDS = (
    "convection",
    "diffusion",
    "production",
    "destruction",
    "sum",
    "residual",
    "decomposition_error",
    "source_identity_error",
    "physical_production",
    "physical_destruction",
    "physical_cross",
    "local_relative",
    "div_phi",
    "wall_orth_flux",
    "wall_owner_flux",
    "wall_molecular_flux",
)
# Exactly the fields the producer emits, in emission order.
_PRODUCER_KEYS = (
    "iteration",
    "field",
    "cell",
    "convection",
    "diffusion",
    "production",
    "destruction",
    "physical_production",
    "physical_destruction",
    "physical_cross",
    "source_identity_error",
    "local_relative",
    "sum",
    "residual",
    "decomposition_error",
    "div_phi",
    "wall_faces",
    "wall_orth_flux",
    "wall_owner_flux",
    "wall_molecular_flux",
    "qualified",
)
_CERTIFIED_KEYS = (
    "iteration",
    "k_nonlinear_raw",
    "omega_nonlinear_raw",
    "k_local_relative",
    "omega_local_relative",
    "k_linear_status",
    "omega_linear_status",
    "physical_qualification",
)
_LINEAR_STATUSES = (
    "converged",
    "max_iter_reached",
    "diverged",
    "not_applicable",
    "unknown",
)


def _row(marker: str, line: str, expected_keys: tuple[str, ...]) -> dict[str, str]:
    # kv() strips the SST_JFNK_V22 marker; reuse its duplicate/junk checks
    # for these records under their own markers.
    row = kv("SST_JFNK_V22" + line[len(marker) :])
    if set(row) != set(expected_keys):
        missing = sorted(set(expected_keys) - set(row))
        extra = sorted(set(row) - set(expected_keys))
        raise ValueError(
            f"{marker} fields differ from the producer record "
            f"(missing={missing}, extra={extra})"
        )
    return row


def _number(row: dict[str, str], key: str) -> float:
    raw = row.get(key)
    if raw is None or not _NUMBER.fullmatch(raw):
        raise ValueError(f"missing or malformed SST cell budget key: {key}")
    value = float(raw)
    if not math.isfinite(value):
        raise ValueError(f"SST cell budget key overflows a double: {key}")
    if value == 0.0 and any(char in "123456789" for char in raw):
        raise ValueError(f"SST cell budget key underflows to zero: {key}")
    return value + 0.0  # normalize -0.0


def _nonnegative(row: dict[str, str], key: str) -> float:
    value = _number(row, key)
    if value < 0:
        raise ValueError(f"negative SST cell budget diagnostic: {key}")
    return value


def _count(row: dict[str, str], key: str, maximum: int) -> int:
    raw = row.get(key)
    if raw is None or not _INTEGER.fullmatch(raw) or len(raw) > 16:
        raise ValueError(f"missing or malformed SST cell budget count: {key}")
    value = int(raw)
    if value > maximum:
        raise ValueError(f"SST cell budget count out of bounds: {key}")
    return value


def _close(actual: float, expected: float, scale: float) -> bool:
    # Written as a positive check so an overflow-generated NaN difference
    # is refused instead of slipping past a ``> tolerance`` comparison.
    return abs(actual - expected) <= 2e-10 * scale


def _sample(row: dict[str, str]) -> dict:
    if row["qualified"] != "0":
        raise ValueError("unexpected turbulence field or physical qualification")
    if row["field"] not in ("k", "omega"):
        raise ValueError("unexpected turbulence field or physical qualification")
    iteration = _count(row, "iteration", _MAX_ITERATION)
    if iteration < 1:
        raise ValueError("SST cell budget iteration out of bounds")
    sample = {
        "iteration": iteration,
        "field": row["field"],
        "cell": _count(row, "cell", _MAX_CELL),
        "wall_faces": _count(row, "wall_faces", _MAX_WALL_FACES),
    }
    for key in _FIELDS:
        sample[key] = (
            _nonnegative(row, key) if key == "local_relative" else _number(row, key)
        )
    source_sum = sum(
        sample[k] for k in ("convection", "diffusion", "production", "destruction")
    )
    scale = max(1.0, *(abs(sample[k]) for k in _FIELDS))
    if not _close(source_sum, sample["sum"], scale):
        raise ValueError("invalid SST budget decomposition sum")
    if not _close(sample["residual"], sample["sum"], scale):
        raise ValueError("production matrix and row budget disagree")
    if not _close(
        sample["decomposition_error"], sample["residual"] - sample["sum"], scale
    ):
        raise ValueError("SST decomposition error differs from residual minus sum")
    source_scale = max(
        1.0,
        abs(sample["production"]),
        abs(sample["destruction"]),
        abs(sample["physical_production"]),
        abs(sample["physical_destruction"]),
        abs(sample["physical_cross"]),
    )
    if not abs(sample["source_identity_error"]) <= 2e-10 * source_scale:
        raise ValueError("SST frozen source differs from physical nonlinear source")
    physical_source = (
        sample["physical_production"]
        + sample["physical_destruction"]
        + sample["physical_cross"]
    )
    if not _close(
        sample["source_identity_error"],
        sample["production"] + sample["destruction"] - physical_source,
        source_scale,
    ):
        raise ValueError("SST source identity error differs from the source split")
    if sample["field"] == "k" and sample["physical_cross"] != 0.0:
        raise ValueError("k budget carries a physical cross-diffusion source")
    wall_fluxes = (
        sample["wall_orth_flux"],
        sample["wall_owner_flux"],
        sample["wall_molecular_flux"],
    )
    if sample["wall_faces"] == 0:
        if any(flux != 0.0 for flux in wall_fluxes):
            raise ValueError("wall fluxes reported without a Dirichlet wall face")
    else:
        wall_scale = max(1.0, *(abs(flux) for flux in wall_fluxes))
        if not (
            _close(sample["wall_orth_flux"], sample["wall_owner_flux"], wall_scale)
            or _close(
                sample["wall_orth_flux"], sample["wall_molecular_flux"], wall_scale
            )
        ):
            raise ValueError("wall orthogonal flux is neither owner nor molecular")
        owner = sample["wall_owner_flux"]
        molecular = sample["wall_molecular_flux"]
        if owner and molecular and (owner > 0) != (molecular > 0):
            raise ValueError("wall owner and molecular fluxes disagree in sign")
    sample["normalized_decomposition_error"] = (
        abs(sample["decomposition_error"]) / scale
    )
    if sample["wall_faces"] > 0 and abs(sample["wall_molecular_flux"]) > 1e-25:
        ratio = sample["wall_owner_flux"] / sample["wall_molecular_flux"]
        if not math.isfinite(ratio):
            raise ValueError("wall owner/molecular flux ratio is not finite")
        sample["wall_owner_molecular_ratio"] = ratio
    return sample


def _validate_certified(row: dict[str, str]) -> None:
    iteration = _count(row, "iteration", _MAX_ITERATION)
    if iteration < 1:
        raise ValueError("SST_CERTIFIED_INNER iteration out of bounds")
    for key in (
        "k_nonlinear_raw",
        "omega_nonlinear_raw",
        "k_local_relative",
        "omega_local_relative",
    ):
        _nonnegative(row, key)
    for key in ("k_linear_status", "omega_linear_status"):
        if row[key] not in _LINEAR_STATUSES:
            raise ValueError(f"unknown SST linear solver status: {key}")
    if row["physical_qualification"] != "NOT_QUALIFIED":
        raise ValueError(
            "SST_CERTIFIED_INNER claims physical qualification; "
            "the producer only ever emits NOT_QUALIFIED"
        )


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


def _read_log(path: str) -> str:
    # Lossy decode like V14/V15: stray bytes outside producer records are
    # noise, but inside a record they make its tokens non-canonical.
    return _read_bounded(path).decode("utf-8", errors="replace")


def inspect(path: Path) -> dict:
    log_path = _checked_path(path)
    samples: list[dict] = []
    certified = 0
    terminal = None
    rows_seen = 0
    pending_k: dict | None = None
    for line in _read_log(log_path).splitlines():
        converged = _CONVERGED.fullmatch(line)
        if converged:
            if terminal is not None:
                raise ValueError("duplicate solver terminal record")
            if pending_k is not None:
                raise ValueError("incomplete SST cell budget sample before terminal")
            raw_iterations = converged.group(2)
            if len(raw_iterations) > 9:
                raise ValueError("solver terminal iteration count out of bounds")
            outer_iterations = int(raw_iterations)
            if outer_iterations > _MAX_OUTER_ITERATIONS:
                raise ValueError("solver terminal iteration count out of bounds")
            terminal = {
                "converged": converged.group(1) == "YES",
                "outer_iterations": outer_iterations,
            }
            continue
        if (
            line.startswith("Converged ")
            or "Converged YES" in line
            or "Converged NO" in line
        ):
            raise ValueError(f"malformed solver terminal record {line[:64]!r}")
        marker = next(
            (name for name in _MARKERS if line == name or line.startswith(name + " ")),
            None,
        )
        if marker is None:
            if any(name in line for name in _MARKERS):
                raise ValueError(f"unanchored diagnostic record {line[:64]!r}")
            continue
        if terminal is not None:
            raise ValueError("SST diagnostic record after the solver terminal record")
        if any(name in line[len(marker) :] for name in _MARKERS):
            raise ValueError(f"unanchored diagnostic record {line[:64]!r}")
        rows_seen += 1
        if rows_seen > _MAX_ROWS:
            raise ValueError("too many SST diagnostic records")
        if marker == _CERTIFIED:
            if pending_k is not None:
                raise ValueError("incomplete SST cell budget sample")
            _validate_certified(_row(marker, line, _CERTIFIED_KEYS))
            certified += 1
            continue
        sample = _sample(_row(marker, line, _PRODUCER_KEYS))
        if sample["field"] == "k":
            if pending_k is not None:
                raise ValueError("incomplete SST cell budget sample")
            pending_k = sample
        else:
            if pending_k is None:
                raise ValueError("omega SST cell budget without its k row")
            if (sample["iteration"], sample["cell"]) != (
                pending_k["iteration"],
                pending_k["cell"],
            ):
                raise ValueError("SST cell budget k/omega rows do not pair")
            pending_k = None
        samples.append(sample)
    if pending_k is not None:
        raise ValueError("incomplete SST cell budget sample")
    if not samples:
        raise ValueError("no SST_CELL_BUDGET samples present")
    return {
        "status": "DIAGNOSTIC_ONLY_NOT_QUALIFIED",
        "sample_count": len(samples),
        "max_normalized_decomposition_error": max(
            s["normalized_decomposition_error"] for s in samples
        ),
        "internal_sst_certifications": certified,
        "terminal": terminal,
        "samples": samples,
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--log", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    try:
        args = parser.parse_args(argv)
    except SystemExit as exc:  # argparse already printed usage/help
        return exc.code if type(exc.code) is int else 2
    try:
        log_path = _checked_path(args.log)
        result = inspect(Path(log_path))
        rendered = json.dumps(result, indent=2, allow_nan=False) + "\n"
        summary = json.dumps(
            {k: v for k, v in result.items() if k != "samples"},
            indent=2,
            allow_nan=False,
        )
        output_path = _checked_path(args.output)
        for protected in (log_path, __file__):
            try:
                same = os.path.samefile(output_path, protected)
            except OSError:
                same = os.path.realpath(output_path) == os.path.realpath(protected)
            if same:
                raise ValueError("output would overwrite an input or the script")
        if os.path.islink(output_path) or (
            os.path.lexists(output_path) and not os.path.isfile(output_path)
        ):
            raise ValueError("output is not a regular file")
        Path(output_path).parent.mkdir(parents=True, exist_ok=True)
        Path(output_path).write_text(rendered, encoding="utf-8")
        print(summary)
    except BrokenPipeError:
        return 2
    except (TypeError, ValueError, OSError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
