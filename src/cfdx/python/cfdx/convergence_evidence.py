"""Fail-closed, run-scoped reading of CFDX's persisted solver evidence.

`execution.json` is the overall solver verdict (including energy/turbulence
stages), whereas `convergence.json` holds the incompressible flow history.
Neither a clean process exit, a shrinking residual, nor an old file qualifies
an execution. This module never invents numerical tolerances.
"""

from __future__ import annotations

import hashlib
import json
import math
import operator
import os
import stat
from collections.abc import Mapping
from dataclasses import dataclass
from pathlib import Path

MAX_EVIDENCE_BYTES = 64 * 1024 * 1024
MetricValue = tuple[str, float]
Signature = tuple[int, int, int, int]


class EvidenceError(ValueError):
    """The emitted evidence is absent, stale, malformed or contradictory."""


def _validated_path(value: object, name: str) -> Path:
    if not isinstance(value, (str, os.PathLike)):
        raise EvidenceError(f"{name} must be a string or path")
    path = Path(value)
    if not str(path) or "\x00" in str(path):
        raise EvidenceError(f"{name} must be a non-empty path")
    return path


def file_signature(path: Path | str) -> Signature | None:
    """Read file identity without following symlinks or opening its contents."""
    path = _validated_path(path, "evidence path")
    try:
        info = os.lstat(path)
    except FileNotFoundError:
        return None
    except OSError as exc:
        raise EvidenceError(f"cannot inspect evidence path {path.name}: {exc}") from exc
    if stat.S_ISLNK(info.st_mode):
        raise EvidenceError(f"symbolic-link evidence is not supported: {path.name}")
    if not stat.S_ISREG(info.st_mode):
        raise EvidenceError(f"evidence path is not a regular file: {path.name}")
    return (
        int(info.st_dev),
        int(info.st_ino),
        int(info.st_size),
        int(info.st_mtime_ns),
    )


def baseline_signatures(directory: Path | None) -> dict[str, Signature | None]:
    """Snapshot pre-run artifacts. A subsequent artifact must differ."""
    if directory is None:
        return {}
    root = _validated_path(directory, "output directory")
    try:
        info = os.stat(root)
    except FileNotFoundError:
        info = None
    except OSError as exc:
        raise EvidenceError(f"cannot inspect output directory: {exc}") from exc
    if info is not None and not stat.S_ISDIR(info.st_mode):
        raise EvidenceError("output directory is not a directory")
    return {
        name: file_signature(root / name)
        for name in ("execution.json", "convergence.json")
    }


def _unique_object(pairs: list[tuple[str, object]]) -> dict[str, object]:
    result: dict[str, object] = {}
    for key, value in pairs:
        if key in result:
            raise EvidenceError(f"duplicate evidence JSON key: {key}")
        result[key] = value
    return result


def _reject_constant(value: str) -> object:
    raise EvidenceError(f"non-finite JSON numeric literal: {value}")


def _read_json(
    path: Path, baseline: Mapping[str, Signature | None], max_bytes: int
) -> tuple[dict, str]:
    before = file_signature(path)
    if before is None:
        raise EvidenceError(f"{path.name} is missing")
    if before == baseline.get(path.name):
        raise EvidenceError(f"{path.name} belongs to a previous run (unchanged)")
    if before[2] <= 0 or before[2] > max_bytes:
        raise EvidenceError(
            f"{path.name} exceeds the bounded evidence read ({max_bytes} bytes)"
        )
    # Bounded, no-follow read: read_bytes() would follow a symlink swapped
    # in after the signature check and would load a file that grew past
    # max_bytes entirely into memory before any length check could run.
    flags = os.O_RDONLY | getattr(os, "O_NOFOLLOW", 0) | getattr(os, "O_NONBLOCK", 0)
    try:
        fd = os.open(path, flags)
    except OSError as exc:
        raise EvidenceError(f"cannot open {path.name} safely: {exc}") from exc
    try:
        opened = os.fstat(fd)
        opened_signature = (
            int(opened.st_dev),
            int(opened.st_ino),
            int(opened.st_size),
            int(opened.st_mtime_ns),
        )
        if not stat.S_ISREG(opened.st_mode) or opened_signature != before:
            raise EvidenceError(f"{path.name} changed while it was inspected")
        with os.fdopen(fd, "rb", closefd=False) as stream:
            raw = stream.read(max_bytes + 1)
        after = os.fstat(fd)
        after_signature = (
            int(after.st_dev),
            int(after.st_ino),
            int(after.st_size),
            int(after.st_mtime_ns),
        )
    except OSError as exc:
        raise EvidenceError(f"cannot read {path.name} safely: {exc}") from exc
    finally:
        os.close(fd)
    if (
        len(raw) != before[2]
        or after_signature != before
        or file_signature(path) != before
    ):
        raise EvidenceError(f"{path.name} changed while it was inspected")
    try:
        payload = json.loads(
            raw.decode("utf-8"),
            object_pairs_hook=_unique_object,
            parse_constant=_reject_constant,
        )
    except EvidenceError:
        raise
    except (UnicodeDecodeError, ValueError, RecursionError) as exc:
        # ValueError also covers the int digit limit on giant literals;
        # RecursionError covers pathologically nested arrays/objects.
        raise EvidenceError(f"{path.name} is not valid UTF-8 JSON: {exc}") from exc
    if not isinstance(payload, dict):
        raise EvidenceError(f"{path.name} must contain a JSON object")
    return payload, hashlib.sha256(raw).hexdigest()


def _nonnegative_int(value: object, key: str) -> int:
    if isinstance(value, bool) or not isinstance(value, int) or value < 0:
        raise EvidenceError(f"{key} must be a non-negative integer")
    return value


def _exact_int(value: object) -> int | None:
    """JSON integer exactly, rejecting bool and float lookalikes (True, 1.0)."""
    if isinstance(value, bool) or not isinstance(value, int):
        return None
    return value


def _finite_float(value: object, key: str) -> float:
    """Finite float for a JSON number, rejecting unrepresentable giant ints."""
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise EvidenceError(f"{key} must be a finite number")
    try:
        number = float(value)
    except OverflowError as exc:
        raise EvidenceError(f"{key} must be a finite number") from exc
    if not math.isfinite(number):
        raise EvidenceError(f"{key} must be a finite number")
    return number


def _validated_baseline(
    baseline: Mapping[str, Signature | None] | None,
) -> dict[str, Signature | None]:
    """Fail closed on a malformed pre-run baseline instead of bypassing it."""
    if not isinstance(baseline, Mapping) or set(baseline) != {
        "execution.json",
        "convergence.json",
    }:
        raise EvidenceError("pre-run artifact baseline is required")
    validated: dict[str, Signature | None] = {}
    for name, signature in baseline.items():
        if signature is None:
            validated[name] = None
            continue
        if (
            not isinstance(signature, (tuple, list))
            or len(signature) != 4
            or any(_exact_int(part) is None for part in signature)
            # Device/inode/size can never be negative; mtime_ns can (a
            # pre-1970 timestamp), so only the first three are bounded.
            or any(part < 0 for part in signature[:3])
        ):
            raise EvidenceError(f"pre-run baseline signature for {name} is invalid")
        validated[name] = tuple(signature)  # type: ignore[assignment]
    return validated


def _format_check(data: dict, fmt: str, filename: str) -> None:
    if data.get("format") != fmt or _exact_int(data.get("schema_version")) != 1:
        raise EvidenceError(f"unsupported {filename} format or schema_version")
    if not isinstance(data.get("converged"), bool):
        raise EvidenceError(f"{filename} must have a boolean converged field")
    _nonnegative_int(data.get("iterations"), f"{filename}.iterations")


def _clean_text(
    value: object, name: str, *, max_length: int, allow_empty: bool = False
) -> str:
    if (
        not isinstance(value, str)
        or (not value and not allow_empty)
        or len(value) > max_length
        or any(
            (ord(char) < 0x20 and char not in "\n\r\t") or 0xD800 <= ord(char) <= 0xDFFF
            for char in value
        )
    ):
        raise EvidenceError(f"{name} must be clean text")
    return value


@dataclass(frozen=True, slots=True)
class ConvergenceEvidence:
    """Observed solver evidence, not a grid/physics qualification certificate."""

    overall_converged: bool
    flow_converged: bool
    iterations: int
    reason: str
    convergence_status: int
    final_metrics: tuple[MetricValue, ...]
    flow_history_count: int
    execution_sha256: str
    convergence_sha256: str
    output_directory: str
    source: str = "CFDX-EXECUTION v1 + CFDX-CONVERGENCE v1"

    def __post_init__(self) -> None:
        # Direct construction obeys the loader contract: a hand-built
        # "converged" record with NaN metrics or duplicate metric names
        # (silently last-wins in to_dict) is not solver evidence.
        if not isinstance(self.overall_converged, bool) or not isinstance(
            self.flow_converged, bool
        ):
            raise EvidenceError("convergence flags must be boolean")
        if self.overall_converged and not self.flow_converged:
            raise EvidenceError(
                "overall solver cannot converge if flow did not converge"
            )
        _nonnegative_int(self.iterations, "iterations")
        _clean_text(self.reason, "reason", max_length=4096, allow_empty=True)
        if _exact_int(self.convergence_status) is None:
            raise EvidenceError("invalid convergence status")
        if not isinstance(self.final_metrics, (list, tuple)):
            raise EvidenceError("final_metrics must be a sequence of pairs")
        metrics: list[MetricValue] = []
        seen: set[str] = set()
        for entry in self.final_metrics:
            if not isinstance(entry, (list, tuple)) or len(entry) != 2:
                raise EvidenceError("final_metrics entries must be name/value pairs")
            name, value = entry
            _clean_text(name, "final metric name", max_length=256)
            if name in seen:
                raise EvidenceError(f"duplicate final metric {name}")
            seen.add(name)
            metrics.append((name, _finite_float(value, f"final flow metric {name}")))
        if self.overall_converged and not metrics:
            raise EvidenceError("converged result has no final flow metrics")
        object.__setattr__(self, "final_metrics", tuple(sorted(metrics)))
        _nonnegative_int(self.flow_history_count, "flow_history_count")
        if self.flow_converged and self.flow_history_count == 0:
            raise EvidenceError("flow convergence has no history evidence")
        for name in ("execution_sha256", "convergence_sha256"):
            digest = getattr(self, name)
            if (
                not isinstance(digest, str)
                or len(digest) != 64
                or any(char not in "0123456789abcdef" for char in digest)
            ):
                raise EvidenceError(f"{name} must be a lowercase hex digest")
        _clean_text(self.output_directory, "output_directory", max_length=4096)
        _clean_text(self.source, "source", max_length=256)

    def to_dict(self) -> dict[str, object]:
        return {
            "overall_converged": self.overall_converged,
            "flow_converged": self.flow_converged,
            "iterations": self.iterations,
            "reason": self.reason,
            "convergence_status": self.convergence_status,
            "final_metrics": dict(self.final_metrics),
            "flow_history_count": self.flow_history_count,
            "execution_sha256": self.execution_sha256,
            "convergence_sha256": self.convergence_sha256,
            "output_directory": self.output_directory,
            "source": self.source,
            "independent_physical_qualification": "not_evaluated",
        }


_V8_CERTIFICATE_KEYS = {
    "evaluated",
    "algorithm",
    "schur",
    "momentum_global_relative",
    "momentum_max_active_component_relative",
    "momentum_component_relative",
    "continuity",
    "k",
    "omega",
    "eddy_viscosity_closure",
    "merit",
    "sst",
    "sst_transport_committed",
    "bounded",
    "all_finite",
    "converged",
}
_V8_NUMERIC_KEYS = (
    "momentum_global_relative",
    "momentum_max_active_component_relative",
    "continuity",
    "k",
    "omega",
    "eddy_viscosity_closure",
    "merit",
)
_V8_BOOLEAN_KEYS = (
    "evaluated",
    "sst",
    "sst_transport_committed",
    "bounded",
    "all_finite",
    "converged",
)
_V8_ALGORITHMS = {"simple", "simplec", "piso", "pimple", "fractional_step", "coupled"}


def _optional_nonnegative_finite(value: object, key: str) -> None:
    if value is None:
        return
    try:
        number = _finite_float(value, key)
    except EvidenceError as exc:
        raise EvidenceError(
            f"{key} must be null or a finite non-negative number"
        ) from exc
    if number < 0:
        raise EvidenceError(f"{key} must be null or a finite non-negative number")


def _validate_global_nonlinear_v8(value: object, history_index: int) -> None:
    """Validate the one nested certificate object emitted by the V8 writer."""
    key = f"history[{history_index}].global_nonlinear_v8"
    if not isinstance(value, dict):
        raise EvidenceError(f"{key} must be an object")
    if set(value) != _V8_CERTIFICATE_KEYS:
        missing = sorted(_V8_CERTIFICATE_KEYS - set(value))
        extra = sorted(set(value) - _V8_CERTIFICATE_KEYS)
        raise EvidenceError(
            f"{key} has invalid keys (missing={missing}, extra={extra})"
        )
    for name in _V8_BOOLEAN_KEYS:
        if not isinstance(value[name], bool):
            raise EvidenceError(f"{key}.{name} must be a boolean")
    algorithm = value["algorithm"]
    if not isinstance(algorithm, str) or algorithm not in _V8_ALGORITHMS:
        raise EvidenceError(f"{key}.algorithm is unsupported")
    schur = value["schur"]
    if algorithm == "coupled":
        if not isinstance(schur, str) or not schur.strip():
            raise EvidenceError(f"{key}.schur must name the resolved coupled method")
        _clean_text(schur, f"{key}.schur", max_length=256)
    elif schur is not None:
        raise EvidenceError(f"{key}.schur must be null for a non-coupled algorithm")
    for name in _V8_NUMERIC_KEYS:
        _optional_nonnegative_finite(value[name], f"{key}.{name}")
    components = value["momentum_component_relative"]
    if not isinstance(components, list) or len(components) != 3:
        raise EvidenceError(f"{key}.momentum_component_relative must have 3 entries")
    for component in components:
        _optional_nonnegative_finite(component, f"{key}.momentum_component_relative")
    if value["sst_transport_committed"] and not value["sst"]:
        raise EvidenceError(f"{key}.sst_transport_committed requires sst")
    if value["converged"] and not (
        value["evaluated"] and value["all_finite"] and value["bounded"]
    ):
        raise EvidenceError(
            f"{key}.converged requires evaluated, finite, bounded state"
        )


def load_run_evidence(
    output_dir: str | Path,
    *,
    process_exit_code: int,
    baseline: Mapping[str, Signature | None] | None = None,
    max_bytes: int = MAX_EVIDENCE_BYTES,
) -> ConvergenceEvidence:
    """Validate both native solver artifacts, including the overall stage gate.

    `baseline` is mandatory when verifying an execution; callers must capture
    it *before* starting the child process. This rejects stale work directories.
    """
    baseline = _validated_baseline(baseline)
    if isinstance(max_bytes, bool):
        raise TypeError("max_bytes must be an integer")
    try:
        max_bytes = operator.index(max_bytes)
    except TypeError as exc:
        raise TypeError("max_bytes must be an integer") from exc
    if max_bytes < 1024:
        raise ValueError("max_bytes must be at least 1024")
    if isinstance(process_exit_code, bool):
        raise EvidenceError("not a recognized CFDX production-solver exit code")
    try:
        process_exit_code = operator.index(process_exit_code)
    except TypeError as exc:
        raise EvidenceError(
            "not a recognized CFDX production-solver exit code"
        ) from exc
    if process_exit_code not in (0, 1, 2):
        raise EvidenceError("not a recognized CFDX production-solver exit code")
    root = _validated_path(output_dir, "output directory")
    execution, execution_hash = _read_json(root / "execution.json", baseline, max_bytes)
    convergence, convergence_hash = _read_json(
        root / "convergence.json", baseline, max_bytes
    )
    _format_check(execution, "CFDX-EXECUTION", "execution.json")
    _format_check(convergence, "CFDX-CONVERGENCE", "convergence.json")
    if _exact_int(execution.get("process_exit_code")) != process_exit_code:
        raise EvidenceError(
            "execution.json process_exit_code disagrees with the process"
        )
    if execution["iterations"] != convergence["iterations"]:
        raise EvidenceError("execution and convergence iteration counts disagree")
    declared = execution.get("artifacts")
    if not isinstance(declared, dict) or declared.get("convergence_json") is not True:
        raise EvidenceError("execution.json does not certify its convergence artifact")
    overall, flow = execution["converged"], convergence["converged"]
    if overall and not flow:
        raise EvidenceError("overall solver cannot converge if flow did not converge")
    if overall != (process_exit_code == 0):
        raise EvidenceError(
            "overall convergence flag disagrees with production exit semantics"
        )
    reason = _clean_text(
        execution.get("convergence_reason"),
        "invalid convergence reason",
        max_length=4096,
        allow_empty=True,
    )
    status = _exact_int(execution.get("convergence_status"))
    # The status value itself stays opaque (native enum or stage sentinel);
    # only its exact integer type is part of the v1 contract.
    if status is None:
        raise EvidenceError("invalid convergence status")
    if "elapsed_wall_seconds" in execution:
        _optional_nonnegative_finite(
            execution["elapsed_wall_seconds"], "execution.json.elapsed_wall_seconds"
        )
    if "convergence_status" in convergence and (
        _exact_int(convergence["convergence_status"]) is None
    ):
        raise EvidenceError("invalid convergence.json convergence status")
    if "convergence_reason" in convergence:
        _clean_text(
            convergence["convergence_reason"],
            "invalid convergence.json convergence reason",
            max_length=4096,
            allow_empty=True,
        )
    if "reference_momentum_residual" in convergence:
        reference = _finite_float(
            convergence["reference_momentum_residual"],
            "convergence.json.reference_momentum_residual",
        )
        if reference < 0:
            raise EvidenceError(
                "convergence.json.reference_momentum_residual must be non-negative"
            )
    rows = convergence.get("history")
    if not isinstance(rows, list):
        raise EvidenceError("flow history is missing")
    if (overall or flow) and not rows:
        raise EvidenceError("converged result has no final flow metrics")
    last_iteration = -1
    for index, row in enumerate(rows):
        if not isinstance(row, dict):
            raise EvidenceError(f"history[{index}] is not an object")
        iteration = _nonnegative_int(
            row.get("iteration"), f"history[{index}].iteration"
        )
        if iteration <= last_iteration or iteration > convergence["iterations"]:
            raise EvidenceError(
                "history iterations are not strictly increasing or exceed run count"
            )
        for metric, value in row.items():
            _clean_text(metric, f"history[{index}] metric name", max_length=256)
            if metric == "iteration":
                continue
            if metric == "global_nonlinear_v8":
                _validate_global_nonlinear_v8(value, index)
                continue
            if value is None or isinstance(value, bool):
                continue
            if isinstance(value, str):
                _clean_text(
                    value,
                    f"history[{index}].{metric}",
                    max_length=4096,
                    allow_empty=True,
                )
                continue
            if isinstance(value, (int, float)):
                _finite_float(value, f"history[{index}].{metric}")
            elif isinstance(value, list):
                for item in value:
                    if item is not None:
                        _finite_float(item, f"history[{index}].{metric}")
            else:
                raise EvidenceError(f"unsupported history[{index}].{metric} value")
        last_iteration = iteration
    if (overall or flow) and last_iteration != convergence["iterations"]:
        raise EvidenceError(
            "converged history does not reach its declared final iteration"
        )
    latest = rows[-1] if rows else {}
    metrics: list[MetricValue] = []
    for name, value in latest.items():
        if name == "iteration" or isinstance(value, bool):
            continue
        if isinstance(value, (float, int)):
            metrics.append((name, _finite_float(value, f"final flow metric {name}")))
    if overall and not metrics:
        raise EvidenceError("converged result has no final flow metrics")
    return ConvergenceEvidence(
        overall_converged=overall,
        flow_converged=flow,
        iterations=execution["iterations"],
        reason=reason,
        convergence_status=status,
        final_metrics=tuple(sorted(metrics)),
        flow_history_count=len(rows),
        execution_sha256=execution_hash,
        convergence_sha256=convergence_hash,
        output_directory=str(root.resolve()),
    )
