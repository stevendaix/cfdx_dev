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
import unicodedata
from collections.abc import Mapping
from dataclasses import dataclass
from pathlib import Path

MAX_EVIDENCE_BYTES = 64 * 1024 * 1024
_MAX_READ_BYTES = 512 * 1024 * 1024
_MAX_FINAL_METRICS = 4096
_MAX_HISTORY_ROWS = 1_000_000
_MAX_HISTORY_ENTRIES = 4096
MetricValue = tuple[str, float]
Signature = tuple[int, int, int, int]


class EvidenceError(ValueError):
    """The emitted evidence is absent, stale, malformed or contradictory."""


def _exact_text(value: object) -> str | None:
    """Exact ``str`` via the C encoder, or None for non-text/hostile input.

    A hostile ``str`` subclass could override ``__len__``/``__iter__``/
    ``__hash__`` and escape validation as a raw ``RuntimeError`` (or
    validate one value and store/display another); normalising through
    ``str.encode`` first means every later check and the stored value
    use the same exact text. Mirrors cell_convergence.
    """
    if not isinstance(value, str):
        return None
    try:
        return str.encode(value, "utf-8").decode("utf-8")
    except UnicodeEncodeError:
        return None


def _is_clean(text: str, *, multiline: bool = False) -> bool:
    # Control/format/bidi/separator characters would spoof the displayed
    # reason, metric name or path. Free-text reasons keep the native
    # writer's \n\r\t escapes; names and paths allow no Cc at all.
    return not any(
        (
            unicodedata.category(char) in {"Cc", "Cf", "Cs"}
            and not (multiline and char in "\n\r\t")
        )
        or char in "\u2028\u2029"
        for char in text
    )


def _exact_sequence(value: object, max_length: int) -> tuple | None:
    """Bounded exact tuple snapshot of a list/tuple via the C slots."""
    if isinstance(value, list):
        length, getitem = list.__len__(value), list.__getitem__
    elif isinstance(value, tuple):
        length, getitem = tuple.__len__(value), tuple.__getitem__
    else:
        return None
    if length > max_length:
        return None
    return tuple(getitem(value, index) for index in range(length))


def _index(value: object) -> int | None:
    if isinstance(value, bool):
        return None
    try:
        return operator.index(value)  # type: ignore[arg-type]
    except Exception:  # noqa: BLE001 - a hostile __index__ is invalid input
        return None


def _validated_path(value: object, name: str) -> Path:
    """Resolve a path exactly once, as clean exact text.

    A hostile ``__fspath__`` previously escaped as a raw ``RuntimeError``
    (or ``TypeError`` for bytes), and blank/control/format/oversized text
    was accepted or reported through a misleading raw ``OSError`` whose
    message echoed the untrusted name. Mirrors cell_convergence.
    """
    if not isinstance(value, (str, os.PathLike)):
        raise EvidenceError(f"{name} must be a string or path")
    try:
        raw = os.fspath(value)
    except Exception:  # noqa: BLE001 - a hostile __fspath__ is invalid input
        raise EvidenceError(f"{name} must be a string or path") from None
    text = _exact_text(raw)
    if text is None or not text.strip() or len(text) > 4096 or not _is_clean(text):
        raise EvidenceError(
            f"{name} must not be blank or contain "
            "control/format characters or exceed 4096 characters"
        )
    return Path(text)


def file_signature(path: Path | str) -> Signature | None:
    """Read file identity without following symlinks or opening its contents."""
    path = _validated_path(path, "evidence path")
    try:
        info = os.lstat(path)
    except FileNotFoundError:
        return None
    except OSError as exc:
        # Never echo the untrusted path name into a displayed error.
        raise EvidenceError(
            f"cannot inspect evidence path: {exc.strerror or 'OS error'}"
        ) from exc
    if stat.S_ISLNK(info.st_mode):
        raise EvidenceError("symbolic-link evidence is not supported")
    if not stat.S_ISREG(info.st_mode):
        raise EvidenceError("evidence path is not a regular file")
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
        raise EvidenceError(
            f"cannot inspect output directory: {exc.strerror or 'OS error'}"
        ) from exc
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
            # The key is untrusted text; do not echo it into a displayed
            # error (it may carry terminal/bidi spoofing characters).
            raise EvidenceError("duplicate evidence JSON key")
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
        raise EvidenceError(
            f"cannot open {path.name} safely: {exc.strerror or 'OS error'}"
        ) from exc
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
        # Chunked read: read(max_bytes + 1) pre-allocates the budget, so
        # a huge caller budget raised MemoryError on a tiny artifact.
        chunks: list[bytes] = []
        remaining = max_bytes + 1
        while remaining > 0:
            chunk = os.read(fd, min(1024 * 1024, remaining))
            if not chunk:
                break
            chunks.append(chunk)
            remaining -= len(chunk)
        raw = b"".join(chunks)
        after = os.fstat(fd)
        after_signature = (
            int(after.st_dev),
            int(after.st_ino),
            int(after.st_size),
            int(after.st_mtime_ns),
        )
    except OSError as exc:
        raise EvidenceError(
            f"cannot read {path.name} safely: {exc.strerror or 'OS error'}"
        ) from exc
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
    if isinstance(value, bool) or not isinstance(value, int):
        raise EvidenceError(f"{key} must be a non-negative integer")
    # Exact int via the C slot: a hostile int subclass could otherwise
    # raise from __lt__, lie about its sign, and be stored as-is.
    exact = int.__int__(value)
    if exact < 0 or exact > 2**64 - 1:
        raise EvidenceError(f"{key} must be a non-negative integer")
    return exact


def _exact_int(value: object) -> int | None:
    """JSON integer exactly, rejecting bool and float lookalikes (True, 1.0)."""
    if isinstance(value, bool) or not isinstance(value, int):
        return None
    exact = int.__int__(value)
    if exact < -(2**63) or exact > 2**64 - 1:
        return None
    return exact


def _finite_float(value: object, key: str) -> float:
    """Finite float for a JSON number, rejecting unrepresentable giant ints."""
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise EvidenceError(f"{key} must be a finite number")
    try:
        # C slots: a hostile int/float subclass cannot override conversion.
        number = (
            float.__float__(value)
            if isinstance(value, float)
            else float(int.__int__(value))
        )
    except (OverflowError, ValueError) as exc:
        raise EvidenceError(f"{key} must be a finite number") from exc
    if not math.isfinite(number):
        raise EvidenceError(f"{key} must be a finite number")
    return number


def _validated_baseline(
    baseline: Mapping[str, Signature | None] | None,
) -> dict[str, Signature | None]:
    """Fail closed on a malformed pre-run baseline instead of bypassing it."""
    # Snapshot the mapping exactly once: a hostile Mapping/str/int
    # subclass could raise from __iter__/__hash__/__eq__, or lie in the
    # stale-artifact comparison and bypass the pre-run baseline.
    snapshot: dict[object, object] | None
    if isinstance(baseline, dict):
        try:
            snapshot = {
                key: dict.__getitem__(baseline, key) for key in dict.__iter__(baseline)
            }
        except Exception:  # noqa: BLE001 - hostile key hash/eq
            snapshot = None
    elif isinstance(baseline, Mapping):
        try:
            snapshot = {key: baseline[key] for key in baseline}
        except Exception:  # noqa: BLE001 - hostile mapping hooks
            snapshot = None
    else:
        snapshot = None
    try:
        keys_match = snapshot is not None and set(snapshot) == {
            "execution.json",
            "convergence.json",
        }
    except Exception:  # noqa: BLE001 - hostile key hash/eq
        keys_match = False
    if not keys_match:
        raise EvidenceError("pre-run artifact baseline is required")
    validated: dict[str, Signature | None] = {}
    for name, signature in snapshot.items():
        exact_name = _exact_text(name)
        if exact_name is None:  # pragma: no cover - set check above
            raise EvidenceError("pre-run artifact baseline is required")
        if signature is None:
            validated[exact_name] = None
            continue
        parts = _exact_sequence(signature, 4)
        exact_parts = (
            tuple(_exact_int(part) for part in parts) if parts is not None else ()
        )
        if (
            parts is None
            or len(parts) != 4
            or any(part is None for part in exact_parts)
            # Device/inode/size can never be negative; mtime_ns can (a
            # pre-1970 timestamp), so only the first three are bounded.
            or any(part < 0 for part in exact_parts[:3])  # type: ignore[operator]
        ):
            raise EvidenceError(
                f"pre-run baseline signature for {exact_name} is invalid"
            )
        validated[exact_name] = exact_parts  # type: ignore[assignment]
    return validated


def _format_check(data: dict, fmt: str, filename: str) -> None:
    if (
        _exact_text(data.get("format")) != fmt
        or _exact_int(data.get("schema_version")) != 1
    ):
        raise EvidenceError(f"unsupported {filename} format or schema_version")
    if not isinstance(data.get("converged"), bool):
        raise EvidenceError(f"{filename} must have a boolean converged field")
    _nonnegative_int(data.get("iterations"), f"{filename}.iterations")


def _clean_text(
    value: object,
    name: str,
    *,
    max_length: int,
    allow_empty: bool = False,
    multiline: bool = False,
) -> str:
    text = _exact_text(value)
    if (
        text is None
        or (not text.strip() and not allow_empty)
        or len(text) > max_length
        or not _is_clean(text, multiline=multiline)
    ):
        raise EvidenceError(f"{name} must be clean text")
    return text


def _clean_metric_name(value: object, name: str) -> str:
    # Blank or padded names would display as a different metric than the
    # one they claim to report (and collide after trimming downstream).
    text = _clean_text(value, name, max_length=256)
    if text != text.strip():
        raise EvidenceError(f"{name} must be clean text")
    return text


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
        # Store the exact validated values, never the caller's objects:
        # a hostile subclass must not validate as one value and then
        # display/export as another.
        object.__setattr__(
            self, "iterations", _nonnegative_int(self.iterations, "iterations")
        )
        object.__setattr__(
            self,
            "reason",
            _clean_text(
                self.reason,
                "reason",
                max_length=4096,
                allow_empty=True,
                multiline=True,
            ),
        )
        status = _exact_int(self.convergence_status)
        if status is None:
            raise EvidenceError("invalid convergence status")
        object.__setattr__(self, "convergence_status", status)
        entries = _exact_sequence(self.final_metrics, _MAX_FINAL_METRICS)
        if entries is None:
            raise EvidenceError("final_metrics must be a bounded sequence of pairs")
        metrics: list[MetricValue] = []
        seen: set[str] = set()
        for entry in entries:
            pair = _exact_sequence(entry, 2)
            if pair is None or len(pair) != 2:
                raise EvidenceError("final_metrics entries must be name/value pairs")
            name = _clean_metric_name(pair[0], "final metric name")
            if name in seen:
                raise EvidenceError("duplicate final metric")
            seen.add(name)
            metrics.append((name, _finite_float(pair[1], "final flow metric")))
        if (self.overall_converged or self.flow_converged) and not metrics:
            raise EvidenceError("converged result has no final flow metrics")
        object.__setattr__(self, "final_metrics", tuple(sorted(metrics)))
        object.__setattr__(
            self,
            "flow_history_count",
            _nonnegative_int(self.flow_history_count, "flow_history_count"),
        )
        if self.flow_converged and self.flow_history_count == 0:
            raise EvidenceError("flow convergence has no history evidence")
        # Loader history iterations strictly increase within
        # [0, iterations], so a larger count cannot be run evidence.
        if self.flow_history_count > self.iterations + 1:
            raise EvidenceError("flow history count exceeds iteration count")
        for name in ("execution_sha256", "convergence_sha256"):
            digest = _exact_text(getattr(self, name))
            if (
                digest is None
                or len(digest) != 64
                or any(char not in "0123456789abcdef" for char in digest)
            ):
                raise EvidenceError(f"{name} must be a lowercase hex digest")
            object.__setattr__(self, name, digest)
        object.__setattr__(
            self,
            "output_directory",
            _clean_text(self.output_directory, "output_directory", max_length=4096),
        )
        object.__setattr__(
            self, "source", _clean_text(self.source, "source", max_length=256)
        )

    def to_dict(self) -> dict[str, object]:
        # Export boundary: revalidate through the base class so a record
        # mutated past its frozen contract (NaN/duplicate metrics, ESC
        # reason) or a subclass that bypassed __post_init__ cannot be
        # exported as solver evidence.
        ConvergenceEvidence.__post_init__(self)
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
# CoupledSchurModel names emitted by the native writer (never "unknown").
_V8_SCHUR_MODELS = {"block_local", "pcd", "lsc", "bfbt", "simple", "simplec"}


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
        # Missing names are known constants; extra keys are untrusted
        # text and must not be echoed into a displayed error.
        missing = sorted(_V8_CERTIFICATE_KEYS - set(value))
        extra_count = len(set(value) - _V8_CERTIFICATE_KEYS)
        raise EvidenceError(
            f"{key} has invalid keys (missing={missing}, extra_count={extra_count})"
        )
    for name in _V8_BOOLEAN_KEYS:
        if not isinstance(value[name], bool):
            raise EvidenceError(f"{key}.{name} must be a boolean")
    algorithm = _exact_text(value["algorithm"])
    if algorithm is None or algorithm not in _V8_ALGORITHMS:
        raise EvidenceError(f"{key}.algorithm is unsupported")
    schur = value["schur"]
    if algorithm == "coupled":
        if _exact_text(schur) not in _V8_SCHUR_MODELS:
            raise EvidenceError(f"{key}.schur must name the resolved coupled method")
    elif schur is not None:
        raise EvidenceError(f"{key}.schur must be null for a non-coupled algorithm")
    for name in _V8_NUMERIC_KEYS:
        _optional_nonnegative_finite(value[name], f"{key}.{name}")
    components = value["momentum_component_relative"]
    if not isinstance(components, list) or len(components) != 3:
        raise EvidenceError(f"{key}.momentum_component_relative must have 3 entries")
    for component in components:
        _optional_nonnegative_finite(component, f"{key}.momentum_component_relative")
    # Producer coherence (certify_global_nonlinear_residual_v8 and its
    # call site): without SST, sst_transport_committed and bounded are
    # vacuously true and the SST residuals are null -- rejecting the
    # committed flag there rejected every legitimate laminar run.
    # evaluated is exactly "continuity finite or SST on"; merit is
    # non-null exactly when all_finite and then equals the max of the
    # certified residuals, so it can never understate them.
    if value["evaluated"] != (value["continuity"] is not None or value["sst"]):
        raise EvidenceError(f"{key}.evaluated disagrees with continuity/sst")
    # The native history serializer also emits a default V8 object for
    # paths that never evaluate V8. It is not a physical certificate.
    # Accept only the exact empty sentinel when bounded is false.
    if not value["evaluated"] and not value["bounded"]:
        if (
            value["algorithm"] != "simple"
            or value["schur"] is not None
            or value["sst_transport_committed"]
            or value["all_finite"]
            or value["converged"]
            or value["momentum_global_relative"] != 0
            or value["momentum_max_active_component_relative"] != 0
            or list(components) != [0, 0, 0]
            or any(
                value[field] is not None
                for field in (
                    "continuity",
                    "k",
                    "omega",
                    "eddy_viscosity_closure",
                    "merit",
                )
            )
        ):
            raise EvidenceError(f"{key} invalid unevaluated V8 sentinel")
        return
    if not value["sst"] and (
        not value["bounded"]
        or value["k"] is not None
        or value["omega"] is not None
        or value["eddy_viscosity_closure"] is not None
    ):
        raise EvidenceError(f"{key} SST fields disagree with sst=false")
    if value["all_finite"]:
        certified = [
            value["momentum_global_relative"],
            value["momentum_max_active_component_relative"],
            value["continuity"],
            *components,
        ]
        if value["sst"]:
            certified += [
                value["k"],
                value["omega"],
                value["eddy_viscosity_closure"],
            ]
        if any(number is None for number in certified) or value["merit"] is None:
            raise EvidenceError(f"{key}.all_finite requires certified residuals")
        expected_merit = max(
            float(number)
            for number in (
                value["momentum_global_relative"],
                value["momentum_max_active_component_relative"],
                value["continuity"],
                *(
                    (value["k"], value["omega"], value["eddy_viscosity_closure"])
                    if value["sst"]
                    else ()
                ),
            )
        )
        if float(value["merit"]) != expected_merit:
            raise EvidenceError(f"{key}.merit disagrees with certified residuals")
    elif value["merit"] is not None:
        raise EvidenceError(f"{key}.merit requires all_finite")
    if value["converged"] and not (
        value["evaluated"]
        and value["all_finite"]
        and value["bounded"]
        and (not value["sst"] or value["sst_transport_committed"])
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
    exact_max_bytes = _index(max_bytes)
    if exact_max_bytes is None:
        raise TypeError("max_bytes must be an integer")
    max_bytes = exact_max_bytes
    if max_bytes < 1024 or max_bytes > _MAX_READ_BYTES:
        raise ValueError("max_bytes outside supported bounds")
    exact_exit_code = _index(process_exit_code)
    if exact_exit_code is None:
        raise EvidenceError("not a recognized CFDX production-solver exit code")
    process_exit_code = exact_exit_code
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
        multiline=True,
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
            multiline=True,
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
    if not isinstance(rows, list) or len(rows) > _MAX_HISTORY_ROWS:
        raise EvidenceError("flow history is missing or exceeds the row budget")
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
        if len(row) > _MAX_HISTORY_ENTRIES:
            raise EvidenceError(f"history[{index}] exceeds the entry budget")
        for metric, value in row.items():
            # Metric names are untrusted text: validate strictly and
            # never interpolate them into a displayed error label.
            metric = _clean_metric_name(metric, f"history[{index}] metric name")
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
                    f"history[{index}] metric value",
                    max_length=4096,
                    allow_empty=True,
                    multiline=True,
                )
                continue
            if isinstance(value, (int, float)):
                _finite_float(value, f"history[{index}] metric value")
            elif isinstance(value, list):
                if len(value) > _MAX_HISTORY_ENTRIES:
                    raise EvidenceError(
                        f"history[{index}] metric value exceeds the entry budget"
                    )
                for item in value:
                    if item is not None:
                        _finite_float(item, f"history[{index}] metric value")
            else:
                raise EvidenceError(f"unsupported history[{index}] metric value")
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
            metrics.append((name, _finite_float(value, "final flow metric")))
    if (overall or flow) and not metrics:
        raise EvidenceError("converged result has no final flow metrics")
    try:
        output_directory = str(root.resolve())
    except (OSError, RuntimeError) as exc:
        raise EvidenceError("output directory cannot be resolved") from exc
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
        output_directory=output_directory,
    )
