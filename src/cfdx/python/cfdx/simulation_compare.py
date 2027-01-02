"""Fail-closed comparison of physically compatible CFDX HDF5 scalar fields.

No implicit interpolation, regridding, or time/units conversion is performed.
All numerical reductions are chunked and avoid materialising full datasets.
"""

from __future__ import annotations

import hashlib
import math
import numbers
import operator
import os
import unicodedata
from dataclasses import asdict, dataclass
from pathlib import Path

import h5py
import numpy as np

from .progressive_fields import MAX_BLOCK_BYTES, _field

_MESH_DATASETS = (
    "points",
    "face_vertices",
    "face_offsets",
    "owner",
    "neighbour",
    "cell_faces",
    "cell_offsets",
)


class IncompatibleSimulations(ValueError):
    """Cannot compare without an independently verified common mesh or units."""


def _exact_text(value: object) -> str | None:
    """Exact ``str`` via the C encoder, or None for non-text/hostile input.

    A hostile ``str`` subclass could override ``strip``/``encode``/``__eq__``
    and escape validation as a raw ``RuntimeError`` (or validate one value
    and store another); normalising through ``str.encode`` first means
    every later check and the stored value use the same exact text.
    """
    if not isinstance(value, str):
        return None
    try:
        return str.encode(value, "utf-8").decode("utf-8")
    except UnicodeEncodeError:
        return None


def _is_clean(text: str) -> bool:
    return not any(
        unicodedata.category(char) in {"Cc", "Cf", "Cs"} or char in "\u2028\u2029"
        for char in text
    )


def _clean_text(value: object) -> str | None:
    """Return exact, printable, UTF-8-encodable text, or None."""
    text = _exact_text(value)
    if text is None or not text or text != text.strip() or not _is_clean(text):
        return None
    return text


def _validated_path(value: object, label: str) -> Path:
    """Return a text path, rejecting bytes/int coercion and unsafe text.

    ``os.fspath`` is resolved exactly once and a hostile ``__fspath__``
    is invalid input, not a raw ``RuntimeError`` escaping the refusal
    contract. Mirrors the remap entry points.
    """
    if not isinstance(value, (str, os.PathLike)):
        raise ValueError(f"{label} must be a non-empty text path")  # noqa: TRY004
    try:
        raw = os.fspath(value)
    except Exception:  # noqa: BLE001 - a hostile __fspath__ is invalid input
        raise ValueError(f"{label} must be a non-empty text path") from None
    text = _exact_text(raw)
    if text is None or not text.strip() or len(text) > 4096 or not _is_clean(text):
        raise ValueError(f"{label} must be a non-empty text path")
    return Path(text)


def _exact_int(value: object) -> int | None:
    if isinstance(value, bool):
        return None
    try:
        result = operator.index(value)  # type: ignore[arg-type]
    except Exception:  # noqa: BLE001 - a hostile __index__ is invalid input
        return None
    # Exact int via the C slot: a hostile int subclass cannot override it.
    return int.__int__(result)


def _finite_float(value: object) -> float | None:
    """Float value of a JSON number, or None when not float-representable."""
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        return None
    try:
        # C slots: a hostile int/float subclass cannot override conversion.
        if isinstance(value, float):
            result = float.__float__(value)
        else:
            result = float(int.__int__(value))
    except OverflowError:
        return None
    return result if math.isfinite(result) else None


def _validated_units(value: object) -> str:
    """Return a nonempty units string, rejecting non-text HDF5 attributes."""
    if isinstance(value, bytes):
        try:
            value = value.decode("utf-8")
        except UnicodeDecodeError as exc:
            raise IncompatibleSimulations(
                "field units missing or incompatible"
            ) from exc
    units = _clean_text(value)
    if units is None:
        raise IncompatibleSimulations("field units missing or incompatible")
    return units


def _validated_time(value: object) -> float | None:
    """Return a finite real scalar physical time, or None when absent."""
    if value is None:
        return None
    if isinstance(value, bool) or not isinstance(value, numbers.Real):
        raise IncompatibleSimulations("physical time must be a finite real scalar")
    try:
        # C slot for float subclasses; other Real scalars (numpy, Fraction)
        # go through float() but a hostile __float__ is invalid input.
        result = float.__float__(value) if isinstance(value, float) else float(value)
    except Exception:  # noqa: BLE001 - a hostile __float__ is invalid input
        raise IncompatibleSimulations(
            "physical time must be a finite real scalar"
        ) from None
    if not math.isfinite(result):
        raise IncompatibleSimulations("physical time must be a finite real scalar")
    return result


@dataclass
class _ScaledSumSquares:
    """Sum of squares kept at a power-of-two scale so it cannot overflow.

    ``total`` holds sum((value / 2**exponent)**2) for the largest block
    scale seen; smaller blocks are rescaled down (their contribution is
    then genuinely negligible when it underflows). Norms are only
    materialised at the end, where a truly unrepresentable norm is a
    clean incompatibility instead of an ``inf``/``nan`` report field.
    """

    total: float = 0.0
    exponent: int = 0

    def add(self, values: np.ndarray) -> None:
        peak = float(np.max(np.abs(values))) if values.size else 0.0
        if peak == 0.0:
            return
        exponent = math.frexp(peak)[1]
        scaled = np.ldexp(values, -exponent)
        block = float(np.dot(scaled, scaled))
        if self.total == 0.0:
            self.total, self.exponent = block, exponent
        elif exponent > self.exponent:
            self.total = math.ldexp(self.total, 2 * (self.exponent - exponent))
            self.total += block
            self.exponent = exponent
        else:
            self.total += math.ldexp(block, 2 * (exponent - self.exponent))

    def norm(self, count: int = 1) -> float:
        try:
            return math.ldexp(math.sqrt(self.total / count), self.exponent)
        except OverflowError:
            raise IncompatibleSimulations(
                "field difference norm overflows float64"
            ) from None

    def relative_to(self, reference: _ScaledSumSquares) -> float | None:
        if reference.total == 0.0:
            return None
        try:
            return math.ldexp(
                math.sqrt(self.total / reference.total),
                self.exponent - reference.exponent,
            )
        except OverflowError:
            raise IncompatibleSimulations(
                "relative field difference overflows float64"
            ) from None


def _mesh_sha256(h5: h5py.File) -> str:
    """Stable topology/geometry identity from actual byte content, not names."""
    digest = hashlib.sha256()
    for name in _MESH_DATASETS:
        if name not in h5:
            raise IncompatibleSimulations(f"missing mesh dataset: {name}")
        link = h5.get(name, getlink=True)
        dataset = h5[name]
        if (
            not isinstance(link, h5py.HardLink)
            or not isinstance(dataset, h5py.Dataset)
            or dataset.is_virtual
            or dataset.external
        ):
            raise IncompatibleSimulations("untrusted mesh topology")
        digest.update(name.encode("ascii"))
        digest.update(str(dataset.dtype).encode("ascii"))
        digest.update(str(tuple(dataset.shape)).encode("ascii"))
        if dataset.ndim not in (1, 2):
            raise IncompatibleSimulations("unsupported mesh topology rank")
        if (
            dataset.chunks is not None
            and math.prod(dataset.chunks) * dataset.dtype.itemsize > MAX_BLOCK_BYTES
        ):
            raise IncompatibleSimulations(
                "mesh chunk exceeds HDF5 decompression budget"
            )
        count = max(
            1,
            MAX_BLOCK_BYTES
            // max(
                1,
                dataset.dtype.itemsize
                * (dataset.shape[-1] if dataset.ndim == 2 else 1),
            ),
        )
        for start in range(0, dataset.shape[0], count):
            digest.update(np.asarray(dataset[start : start + count]).tobytes())
    return digest.hexdigest()


@dataclass(frozen=True)
class ComparisonReport:
    field: str
    units: str
    cells: int
    mesh_sha256: str
    time: float | None
    l2_difference: float
    rms_difference: float
    linf_difference: float
    relative_l2_difference: float | None
    compared_points: int
    nonfinite: int
    certificate: bool = False

    def __post_init__(self) -> None:
        # A directly constructed report must not carry hostile subclasses,
        # format/control text, negative counts or non-finite norms into
        # JSON/display consumers. Mirrors the remap reports.
        for label in ("field", "units", "mesh_sha256"):
            text = _clean_text(getattr(self, label))
            if text is None:
                raise ValueError(
                    f"comparison report {label} must be nonempty clean text"
                )
            object.__setattr__(self, label, text)
        for label, minimum in (
            ("cells", 1),
            ("compared_points", 1),
            ("nonfinite", 0),
        ):
            value = getattr(self, label)
            if isinstance(value, bool) or not isinstance(value, int):
                raise ValueError(  # noqa: TRY004
                    f"comparison report {label} must be a positive integer"
                )
            count = int.__int__(value)
            if count < minimum or count > 2**63 - 1:
                raise ValueError(
                    f"comparison report {label} must be a positive integer"
                )
            object.__setattr__(self, label, count)
        if self.time is not None:
            time = _finite_float(self.time)
            if time is None:
                raise ValueError("comparison report time must be finite")
            object.__setattr__(self, "time", time)
        for label in (
            "l2_difference",
            "rms_difference",
            "linf_difference",
            "relative_l2_difference",
        ):
            value = getattr(self, label)
            if value is None and label == "relative_l2_difference":
                continue
            number = _finite_float(value)
            if number is None or number < 0:
                raise ValueError(
                    f"comparison report {label} must be finite and nonnegative"
                )
            object.__setattr__(self, label, number)
        if not isinstance(self.certificate, bool):
            raise ValueError("comparison report certificate must be a bool")  # noqa: TRY004

    def to_dict(self):
        return asdict(self)


def compare_scalar_fields(
    left: str | Path,
    right: str | Path,
    field: str,
    *,
    block_bytes: int = MAX_BLOCK_BYTES,
) -> ComparisonReport:
    budget = _exact_int(block_bytes)
    if budget is None or not (1024 <= budget <= MAX_BLOCK_BYTES):
        raise ValueError("comparison block budget must be 1 KiB..8 MiB")
    left_path = _validated_path(left, "left")
    right_path = _validated_path(right, "right")
    # Exact text before _field/report storage: a hostile str subclass
    # must not validate one name and be stored/displayed as another.
    field_text = _exact_text(field)
    if field_text is None:
        raise IncompatibleSimulations(
            "field must be an absolute /fields/... HDF5 dataset path"
        )
    field = field_text
    with h5py.File(left_path, "r") as a, h5py.File(right_path, "r") as b:
        mesh_a = _mesh_sha256(a)
        mesh_b = _mesh_sha256(b)
        if mesh_a != mesh_b:
            raise IncompatibleSimulations(
                "mesh topology or geometry differs; conservative remapping required"
            )
        arr_a, arr_b = _field(a, field), _field(b, field)
        # These are cell fields, not arbitrary arrays with a matching name.
        # A mismatch could otherwise make an incorrect pairwise subtraction
        # look like a valid CFD comparison.
        for h5, array in ((a, arr_a), (b, arr_b)):
            cell_offsets = h5["cell_offsets"]
            if (
                cell_offsets.ndim != 1
                or cell_offsets.size < 2
                or array.size != cell_offsets.size - 1
            ):
                raise IncompatibleSimulations(
                    "cell field size does not match mesh cell_offsets"
                )
        if arr_a.shape != arr_b.shape:
            raise IncompatibleSimulations("field shapes differ")
        unit_a = _validated_units(arr_a.attrs.get("units", None))
        unit_b = _validated_units(arr_b.attrs.get("units", None))
        if unit_a != unit_b:
            raise IncompatibleSimulations("field units missing or incompatible")
        time_a = _validated_time(a.attrs.get("physical_time", None))
        time_b = _validated_time(b.attrs.get("physical_time", None))
        if (time_a is None) != (time_b is None) or (
            time_a is not None and time_a != time_b
        ):
            raise IncompatibleSimulations("physical times incompatible")
        sum_sq, reference_sq = _ScaledSumSquares(), _ScaledSumSquares()
        max_abs, nonfinite = 0.0, 0
        n = int(arr_a.size)
        count = max(1, budget // (8 * 3))
        for start in range(0, n, count):
            lhs = np.asarray(arr_a[start : start + count], dtype=np.float64)
            rhs = np.asarray(arr_b[start : start + count], dtype=np.float64)
            valid = np.isfinite(lhs) & np.isfinite(rhs)
            nonfinite += int((~valid).sum())
            if not valid.all():
                raise IncompatibleSimulations(
                    "non-finite comparison values: no trustworthy field difference"
                )
            delta = rhs - lhs
            if not np.isfinite(delta).all():
                raise IncompatibleSimulations("field difference overflows")
            sum_sq.add(delta)
            reference_sq.add(lhs)
            max_abs = max(max_abs, float(np.max(np.abs(delta))))
        return ComparisonReport(
            field,
            str(unit_a),
            n,
            mesh_a,
            float(time_a) if time_a is not None else None,
            sum_sq.norm(),
            sum_sq.norm(n),
            max_abs,
            sum_sq.relative_to(reference_sq),
            n,
            nonfinite,
        )


def _read_report(path: Path, *, max_bytes: int = 16 * 1024 * 1024) -> dict:
    """Bounded, race-checked native JSON snapshot, not a live run certificate."""
    import json
    import stat

    from .convergence_evidence import _reject_constant, _unique_object

    if path.is_symlink():
        raise IncompatibleSimulations("symbolic-link solver report is not supported")
    try:
        before = path.stat()
        if (
            not stat.S_ISREG(before.st_mode)
            or before.st_size < 8
            or before.st_size > max_bytes
        ):
            raise IncompatibleSimulations("report is missing, unsafe or oversized")
        with path.open("rb") as source:
            raw = source.read(max_bytes + 1)
        after = path.stat()
    except OSError as exc:
        raise IncompatibleSimulations(f"cannot read native report: {exc}") from exc
    if (
        len(raw) != before.st_size
        or len(raw) > max_bytes
        or (before.st_dev, before.st_ino, before.st_size, before.st_mtime_ns)
        != (after.st_dev, after.st_ino, after.st_size, after.st_mtime_ns)
    ):
        raise IncompatibleSimulations("solver report changed while reading")
    try:
        value = json.loads(
            raw, object_pairs_hook=_unique_object, parse_constant=_reject_constant
        )
    except (json.JSONDecodeError, UnicodeError, ValueError, RecursionError) as exc:
        raise IncompatibleSimulations(f"invalid native report: {exc}") from exc
    if not isinstance(value, dict):
        raise IncompatibleSimulations("native report must be an object")
    return value


def _wall_reference(obj: dict) -> tuple:
    """Validated wall-force reference identity; missing keys never match."""
    normal = _clean_text(obj.get("normal_convention"))
    definition = _clean_text(obj.get("force_definition"))
    pressure = _finite_float(obj.get("pressure_reference_pa"))
    center = obj.get("moment_center_m")
    patches = obj.get("wall_patches")
    if (
        normal is None
        or definition is None
        or pressure is None
        or not isinstance(center, list)
        or len(center) != 3
        or any(_finite_float(value) is None for value in center)
        or not isinstance(patches, list)
        or any(_clean_text(patch) is None for patch in patches)
        or len(set(patches)) != len(patches)
    ):
        raise IncompatibleSimulations("wall force reference is missing or invalid")
    return (
        normal,
        pressure,
        tuple(float(value) for value in center),
        definition,
        tuple(patches),
    )


def compare_run_reports(left_dir: str | Path, right_dir: str | Path) -> dict:
    """Compare recorded solver telemetry, and optionally dimensional wall forces.

    A comparison of telemetry is NOT a verified comparison of the same
    geometry/physics or a physical validation. Workbench never invents elapsed
    time or force coefficients absent from the native artifacts.
    """
    roots = (
        _validated_path(left_dir, "left_dir"),
        _validated_path(right_dir, "right_dir"),
    )
    reports = []
    for root in roots:
        execution = _read_report(root / "execution.json")
        convergence = _read_report(root / "convergence.json")
        iterations = _exact_int(execution.get("iterations"))
        if (
            execution.get("format") != "CFDX-EXECUTION"
            or convergence.get("format") != "CFDX-CONVERGENCE"
            or _exact_int(execution.get("schema_version")) != 1
            or _exact_int(convergence.get("schema_version")) != 1
            or not isinstance(execution.get("converged"), bool)
            or not isinstance(convergence.get("converged"), bool)
            or iterations is None
            or iterations < 0
            or _exact_int(convergence.get("iterations")) != iterations
        ):
            raise IncompatibleSimulations(
                "native solver report schemas or iteration counts disagree"
            )
        rows = convergence.get("history")
        if not isinstance(rows, list) or not rows:
            raise IncompatibleSimulations("native solver history is missing")
        previous = -1
        for row in rows:
            iteration = (
                _exact_int(row.get("iteration")) if isinstance(row, dict) else None
            )
            if iteration is None or not previous < iteration <= iterations:
                raise IncompatibleSimulations(
                    "native solver history iterations are inconsistent"
                )
            previous = iteration
        if (execution["converged"] or convergence["converged"]) and (
            previous != iterations
        ):
            raise IncompatibleSimulations(
                "converged history does not reach its declared final iteration"
            )
        reports.append((execution, rows[-1], iterations))
    fields = set(reports[0][1]) & set(reports[1][1])
    data = {}
    for name in sorted(fields):
        if name == "iteration":
            continue
        lhs = _finite_float(reports[0][1][name])
        rhs = _finite_float(reports[1][1][name])
        if lhs is None or rhs is None:
            continue
        delta = rhs - lhs
        if math.isfinite(delta):
            data[name] = {"reference": lhs, "candidate": rhs, "delta": delta}
    if not data:
        raise IncompatibleSimulations("no comparable recorded final scalar metrics")
    durations = []
    for execution, _, _ in reports:
        duration = execution.get("elapsed_wall_seconds")
        if duration is None:
            durations.append(None)  # Legacy execution.json has no measured time.
            continue
        value = _finite_float(duration)
        if value is None or value < 0:
            raise IncompatibleSimulations(
                "elapsed_wall_seconds must be nonnegative and finite"
            )
        durations.append(value)
    comparison_time = (
        {
            "reference": durations[0],
            "candidate": durations[1],
            "delta": durations[1] - durations[0],
        }
        if all(value is not None for value in durations)
        else "not_recorded_in_native_reports"
    )
    result = {
        "kind": "CFDX-TELEMETRY-COMPARISON",
        "comparison_certificate": False,
        "mesh_compatibility": "not_verified_for_report_only_comparison",
        "reference_iterations": reports[0][2],
        "candidate_iterations": reports[1][2],
        "reference_converged_as_recorded": reports[0][0]["converged"],
        "candidate_converged_as_recorded": reports[1][0]["converged"],
        "final_solver_metrics": data,
        "wall_forces": None,
        "elapsed_wall_seconds": comparison_time,
    }
    files = [root / "wall_forces.json" for root in roots]
    present = [path.is_symlink() or path.exists() for path in files]
    if any(present) and not all(present):
        # Silently dropping one side's forces would look like "no forces".
        raise IncompatibleSimulations("wall force artifact present for only one run")
    if all(present):
        a, b = (_read_report(path) for path in files)
        if any(
            obj.get("format") != "CFDX-WALL-FORCES"
            or _exact_int(obj.get("schema_version")) != 1
            or obj.get("method") != "quadratic_wls_3d"
            for obj in (a, b)
        ):
            raise IncompatibleSimulations(
                "wall force artifact uses an incompatible method"
            )
        if _wall_reference(a) != _wall_reference(b):
            raise IncompatibleSimulations("wall force reference incompatible")
        forces = {}
        for field in (
            "pressure_force_n",
            "viscous_force_n",
            "total_force_n",
            "total_moment_nm",
        ):
            vectors = []
            for obj in (a, b):
                raw = obj.get(field)
                if (
                    not isinstance(raw, list)
                    or len(raw) != 3
                    or any(_finite_float(value) is None for value in raw)
                ):
                    raise IncompatibleSimulations(f"invalid wall force vector {field}")
                vectors.append([float(value) for value in raw])
            delta = [right - left for left, right in zip(*vectors, strict=True)]
            if not all(math.isfinite(value) for value in delta):
                raise IncompatibleSimulations(
                    f"wall force difference overflows: {field}"
                )
            forces[field] = {
                "reference": vectors[0],
                "candidate": vectors[1],
                "delta": delta,
            }
        result["wall_forces"] = {
            "dimensional_only": True,
            "mesh_and_reference_area_identity": "not_verified",
            "vectors": forces,
        }
    return result
