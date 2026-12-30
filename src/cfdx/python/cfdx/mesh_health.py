"""Bounded, verifiable volume-mesh health summaries, independent of Qt.

The native CFDX finite-volume skewness convention is used. Thresholds are
*user-adjustable visual alerts*, never numerical solver accept/reject gates.
Cells without an internal face are unassessed rather than silently scored 0.
"""

from __future__ import annotations

import math
import os
import unicodedata
from dataclasses import dataclass
from itertools import pairwise
from pathlib import Path

import numpy as np

from .volume_mesh_quality import VolumeSkewnessReport, analyze_cfdx_volume_skewness

_SKEW_BINS = (0.0, 0.1, 0.25, 0.5, 1.0, 2.0, math.inf)
_ANGLE_BINS = (0.0, 10.0, 30.0, 45.0, 60.0, 70.0, 80.0, 90.0, 180.0, math.inf)


@dataclass(frozen=True, slots=True)
class MetricDistribution:
    label: str
    units: str
    assessed: int
    unavailable: int
    minimum: float | None
    p50: float | None
    p95: float | None
    maximum: float | None
    alert_limit: float
    above_alert: int
    intervals: tuple[tuple[str, int], ...]

    def to_dict(self) -> dict[str, object]:
        return {
            "label": self.label,
            "units": self.units,
            "assessed": self.assessed,
            "unavailable": self.unavailable,
            "minimum": self.minimum,
            "p50": self.p50,
            "p95": self.p95,
            "maximum": self.maximum,
            "alert_limit": self.alert_limit,
            "above_alert": self.above_alert,
            "intervals": [
                {"range": interval, "count": count}
                for interval, count in self.intervals
            ],
        }


@dataclass(frozen=True, slots=True)
class MeshHealthSummary:
    cell_count: int
    internal_face_count: int
    skewness: MetricDistribution
    non_orthogonality: MetricDistribution
    worst_cells: tuple[tuple[int, float | None, float | None], ...]
    source_file: str
    file_signature: tuple[int, int, int, int]

    def to_dict(self) -> dict[str, object]:
        return {
            "format": "CFDX-MESH-HEALTH",
            "schema_version": 1,
            "source_file": self.source_file,
            "file_signature": list(self.file_signature),
            "cell_count": self.cell_count,
            "internal_face_count": self.internal_face_count,
            "skewness": self.skewness.to_dict(),
            "non_orthogonality_deg": self.non_orthogonality.to_dict(),
            "worst_cells": [
                {"cell_id": cell, "skewness": skew, "non_orthogonality_deg": angle}
                for cell, skew, angle in self.worst_cells
            ],
            "solver_mesh_acceptance": "not_evaluated",
        }


def _exact_int(value: object) -> int | None:
    if isinstance(value, bool):
        return None
    try:
        # Direct call: operator.index would launder a bool result to 1.
        result = value.__index__()  # type: ignore[union-attr]
    except Exception:  # noqa: BLE001 - a hostile __index__ is invalid input
        return None
    # The __index__ result itself must be an exact int (not a bool).
    return result if type(result) is int else None


def _validated_signature(
    file_signature: tuple[int, int, int, int],
) -> tuple[int, int, int, int]:
    # Exact container only: a subclass may lie about its length or
    # raise from iteration instead of yielding the four components.
    if type(file_signature) not in (tuple, list) or len(file_signature) != 4:
        raise ValueError("invalid source signature")
    values = tuple(_exact_int(v) for v in file_signature)
    # st_dev/st_ino/st_size are non-negative, but st_mtime_ns is negative
    # for a file timestamped before the epoch. All four are int64 stat
    # fields (same bounds as the case-file panel signature contract).
    limit = 2**63 - 1
    if (
        any(v is None for v in values)
        or any(not 0 <= v <= limit for v in values[:3])  # type: ignore[operator]
        or not -(2**63) <= values[3] <= limit  # type: ignore[operator]
    ):
        raise ValueError("invalid source signature")
    return values  # type: ignore[return-value]


def _validated_source(value: object) -> str:
    """Text path identity that survives JSON/text rendering unchanged."""
    try:
        raw = os.fspath(value) if isinstance(value, (str, os.PathLike)) else None
    except Exception:  # noqa: BLE001 - a hostile __fspath__ is invalid input
        raise ValueError("source_file must be a non-empty path") from None
    if not isinstance(raw, str):
        raise ValueError("source_file must be a non-empty path")  # noqa: TRY004
    try:
        # Normalize to an exact str through the C encoder so a hostile
        # str subclass cannot override strip/encode/iteration below.
        text = str.encode(raw, "utf-8").decode("utf-8")
    except UnicodeEncodeError:
        raise ValueError("source_file must be a non-empty path") from None
    if not text.strip() or any(
        unicodedata.category(char) in {"Cc", "Cf", "Cs"} or char in "\u2028\u2029"
        for char in text
    ):
        raise ValueError("source_file must be a non-empty path")
    return text


def _validated_limit(limit: object, name: str) -> float:
    if isinstance(limit, bool) or not isinstance(
        limit, (int, float, np.integer, np.floating)
    ):
        raise ValueError(  # noqa: TRY004
            f"{name} alert threshold must be a positive finite number"
        )
    try:
        # Bypass a hostile __float__/__int__ override on a subclass;
        # NumPy scalars keep their own exact conversion.
        if isinstance(limit, (np.integer, np.floating)):
            value = float(limit)
        elif isinstance(limit, float):
            value = float.__float__(limit)
        else:
            value = float(int.__int__(limit))  # type: ignore[arg-type]
    except Exception:  # noqa: BLE001 - hostile/overflowing limit is invalid
        raise ValueError(
            f"{name} alert threshold must be a positive finite number"
        ) from None
    if not math.isfinite(value) or value <= 0:
        raise ValueError(f"{name} alert threshold must be a positive finite number")
    return value


def _reject_coerced_values(values: object, *, name: str, depth: int = 0) -> None:
    """Reject inputs NumPy would silently read as plausible measurements.

    A bool array is caught by the dtype check, but a bool mixed into a
    list of floats is coerced to 1.0/0.0 before any dtype exists, and
    bytearray/bytes-like memoryviews are read as their octet values.
    """
    if isinstance(values, (bool, np.bool_, bytes, bytearray)) or (
        isinstance(values, memoryview) and values.format in (None, "B", "b", "c")
    ):
        raise ValueError(f"{name} must contain real numbers")
    if depth > 8:
        raise ValueError(f"{name} must contain real numbers")
    if isinstance(values, (list, tuple)):
        # Iterate the underlying storage so a subclass cannot hide a
        # coerced entry behind a hostile __iter__.
        items = (
            list.__iter__(values)
            if isinstance(values, list)
            else tuple.__iter__(values)
        )  # type: ignore[arg-type]
        for item in items:
            _reject_coerced_values(item, name=name, depth=depth + 1)
    elif isinstance(values, np.ndarray) and values.dtype.kind in "bO":
        for item in values.flat:
            _reject_coerced_values(item, name=name, depth=depth + 1)


def _metric_array(values: object, *, name: str) -> np.ndarray:
    _reject_coerced_values(values, name=name)
    try:
        data = np.asarray(values)
    except Exception:  # noqa: BLE001 - hostile __array__/ragged is invalid
        raise ValueError(f"{name} must contain real numbers") from None
    # Bool/complex/string arrays would silently coerce to plausible floats
    # (True -> 1.0, 0.5+2j -> 0.5); only real numeric measurements count.
    if data.dtype.kind not in "fiu":
        raise ValueError(f"{name} must contain real numbers")
    if data.dtype.kind == "f" and data.dtype.itemsize > 8:
        # Wider floats (longdouble) must survive the float64 summary:
        # a finite 1e4000 would become inf and 1e-4000 a silent 0.0.
        with np.errstate(over="ignore", under="ignore"):
            converted = data.astype(float)
        unrepresentable = (
            np.isfinite(data)
            & (data != 0)
            & ((converted == 0) | ~np.isfinite(converted))
        )
        if np.any(unrepresentable):
            raise ValueError(f"{name} must be representable in float64")
        return converted
    if data.dtype.kind in "iu" and np.any((data > 2**53) | (data < -(2**53))):
        # An integer metric beyond float64's exact range would be
        # summarized as a different, rounded measurement.
        raise ValueError(f"{name} must be representable in float64")
    try:
        return data.astype(float)
    except Exception:  # noqa: BLE001 - hostile array subclass is invalid
        raise ValueError(f"{name} must contain real numbers") from None


def _distribution(
    values: np.ndarray,
    *,
    name: str,
    unit: str,
    limit: float,
    bins: tuple[float, ...],
    maximum_value: float | None = None,
) -> MetricDistribution:
    limit = _validated_limit(limit, name)
    data = _metric_array(values, name=name)
    if data.ndim != 1:
        raise ValueError(f"{name} must be one-dimensional")
    # Missing values use NaN, and infinities are never legitimate measurements.
    if np.isinf(data).any():
        raise ValueError(f"{name} contains infinite values")
    valid = data[np.isfinite(data)]
    if np.any(valid < 0):
        raise ValueError(f"{name} contains negative values")
    if maximum_value is not None and np.any(valid > maximum_value):
        raise ValueError(f"{name} exceeds {maximum_value:g}")
    distribution = []
    for lower, upper in pairwise(bins):
        count = int(np.count_nonzero((valid >= lower) & (valid < upper)))
        label = f"{lower:g}–{upper:g}" if math.isfinite(upper) else f">={lower:g}"
        distribution.append((label, count))
    return MetricDistribution(
        label=name,
        units=unit,
        assessed=int(valid.size),
        unavailable=int(data.size - valid.size),
        minimum=float(np.min(valid)) if valid.size else None,
        p50=float(np.percentile(valid, 50)) if valid.size else None,
        p95=float(np.percentile(valid, 95)) if valid.size else None,
        maximum=float(np.max(valid)) if valid.size else None,
        alert_limit=float(limit),
        above_alert=int(np.count_nonzero(valid > limit)),
        intervals=tuple(distribution),
    )


def summarize_mesh_health(
    report: VolumeSkewnessReport,
    *,
    source_file: str | Path,
    file_signature: tuple[int, int, int, int],
    skewness_alert: float = 0.5,
    non_orthogonality_alert_deg: float = 70.0,
    top_n: int = 20,
) -> MeshHealthSummary:
    """Summarize only evaluated cells, preserving source identity and bounds."""
    top = _exact_int(top_n)
    if top is None or not 1 <= top <= 100:
        raise ValueError("top_n must be between 1 and 100")
    signature = _validated_signature(file_signature)
    source = _validated_source(source_file)
    try:
        face_count = _exact_int(report.internal_face_count)
        raw_scores = report.cell_skewness
        raw_angles = report.cell_non_orthogonality_deg
    except Exception:  # noqa: BLE001 - hostile report attribute is invalid
        raise ValueError("report must be a VolumeSkewnessReport") from None
    if face_count is None or not 0 <= face_count <= 2**63 - 1:
        raise ValueError("internal_face_count must be a non-negative integer")
    scores = _metric_array(raw_scores, name="cell maximum internal-face skewness")
    angles = _metric_array(
        raw_angles,
        name="cell maximum face non-orthogonality",
    )
    if scores.shape != angles.shape:
        raise ValueError("mesh metrics must share the same cell index range")
    if scores.ndim != 1 or scores.size == 0:
        raise ValueError("mesh metrics must cover at least one cell")
    skew = _distribution(
        scores,
        name="cell maximum internal-face skewness",
        unit="1",
        limit=skewness_alert,
        bins=_SKEW_BINS,
    )
    angle = _distribution(
        angles,
        name="cell maximum face non-orthogonality",
        unit="deg",
        limit=non_orthogonality_alert_deg,
        bins=_ANGLE_BINS,
        maximum_value=180.0,
    )
    evaluated = np.flatnonzero(np.isfinite(scores))
    # Stable descending order: equal scores keep ascending cell ids.
    worst_order = evaluated[np.argsort(-scores[evaluated], kind="stable")][:top]
    worst = tuple(
        (
            int(i),
            float(scores[i]),
            float(angles[i]) if math.isfinite(angles[i]) else None,
        )
        for i in worst_order
    )
    return MeshHealthSummary(
        cell_count=int(scores.size),
        internal_face_count=int(face_count),
        skewness=skew,
        non_orthogonality=angle,
        worst_cells=worst,
        source_file=source,
        file_signature=signature,
    )


def analyze_mesh_health_file(
    path: str | Path,
    *,
    expected_signature: tuple[int, int, int, int] | None = None,
    skewness_alert: float = 0.5,
    non_orthogonality_alert_deg: float = 70.0,
) -> MeshHealthSummary:
    """Run the existing guarded HDF5 loader; reject files modified mid-read."""
    source = Path(_validated_source(path))
    skewness_alert = _validated_limit(
        skewness_alert, "cell maximum internal-face skewness"
    )
    non_orthogonality_alert_deg = _validated_limit(
        non_orthogonality_alert_deg, "cell maximum face non-orthogonality"
    )
    expected = (
        _validated_signature(expected_signature)
        if expected_signature is not None
        else None
    )
    stat = source.stat()
    signature = (
        int(stat.st_dev),
        int(stat.st_ino),
        int(stat.st_size),
        int(stat.st_mtime_ns),
    )
    if expected is not None and expected != signature:
        raise RuntimeError("mesh has changed since it was inspected")
    report = analyze_cfdx_volume_skewness(
        source,
        expected_signature=signature,
        threshold=skewness_alert,
    )
    return summarize_mesh_health(
        report,
        source_file=source,
        file_signature=signature,
        skewness_alert=skewness_alert,
        non_orthogonality_alert_deg=non_orthogonality_alert_deg,
    )


def mesh_health_text(summary: MeshHealthSummary) -> str:
    """Readable, source-grounded report for the GUI and CLI."""
    lines = [
        "Volume mesh diagnostic — CFDX native finite-volume conventions",
        f"Cells: {summary.cell_count:,} | internal faces: {summary.internal_face_count:,}",
        "Alert limits are visualization choices, NOT solver quality gates.",
    ]
    for distribution in (summary.skewness, summary.non_orthogonality):
        lines.append(
            f"{distribution.label} [{distribution.units}] | assessed "
            f"{distribution.assessed:,}/{summary.cell_count:,}, "
            f"unavailable {distribution.unavailable:,}; "
            f"p95 {distribution.p95 if distribution.p95 is not None else 'n/a'}; "
            f"max {distribution.maximum if distribution.maximum is not None else 'n/a'}; "
            f"> {distribution.alert_limit:g}: {distribution.above_alert:,}"
        )
        highest_count = max((count for _, count in distribution.intervals), default=0)
        for label, count in distribution.intervals:
            bar = "█" * (round(22 * count / highest_count) if highest_count else 0)
            lines.append(f"  {label:>10} | {count:>7,} {bar}")
    lines.append("Worst assessed cells (cell ID : skewness, non-orthogonality deg):")
    lines.extend(
        f"  {cell}: {skew:.6g}, {angle if angle is not None else 'n/a'}"
        for cell, skew, angle in summary.worst_cells
    )
    lines.append("External physical/mesh qualification: NOT EVALUATED")
    return "\n".join(lines)
