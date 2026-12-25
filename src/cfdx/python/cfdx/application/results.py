"""Application-level result browsing and display-object contracts."""

from __future__ import annotations

import math
from dataclasses import dataclass
from pathlib import Path

from ..results_series import ResultSeries


def _require_text(value: object, label: str) -> str:
    if not isinstance(value, str) or not value.strip():
        raise ValueError(f"{label} must be a non-empty string")
    return value


def _require_fields(value: object, label: str) -> tuple[str, ...]:
    if isinstance(value, (str, bytes)) or not isinstance(value, (tuple, list)):
        raise ValueError(f"{label} must be a tuple of field names")  # noqa: TRY004 - ValueError contract
    fields = tuple(_require_text(field, f"{label} entry") for field in value)
    if len(set(fields)) != len(fields):
        raise ValueError(f"{label} must not contain duplicates")
    return fields


def _require_count(value: object, label: str) -> int:
    if isinstance(value, bool) or not isinstance(value, int) or value < 0:
        raise ValueError(f"{label} must be a non-negative integer")
    return value


def _require_time(value: object, label: str) -> float | None:
    if value is None:
        return None
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise ValueError(f"{label} must be a finite number or None")  # noqa: TRY004 - ValueError contract
    if not math.isfinite(value):
        raise ValueError(f"{label} must be a finite number or None")
    return float(value)


@dataclass(frozen=True)
class ResultFrameState:
    stable_id: str
    path: str
    sequence: int
    time: float | None
    iteration: int | None
    complete: bool
    fields: tuple[str, ...]

    def __post_init__(self) -> None:
        _require_text(self.stable_id, "result frame stable_id")
        _require_text(self.path, "result frame path")
        _require_count(self.sequence, "result frame sequence")
        object.__setattr__(self, "time", _require_time(self.time, "result frame time"))
        if self.iteration is not None:
            _require_count(self.iteration, "result frame iteration")
        if not isinstance(self.complete, bool):
            raise ValueError("result frame complete must be a boolean")  # noqa: TRY004 - ValueError contract
        object.__setattr__(
            self, "fields", _require_fields(self.fields, "result frame fields")
        )


@dataclass(frozen=True)
class ResultsState:
    directory: str | None = None
    frames: tuple[ResultFrameState, ...] = ()
    selected_frame_id: str | None = None
    selected_field: str | None = None

    def __post_init__(self) -> None:
        if self.directory is not None:
            _require_text(self.directory, "results directory")
        if isinstance(self.frames, (str, bytes)) or not isinstance(
            self.frames, (tuple, list)
        ):
            raise ValueError("results frames must be a tuple of ResultFrameState")  # noqa: TRY004 - ValueError contract
        frames = tuple(self.frames)
        if any(not isinstance(frame, ResultFrameState) for frame in frames):
            raise ValueError("results frames must be a tuple of ResultFrameState")
        object.__setattr__(self, "frames", frames)
        ids = [frame.stable_id for frame in frames]
        if len(set(ids)) != len(ids):
            raise ValueError("results frames must have unique stable_id values")
        if self.selected_frame_id is not None:
            _require_text(self.selected_frame_id, "selected_frame_id")
            if self.selected_frame_id not in ids:
                raise ValueError("selected_frame_id does not match any result frame")
        if self.selected_field is not None:
            _require_text(self.selected_field, "selected_field")
            if self.selected_field not in self.field_names:
                raise ValueError("selected_field is not available in any result frame")

    @property
    def field_names(self) -> tuple[str, ...]:
        return tuple(sorted({field for frame in self.frames for field in frame.fields}))

    @property
    def selected_frame(self) -> ResultFrameState | None:
        return next(
            (
                frame
                for frame in self.frames
                if frame.stable_id == self.selected_frame_id
            ),
            None,
        )


_DISPLAY_KINDS = frozenset(
    {"surface", "contour", "slice", "vector", "streamline", "volume", "probe"}
)


@dataclass(frozen=True)
class ResultDataset:
    """Authoritative result dataset reference, independent of any renderer."""

    stable_id: str
    frame_id: str
    path: str
    fields: tuple[str, ...]
    time: float | None = None
    iteration: int | None = None

    def __post_init__(self) -> None:
        _require_text(self.stable_id, "result dataset stable_id")
        _require_text(self.frame_id, "result dataset frame_id")
        _require_text(self.path, "result dataset path")
        object.__setattr__(
            self, "fields", _require_fields(self.fields, "result dataset fields")
        )
        object.__setattr__(
            self, "time", _require_time(self.time, "result dataset time")
        )
        if self.iteration is not None:
            _require_count(self.iteration, "result dataset iteration")

    def field_available(self, field: str) -> bool:
        return field in self.fields


@dataclass(frozen=True)
class DisplayObject:
    """Serializable presentation object referencing authoritative result data."""

    stable_id: str
    kind: str
    dataset_id: str
    field: str | None = None
    parameters: tuple[tuple[str, str], ...] = ()

    def __post_init__(self) -> None:
        _require_text(self.stable_id, "display object stable_id")
        if self.kind not in _DISPLAY_KINDS:
            raise ValueError(f"unsupported display object kind: {self.kind!r}")
        _require_text(self.dataset_id, "display object dataset_id")
        if self.field is not None:
            _require_text(self.field, "display object field")
        if isinstance(self.parameters, (str, bytes, dict)) or not isinstance(
            self.parameters, (tuple, list)
        ):
            raise ValueError("display object parameters must be key/value pairs")  # noqa: TRY004 - ValueError contract
        parameters: list[tuple[str, str]] = []
        for entry in self.parameters:
            if not isinstance(entry, (tuple, list)) or len(entry) != 2:
                raise ValueError("display object parameters must be key/value pairs")
            key, value = entry
            _require_text(key, "display object parameter name")
            if not isinstance(value, str):
                raise ValueError("display object parameter values must be strings")  # noqa: TRY004 - ValueError contract
            parameters.append((key, value))
        if len({key for key, _ in parameters}) != len(parameters):
            raise ValueError("display object parameters must not contain duplicates")
        object.__setattr__(self, "parameters", tuple(parameters))

    def parameter_map(self) -> dict[str, str]:
        return dict(self.parameters)

    def to_dict(self) -> dict[str, object]:
        return {
            "stable_id": self.stable_id,
            "kind": self.kind,
            "dataset_id": self.dataset_id,
            "field": self.field,
            "parameters": {key: value for key, value in self.parameters},
        }

    @classmethod
    def from_dict(cls, data: dict[str, object]) -> DisplayObject:
        if not isinstance(data, dict):
            raise ValueError("display object data must be an object")  # noqa: TRY004 - ValueError contract
        allowed = {"stable_id", "kind", "dataset_id", "field", "parameters"}
        unknown = set(data) - allowed
        if unknown:
            raise ValueError(
                f"unknown display object keys: {', '.join(sorted(map(str, unknown)))}"
            )
        missing = {"stable_id", "kind", "dataset_id"} - set(data)
        if missing:
            raise ValueError(
                f"missing display object keys: {', '.join(sorted(missing))}"
            )
        raw_parameters = data.get("parameters", {})
        if not isinstance(raw_parameters, dict):
            raise ValueError("display object parameters must be an object")  # noqa: TRY004 - ValueError contract
        # Values are passed through uncoerced: the constructor rejects
        # non-strings instead of silently stringifying None/numbers/lists.
        return cls(
            stable_id=data["stable_id"],  # type: ignore[arg-type]
            kind=data["kind"],  # type: ignore[arg-type]
            dataset_id=data["dataset_id"],  # type: ignore[arg-type]
            field=data.get("field"),  # type: ignore[arg-type]
            parameters=tuple(raw_parameters.items()),
        )


def build_results_state(
    series: ResultSeries | None,
    *,
    directory: str | Path | None = None,
    selected_frame_id: str | None = None,
    selected_field: str | None = None,
) -> ResultsState:
    frames = tuple(
        ResultFrameState(
            stable_id=f"result:{frame.sequence}",
            path=str(frame.path),
            sequence=frame.sequence,
            time=frame.time,
            iteration=frame.iteration,
            complete=frame.complete,
            fields=frame.fields,
        )
        for frame in (series.frames if series is not None else ())
    )
    if len({frame.stable_id for frame in frames}) != len(frames):
        raise ValueError("result series contains duplicate frame sequences")
    if selected_frame_id is None and frames:
        selected_frame_id = frames[0].stable_id
    if selected_frame_id not in {frame.stable_id for frame in frames}:
        selected_frame_id = None
    field_names = {field for frame in frames for field in frame.fields}
    if selected_field not in field_names:
        selected_field = next(iter(sorted(field_names)), None)
    return ResultsState(
        directory=str(directory) if directory is not None else None,
        frames=frames,
        selected_frame_id=selected_frame_id,
        selected_field=selected_field,
    )
