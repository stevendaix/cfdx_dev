"""Application-level result browsing and display-object contracts."""

from __future__ import annotations

import math
import os
import unicodedata
from dataclasses import dataclass
from pathlib import Path

from ..results_series import ResultFrame, ResultSeries

# Bounds mirror the results_series/results_series_panel contracts these
# snapshots feed: field/id names are displayed (panel combo/status), so
# they get the same clean-text rules and 1024-char cap, collections the
# same 4096 cap, and iteration the native writer's UInt64 bound.
_MAX_NAME_CHARS = 1024
_MAX_TEXT_CHARS = 4096
_MAX_FIELDS = 4096
_MAX_PARAMETERS = 4096
_MAX_ITERATION = 2**64 - 1
_UNCLEAN_CATEGORIES = frozenset({"Cc", "Cf", "Cs", "Zl", "Zp"})


def _is_clean(value: str) -> bool:
    return not any(unicodedata.category(char) in _UNCLEAN_CATEGORIES for char in value)


def _require_text(value: object, label: str, max_chars: int = _MAX_NAME_CHARS) -> str:
    # Exact str: a hostile subclass overriding strip/hash crashed
    # validation and the set lookups below with a raw RuntimeError.
    if type(value) is not str or not value.strip():
        raise ValueError(f"{label} must be a non-empty string")
    if len(value) > max_chars:
        raise ValueError(f"{label} is too long")
    if not _is_clean(value):
        raise ValueError(f"{label} must be clean text")
    return value


def _require_path_text(value: object, label: str) -> str:
    """Stored path text under the same clean-text rules as Project paths.

    The facade validates before delegating, but these contracts are also
    built directly: a NUL/newline/surrogate/over-long path stored verbatim
    only failed when something later tried to open or display it. Exact
    ``str`` only, so a hostile subclass cannot crash validation itself.
    """
    if type(value) is not str or not value.strip():
        raise ValueError(f"{label} must be a non-empty string")
    if len(value) > _MAX_TEXT_CHARS:
        raise ValueError(f"{label} is too long")
    if not _is_clean(value):
        raise ValueError(f"{label} must be clean text")
    return value


def _checked_path_text(value: object, label: str) -> str:
    """Path argument (``str``/``PathLike``) as stored path text.

    ``str(directory)`` stored ``"123"`` for an int, ``"b'/tmp/x'"`` for
    bytes and the repr of an exotic PathLike; resolve ``os.fspath``
    exactly once and validate what will actually be stored instead.
    """
    if isinstance(value, (str, os.PathLike)):
        try:
            raw = os.fspath(value)
        except TypeError:
            raise ValueError(f"{label} must be a string or path") from None
    else:
        raise ValueError(f"{label} must be a string or path")  # noqa: TRY004
    return str(Path(_require_path_text(raw, label)))


def _require_fields(value: object, label: str) -> tuple[str, ...]:
    # Exact tuple/list: a hostile list subclass crashed iteration with a
    # raw RuntimeError, and an unbounded field list flooded the panel.
    if type(value) not in (tuple, list) or len(value) > _MAX_FIELDS:
        raise ValueError(f"{label} must be a tuple of field names")
    fields = tuple(_require_text(field, f"{label} entry") for field in value)
    if len(set(fields)) != len(fields):
        raise ValueError(f"{label} must not contain duplicates")
    return fields


def _require_count(value: object, label: str, maximum: int = _MAX_ITERATION) -> int:
    # Exact int: a hostile subclass crashed the comparison, and an
    # unbounded count (10**5000) crashed int->str formatting downstream.
    if type(value) is not int or value < 0 or value > maximum:
        raise ValueError(f"{label} must be a non-negative integer")
    return value


def _require_time(value: object, label: str) -> float | None:
    if value is None:
        return None
    if type(value) not in (int, float):
        raise ValueError(f"{label} must be a finite number or None")
    try:
        number = float(value)
    except OverflowError:
        raise ValueError(f"{label} must be a finite number or None") from None
    if not math.isfinite(number):
        raise ValueError(f"{label} must be a finite number or None")
    return 0.0 if number == 0 else number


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
        _require_path_text(self.path, "result frame path")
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
            _require_path_text(self.directory, "results directory")
        if type(self.frames) not in (tuple, list):
            raise ValueError("results frames must be a tuple of ResultFrameState")
        frames = tuple(self.frames)
        if any(not isinstance(frame, ResultFrameState) for frame in frames):
            raise ValueError("results frames must be a tuple of ResultFrameState")
        object.__setattr__(self, "frames", frames)
        ids = [frame.stable_id for frame in frames]
        if len(set(ids)) != len(ids):
            raise ValueError("results frames must have unique stable_id values")
        # The union feeds the panel field combo: bound it like the series
        # panel bounds its own union instead of materialising it unbounded.
        field_names = {field for frame in frames for field in frame.fields}
        if len(field_names) > _MAX_FIELDS:
            raise ValueError("results frames contain too many distinct fields")
        if self.selected_frame_id is not None:
            _require_text(self.selected_frame_id, "selected_frame_id")
            if self.selected_frame_id not in ids:
                raise ValueError("selected_frame_id does not match any result frame")
        if self.selected_field is not None:
            _require_text(self.selected_field, "selected_field")
            if self.selected_field not in field_names:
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
        _require_path_text(self.path, "result dataset path")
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
        if type(self.kind) is not str or self.kind not in _DISPLAY_KINDS:
            # No repr of the rejected value: a hostile __repr__ crashed
            # validation and a huge kind flooded the error message.
            raise ValueError("unsupported display object kind")
        _require_text(self.dataset_id, "display object dataset_id")
        if self.field is not None:
            _require_text(self.field, "display object field")
        if type(self.parameters) not in (tuple, list) or (
            len(self.parameters) > _MAX_PARAMETERS
        ):
            raise ValueError("display object parameters must be key/value pairs")
        parameters: list[tuple[str, str]] = []
        for entry in self.parameters:
            if type(entry) not in (tuple, list) or len(entry) != 2:
                raise ValueError("display object parameters must be key/value pairs")
            key, value = entry
            _require_text(key, "display object parameter name")
            if (
                type(value) is not str
                or len(value) > _MAX_TEXT_CHARS
                or not _is_clean(value)
            ):
                raise ValueError("display object parameter values must be strings")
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
        if type(data) is not dict:
            raise ValueError("display object data must be an object")
        allowed = {"stable_id", "kind", "dataset_id", "field", "parameters"}
        if set(data) - allowed:
            # Do not echo the rejected keys: they are unbounded input.
            raise ValueError("unknown display object keys")
        missing = {"stable_id", "kind", "dataset_id"} - set(data)
        if missing:
            raise ValueError(
                f"missing display object keys: {', '.join(sorted(missing))}"
            )
        raw_parameters = data.get("parameters", {})
        if type(raw_parameters) is not dict:
            raise ValueError("display object parameters must be an object")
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
    # Validate the boundary arguments before converting any frame: a
    # non-series leaked a raw AttributeError, ``str()`` stored any object
    # as the directory/frame path, and a non-text selection was silently
    # dropped or crashed on hashing, unlike every other field here.
    checked_directory = (
        None
        if directory is None
        else _checked_path_text(directory, "results directory")
    )
    for selection, label in (
        (selected_frame_id, "selected_frame_id"),
        (selected_field, "selected_field"),
    ):
        if selection is not None and type(selection) is not str:
            raise ValueError(f"{label} must be a string or None")
    raw_frames: tuple[ResultFrame, ...] = ()
    if series is not None:
        if not isinstance(series, ResultSeries):
            raise ValueError("result series must be a ResultSeries or None")
        if type(series.frames) not in (tuple, list):
            raise ValueError("result series frames must be a tuple of ResultFrame")
        if any(not isinstance(frame, ResultFrame) for frame in series.frames):
            raise ValueError("result series frames must be a tuple of ResultFrame")
        raw_frames = tuple(series.frames)
    frames = tuple(
        ResultFrameState(
            stable_id=f"result:{frame.sequence}",
            path=_checked_path_text(frame.path, "result frame path"),
            sequence=frame.sequence,
            time=frame.time,
            iteration=frame.iteration,
            complete=frame.complete,
            fields=frame.fields,
        )
        for frame in raw_frames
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
        directory=checked_directory,
        frames=frames,
        selected_frame_id=selected_frame_id,
        selected_field=selected_field,
    )
