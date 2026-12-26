"""Headless discovery of CFD result time series."""

from __future__ import annotations

import errno
import itertools
import math
import operator
import os
import re
import unicodedata
from dataclasses import dataclass
from pathlib import Path

_SUPPORTED = {".vtu", ".vtk", ".vtp", ".pvtu"}
_NUMBER = re.compile(
    r"(?<![A-Za-z])(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?(?![A-Za-z])"
)
_XML_SUFFIXES = frozenset({".vtu", ".vtp", ".pvtu"})
_XML_HEADER = b"<?xml"
_LEGACY_HEADER = b"# vtk DataFile Version"


def _checked_frame_path(value: object) -> Path:
    """Frame path under the union of its consumers' contracts.

    ``build_results_state`` stores clean path text (non-blank, bounded, no
    control/format/surrogate characters) and the results panel additionally
    requires a ``Path`` with a usable file name. A directly built frame
    bypassed both: an int/str/bytes path, ``Path("")`` or a newline name
    was stored verbatim and only failed far later.
    """
    if not isinstance(value, Path):
        raise ValueError("result frame path must be a Path")  # noqa: TRY004
    raw = os.fspath(value)
    if type(raw) is not str or not raw.strip() or not Path(raw).name.strip():
        raise ValueError("result frame path must be a non-empty file path")
    if len(raw) > 4096:
        raise ValueError("result frame path is too long")
    if any(unicodedata.category(char) in {"Cc", "Cf", "Cs"} for char in raw):
        raise ValueError("result frame path must be clean text")
    return Path(raw)


def _checked_count(value: object, label: str) -> int:
    if isinstance(value, bool) or not isinstance(value, int) or value < 0:
        raise ValueError(f"{label} must be a non-negative integer")
    return value


def _checked_frame_time(value: object) -> float | None:
    if value is None:
        return None
    message = "result frame time must be a finite non-negative number or None"
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise ValueError(message)  # noqa: TRY004
    try:
        number = float(value)
    except OverflowError:
        raise ValueError(message) from None
    if not math.isfinite(number) or number < 0:
        raise ValueError(message)
    return number


def _checked_frame_fields(value: object) -> tuple[str, ...]:
    if isinstance(value, (str, bytes)) or not isinstance(value, (tuple, list)):
        raise ValueError("result frame fields must be a tuple of field names")  # noqa: TRY004
    fields: list[str] = []
    for field in value:
        # Exact str, as in the application contracts: a hostile subclass
        # could crash the set lookups in field_names()/the panel.
        if (
            type(field) is not str
            or not field.strip()
            or any(unicodedata.category(char) in {"Cc", "Cs"} for char in field)
        ):
            raise ValueError("result frame fields entries must be clean field names")
        fields.append(field)
    if len(set(fields)) != len(fields):
        raise ValueError("result frame fields must not contain duplicates")
    return tuple(fields)


_TIME_SOURCES = frozenset({"metadata", "filename"})


@dataclass(frozen=True)
class ResultFrame:
    """One discovered output file.

    ``complete`` reports whether every readability check that discovery
    actually performed succeeded. Without ``inspect_fields`` that is the
    non-empty size plus the format banner, which rejects empty, truncated and
    non-VTK files but cannot judge a file whose body was cut after a valid
    header. With ``inspect_fields`` a VTK reader is additionally asked, so the
    field reflects a real parse. Discovery never guesses beyond the evidence it
    gathered; it does not treat "unverified" as "usable".
    """

    path: Path
    sequence: int
    time: float | None = None
    complete: bool = True
    fields: tuple[str, ...] = ()
    iteration: int | None = None
    time_source: str | None = None

    def __post_init__(self) -> None:
        # Direct construction enforces the same contract discovery
        # produces and the panel/build_results_state already require, so
        # an invalid frame fails here instead of far later (or, for a
        # string ``fields``, silently iterating into single characters).
        object.__setattr__(self, "path", _checked_frame_path(self.path))
        _checked_count(self.sequence, "result frame sequence")
        object.__setattr__(self, "time", _checked_frame_time(self.time))
        if not isinstance(self.complete, bool):
            raise ValueError("result frame complete must be a boolean")  # noqa: TRY004
        object.__setattr__(self, "fields", _checked_frame_fields(self.fields))
        if self.iteration is not None:
            _checked_count(self.iteration, "result frame iteration")
        if self.time_source is not None:
            if type(self.time_source) is not str or (
                self.time_source not in _TIME_SOURCES
            ):
                raise ValueError(
                    f"unsupported result frame time source: {self.time_source!r}"
                )
            if self.time is None:
                raise ValueError("result frame time source requires a time value")


@dataclass(frozen=True)
class ResultSeries:
    frames: tuple[ResultFrame, ...]

    def __post_init__(self) -> None:
        if isinstance(self.frames, (str, bytes)) or not isinstance(
            self.frames, (tuple, list)
        ):
            raise ValueError("result series frames must be a tuple of ResultFrame")  # noqa: TRY004
        frames = tuple(self.frames)
        if any(not isinstance(frame, ResultFrame) for frame in frames):
            raise ValueError("result series frames must be a tuple of ResultFrame")
        # Discovery numbers frames by position and the panel requires it;
        # a duplicate or offset sequence only failed in a consumer.
        for position, frame in enumerate(frames):
            if frame.sequence != position:
                raise ValueError("result frame sequence must match its position")
        object.__setattr__(self, "frames", frames)

    @property
    def is_transient(self) -> bool:
        return len(self.frames) > 1

    @property
    def paths(self) -> tuple[Path, ...]:
        return tuple(frame.path for frame in self.frames)

    def field_names(self) -> tuple[str, ...]:
        return tuple(sorted({field for frame in self.frames for field in frame.fields}))

    def frame(self, index: int) -> ResultFrame:
        if isinstance(index, bool):
            raise TypeError("result frame index must be an integer, not bool")
        try:
            index = operator.index(index)
        except TypeError as exc:
            raise TypeError("result frame index must be an integer") from exc
        try:
            return self.frames[index]
        except IndexError as exc:
            raise IndexError(f"result frame index out of range: {index}") from exc


def _sort_key(path: Path) -> tuple[float, int, str]:
    values = _NUMBER.findall(path.stem)
    value = float(values[-1]) if values else float("inf")
    return (value, 0, path.name)


def _metadata_scalar(field_data, names: tuple[str, ...]) -> float | None:
    """Read one non-negative finite scalar (physical time or iteration).

    Both quantities the native writer emits are non-negative, so a negative,
    boolean, textual or unrepresentable value is malformed metadata, not a
    value to trust. Such an entry is skipped like a missing one instead of
    crashing discovery or being silently converted.
    """
    for name in names:
        if name not in field_data:
            continue
        value = field_data[name]
        try:
            if hasattr(value, "reshape"):
                value = value.reshape(-1)
            if len(value) != 1:
                continue
            raw = value[0]
            if isinstance(raw, (bool, str, bytes)):
                continue
            value = float(raw)
        except (TypeError, ValueError, IndexError, OverflowError):
            continue
        if math.isfinite(value) and value >= 0:
            return value
    return None


def _dataset_is_empty(dataset) -> bool:
    """Report whether a reader produced no points and no cells.

    Missing attributes are treated as unknown rather than empty: readers that
    expose neither count cannot be judged, so the frame is not penalised.
    """
    return (
        getattr(dataset, "n_points", None) == 0
        and getattr(dataset, "n_cells", None) == 0
    )


def _has_recognised_header(path: Path) -> bool:
    """Probe the format banner every supported VTK-family file starts with.

    A size check alone reports a truncated or non-VTK file as usable, because a
    partially written output still has a non-zero length. XML-family files open
    with the XML declaration and legacy .vtk with its version banner, so the
    banner is the cheapest available structural evidence of readability.
    """
    suffix = path.suffix.lower()
    if suffix not in _XML_SUFFIXES and suffix != ".vtk":
        return True
    try:
        with path.open("rb") as handle:
            # A UTF-8 BOM may precede the XML declaration in a valid document.
            head = handle.read(64).removeprefix(b"\xef\xbb\xbf").lstrip()
    except OSError:
        return False
    if suffix in _XML_SUFFIXES:
        return head.startswith(_XML_HEADER)
    return head.startswith(_LEGACY_HEADER)


def validate_physical_time_provenance(series: ResultSeries) -> None:
    """Require every usable result frame to carry authoritative physical time.

    Filename-derived values remain available for browsing legacy output, but a
    solver-facing acceptance path must reject them because filenames are not a
    numerical time provenance contract. Incomplete frames are retained and
    flagged for display but are not usable, so they do not govern acceptance;
    a complete frame must actually carry a finite, non-negative metadata
    time, not merely claim the metadata source.
    """
    if not isinstance(series, ResultSeries):
        raise ValueError("result series must be a ResultSeries")  # noqa: TRY004
    missing = [
        frame.path.name
        for frame in series.frames
        if frame.complete
        and (
            frame.time_source != "metadata"
            or isinstance(frame.time, bool)
            or not isinstance(frame.time, (int, float))
            or not math.isfinite(frame.time)
            or frame.time < 0
        )
    ]
    if missing:
        raise ValueError(
            "authoritative physical-time metadata missing for: " + ", ".join(missing)
        )
    times = [frame.time for frame in series.frames if frame.complete]
    if any(b < a for a, b in itertools.pairwise(times)):
        raise ValueError("physical-time metadata must be monotonic")


def _checked_directory(value: object) -> Path:
    """Validate a discovery directory under the Project ValueError contract.

    ``Path("")`` is ``"."``, so an empty directory silently discovered the
    current directory; int/bytes/exotic PathLike results leaked a raw
    TypeError (which the GUI results handlers do not catch), malformed
    text reported a misleading NotADirectoryError, an over-long path a
    raw OSError, and an existing control-character directory produced
    frame paths ``build_results_state`` then rejected. Resolve
    ``os.fspath`` exactly once; exact ``str`` only, so a hostile subclass
    cannot crash validation itself. The clean-text rules mirror
    ``Project._checked_path``.
    """
    if isinstance(value, (str, os.PathLike)):
        try:
            raw = os.fspath(value)
        except TypeError:
            raise ValueError("results directory must be a string or path") from None
    else:
        raise ValueError("results directory must be a string or path")  # noqa: TRY004
    if type(raw) is not str:
        raise ValueError("results directory must be a string or path")
    if not raw.strip():
        raise ValueError("results directory must be a non-empty string path")
    if len(raw) > 4096:
        raise ValueError("results directory is too long")
    if any(unicodedata.category(char) in {"Cc", "Cf", "Cs"} for char in raw):
        raise ValueError("results directory must be clean text")
    return Path(raw)


def discover_result_series(
    directory: str | Path,
    *,
    inspect_fields: bool = False,
    require_physical_time: bool = False,
) -> ResultSeries:
    """Discover VTK-family files; preserve explicit time/iteration metadata when available."""
    # Truthy non-booleans silently enabled inspection/acceptance
    # (``inspect_fields="false"`` inspected); require real booleans.
    for flag, name in (
        (inspect_fields, "inspect_fields"),
        (require_physical_time, "require_physical_time"),
    ):
        if not isinstance(flag, bool):
            raise ValueError(f"{name} must be a boolean")  # noqa: TRY004
    directory = _checked_directory(directory)
    try:
        is_directory = directory.is_dir()
    except OSError as exc:
        # A component beyond NAME_MAX leaks ENAMETOOLONG from is_dir();
        # it names no possible directory, like a missing one.
        if exc.errno != errno.ENAMETOOLONG:
            raise
        is_directory = False
    if not is_directory:
        raise NotADirectoryError(directory)
    paths = sorted(
        (
            p
            for p in directory.iterdir()
            if p.is_file() and p.suffix.lower() in _SUPPORTED
        ),
        key=_sort_key,
    )
    frames = []
    for p in paths:
        try:
            # A results directory changes under the watcher while the solver
            # writes: a file that vanishes after listing is an incomplete
            # frame to flag, not a reason to crash the whole discovery.
            complete = p.stat().st_size > 0 and _has_recognised_header(p)
        except OSError:
            complete = False
        fields = ()
        iteration = None
        metadata_time = None
        if inspect_fields and complete:
            try:
                import pyvista as pv

                dataset = pv.read(p)
                # pyvista does not raise on a structurally broken file: the VTK
                # reader logs, warns and hands back an empty dataset. An empty
                # dataset is therefore the only usable unreadability signal.
                if _dataset_is_empty(dataset):
                    complete = False
                fields = tuple(
                    sorted(
                        set(dataset.point_data.keys()) | set(dataset.cell_data.keys())
                    )
                )
                iteration_value = _metadata_scalar(
                    dataset.field_data, ("iteration", "Iteration", "step", "Step")
                )
                metadata_time = _metadata_scalar(
                    dataset.field_data,
                    (
                        "physical_time",
                        "PhysicalTime",
                        "time",
                        "Time",
                        "timeValue",
                        "TIME",
                    ),
                )
                iteration = (
                    int(iteration_value)
                    if iteration_value is not None
                    and iteration_value.is_integer()
                    # The native writer emits a std::size_t iteration.
                    and iteration_value < 2**64
                    else None
                )
            except (
                ImportError,
                OSError,
                RuntimeError,
                ValueError,
                TypeError,
                AttributeError,
                KeyError,
                OverflowError,
            ):
                complete = False
        filename_time = _sort_key(p)[0]
        if filename_time == float("inf"):
            filename_time = None
        frame_time = metadata_time if metadata_time is not None else filename_time
        time_source = (
            "metadata"
            if metadata_time is not None
            else ("filename" if filename_time is not None else None)
        )
        frames.append(
            ResultFrame(
                p, len(frames), frame_time, complete, fields, iteration, time_source
            )
        )
    series = ResultSeries(tuple(frames))
    if require_physical_time:
        validate_physical_time_provenance(series)
    return series
