"""Strict reader for opt-in per-cell CFDX solver diagnostics.

Records describe a bounded union of cell hotspots, NOT the full residual field.
The 'nondecrease_streak' is computed on the same cell at *every accepted*
nonlinear iteration, never from a sequence of different worst-cell IDs.
None of these diagnostics is a convergence or independent V&V certificate.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import operator
import os
import stat
import unicodedata
from dataclasses import dataclass
from pathlib import Path

MAX_TRACE_BYTES = 32 * 1024 * 1024
MAX_CELLS_PER_FRAME = 192  # 3 diagnostic top-K collections, each K <= 64


class CellConvergenceError(ValueError):
    """Malformed, oversized, stale or incompatible trace."""


def _exact_text(value: object) -> str | None:
    """Exact ``str`` via the C encoder, or None for non-text/hostile input.

    A hostile ``str`` subclass could override ``__hash__``/``__eq__``/
    ``__iter__`` and escape validation as a raw ``RuntimeError`` (or
    validate one value and store/display another); normalising through
    ``str.encode`` first means every later check and the stored value
    use the same exact text. Mirrors progressive_fields.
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


def _exact_sequence(value: object, max_length: int) -> tuple | None:
    """Bounded exact tuple snapshot of a list/tuple via the C slots.

    A hostile list/tuple subclass could override ``__len__``/``__iter__``
    and raise (or diverge) during validation; reading through the base
    class slots snapshots the real items exactly once.
    """
    if isinstance(value, list):
        length, getitem = list.__len__(value), list.__getitem__
    elif isinstance(value, tuple):
        length, getitem = tuple.__len__(value), tuple.__getitem__
    else:
        return None
    if length > max_length:
        return None
    return tuple(getitem(value, index) for index in range(length))


def cell_trace_metric_name(metric: str) -> str:
    """Human-readable scalar name used by the UI and exports."""
    names = {
        "momentum": "Momentum / RHS",
        "mass": "|mass defect|",
        "persistence": "Non-decrease streak",
    }
    exact = _exact_text(metric)
    if exact is None or exact not in names:
        raise ValueError("metric must be momentum, mass, or persistence")
    return names[exact]


def sampled_cell_scalar_map(
    trace: CellTrace, frame: CellFrame, metric: str = "momentum"
) -> tuple[str, tuple[float, ...]]:
    """Build a sparse per-cell scalar map from a sampled frame.

    Cells not present in the bounded top-K snapshot are returned as NaN, so
    callers can render them in a neutral color instead of inventing a value.
    """
    title = cell_trace_metric_name(metric)
    metric = _exact_text(metric)  # type: ignore[assignment]
    # Exact records only: a subclass could skip __post_init__ validation
    # entirely and carry garbage metrics into the overlay.
    if type(trace) is not CellTrace or type(frame) is not CellFrame:
        raise ValueError("scalar map requires a CellTrace and a CellFrame")
    n_cells = _index(trace.n_cells)
    if n_cells is None or not 1 <= n_cells <= 5_000_000:
        raise ValueError("trace cell count must be a positive integer")
    assessed = _index(frame.assessed)
    nonfinite = _index(frame.nonfinite)
    if assessed is None or nonfinite is None or assessed + nonfinite != n_cells:
        raise ValueError("frame cell counts disagree with the trace mesh")
    values = [math.nan] * n_cells
    field = {
        "momentum": "momentum_scaled",
        "mass": "mass_imbalance_abs",
        "persistence": "nondecrease_streak",
    }[metric]
    cells = _exact_sequence(frame.cells, MAX_CELLS_PER_FRAME)
    if cells is None:
        raise ValueError("frame cells exceed the bounded top-K budget")
    seen: set[int] = set()
    for raw_cell in cells:
        # Revalidated exact copy: a sample mutated after construction (or
        # a fake object) must not render, and a negative ID would silently
        # wrap onto the last cell, attributing the hotspot to the wrong
        # cell in the overlay.
        cell = _revalidated_sample(raw_cell)
        if cell.cell_id >= n_cells or cell.cell_id in seen:
            raise ValueError("frame cell ID duplicate or outside the trace mesh")
        seen.add(cell.cell_id)
        values[cell.cell_id] = float(getattr(cell, field))
    return title, tuple(values)


def _index(value: object) -> int | None:
    if isinstance(value, bool):
        return None
    try:
        return operator.index(value)  # type: ignore[arg-type]
    except Exception:  # noqa: BLE001 - a hostile __index__ is invalid input
        return None


def _unique_pairs(pairs: list[tuple[str, object]]) -> dict[str, object]:
    result: dict[str, object] = {}
    for key, value in pairs:
        if key in result:
            # Never echo the key: it is untrusted trace text and could
            # carry terminal escapes into the CLI/panel error display.
            raise CellConvergenceError("duplicate trace JSON key")
        result[key] = value
    return result


def _nonfinite(value: str) -> object:
    raise CellConvergenceError(f"non-finite JSON numeric value: {value}")


def _integer(value: object, name: str, *, min_value: int = 0) -> int:
    if isinstance(value, bool) or not isinstance(value, int):
        raise CellConvergenceError(f"{name} must be an integer >= {min_value}")
    # Exact int via the C slot: a hostile int subclass could otherwise
    # raise from __lt__/__gt__ or lie about its bounds and be stored.
    exact = int.__int__(value)
    if exact < min_value or exact > 2**64 - 1:
        raise CellConvergenceError(f"{name} must be an integer >= {min_value}")
    return exact


def _number(value: object, name: str, *, nonnegative: bool = True) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise CellConvergenceError(f"{name} must be numeric")
    try:
        # C slots: a hostile int/float subclass cannot override conversion.
        result = (
            float.__float__(value)
            if isinstance(value, float)
            else float(int.__int__(value))
        )
    except OverflowError as exc:
        # A JSON integer with hundreds of digits is numeric in form but not
        # representable; report it like any other malformed trace value.
        raise CellConvergenceError(f"{name} must be finite") from exc
    if not math.isfinite(result) or (nonnegative and result < 0):
        raise CellConvergenceError(
            f"{name} must be finite{' and nonnegative' if nonnegative else ''}"
        )
    return result


def _triple(
    value: object, name: str, *, nonnegative: bool = False
) -> tuple[float, float, float]:
    parts = _exact_sequence(value, 3) if isinstance(value, list) else None
    if parts is None or len(parts) != 3:
        raise CellConvergenceError(f"{name} must contain three components")
    return tuple(_number(part, name, nonnegative=nonnegative) for part in parts)  # type: ignore[return-value]


def _validated_triple(
    value: object, name: str, *, nonnegative: bool = False, positive: bool = False
) -> tuple[float, float, float]:
    """Triple for direct dataclass construction (list or tuple, no coercion)."""
    parts = _exact_sequence(value, 3)
    if parts is None or len(parts) != 3:
        raise CellConvergenceError(f"{name} must contain three components")
    result = tuple(
        _number(part, name, nonnegative=nonnegative or positive) for part in parts
    )
    if positive and any(part <= 0 for part in result):
        raise CellConvergenceError(f"{name} components must be positive")
    return result  # type: ignore[return-value]


def _validated_text(value: object, name: str, *, max_length: int = 4096) -> str:
    # Exact clean text: control/format/bidi/separator characters would
    # spoof the displayed source path; blank text names no source.
    text = _exact_text(value)
    if (
        text is None
        or not text.strip()
        or len(text) > max_length
        or not _is_clean(text)
    ):
        raise CellConvergenceError(f"{name} must be clean non-empty text")
    return text


@dataclass(frozen=True, slots=True)
class CellSample:
    cell_id: int
    center: tuple[float, float, float]
    momentum_abs: tuple[float, float, float]
    momentum_scaled: float
    mass_imbalance_abs: float
    nondecrease_streak: int

    def __post_init__(self) -> None:
        # Direct construction must obey the same contract as the trace
        # reader: a NaN/negative hotspot would otherwise rank first, render
        # as a real scalar, or be exported as if it were solver evidence.
        object.__setattr__(self, "cell_id", _integer(self.cell_id, "cell_id"))
        if self.cell_id >= 5_000_000:
            # The recorder caps n_cells at 5,000,000, so no real mesh can
            # contain this cell.
            raise CellConvergenceError("cell_id outside the native mesh cap")
        object.__setattr__(self, "center", _validated_triple(self.center, "center"))
        object.__setattr__(
            self,
            "momentum_abs",
            _validated_triple(self.momentum_abs, "momentum_abs", nonnegative=True),
        )
        object.__setattr__(
            self, "momentum_scaled", _number(self.momentum_scaled, "momentum_scaled")
        )
        object.__setattr__(
            self,
            "mass_imbalance_abs",
            _number(self.mass_imbalance_abs, "mass_imbalance_abs"),
        )
        object.__setattr__(
            self,
            "nondecrease_streak",
            _integer(self.nondecrease_streak, "nondecrease_streak"),
        )
        if self.nondecrease_streak > 65535:
            raise CellConvergenceError(
                "nondecrease_streak exceeds the recorder uint16 cap"
            )

    @property
    def stagnant(self) -> bool:
        streak = _index(self.nondecrease_streak)
        if streak is None or not 0 <= streak <= 65535:
            raise CellConvergenceError(
                "nondecrease_streak exceeds the recorder uint16 cap"
            )
        return streak >= 3

    def to_dict(self) -> dict[str, object]:
        # Emit only a revalidated exact copy: fields mutated after
        # construction must not be exported as solver evidence.
        cell = _revalidated_sample(self)
        return {
            "cell_id": cell.cell_id,
            "center": list(cell.center),
            "momentum_abs": list(cell.momentum_abs),
            "momentum_scaled": cell.momentum_scaled,
            "mass_imbalance_abs": cell.mass_imbalance_abs,
            "nondecrease_streak": cell.nondecrease_streak,
            "classification": "nondecreasing_3+"
            if cell.stagnant
            else "not_established",
        }


@dataclass(frozen=True, slots=True)
class CellFrame:
    iteration: int
    assessed: int
    nonfinite: int
    momentum_above_reference: int
    persistent_momentum_cells: int
    operator_comparable: bool
    rhs_scale: tuple[float, float, float]
    cells: tuple[CellSample, ...]

    def __post_init__(self) -> None:
        object.__setattr__(
            self,
            "iteration",
            _integer(self.iteration, "frame.iteration", min_value=1),
        )
        for name in (
            "assessed",
            "nonfinite",
            "momentum_above_reference",
            "persistent_momentum_cells",
        ):
            object.__setattr__(
                self, name, _integer(getattr(self, name), f"frame.{name}")
            )
        if (
            self.momentum_above_reference > self.assessed
            or self.persistent_momentum_cells > self.momentum_above_reference
            # The recorder caps n_cells at 5,000,000 and assessed +
            # nonfinite is exactly n_cells, so no real frame exceeds it.
            or self.assessed + self.nonfinite > 5_000_000
        ):
            raise CellConvergenceError("invalid frame cell counts")
        if not isinstance(self.operator_comparable, bool):
            raise CellConvergenceError("operator comparability flag must be boolean")
        if self.persistent_momentum_cells and (
            not self.operator_comparable or self.iteration < 4
        ):
            raise CellConvergenceError(
                "persistent cells disagree with operator comparability or iteration"
            )
        object.__setattr__(
            self,
            "rhs_scale",
            _validated_triple(self.rhs_scale, "rhs_scale", positive=True),
        )
        raw_cells = _exact_sequence(self.cells, MAX_CELLS_PER_FRAME)
        if raw_cells is None:
            raise CellConvergenceError("frame cells exceed the bounded top-K budget")
        # Store only revalidated exact copies: a subclass could skip
        # __post_init__, and a sample mutated after construction must not
        # enter a frame as if it were solver evidence.
        cells = tuple(_revalidated_sample(cell) for cell in raw_cells)
        seen: set[int] = set()
        for cell in cells:
            if cell.cell_id in seen:
                raise CellConvergenceError("duplicate cell ID in frame")
            seen.add(cell.cell_id)
            if cell.nondecrease_streak > self.iteration - 1 or (
                cell.nondecrease_streak and not self.operator_comparable
            ):
                raise CellConvergenceError(
                    "persistence cannot exceed accepted transitions"
                )
        if sum(cell.stagnant for cell in cells) > self.persistent_momentum_cells:
            raise CellConvergenceError(
                "sampled persistent cells exceed the frame count"
            )
        object.__setattr__(self, "cells", cells)

    def ranked(self, by: str = "momentum", limit: int = 30) -> tuple[CellSample, ...]:
        cell_trace_metric_name(by)
        by = _exact_text(by)  # type: ignore[assignment]
        limit = _index(limit)  # type: ignore[assignment]
        if limit is None or not 1 <= limit <= 192:
            raise ValueError("limit must be within 1..192")
        raw_cells = _exact_sequence(self.cells, MAX_CELLS_PER_FRAME)
        if raw_cells is None:
            raise ValueError("frame cells exceed the bounded top-K budget")
        scored: list[tuple[tuple, CellSample]] = []
        seen: set[int] = set()
        for raw_cell in raw_cells:
            # A sample mutated after construction (or a fake object) must
            # not rank: NaN scores would sort arbitrarily, an unbounded
            # streak would rank first, and duplicate IDs would export the
            # same cell twice. Revalidated exact copies carry only exact
            # finite metrics, so sorting cannot re-enter hostile subclass
            # comparisons.
            cell = _revalidated_sample(raw_cell)
            if cell.cell_id in seen:
                raise ValueError("duplicate cell ID in frame")
            seen.add(cell.cell_id)
            if by == "momentum":
                key = (cell.momentum_scaled, cell.nondecrease_streak)
            elif by == "mass":
                key = (cell.mass_imbalance_abs, cell.momentum_scaled)
            else:
                key = (cell.nondecrease_streak, cell.momentum_scaled)
            scored.append((key, cell))
        scored.sort(key=lambda item: item[0], reverse=True)
        return tuple(cell for _key, cell in scored[:limit])


@dataclass(frozen=True, slots=True)
class CellTrace:
    mesh_source: str
    n_cells: int
    n_faces: int
    every: int
    top_k: int
    frames: tuple[CellFrame, ...]
    complete: bool
    accepted_iterations: int | None
    sha256: str  # integrity of bytes read, NOT a solver/mesh certification
    file_path: str

    def __post_init__(self) -> None:
        object.__setattr__(
            self, "mesh_source", _validated_text(self.mesh_source, "mesh_source")
        )
        for name in ("n_cells", "n_faces", "every", "top_k"):
            object.__setattr__(
                self, name, _integer(getattr(self, name), name, min_value=1)
            )
        if self.n_cells > 5_000_000 or self.top_k > 64 or self.every > 100_000:
            raise CellConvergenceError("diagnostic exceeds native recorder limits")
        raw_frames = _exact_sequence(self.frames, 100_000)
        if raw_frames is None:
            raise CellConvergenceError("trace frames exceed the frame budget")
        # Store only revalidated exact copies, as for frame cells: a
        # subclass could skip __post_init__, and fields mutated after
        # construction must not enter a trace unchecked.
        frames = tuple(_revalidated_frame(frame) for frame in raw_frames)
        previous_iteration = 0
        fixed_rhs_scale: tuple[float, float, float] | None = None
        for frame in frames:
            if frame.iteration <= previous_iteration:
                raise CellConvergenceError("frame iterations must increase strictly")
            previous_iteration = frame.iteration
            if frame.assessed + frame.nonfinite != self.n_cells:
                raise CellConvergenceError("invalid frame cell counts")
            if len(frame.cells) > min(self.n_cells, frame.assessed, 3 * self.top_k):
                raise CellConvergenceError(
                    "trace frame exceeds bounded top-K collection"
                )
            if any(cell.cell_id >= self.n_cells for cell in frame.cells):
                raise CellConvergenceError("cell ID outside the trace mesh")
            if fixed_rhs_scale is None:
                fixed_rhs_scale = frame.rhs_scale
            elif frame.rhs_scale != fixed_rhs_scale:
                raise CellConvergenceError("RHS scale changed between frames")
        object.__setattr__(self, "frames", frames)
        if not isinstance(self.complete, bool):
            raise CellConvergenceError("trace complete flag must be boolean")
        if self.complete:
            object.__setattr__(
                self,
                "accepted_iterations",
                _integer(self.accepted_iterations, "accepted_iterations"),
            )
            if (
                self.accepted_iterations < previous_iteration
                or (self.accepted_iterations > 0 and not frames)
                or (self.accepted_iterations == 0 and frames)
            ):
                raise CellConvergenceError(
                    "end marker disagrees with sampled accepted iterations"
                )
        elif self.accepted_iterations is not None:
            raise CellConvergenceError(
                "an incomplete trace has no accepted iteration count"
            )
        digest = _exact_text(self.sha256)
        if (
            digest is None
            or len(digest) != 64
            or any(char not in "0123456789abcdef" for char in digest)
        ):
            raise CellConvergenceError("trace sha256 must be a lowercase hex digest")
        object.__setattr__(self, "sha256", digest)
        object.__setattr__(
            self, "file_path", _validated_text(self.file_path, "file_path")
        )

    @property
    def latest(self) -> CellFrame | None:
        frames = _exact_sequence(self.frames, 100_000)
        if frames is None:
            raise CellConvergenceError("trace frames exceed the frame budget")
        if not frames:
            return None
        return _revalidated_frame(frames[-1])

    def observed_history(self, cell_id: int) -> tuple[tuple[int, CellSample], ...]:
        """Only recorded top-K snapshots, NOT every accepted cell state.

        The solver itself maintains per-cell streaks on *all* accepted steps.
        Missing snapshots are unknown, never interpolated or assigned zero.
        """
        cell_id = _index(cell_id)  # type: ignore[assignment]
        n_cells = _index(self.n_cells)
        if cell_id is None or n_cells is None or not 0 <= cell_id < n_cells:
            raise ValueError("cell ID outside the originating mesh")
        frames = _exact_sequence(self.frames, 100_000)
        if frames is None:
            raise ValueError("trace frames exceed the frame budget")
        history: list[tuple[int, CellSample]] = []
        for frame in frames:
            if type(frame) is not CellFrame:
                raise ValueError("trace frames must be CellFrame records")
            iteration = _index(frame.iteration)
            if iteration is None or not 1 <= iteration <= 2**64 - 1:
                raise ValueError("frame iteration must be a positive integer")
            cells = _exact_sequence(frame.cells, MAX_CELLS_PER_FRAME)
            if cells is None:
                raise ValueError("frame cells exceed the bounded top-K budget")
            for sample in cells:
                if type(sample) is not CellSample:
                    raise ValueError("frame cells must be CellSample records")
                if _index(sample.cell_id) == cell_id:
                    history.append((iteration, _revalidated_sample(sample)))
        return tuple(history)

    def to_dict(self) -> dict[str, object]:
        # Emit only revalidated exact values: fields mutated after
        # construction must not be exported as solver evidence.
        mesh_source = _validated_text(self.mesh_source, "mesh_source")
        n_cells = _integer(self.n_cells, "n_cells", min_value=1)
        n_faces = _integer(self.n_faces, "n_faces", min_value=1)
        every = _integer(self.every, "every", min_value=1)
        if n_cells > 5_000_000 or every > 100_000:
            raise CellConvergenceError("diagnostic exceeds native recorder limits")
        frames = _exact_sequence(self.frames, 100_000)
        if frames is None:
            raise CellConvergenceError("trace frames exceed the frame budget")
        if not isinstance(self.complete, bool):
            raise CellConvergenceError("trace complete flag must be boolean")
        accepted = (
            _integer(self.accepted_iterations, "accepted_iterations")
            if self.complete
            else None
        )
        if not self.complete and self.accepted_iterations is not None:
            raise CellConvergenceError(
                "an incomplete trace has no accepted iteration count"
            )
        digest = _exact_text(self.sha256)
        if (
            digest is None
            or len(digest) != 64
            or any(char not in "0123456789abcdef" for char in digest)
        ):
            raise CellConvergenceError("trace sha256 must be a lowercase hex digest")
        frame = self.latest
        return {
            "format": "CFDX-CELL-CONVERGENCE",
            "schema_version": 1,
            "mesh_source": mesh_source,
            "n_cells": n_cells,
            "n_faces": n_faces,
            "every": every,
            "snapshots": len(frames),
            "complete": self.complete,
            "accepted_iterations": accepted,
            "last_iteration": frame.iteration if frame else None,
            "last_assessed": frame.assessed if frame else None,
            "last_nonfinite": frame.nonfinite if frame else None,
            "last_persistent_cells": frame.persistent_momentum_cells if frame else None,
            "latest_hotspots": [cell.to_dict() for cell in frame.ranked(limit=25)]
            if frame
            else [],
            "trace_sha256": digest,
            "solver_convergence_certificate": False,
            "spatial_coverage": "bounded top-K snapshots; full-cell persistence counters computed within solver",
        }


def _revalidated_sample(cell: object) -> CellSample:
    """Exact CellSample copy, or a clean error for any other record.

    A subclass could skip ``__post_init__`` and a frozen record can still
    be mutated via ``object.__setattr__``; consumers therefore never trust
    a sample they did not just revalidate.
    """
    if type(cell) is not CellSample:
        raise CellConvergenceError("frame cells must be CellSample records")
    return CellSample(
        cell.cell_id,
        cell.center,
        cell.momentum_abs,
        cell.momentum_scaled,
        cell.mass_imbalance_abs,
        cell.nondecrease_streak,
    )


def _revalidated_frame(frame: object) -> CellFrame:
    """Exact CellFrame copy; see ``_revalidated_sample``."""
    if type(frame) is not CellFrame:
        raise CellConvergenceError("trace frames must be CellFrame records")
    return CellFrame(
        frame.iteration,
        frame.assessed,
        frame.nonfinite,
        frame.momentum_above_reference,
        frame.persistent_momentum_cells,
        frame.operator_comparable,
        frame.rhs_scale,
        frame.cells,
    )


def _validated_path(path: str | Path) -> str:
    """Resolve a trace path exactly once, as clean exact text.

    A hostile ``__fspath__`` previously escaped as a raw ``RuntimeError``
    (or ``TypeError`` for bytes), a NUL as a raw ``ValueError`` from
    ``os.open``, and blank/control/format/oversized text as a misleading
    raw ``OSError``. Mirrors volume_partitions.
    """
    if not isinstance(path, (str, os.PathLike)):
        raise CellConvergenceError("trace path must be a string or path")
    try:
        raw = os.fspath(path)
    except Exception:  # noqa: BLE001 - a hostile __fspath__ is invalid input
        raise CellConvergenceError("trace path must be a string or path") from None
    text = _exact_text(raw)
    if text is None or not text.strip() or len(text) > 4096 or not _is_clean(text):
        raise CellConvergenceError(
            "trace path must not be blank or contain "
            "control/format characters or exceed 4096 characters"
        )
    return text


def _read_bounded_file(path: Path, max_bytes: int) -> bytes:
    if isinstance(max_bytes, bool) or not isinstance(max_bytes, int):
        raise ValueError(  # noqa: TRY004
            "trace read budget outside supported bounds"
        )
    max_bytes = int.__int__(max_bytes)
    if max_bytes < 1024 or max_bytes > 512 * 1024 * 1024:
        raise ValueError("trace read budget outside supported bounds")
    # No symlink or special-file reads: a FIFO could hang the GUI forever.
    flags = os.O_RDONLY | getattr(os, "O_NOFOLLOW", 0) | getattr(os, "O_NONBLOCK", 0)
    try:
        fd = os.open(path, flags)
    except OSError as exc:
        raise CellConvergenceError(f"cannot open trace safely: {exc}") from exc
    try:
        before = os.fstat(fd)
        if not stat.S_ISREG(before.st_mode) or before.st_size > max_bytes:
            raise CellConvergenceError(
                "trace is not a regular file or exceeds the read budget"
            )
        with os.fdopen(fd, "rb", closefd=False) as stream:
            data = stream.read(max_bytes + 1)
        after = os.fstat(fd)
        if len(data) > max_bytes or not stat.S_ISREG(after.st_mode):
            raise CellConvergenceError("trace exceeds the byte budget")
        if (before.st_dev, before.st_ino, before.st_size, before.st_mtime_ns) != (
            after.st_dev,
            after.st_ino,
            after.st_size,
            after.st_mtime_ns,
        ):
            raise CellConvergenceError("trace changed during the bounded read; retry")
        if len(data) != before.st_size:
            raise CellConvergenceError("trace changed or was truncated during read")
        return data
    finally:
        os.close(fd)


def read_cell_trace(path: str | Path, *, max_bytes: int = MAX_TRACE_BYTES) -> CellTrace:
    """Read live JSONL or finished output. Ignore *only* a trailing partial line."""
    source = Path(_validated_path(path))
    raw = _read_bounded_file(source, max_bytes)
    if not raw:
        raise CellConvergenceError("empty diagnostic stream")
    lines = raw.split(b"\n")
    # A producer may still be writing the last record. Such a record has NOT
    # been committed to JSONL; never interpret it as a valid frame.
    lines.pop()  # empty final terminator, or incomplete record while writing
    if not lines:
        raise CellConvergenceError("diagnostic header not committed")

    def parse(row: bytes, number: int) -> dict:
        if len(row) > 128 * 1024:
            raise CellConvergenceError(f"trace line {number} exceeds 128 KiB")
        try:
            value = json.loads(
                row.decode("utf-8"),
                object_pairs_hook=_unique_pairs,
                parse_constant=_nonfinite,
            )
        except CellConvergenceError:
            raise
        except (UnicodeError, ValueError) as exc:
            # ValueError also covers the int-max-str-digits guard json hits
            # on absurd integer literals, not just JSONDecodeError.
            raise CellConvergenceError(f"invalid trace line {number}: {exc}") from exc
        if not isinstance(value, dict):
            raise CellConvergenceError(f"trace line {number} must be an object")
        return value

    header = parse(lines[0], 1)
    schema_version = header.get("schema_version")
    if (
        header.get("kind") != "header"
        or header.get("format") != "CFDX-CELL-CONVERGENCE"
        # Exact integer: True and 1.0 both compare equal to 1 in Python.
        or isinstance(schema_version, bool)
        or not isinstance(schema_version, int)
        or schema_version != 1
    ):
        raise CellConvergenceError("not a supported CFDX cell convergence trace")
    try:
        mesh_source = _validated_text(header.get("mesh_source"), "mesh_source")
    except CellConvergenceError:
        raise CellConvergenceError("missing or invalid mesh source") from None
    n_cells = _integer(header.get("n_cells"), "n_cells", min_value=1)
    n_faces = _integer(header.get("n_faces"), "n_faces", min_value=1)
    every = _integer(header.get("every"), "every", min_value=1)
    top_k = _integer(header.get("top_k"), "top_k", min_value=1)
    if n_cells > 5_000_000 or top_k > 64 or every > 100_000:
        raise CellConvergenceError("diagnostic exceeds native recorder limits")
    # The native recorder always writes its reference tolerance; the frame
    # counts below are only meaningful against it, so a missing or malformed
    # value is a malformed trace, not a default to invent.
    reference_tolerance = _number(
        header.get("reference_relative_tolerance"), "reference_relative_tolerance"
    )
    if reference_tolerance <= 0:
        raise CellConvergenceError("reference_relative_tolerance must be positive")
    if header.get("convergence_certificate", False) is not False:
        raise CellConvergenceError(
            "cell trace must not claim a convergence certificate"
        )
    frames: list[CellFrame] = []
    fixed_rhs_scale: tuple[float, float, float] | None = None
    finished = False
    accepted: int | None = None
    previous_iteration = 0
    for index, line in enumerate(lines[1:], 2):
        data = parse(line, index)
        kind = data.get("kind")
        if finished:
            raise CellConvergenceError("unexpected data after end-of-run marker")
        if kind == "end":
            accepted = _integer(data.get("iterations"), "end.iterations")
            final_frame = _integer(
                data.get("last_frame_iteration"), "end.last_frame_iteration"
            )
            if (
                accepted < previous_iteration
                or final_frame != previous_iteration
                or (accepted > 0 and not frames)
                or (accepted == 0 and frames)
            ):
                raise CellConvergenceError(
                    "end marker disagrees with sampled accepted iterations"
                )
            finished = True
            continue
        if kind != "frame":
            raise CellConvergenceError(f"unexpected record kind at line {index}")
        iteration = _integer(data.get("iteration"), "frame.iteration", min_value=1)
        if iteration <= previous_iteration:
            raise CellConvergenceError("frame iterations must increase strictly")
        previous_iteration = iteration
        assessed = _integer(data.get("assessed"), "frame.assessed")
        nonfinite = _integer(data.get("nonfinite"), "frame.nonfinite")
        above = _integer(
            data.get("momentum_above_reference"), "momentum_above_reference"
        )
        persistent = _integer(
            data.get("persistent_momentum_cells"), "persistent_momentum_cells"
        )
        if assessed + nonfinite != n_cells or above > assessed or persistent > above:
            raise CellConvergenceError("invalid frame cell counts")
        comparable = data.get("operator_comparable")
        if not isinstance(comparable, bool):
            raise CellConvergenceError("operator comparability flag must be boolean")
        if persistent and (not comparable or iteration < 4):
            # The recorder resets every streak when the operator changes, and
            # a streak of 3 needs three accepted transitions (iteration >= 4),
            # so no cell can be persistent in either case.
            raise CellConvergenceError(
                "persistent cells disagree with operator comparability or iteration"
            )
        scale = _triple(data.get("rhs_scale"), "rhs_scale", nonnegative=True)
        if any(value <= 0 for value in scale):
            raise CellConvergenceError("RHS scales must be positive")
        if fixed_rhs_scale is None:
            fixed_rhs_scale = scale
        elif scale != fixed_rhs_scale:
            # The recorder freezes the RHS denominator at the first accepted
            # iteration; a drifting scale makes scores and streaks across
            # frames incomparable.
            raise CellConvergenceError("RHS scale changed between frames")
        entries = data.get("cells")
        if not isinstance(entries, list) or len(entries) > min(
            n_cells, assessed, 3 * top_k
        ):
            raise CellConvergenceError("trace frame exceeds bounded top-K collection")
        cells: list[CellSample] = []
        seen: set[int] = set()
        for row in entries:
            if not isinstance(row, dict):
                raise CellConvergenceError("cell record must be an object")
            cell = _integer(row.get("cell_id"), "cell_id")
            if cell >= n_cells or cell in seen:
                raise CellConvergenceError("duplicate or out-of-range cell ID")
            seen.add(cell)
            center = _triple(row.get("center"), "center")
            momentum = _triple(
                row.get("momentum_abs"), "momentum_abs", nonnegative=True
            )
            score = _number(row.get("momentum_scaled"), "momentum_scaled")
            mass = _number(row.get("mass_imbalance_abs"), "mass_imbalance_abs")
            streak = _integer(row.get("nondecrease_streak"), "nondecrease_streak")
            actual = max(component / scale[d] for d, component in enumerate(momentum))
            if not math.isclose(score, actual, rel_tol=1e-9, abs_tol=1e-14):
                raise CellConvergenceError(
                    "per-cell normalized momentum does not match component residuals"
                )
            # Streaks start at 0 on the first accepted iteration, grow by at
            # most one per later transition, reset on an operator change, and
            # saturate at the recorder's uint16 cap.
            if streak > min(iteration - 1, 65535) or (streak and not comparable):
                raise CellConvergenceError(
                    "persistence cannot exceed accepted transitions"
                )
            if streak and score <= reference_tolerance:
                raise CellConvergenceError(
                    "nondecrease streak at or below the reference tolerance"
                )
            cells.append(CellSample(cell, center, momentum, score, mass, streak))
        if sum(cell.momentum_scaled > reference_tolerance for cell in cells) > above:
            raise CellConvergenceError(
                "sampled cells above reference exceed the frame count"
            )
        if sum(cell.stagnant for cell in cells) > persistent:
            raise CellConvergenceError(
                "sampled persistent cells exceed the frame count"
            )
        frames.append(
            CellFrame(
                iteration,
                assessed,
                nonfinite,
                above,
                persistent,
                comparable,
                scale,
                tuple(cells),
            )
        )
        if len(frames) > 100_000:
            raise CellConvergenceError("trace frame budget exceeded")
    return CellTrace(
        mesh_source,
        n_cells,
        n_faces,
        every,
        top_k,
        tuple(frames),
        finished,
        accepted,
        hashlib.sha256(raw).hexdigest(),
        str(source),
    )


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Inspect actual CFDX per-cell solver residual hotspots"
    )
    parser.add_argument(
        "trace", type=Path, help="cell_convergence.jsonl from --cell-hotspots"
    )
    parser.add_argument(
        "--metric", choices=("momentum", "mass", "persistence"), default="momentum"
    )
    parser.add_argument("--top", type=int, default=20)
    parser.add_argument("--json", action="store_true")
    args = parser.parse_args(argv)
    try:
        trace = read_cell_trace(args.trace)
        if args.json:
            print(
                json.dumps(trace.to_dict(), indent=2, sort_keys=True, allow_nan=False)
            )
        else:
            frame = trace.latest
            if frame is None:
                print("Trace initialized; no accepted solver frame recorded yet")
            else:
                print(
                    f"Accepted iteration {frame.iteration}, {frame.assessed}/{trace.n_cells} finite cells; "
                    f"{frame.persistent_momentum_cells} nondecreasing residual histories; "
                    f"trace {'COMPLETE' if trace.complete else 'LIVE / incomplete'}"
                )
                print(
                    "Diagnostics only — no convergence certificate; only sampled top-K cells are displayed."
                )
                for cell in frame.ranked(args.metric, args.top):
                    print(
                        f"  cell {cell.cell_id:8d} xyz={cell.center} "
                        f"momentum={cell.momentum_scaled:.6g} "
                        f"mass={cell.mass_imbalance_abs:.6g} "
                        f"nondecrease={cell.nondecrease_streak}"
                    )
    except (CellConvergenceError, OSError, ValueError) as exc:
        parser.exit(2, f"Invalid cell trace: {exc}\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
