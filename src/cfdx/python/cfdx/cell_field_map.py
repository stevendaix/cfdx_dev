"""Memory-mapped, bounded CFDX native per-cell residual maps (CFDXMAP1).

Diagnostic only. No normalization to a solver convergence certificate.
Every row follows the original CFDX cell ordering on the originating mesh.
"""

from __future__ import annotations

import math
import mmap
import operator
import os
import stat
import struct
import unicodedata
from dataclasses import dataclass
from pathlib import Path

import numpy as np

MAX_MAP_BYTES = 512 * 1024 * 1024 + 8192
ROW_DTYPE = np.dtype(
    [("momentum", "<f8"), ("mass", "<f8"), ("streak", "<u2"), ("valid", "u1")],
    align=False,
)
assert ROW_DTYPE.itemsize == 19


class CellMapError(ValueError):
    """Binary output is malformed, inconsistent, or too expensive to read."""


def _exact_int(value, name: str) -> int:
    if isinstance(value, (bool, np.bool_)):
        raise TypeError(f"{name} must be an integer, not a boolean")
    try:
        result = operator.index(value)
    except Exception:  # noqa: BLE001 - hostile __index__ is invalid input
        raise TypeError(f"{name} must be an integer") from None
    if isinstance(result, bool):
        raise TypeError(f"{name} must be an integer, not a boolean")
    # Snapshot through the C slot so an int subclass cannot lie later.
    return int.__int__(result)


def _is_clean(text: str) -> bool:
    # Same provenance rule as the cell-convergence trace reader.
    return not any(
        unicodedata.category(char) in {"Cc", "Cf", "Cs"} or char in "\u2028\u2029"
        for char in text
    )


@dataclass(frozen=True)
class CellMapFrame:
    iteration: int
    offset: int
    operator_comparable: bool

    def __post_init__(self):
        iteration = _exact_int(self.iteration, "iteration")
        offset = _exact_int(self.offset, "offset")
        if iteration < 1 or offset < 0:
            raise ValueError("cell frame iteration and offset are out of range")
        if type(self.operator_comparable) is not bool:
            raise TypeError("operator_comparable must be a boolean")
        object.__setattr__(self, "iteration", iteration)
        object.__setattr__(self, "offset", offset)


class CellFieldMap:
    """Read-only, memory-mapped observations; uncommitted tail is omitted."""

    def __init__(self, path: str | Path, max_bytes: int = MAX_MAP_BYTES):
        if isinstance(path, (str, os.PathLike)):
            try:
                # Resolve exactly once; a hostile __fspath__ is invalid
                # input, not a raw error for the caller to leak.
                text = os.fspath(path)
            except Exception:  # noqa: BLE001 - hostile __fspath__ hook
                raise TypeError(
                    "cell map path must be a string or path-like object"
                ) from None
            if not isinstance(text, str):
                raise TypeError("cell map path must be a string or path-like object")
            # Judge and open the exact text, not str-subclass hooks.
            text = str.__str__(text)
        else:
            raise TypeError("cell map path must be a string or path-like object")
        if not text or "\x00" in text:
            # Path("") is "." and a NUL would truncate at the C boundary;
            # neither names the map the caller asked for.
            raise CellMapError(
                "cannot safely open map: path must not be empty or contain NUL"
            )
        max_bytes = _exact_int(max_bytes, "max_bytes")
        self.path = Path(text)
        self._mapping = None
        flags = (
            os.O_RDONLY | getattr(os, "O_NOFOLLOW", 0) | getattr(os, "O_NONBLOCK", 0)
        )
        try:
            fd = os.open(self.path, flags)
        except OSError as exc:
            # Never echo the caller path (controls could forge log lines).
            raise CellMapError(
                f"cannot safely open map: {exc.strerror or 'open failed'}"
            ) from exc
        try:
            try:
                info = os.fstat(fd)
                if (
                    not stat.S_ISREG(info.st_mode)
                    or info.st_size < 36
                    or info.st_size > max_bytes
                ):
                    raise CellMapError(
                        "map must be a regular file within its size budget"
                    )
                self._mapping = mmap.mmap(fd, 0, access=mmap.ACCESS_READ)
            except CellMapError:
                raise
            except (OSError, ValueError) as exc:
                # The file shrank or vanished between fstat and mmap.
                raise CellMapError("cannot safely open map") from exc
        finally:
            os.close(fd)
        try:
            self._parse()
        except Exception:
            self.close()
            raise

    def __enter__(self):
        return self

    def __exit__(self, *_exc):
        self.close()

    def close(self):
        if self._mapping is not None:
            try:
                self._mapping.close()
            except BufferError as exc:
                # Rows views still export the mapping; it stays open so the
                # caller can release them and close again.
                raise CellMapError(
                    "cell map rows are still in use; release them before closing"
                ) from exc
            self._mapping = None

    def _parse(self):
        raw = self._mapping
        if raw[:8] != b"CFDXMAP1":
            raise CellMapError("unsupported CFDX cell map format")
        self.n_cells, self.n_faces, size, self.reference_tolerance = struct.unpack_from(
            "<QQId", raw, 8
        )
        if not (
            0 < self.n_cells <= 5_000_000
            and self.n_faces > 0
            and 0 < size <= 4096
            and math.isfinite(self.reference_tolerance)
            and self.reference_tolerance > 0
        ):
            raise CellMapError("invalid cell map header or tolerance")
        pos = 36 + size
        if pos > len(raw):
            raise CellMapError("truncated cell map header")
        try:
            self.mesh_source = raw[36:pos].decode("utf-8")
        except UnicodeDecodeError as exc:
            raise CellMapError("mesh provenance is not valid UTF-8") from exc
        if not self.mesh_source or not _is_clean(self.mesh_source):
            # A NUL breaks Path(mesh_source) in consumers; controls,
            # bidi/format characters and line separators can forge
            # lines or reorder text in reports.
            raise CellMapError("invalid mesh provenance: empty or control characters")
        frames: list[CellMapFrame] = []
        self.complete = False
        self.accepted_iterations = None
        previous = 0
        record_bytes = self.n_cells * ROW_DTYPE.itemsize
        while pos < len(raw):
            marker = raw[pos : pos + 4]
            if marker == b"CFND":
                if pos + 12 > len(raw):
                    break  # live, unfinished end marker
                (accepted,) = struct.unpack_from("<Q", raw, pos + 4)
                if (
                    accepted < previous
                    or pos + 12 != len(raw)
                    or (accepted > 0 and not frames)
                ):
                    raise CellMapError("invalid end marker")
                self.complete = True
                self.accepted_iterations = accepted
                pos += 12
                break
            if marker != b"FRME":
                # Only an incomplete trailing fragment of a marker the
                # writer could still be appending can be ignored.
                if pos + 4 > len(raw) and (
                    b"FRME".startswith(marker) or b"CFND".startswith(marker)
                ):
                    break
                raise CellMapError("invalid cell frame marker")
            end = pos + 13 + record_bytes + 4
            if end > len(raw):
                break  # half-written frame is never visible
            (iteration,) = struct.unpack_from("<Q", raw, pos + 4)
            comparable = raw[pos + 12]
            if (
                iteration <= previous
                or comparable not in (0, 1)
                or raw[end - 4 : end] != b"DONE"
            ):
                raise CellMapError("invalid or uncommitted cell frame")
            frames.append(CellMapFrame(iteration, pos + 13, bool(comparable)))
            previous = iteration
            pos = end
        # Immutable: a caller appending a forged frame offset would
        # otherwise reach np.frombuffer as a raw ValueError.
        self.frames: tuple[CellMapFrame, ...] = tuple(frames)
        # Closing a frame stream does NOT establish physical or solver convergence.
        # Authoritative snapshot: public attributes mutated after opening
        # are detected at every boundary instead of being believed.
        self._n_cells = self.n_cells
        self._n_faces = self.n_faces
        self._reference_tolerance = self.reference_tolerance
        self._mesh_source = self.mesh_source
        self._frames = self.frames
        self._complete = self.complete
        self._accepted_iterations = self.accepted_iterations

    def _check_state(self) -> tuple[CellMapFrame, ...]:
        """Return the opened frames, rejecting mutated public state."""
        if not isinstance(getattr(self, "_mapping", None), mmap.mmap):
            raise CellMapError("cell map is closed")
        public_frames = getattr(self, "frames", None)
        try:
            if isinstance(public_frames, tuple):
                items = tuple(
                    tuple.__getitem__(public_frames, index)
                    for index in range(tuple.__len__(public_frames))
                )
            elif isinstance(public_frames, list):
                items = tuple(
                    list.__getitem__(public_frames, index)
                    for index in range(list.__len__(public_frames))
                )
            else:
                raise CellMapError("cell map state does not match the opened map")
            rebuilt = []
            for frame in items:
                if not isinstance(frame, CellMapFrame):
                    raise CellMapError("cell map state does not match the opened map")
                rebuilt.append(
                    CellMapFrame(
                        frame.iteration, frame.offset, frame.operator_comparable
                    )
                )
            frames = tuple(rebuilt)
        except CellMapError:
            raise
        except Exception:  # noqa: BLE001 - hostile/mutated frame state
            raise CellMapError("cell map state does not match the opened map") from None
        if (
            frames != self._frames
            or type(getattr(self, "n_cells", None)) is not int
            or getattr(self, "n_cells", None) != self._n_cells
            or type(getattr(self, "n_faces", None)) is not int
            or getattr(self, "n_faces", None) != self._n_faces
            or type(getattr(self, "reference_tolerance", None)) is not float
            or getattr(self, "reference_tolerance", None) != self._reference_tolerance
            or type(getattr(self, "mesh_source", None)) is not str
            or getattr(self, "mesh_source", None) != self._mesh_source
            or type(getattr(self, "complete", None)) is not bool
            or getattr(self, "complete", None) != self._complete
            or getattr(self, "accepted_iterations", None) != self._accepted_iterations
            or type(getattr(self, "accepted_iterations", None))
            is not type(self._accepted_iterations)
        ):
            raise CellMapError("cell map state does not match the opened map")
        return frames

    def frame(self, iteration: int | None = None) -> CellMapFrame:
        frames = self._check_state()
        if not frames:
            raise CellMapError("no committed full-cell map frame")
        if iteration is None:
            return frames[-1]
        iteration = _exact_int(iteration, "iteration")
        for frame in frames:
            if frame.iteration == iteration:
                return frame
        raise CellMapError("requested iteration has no full-cell snapshot")

    def rows(self, iteration: int | None = None):
        self._check_state()
        frame = self.frame(iteration)
        if (
            not 0
            <= frame.offset
            <= len(self._mapping) - self._n_cells * ROW_DTYPE.itemsize
        ):
            raise CellMapError("cell frame offset is outside the map")
        rows = np.frombuffer(
            self._mapping, dtype=ROW_DTYPE, count=self._n_cells, offset=frame.offset
        )
        if np.any(rows["valid"] > 1):
            raise CellMapError("invalid per-cell valid flag")
        valid = rows["valid"] == 1
        if np.any(~np.isfinite(rows["momentum"][valid])) or np.any(
            rows["momentum"][valid] < 0
        ):
            raise CellMapError("invalid full-cell momentum residual")
        if np.any(~np.isfinite(rows["mass"][valid])) or np.any(rows["mass"][valid] < 0):
            raise CellMapError("invalid full-cell mass defect")
        # The native tracker only ever writes canonical unassessed rows
        # (NaN residuals, zero streak) and a streak is a count of accepted
        # transitions above the reference tolerance under a comparable
        # operator, so it cannot exceed the transitions before this frame.
        if (
            np.any(rows["streak"][~valid] != 0)
            or np.any(~np.isnan(rows["momentum"][~valid]))
            or np.any(~np.isnan(rows["mass"][~valid]))
        ):
            raise CellMapError("invalid unassessed cell row")
        streaks = rows["streak"][valid]
        if np.any(streaks > min(frame.iteration - 1, 65535)) or np.any(
            (streaks > 0) & (rows["momentum"][valid] <= self._reference_tolerance)
        ):
            raise CellMapError("invalid per-cell persistence streak")
        if not frame.operator_comparable and np.any(streaks > 0):
            raise CellMapError("persistence streak under an incomparable operator")
        return rows

    def scalar(self, metric: str, iteration: int | None = None):
        """Return one finite-or-NaN numeric field and a fixed display range.

        Momentum: log10(local residual / fixed recorded reference tolerance).
        This is a diagnostic threshold, not a local solution-error estimate.
        """
        rows = self.rows(iteration)
        # Compare the exact text, not str-subclass __eq__ hooks.
        metric = str.__str__(metric) if isinstance(metric, str) else None
        valid = rows["valid"] == 1
        values = np.full(self._n_cells, np.nan, dtype=np.float64)
        if metric == "momentum":
            # Log domain: the ratio itself overflows/underflows for extreme
            # but finite residuals and tolerances, while the log ratio is
            # always representable. Zero keeps the historical -12 floor.
            momentum = rows["momentum"][valid]
            scaled = np.full(momentum.shape, -12.0, dtype=np.float64)
            positive = momentum > 0
            scaled[positive] = np.maximum(
                np.log10(momentum[positive]) - math.log10(self._reference_tolerance),
                -12.0,
            )
            values[valid] = scaled
            return values, (-2.0, 4.0), "log10(momentum defect / reference)"
        if metric == "mass":
            values[valid] = np.log10(np.maximum(rows["mass"][valid], 1e-18))
            return (
                values,
                (-12.0, 0.0),
                "log10(|mass imbalance|) [units depend on case]",
            )
        if metric == "persistence":
            values[valid] = rows["streak"][valid]
            return values, (0.0, 10.0), "non-decreasing accepted transitions"
        raise CellMapError("unknown cell map metric")

    def summary(self, iteration: int | None = None):
        rows = self.rows(iteration)
        valid = rows["valid"] == 1
        scores = rows["momentum"][valid]
        return {
            "format": "CFDXMAP1",
            "iteration": self.frame(iteration).iteration,
            "n_cells": self._n_cells,
            "assessed": int(valid.sum()),
            "above_reference": int(np.sum(scores > self._reference_tolerance)),
            "persistent": int(np.sum(rows["streak"][valid] >= 3)),
            "unassessed": int((~valid).sum()),
            "reference_tolerance": self._reference_tolerance,
            "operator_comparable": self.frame(iteration).operator_comparable,
            "mesh_source": self._mesh_source,
            "convergence_certificate": False,
        }
