"""Chunk-limited HDF5 field inspection for industrial CFDX projects.

This is *data streaming* (metadata, numeric statistics and previews). It is not
a VTK volume streaming renderer, which requires piece-aware topology readers.
"""

from __future__ import annotations

import math
import operator
import os
import unicodedata
from dataclasses import dataclass
from pathlib import Path

import h5py
import numpy as np

MAX_BLOCK_BYTES = 8 * 1024 * 1024
MAX_PREVIEW = 2048


def _exact_text(value: object) -> str | None:
    """Exact ``str`` via the C encoder, or None for non-text/hostile input.

    A hostile ``str`` subclass could override ``split``/``encode``/
    ``__contains__``/``__iter__`` and escape validation as a raw
    ``RuntimeError`` (or validate one value and open/store another);
    normalising through ``str.encode`` first means every later check,
    the HDF5 lookup and the stored value use the same exact text.
    Mirrors simulation_compare.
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
    """Return exact, nonempty, unpadded, clean text, or None."""
    text = _exact_text(value)
    if text is None or not text or text != text.strip() or not _is_clean(text):
        return None
    return text


def _finite_float(value: object) -> float | None:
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


def _exact_tuple(value: object) -> tuple | None:
    """Exact tuple via the C slots, or None for a non-tuple."""
    if not isinstance(value, tuple):
        return None
    return tuple(
        tuple.__getitem__(value, index) for index in range(tuple.__len__(value))
    )


@dataclass(frozen=True, slots=True)
class FieldStatistics:
    path: str
    shape: tuple[int, ...]
    units: str
    count: int
    finite_count: int
    minimum: float | None
    maximum: float | None
    mean: float | None
    # None marks a sampled non-finite value, so the statistics stay
    # JSON-serializable with allow_nan=False like min/max/mean.
    preview: tuple[float | None, ...]

    def __post_init__(self) -> None:
        # A directly constructed statistic must not carry hostile
        # subclasses, format/control text, inconsistent counts or
        # non-finite values into JSON/display consumers. Mirrors the
        # comparison/remap reports.
        path = _exact_text(self.path)
        components = path.split("/")[1:] if path is not None else []
        if (
            path is None
            or len(path) > 4096
            or not _is_clean(path)
            or len(components) < 2
            or components[0] != "fields"
            or any(component in ("", ".", "..") for component in components)
        ):
            raise ValueError(
                "field statistics path must be an absolute "
                "/fields/... HDF5 dataset path"
            )
        object.__setattr__(self, "path", path)
        units = _clean_text(self.units)
        if units is None or len(units) > 128:
            raise ValueError("field statistics units must be nonempty clean text")
        object.__setattr__(self, "units", units)
        shape = _exact_tuple(self.shape)
        if (
            shape is None
            or len(shape) != 1
            or isinstance(shape[0], bool)
            or not isinstance(shape[0], int)
        ):
            raise ValueError("field statistics shape must be a one-dimensional size")
        size = int.__int__(shape[0])
        if not 1 <= size <= 2**63 - 1:
            raise ValueError("field statistics shape must be a one-dimensional size")
        object.__setattr__(self, "shape", (size,))
        for label in ("count", "finite_count"):
            value = getattr(self, label)
            if isinstance(value, bool) or not isinstance(value, int):
                raise ValueError(  # noqa: TRY004
                    f"field statistics {label} must be an integer"
                )
            object.__setattr__(self, label, int.__int__(value))
        if self.count != size or not 0 <= self.finite_count <= self.count:
            raise ValueError("field statistics counts are inconsistent")
        for label in ("minimum", "maximum", "mean"):
            value = getattr(self, label)
            if not self.finite_count:
                if value is not None:
                    raise ValueError(
                        f"field statistics {label} must be None without finite values"
                    )
                continue
            number = _finite_float(value)
            if number is None:
                raise ValueError(f"field statistics {label} must be finite")
            object.__setattr__(self, label, number)
        if self.finite_count and self.minimum > self.maximum:
            raise ValueError("field statistics minimum exceeds maximum")
        preview = _exact_tuple(self.preview)
        if preview is None or len(preview) > min(MAX_PREVIEW, self.count):
            raise ValueError("field statistics preview exceeds the preview budget")
        samples = []
        for sample in preview:
            if sample is None:
                samples.append(None)
                continue
            number = _finite_float(sample)
            if number is None:
                raise ValueError("field statistics preview must be finite or None")
            samples.append(number)
        object.__setattr__(self, "preview", tuple(samples))


def _exact_int(value, label: str) -> int:
    if isinstance(value, (bool, np.bool_)):
        raise ValueError(f"{label} must be an integer")  # noqa: TRY004
    try:
        result = operator.index(value)
    except Exception:  # noqa: BLE001 - a hostile __index__ is invalid input
        raise ValueError(f"{label} must be an integer") from None
    # Exact int via the C slot: a hostile int subclass cannot override it.
    return int.__int__(result)


def _validated_path(path: str | Path) -> str:
    """Resolve a field file path exactly once, as clean exact text.

    A hostile ``__fspath__`` or ``str`` subclass previously escaped as
    a raw ``RuntimeError``, hid a NUL from the ``in`` check (HDF5 then
    truncates at the C boundary and silently opens a different file),
    or reported blank/control/format/surrogate/oversized text as a
    misleading raw ``OSError``. Mirrors the remap/compare entry points.
    """
    if not isinstance(path, (str, os.PathLike)):
        raise TypeError("field path must be a string or path-like object")
    try:
        raw = os.fspath(path)
    except Exception:  # noqa: BLE001 - a hostile __fspath__ is invalid input
        raise TypeError("field path must be a string or path-like object") from None
    if not isinstance(raw, str):
        raise TypeError("field path must be a string or path-like object")
    text = _exact_text(raw)
    if text is not None and (not text or "\x00" in text):
        raise ValueError("field path must not be empty or contain NUL")
    if text is None or not text.strip() or len(text) > 4096 or not _is_clean(text):
        raise ValueError(
            "field path must not be blank or contain control/format "
            "characters or exceed 4096 characters"
        )
    return text


def _field(h5, name: str):
    # Exact text first: a hostile str subclass must not validate one
    # name (split/iteration/encode overrides) and open another, and
    # format/bidi text or an oversized name is refused, not streamed
    # into catalogs, statistics and displays.
    text = _exact_text(name)
    components = text.split("/")[1:] if text is not None else []
    if (
        text is None
        or len(text) > 4096
        or not _is_clean(text)
        or len(components) < 2
        or components[0] != "fields"
        or any(component in ("", ".", "..") for component in components)
    ):
        raise ValueError("field must be an absolute /fields/... HDF5 dataset path")
    name = text
    # Every component, not just the dataset, must be hard-linked:
    # an intermediate soft/external link would otherwise stream a
    # dataset from outside this file.
    for depth in range(1, len(components) + 1):
        prefix = "/" + "/".join(components[:depth])
        if not isinstance(h5.get(prefix, getlink=True), h5py.HardLink):
            raise ValueError("field is not an internal hard-linked dataset")  # noqa: TRY004
    data = h5.get(name)
    if not isinstance(data, h5py.Dataset):
        raise ValueError("field is not an internal hard-linked dataset")  # noqa: TRY004
    if data.is_virtual or data.external:
        raise ValueError("external and virtual fields are not streamed")
    if data.dtype.kind not in "fiu" or data.dtype.itemsize > 8 or data.ndim != 1:
        raise ValueError("only one-dimensional numeric cell fields are supported")
    if data.size == 0:
        raise ValueError("empty field")
    if (
        data.chunks is not None
        and math.prod(data.chunks) * data.dtype.itemsize > MAX_BLOCK_BYTES
    ):
        raise ValueError("HDF5 chunk decompression exceeds the streaming budget")
    return data


def field_catalog(path: str | Path, *, max_fields: int = 4096) -> tuple[str, ...]:
    """Enumerate bounded direct scalar fields; no volume arrays are loaded."""
    max_fields = _exact_int(max_fields, "max_fields")
    if max_fields < 0:
        raise ValueError("max_fields must be nonnegative")
    found = []
    with h5py.File(_validated_path(path), "r") as h5:
        root = h5.get("/fields", getlink=True)
        if root is None:
            return ()
        if not isinstance(root, h5py.HardLink):
            raise ValueError("field catalog group must be internal and hard-linked")  # noqa: TRY004
        for prefix in ("/fields/scalar", "/fields/cell"):
            link = h5.get(prefix, getlink=True)
            if link is None:
                continue
            if not isinstance(link, h5py.HardLink):
                raise ValueError("field catalog group must be internal and hard-linked")  # noqa: TRY004
            group = h5[prefix]
            if not isinstance(group, h5py.Group):
                continue
            if len(group) > max_fields:
                raise ValueError("field catalog exceeds metadata budget")
            for name in group:
                full = f"{prefix}/{name}"
                try:
                    _field(h5, full)
                except (ValueError, KeyError):
                    continue
                found.append(full)
                if len(found) > max_fields:
                    raise ValueError("field catalog exceeds metadata budget")
    return tuple(sorted(found))


def stream_field_statistics(
    path: str | Path,
    name: str,
    *,
    max_block_bytes: int = MAX_BLOCK_BYTES,
    preview_count: int = 64,
) -> FieldStatistics:
    max_block_bytes = _exact_int(max_block_bytes, "max_block_bytes")
    preview_count = _exact_int(preview_count, "preview_count")
    if not (1024 <= max_block_bytes <= MAX_BLOCK_BYTES) or not (
        1 <= preview_count <= MAX_PREVIEW
    ):
        raise ValueError("invalid streaming memory or preview budget")
    with h5py.File(_validated_path(path), "r") as h5:
        field = _field(h5, name)
        before = (field.shape, field.dtype.str)
        block = max(1, max_block_bytes // field.dtype.itemsize)
        n, finite_count, minimum, maximum = (
            int(field.size),
            0,
            math.inf,
            -math.inf,
        )
        # Block sums scaled by a power of two: a plain fsum overflows on
        # [1e308, 1e308] although the mean itself is representable.
        scaled_sums: list[tuple[float, int]] = []
        samples = []
        interval = max(1, math.ceil(n / preview_count))
        for start in range(0, n, block):
            end = min(n, start + block)
            values = np.asarray(field[start:end], dtype=np.float64)
            finite = values[np.isfinite(values)]
            if finite.size:
                finite_count += int(finite.size)
                block_max = float(np.max(np.abs(finite)))
                if block_max > 0.0:
                    exponent = math.frexp(block_max)[1]
                    scaled = np.ldexp(finite, -exponent)
                    scaled_sums.append((math.fsum(float(v) for v in scaled), exponent))
                minimum = min(minimum, float(finite.min()))
                maximum = max(maximum, float(finite.max()))
            first = ((start + interval - 1) // interval) * interval
            for idx in range(first, end, interval):
                if len(samples) < preview_count:
                    sample = float(values[idx - start])
                    samples.append(sample if math.isfinite(sample) else None)
        if (field.shape, field.dtype.str) != before:
            raise RuntimeError("HDF5 field changed during inspection")
        units = field.attrs.get("units", "unknown")
        if isinstance(units, bytes):
            try:
                units = units.decode("utf-8")
            except UnicodeDecodeError:
                raise ValueError("invalid field units") from None
        # Same clean-text contract as simulation_compare units: empty,
        # padded or format/bidi units are refused, not displayed.
        units = _clean_text(units)
        if units is None or len(units) > 128:
            raise ValueError("invalid field units")
        return FieldStatistics(
            name,
            (n,),
            units,
            n,
            finite_count,
            minimum if finite_count else None,
            maximum if finite_count else None,
            _scaled_mean(scaled_sums, finite_count),
            tuple(samples),
        )


def _scaled_mean(scaled_sums: list[tuple[float, int]], finite_count: int):
    if not finite_count:
        return None
    if not scaled_sums:
        return 0.0
    top = max(exponent for _, exponent in scaled_sums)
    total = math.fsum(
        math.ldexp(value, exponent - top) for value, exponent in scaled_sums
    )
    return math.ldexp(total / finite_count, top)
