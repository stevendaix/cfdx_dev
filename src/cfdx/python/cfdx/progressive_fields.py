"""Chunk-limited HDF5 field inspection for industrial CFDX projects.

This is *data streaming* (metadata, numeric statistics and previews). It is not
a VTK volume streaming renderer, which requires piece-aware topology readers.
"""

from __future__ import annotations

import math
import operator
import os
from dataclasses import dataclass
from pathlib import Path

import h5py
import numpy as np

MAX_BLOCK_BYTES = 8 * 1024 * 1024
MAX_PREVIEW = 2048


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


def _exact_int(value, label: str) -> int:
    if isinstance(value, (bool, np.bool_)):
        raise ValueError(f"{label} must be an integer")  # noqa: TRY004
    try:
        return operator.index(value)
    except TypeError:
        raise ValueError(f"{label} must be an integer") from None


def _validated_path(path: str | Path) -> str:
    if isinstance(path, str):
        text = path
    elif isinstance(path, os.PathLike):
        text = os.fspath(path)
        if not isinstance(text, str):
            raise TypeError("field path must be a string or path-like object")
    else:
        raise TypeError("field path must be a string or path-like object")
    if not text or "\x00" in text:
        # HDF5 truncates a NUL-containing name at the C boundary and
        # would silently open a different file.
        raise ValueError("field path must not be empty or contain NUL")
    return text


def _field(h5, name: str):
    components = name.split("/")[1:] if isinstance(name, str) else []
    if (
        not isinstance(name, str)
        or len(components) < 2
        or components[0] != "fields"
        or any(component in ("", ".", "..") for component in components)
        or any(ord(char) < 0x20 or 0x7F <= ord(char) <= 0x9F for char in name)
    ):
        raise ValueError("field must be an absolute /fields/... HDF5 dataset path")
    try:
        name.encode("utf-8")
    except UnicodeEncodeError:
        raise ValueError(
            "field must be an absolute /fields/... HDF5 dataset path"
        ) from None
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
        if (
            not isinstance(units, str)
            or len(units) > 128
            or any(ord(char) < 0x20 or 0x7F <= ord(char) <= 0x9F for char in units)
        ):
            raise ValueError("invalid field units")
        try:
            units.encode("utf-8")
        except UnicodeEncodeError:
            raise ValueError("invalid field units") from None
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
