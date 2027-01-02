"""Read-only, metadata-first inspection of CFDX HDF5 artifacts.

The inspector deliberately reads HDF5 metadata only. It never materializes mesh
coordinates, connectivity, cell IDs, or field arrays, so opening a large case
does not imply loading its scientific payload into RAM.
"""

from __future__ import annotations

import json
import os
import re
from dataclasses import dataclass
from math import isfinite, prod
from numbers import Integral, Real
from pathlib import Path
from typing import Any

import h5py

_FORMATS = {"CFDX", "CFDX-HDF5-mesh-v1"}

# Summary consumers validate counts and byte sizes against the signed
# 64-bit contract; shape-derived values above it are reported as unknown
# instead of producing a summary those consumers reject wholesale.
_MAX_COUNT = 2**63 - 1

# Summary consumers cap every displayed text and name tuple (case file
# panel: 65,536 characters, 10,000 names); config-derived names beyond
# those caps made the panel reject the whole summary, so the producer
# bounds them here instead.
_MAX_TEXT = 65_536
_MAX_NAMES = 10_000


def _bounded_count(value: int) -> int | None:
    return value if 0 <= value <= _MAX_COUNT else None


def _int_parameter(
    value: Any, name: str, *, minimum: int, maximum: int | None = None
) -> int:
    """Validate an integer budget/limit parameter.

    Booleans, floats and strings previously slipped through comparisons
    (``max_values=2.5`` then crashed inside a slice, ``max_datasets=True``
    silently meant 1); numpy integers remain accepted.
    """
    if isinstance(value, bool) or not isinstance(value, Integral):
        raise TypeError(f"{name} must be an integer")
    if isinstance(value, int):
        # Judge a lying int subclass on its stored value; its __int__
        # could raise or report a different budget than it carries.
        result = int.__int__(value)
    else:
        try:
            result = value.__index__()
        except Exception:  # noqa: BLE001 - hostile __index__ is invalid
            raise TypeError(f"{name} must be an integer") from None
        if type(result) is not int:
            raise TypeError(f"{name} must be an integer")
    if result < minimum or (maximum is not None and result > maximum):
        if maximum is not None:
            raise ValueError(f"{name} must be between {minimum} and {maximum}")
        raise ValueError(f"{name} must be at least {minimum}")
    return result


def _dataset_path_parameter(dataset_path: Any) -> str:
    if not isinstance(dataset_path, str):
        raise TypeError("dataset_path must be a string")
    # Exact text: a lying str subclass previously passed validation for
    # a path it did not carry, and non-canonical forms ("/a/", "//a")
    # were echoed back in the result record.
    exact = str.__str__(dataset_path)
    if len(exact) > _MAX_TEXT:
        raise ValueError("dataset_path exceeds the bounded text limit")
    if not exact.startswith("/") or exact == "/" or exact.endswith("/"):
        raise ValueError("dataset_path must be an absolute HDF5 dataset path")
    parts = exact[1:].split("/")
    if any(part in {"", ".", ".."} for part in parts):
        raise ValueError("dataset_path is not a safe HDF5 path")
    return exact


def _path_parameter(path: Any) -> Path:
    """Snapshot a filesystem path parameter to an exact bounded Path."""
    if isinstance(path, str):
        text = str.__str__(path)
    elif isinstance(path, os.PathLike):
        try:
            raw = os.fspath(path)
        except Exception:  # noqa: BLE001 - hostile __fspath__ is invalid
            raise TypeError("path must be a string or path-like object") from None
        if not isinstance(raw, str):
            raise TypeError("path must be a string or path-like object")
        text = str.__str__(raw)
    else:
        raise TypeError("path must be a string or path-like object")
    if not text:
        raise ValueError("path must not be empty")
    if len(text) > _MAX_TEXT:
        raise ValueError("path exceeds the bounded text limit")
    return Path(text)


def _text(value: Any) -> str:
    if isinstance(value, bytes):
        return value.decode("utf-8", errors="replace")
    shape = getattr(value, "shape", ())
    if shape:
        return str(value.tolist() if hasattr(value, "tolist") else value)
    if hasattr(value, "item"):
        value = value.item()
    return str(value)


def _shape_text(shape: tuple[int, ...]) -> str:
    return " × ".join(str(int(size)) for size in shape) or "scalar"


@dataclass(frozen=True)
class Hdf5DatasetInfo:
    path: str
    shape: tuple[int, ...]
    dtype: str
    size_bytes: int | None
    storage_bytes: int | None
    chunks: tuple[int, ...] | None
    compression: str | None

    @property
    def storage_ratio(self) -> float | None:
        """Return allocated/logical storage, or None when it is not meaningful."""
        if (
            self.size_bytes is None
            or self.size_bytes <= 0
            or self.storage_bytes is None
            or self.storage_bytes < 0
        ):
            return None
        return self.storage_bytes / self.size_bytes

    @property
    def display(self) -> str:
        return f"{self.path}  [{_shape_text(self.shape)} · {self.dtype}]"


@dataclass(frozen=True)
class CaseFileSummary:
    path: Path
    format: str | None
    schema_version: str | None
    is_cfdx: bool
    has_case_config: bool
    has_project_config: bool
    has_mesh: bool
    mesh_counts_complete: bool
    preview_supported: bool
    preview_block_reason: str | None
    n_points: int | None
    n_faces: int | None
    n_cells: int | None
    regions: tuple[str, ...]
    scalar_fields: tuple[str, ...]
    vector_fields: tuple[str, ...]
    case_name: str | None
    physics: tuple[str, ...]
    numerics: tuple[str, ...]
    boundaries: tuple[str, ...]
    attributes: tuple[tuple[str, str], ...]
    datasets: tuple[Hdf5DatasetInfo, ...]
    datasets_truncated: bool = False
    tree_truncated: bool = False
    attributes_truncated: bool = False
    regions_truncated: bool = False
    scalar_fields_truncated: bool = False
    vector_fields_truncated: bool = False
    file_signature: tuple[int, int, int, int] | None = None

    @property
    def total_field_count(self) -> int:
        return len(self.scalar_fields) + len(self.vector_fields)


def _safe_attribute(
    h5: h5py.Group,
    name: str,
    *,
    max_bytes: int = 4096,
    allow_variable_length: bool = False,
):
    """Read one attribute only when its stored payload is explicitly bounded."""
    if name not in h5.attrs:
        return None
    attribute_id = h5.attrs.get_id(name)
    if attribute_id.dtype.kind == "O" and not allow_variable_length:
        return None
    if attribute_id.get_storage_size() > max_bytes:
        return None
    value = h5.attrs[name]
    if isinstance(value, str) and len(value.encode("utf-8")) > max_bytes:
        return None
    return value


def _attribute_text_too_large(raw: Any, max_value_bytes: int) -> bool:
    """Bound the rendered text of an array attribute without building it."""
    shape = getattr(raw, "shape", ())
    if not shape:
        return False
    if prod(shape) > 1024:
        return True
    total = 0
    for item in raw.flat:
        total += len(_text(item).encode("utf-8")) + 2
        if total > max_value_bytes:
            return True
    return False


def _root_attributes(
    h5: h5py.File, *, max_count: int = 100, max_value_bytes: int = 4096
) -> tuple[tuple[tuple[str, str], ...], bool]:
    """Return a bounded, display-safe snapshot of root attributes."""
    attributes = []
    truncated = False
    for index, name in enumerate(h5.attrs):
        if index >= max_count:
            truncated = True
            break
        if len(name) > _MAX_TEXT:
            truncated = True
            continue
        attribute_id = h5.attrs.get_id(name)
        size = attribute_id.get_storage_size()
        if attribute_id.dtype.kind == "O" and name not in {
            "format",
            "schema_version",
            "source_case_name",
        }:
            value = "<omitted: variable-length attribute>"
        elif size > max_value_bytes:
            value = f"<omitted: {size:,} bytes>"
        else:
            raw = h5.attrs[name]
            if isinstance(raw, str) and len(raw.encode("utf-8")) > max_value_bytes:
                value = "<omitted: oversized variable-length attribute>"
            elif _attribute_text_too_large(raw, max_value_bytes):
                # A variable-length array's storage size counts only the
                # string pointers, so e.g. 200 x 10 kB strings reported
                # 3,200 bytes yet rendered a 2 MB attribute value.
                value = "<omitted: oversized variable-length attribute>"
            else:
                value = _text(raw)
        if len(value) > _MAX_TEXT:
            value = "<omitted: oversized attribute>"
        attributes.append((str(name), value))
    return tuple(sorted(attributes)), truncated


def _internal_object(h5: h5py.Group, path: str):
    """Resolve only hard links inside the inspected HDF5 file."""
    parts = path.strip("/").split("/")
    if not parts or any(part in {"", ".", ".."} for part in parts):
        return None
    current = h5
    for index, part in enumerate(parts):
        try:
            link = current.get(part, getlink=True)
        except KeyError:
            return None
        if not isinstance(link, h5py.HardLink):
            return None
        try:
            current = current[part]
        except (KeyError, OSError, RuntimeError):
            return None
        if index < len(parts) - 1 and not isinstance(current, h5py.Group):
            return None
    return current


def _points_count(dataset: Any) -> int | None:
    """Point count only from a plausible (n_points, dim) numeric dataset.

    Any non-scalar dataset used to count: a 1-D string array named
    ``points`` reported a mesh with ``n_points`` set to its length.
    """
    if (
        isinstance(dataset, h5py.Dataset)
        and dataset.ndim == 2
        and dataset.shape[1] > 0
        and dataset.dtype.kind in "fiu"
    ):
        return _bounded_count(int(dataset.shape[0]))
    return None


def _face_count(dataset: Any) -> int | None:
    if (
        isinstance(dataset, h5py.Dataset)
        and dataset.ndim == 1
        and dataset.dtype.kind in "iu"
    ):
        return _bounded_count(int(dataset.shape[0]))
    return None


def _offsets_cell_count(dataset: Any) -> int | None:
    if (
        isinstance(dataset, h5py.Dataset)
        and dataset.ndim == 1
        and dataset.shape[0] > 0
        and dataset.dtype.kind in "iu"
    ):
        return _bounded_count(int(dataset.shape[0]) - 1)
    return None


def _first_count(h5: h5py.File, candidates: tuple[str, ...], counter) -> int | None:
    """First plausible count among alternative layouts.

    An invalid first candidate (scalar ``points`` beside a valid
    ``mesh/points``) must not mask the valid alternative layout.
    """
    for candidate in candidates:
        count = counter(_internal_object(h5, candidate))
        if count is not None:
            return count
    return None


def _region_names(
    h5: h5py.File, *, max_items: int = 300
) -> tuple[tuple[str, ...], bool]:
    region_group = _internal_object(h5, "regions")
    if not isinstance(region_group, h5py.Group):
        return (), False
    names = []
    truncated = False
    scanned = 0
    scan_limit = max_items * 4
    for name in region_group:
        scanned += 1
        if scanned > scan_limit:
            truncated = True
            break
        if not isinstance(region_group.get(name, getlink=True), h5py.HardLink):
            truncated = True
            continue
        if len(name) > _MAX_TEXT:
            truncated = True
            continue
        value = region_group[name]
        if not isinstance(value, h5py.Group):
            truncated = True
            continue
        if len(names) >= max_items:
            truncated = True
            break
        names.append(name)
    return tuple(sorted(names)), truncated


def _nonnegative_count(value: Any) -> int | None:
    """Parse a stored entity count without accepting malformed or negative data."""
    if isinstance(value, bool):
        return None
    if getattr(value, "shape", None) == () and hasattr(value, "item"):
        value = value.item()
        if isinstance(value, bool):
            return None
    count: int | None = None
    if isinstance(value, Integral):
        count = int(value)
    elif isinstance(value, Real):
        # A numpy bool is neither Integral nor Real, so it is rejected
        # below instead of being read as a count of 1.
        if isfinite(value) and value >= 0 and int(value) == value:
            count = int(value)
    elif isinstance(value, (str, bytes)):
        text = (
            value.decode("ascii", errors="ignore")
            if isinstance(value, bytes)
            else value
        )
        # Only a plain decimal token: int() would also accept "4_0", " +4 ".
        if re.fullmatch(r"[0-9]+", text):
            try:
                count = int(text)
            except ValueError:
                count = None
    if count is None or count < 0 or count > 2**63 - 1:
        return None
    return count


def _mesh_counts(h5: h5py.File, regions: tuple[str, ...]):
    if regions:
        counts = []
        for name in regions:
            group = _internal_object(h5, f"regions/{name}")
            if not isinstance(group, h5py.Group):
                return None, None, None
            n_points = _points_count(_internal_object(group, "points"))
            n_faces = _face_count(_internal_object(group, "owner"))
            if n_points is None or n_faces is None:
                return None, None, None
            raw_cells = _nonnegative_count(_safe_attribute(group, "n_cells"))
            if raw_cells is None:
                raw_cells = _offsets_cell_count(_internal_object(group, "cell_offsets"))
            if raw_cells is None:
                return None, None, None
            counts.append((n_points, n_faces, raw_cells))
        totals = tuple(
            _bounded_count(sum(item[i] for item in counts)) for i in range(3)
        )
        if any(total is None for total in totals):
            return None, None, None
        return totals

    n_points = _first_count(
        h5, ("points", "mesh/points", "mesh/topology/points"), _points_count
    )
    n_faces = _first_count(
        h5, ("owner", "mesh/owner", "mesh/topology/owner"), _face_count
    )
    n_cells = _nonnegative_count(_safe_attribute(h5, "n_cells"))
    if n_cells is None:
        n_cells = _first_count(
            h5,
            ("cell_offsets", "mesh/cell_offsets", "mesh/topology/cell_offsets"),
            _offsets_cell_count,
        )
    return n_points, n_faces, n_cells


def _field_names(
    h5: h5py.File, kind: str, *, max_items: int = 300
) -> tuple[tuple[str, ...], bool]:
    path = f"fields/{kind}"
    field_group = _internal_object(h5, path)
    if not isinstance(field_group, h5py.Group):
        return (), False
    names = []
    truncated = False
    scanned = 0
    scan_limit = max_items * 4
    for name in field_group:
        scanned += 1
        if scanned > scan_limit:
            truncated = True
            break
        if not isinstance(field_group.get(name, getlink=True), h5py.HardLink):
            truncated = True
            continue
        if len(name) > _MAX_TEXT:
            truncated = True
            continue
        value = field_group[name]
        if not isinstance(value, h5py.Dataset):
            truncated = True
            continue
        if len(names) >= max_items:
            truncated = True
            break
        names.append(name)
    return tuple(sorted(names)), truncated


def _case_config(h5: h5py.File) -> dict[str, Any] | None:
    raw = None
    project_config = _internal_object(h5, "case/config")
    if project_config is not None:
        dataset = project_config
        if not isinstance(dataset, h5py.Dataset) or dataset.shape != ():
            # A size-1 array was rejected only after materializing it; a
            # chunked, compressed fixed-string element then decompressed
            # far beyond the 1 MiB budget its allocated storage suggested.
            return None
        if dataset.dtype.kind not in "SUO" or dataset.dtype.itemsize > 1_048_576:
            return None
        if dataset.id.get_storage_size() > 1_048_576:
            return None
        raw = dataset[()]
    elif "case_setup_json" in h5.attrs:
        raw = _safe_attribute(
            h5,
            "case_setup_json",
            max_bytes=1_048_576,
            allow_variable_length=True,
        )
    if raw is None:
        return None
    if isinstance(raw, bytes):
        try:
            raw = raw.decode("utf-8")
        except UnicodeDecodeError:
            return None
    if not isinstance(raw, str) or len(raw.encode("utf-8")) > 1_048_576:
        return None
    try:
        value = json.loads(raw)
    except (TypeError, ValueError, RecursionError):
        # Deeply nested JSON within the size bound raised RecursionError.
        return None
    return value if isinstance(value, dict) else None


@dataclass(frozen=True)
class Hdf5DatasetStatistics:
    """Streaming statistics for one explicitly selected numeric dataset."""

    path: str
    shape: tuple[int, ...]
    dtype: str
    value_count: int
    finite_count: int
    non_finite_count: int
    minimum: float | None
    maximum: float | None
    mean: float | None
    rms: float | None
    scanned_bytes: int


def read_hdf5_dataset_statistics(
    path: str | Path,
    dataset_path: str,
    *,
    max_scan_bytes: int = 64 * 1024 * 1024,
    block_bytes: int = 1024 * 1024,
) -> Hdf5DatasetStatistics:
    """Compute finite-value statistics in bounded blocks after explicit user action.

    The logical dataset size and each decompressed HDF5 chunk are checked before
    reading. This is a diagnostic quick-look, not a substitute for a full
    post-processing pipeline or numerically weighted cell statistics.
    """
    dataset_path = _dataset_path_parameter(dataset_path)
    max_scan_bytes = _int_parameter(max_scan_bytes, "max_scan_bytes", minimum=1)
    block_bytes = _int_parameter(block_bytes, "block_bytes", minimum=1)
    if block_bytes > max_scan_bytes:
        raise ValueError("block_bytes cannot exceed max_scan_bytes")

    import numpy as np

    with h5py.File(_path_parameter(path), "r") as h5:
        dataset = _internal_object(h5, dataset_path)
        if dataset is None:
            raise ValueError(
                "dataset path must resolve through internal HDF5 hard links"
            )
        if not isinstance(dataset, h5py.Dataset):
            raise TypeError(f"{dataset_path} is not an HDF5 dataset")
        if dataset.dtype.kind not in "biuf":
            raise ValueError(
                "statistics support integer and real numeric datasets only"
            )
        if dataset.is_virtual:
            raise ValueError("virtual datasets are not scanned")
        if dataset.external:
            raise ValueError("externally stored datasets are not scanned")

        shape = tuple(int(size) for size in dataset.shape)
        value_count = int(prod(shape)) if shape else 1
        logical_bytes = value_count * dataset.dtype.itemsize
        if logical_bytes > max_scan_bytes:
            raise ValueError(
                f"dataset logical size {logical_bytes:,} exceeds "
                f"the {max_scan_bytes:,}-byte statistics budget"
            )
        if dataset.chunks is not None:
            chunk_bytes = prod(dataset.chunks) * dataset.dtype.itemsize
            if chunk_bytes > block_bytes:
                raise ValueError(
                    f"dataset chunk size {chunk_bytes:,} exceeds "
                    f"the {block_bytes:,}-byte statistics block budget"
                )

        if value_count == 0:
            return Hdf5DatasetStatistics(
                path=dataset_path,
                shape=shape,
                dtype=str(dataset.dtype),
                value_count=0,
                finite_count=0,
                non_finite_count=0,
                minimum=None,
                maximum=None,
                mean=None,
                rms=None,
                scanned_bytes=0,
            )

        if not shape:
            blocks = (np.asarray(dataset[()]).reshape(-1),)
        else:
            row_values = int(prod(shape[1:])) if len(shape) > 1 else 1
            row_bytes = row_values * dataset.dtype.itemsize
            if row_bytes > block_bytes:
                raise ValueError("one dataset row exceeds the statistics block budget")
            rows_per_block = max(1, block_bytes // row_bytes)
            blocks = (
                np.asarray(
                    dataset[start : min(shape[0], start + rows_per_block)]
                ).reshape(-1)
                for start in range(0, shape[0], rows_per_block)
            )

        finite_count = 0
        non_finite_count = 0
        total = np.longdouble(0)
        sum_squares = np.longdouble(0)
        minimum = None
        maximum = None
        for block in blocks:
            finite = np.isfinite(block)
            finite_values = block[finite]
            non_finite_count += int(block.size - finite_values.size)
            if finite_values.size == 0:
                continue
            finite_count += int(finite_values.size)
            block_min = float(np.min(finite_values))
            block_max = float(np.max(finite_values))
            minimum = block_min if minimum is None else min(minimum, block_min)
            maximum = block_max if maximum is None else max(maximum, block_max)
            wide = finite_values.astype(np.longdouble, copy=False)
            total += np.sum(wide, dtype=np.longdouble)
            sum_squares += np.sum(wide * wide, dtype=np.longdouble)

        mean = float(total / finite_count) if finite_count else None
        rms = float(np.sqrt(sum_squares / finite_count)) if finite_count else None
        return Hdf5DatasetStatistics(
            path=dataset_path,
            shape=shape,
            dtype=str(dataset.dtype),
            value_count=value_count,
            finite_count=finite_count,
            non_finite_count=non_finite_count,
            minimum=minimum,
            maximum=maximum,
            mean=mean,
            rms=rms,
            scanned_bytes=logical_bytes,
        )


@dataclass(frozen=True)
class Hdf5DatasetSample:
    path: str
    shape: tuple[int, ...]
    dtype: str
    total_values: int
    values: tuple[str, ...]


def read_hdf5_dataset_sample(
    path: str | Path, dataset_path: str, *, max_values: int = 32
) -> Hdf5DatasetSample:
    """Read a bounded numeric/fixed-string sample, never a full HDF5 array."""
    dataset_path = _dataset_path_parameter(dataset_path)
    max_values = _int_parameter(max_values, "max_values", minimum=1, maximum=256)

    with h5py.File(_path_parameter(path), "r") as h5:
        dataset = _internal_object(h5, dataset_path)
        if dataset is None:
            raise ValueError(
                "dataset path must resolve through internal HDF5 hard links"
            )
        if not isinstance(dataset, h5py.Dataset):
            raise TypeError(f"{dataset_path} is not an HDF5 dataset")
        shape = tuple(int(size) for size in dataset.shape)
        dtype = dataset.dtype
        if dtype.kind not in "biufcS":
            raise ValueError(
                f"sampling dtype {dtype} is disabled; only numeric and fixed "
                "strings are supported"
            )
        if dtype.itemsize * max_values > 1_048_576:
            raise ValueError("dataset element width exceeds the 1 MiB sample budget")
        if dataset.is_virtual:
            raise ValueError("virtual datasets are not sampled")
        if dataset.external:
            raise ValueError("externally stored datasets are not sampled")
        if dataset.chunks is not None:
            chunk_bytes = prod(dataset.chunks) * dtype.itemsize
            if chunk_bytes > 1_048_576:
                raise ValueError(
                    "dataset chunk exceeds the 1 MiB decompression sample budget"
                )

        if not shape:
            values = (_text(dataset[()]),)
        elif any(size == 0 for size in shape):
            values = ()
        else:
            counts = [1] * len(shape)
            remaining = max_values
            for axis in reversed(range(len(shape))):
                counts[axis] = min(shape[axis], remaining)
                remaining = max(1, remaining // counts[axis])
            selection = tuple(slice(0, count) for count in counts)
            import numpy as np

            raw = np.asarray(dataset[selection]).reshape(-1)
            values = tuple(_text(value) for value in raw[:max_values])

        return Hdf5DatasetSample(
            path=dataset_path,
            shape=shape,
            dtype=str(dtype),
            total_values=int(prod(shape)),
            values=values,
        )


def _config_names(config: dict[str, Any] | None, key: str) -> tuple[str, ...]:
    """Bounded config section keys, or () when beyond consumer caps."""
    if not config or not isinstance(config.get(key), dict):
        return ()
    names = config[key]
    if len(names) > _MAX_NAMES or any(len(name) > _MAX_TEXT for name in names):
        return ()
    return tuple(sorted(names))


def inspect_cfdx_file(path: str | Path, *, max_datasets: int = 300) -> CaseFileSummary:
    """Inspect CFDX HDF5 metadata without reading any scientific array values.

    max_datasets bounds the returned browser tree; dataset discovery stops
    once the limit is reached and reports how many entries were omitted.
    """
    max_datasets = _int_parameter(max_datasets, "max_datasets", minimum=1, maximum=5000)
    source = _path_parameter(path)
    if source.is_dir():
        # An existing directory is not a missing file; reporting
        # FileNotFoundError sent callers hunting for a path that exists.
        raise IsADirectoryError(source)
    if not source.is_file():
        raise FileNotFoundError(source)

    stat_before = source.stat()
    signature_before = (
        int(stat_before.st_dev),
        int(stat_before.st_ino),
        int(stat_before.st_size),
        int(stat_before.st_mtime_ns),
    )
    with h5py.File(source, "r") as h5:
        attrs, attributes_truncated = _root_attributes(h5)
        attr_map = dict(attrs)
        file_format = attr_map.get("format")
        schema = attr_map.get("schema_version")
        regions, regions_truncated = _region_names(h5)
        n_points, n_faces, n_cells = _mesh_counts(h5, regions)
        has_mesh = n_points is not None and n_faces is not None
        config = _case_config(h5)
        project_config = _internal_object(h5, "case/config")
        has_project_config = (
            isinstance(project_config, h5py.Dataset) and config is not None
        )
        scalar_fields, scalar_fields_truncated = _field_names(h5, "scalar")
        vector_fields, vector_fields_truncated = _field_names(h5, "vector")

        datasets: list[Hdf5DatasetInfo] = []
        datasets_truncated = False
        tree_truncated = False
        visited_objects = 0
        object_limit = min(20_000, max(1_000, max_datasets * 20))

        def collect(name: str, obj: Any):
            nonlocal datasets_truncated, tree_truncated, visited_objects
            visited_objects += 1
            if visited_objects > object_limit:
                tree_truncated = True
                return 1
            if not isinstance(obj, h5py.Dataset):
                return None
            if len(datasets) >= max_datasets:
                datasets_truncated = True
                return 1
            if len(name) + 1 > _MAX_TEXT:
                datasets_truncated = True
                return None
            shape = tuple(int(size) for size in obj.shape)
            size_bytes = (
                None
                if obj.dtype.kind == "O"
                else _bounded_count(int(prod(shape) * obj.dtype.itemsize))
            )
            dtype_text = str(obj.dtype)
            compression_text = str(obj.compression) if obj.compression else None
            datasets.append(
                Hdf5DatasetInfo(
                    path="/" + name,
                    shape=shape,
                    dtype=(
                        dtype_text
                        if len(dtype_text) <= _MAX_TEXT
                        else "<omitted: oversized dtype>"
                    ),
                    size_bytes=size_bytes,
                    storage_bytes=(
                        _bounded_count(int(obj.id.get_storage_size()))
                        if obj.dtype.kind != "O"
                        else None
                    ),
                    chunks=tuple(int(size) for size in obj.chunks)
                    if obj.chunks
                    else None,
                    compression=(
                        compression_text
                        if compression_text is None
                        or len(compression_text) <= _MAX_TEXT
                        else "<omitted: oversized compression>"
                    ),
                )
            )

        h5.visititems(collect)
        is_cfdx = file_format in _FORMATS or config is not None or has_mesh
        preview_datasets = (
            "points",
            "face_vertices",
            "face_offsets",
            "owner",
            "neighbour",
            "patch_face_ids",
            "patch_face_offsets",
        )
        preview_block_reason = None
        region_link = h5.get("regions", getlink=True)
        region_object = _internal_object(h5, "regions")
        if region_link is not None and not isinstance(region_object, h5py.Group):
            preview_block_reason = "region catalog must be an internal HDF5 group"
        elif regions_truncated:
            preview_block_reason = (
                "region catalog is incomplete or contains non-internal links"
            )
        elif regions:
            preview_block_reason = (
                "region-grouped meshes require the streaming renderer"
            )
        elif (
            n_points is not None
            and n_faces is not None
            and n_cells is not None
            and max(n_points, n_faces, n_cells) > 100_000
        ):
            preview_block_reason = "mesh exceeds the 100k entity safety limit"
        elif not all(
            isinstance(_internal_object(h5, name), h5py.Dataset)
            for name in preview_datasets
        ):
            # Keep the generic reason when there is no mesh at all; the
            # specific missing-dataset reason only helps once counts exist.
            preview_block_reason = (
                "required surface topology datasets are missing"
                if has_mesh
                else "mesh topology metadata is incomplete"
            )
        else:
            points_dataset = _internal_object(h5, "points")
            face_vertices_dataset = _internal_object(h5, "face_vertices")
            face_offsets_dataset = _internal_object(h5, "face_offsets")
            owner_dataset = _internal_object(h5, "owner")
            neighbour_dataset = _internal_object(h5, "neighbour")
            patch_ids_dataset = _internal_object(h5, "patch_face_ids")
            patch_offsets_dataset = _internal_object(h5, "patch_face_offsets")
            integer_topology = (
                face_vertices_dataset,
                face_offsets_dataset,
                owner_dataset,
                neighbour_dataset,
                patch_ids_dataset,
                patch_offsets_dataset,
            )
            if points_dataset.ndim != 2 or points_dataset.shape[1] != 3:
                preview_block_reason = "points must have shape (n_points, 3)"
            elif points_dataset.dtype.kind != "f":
                preview_block_reason = (
                    "point coordinates must use a floating-point dtype"
                )
            elif any(dataset.dtype.kind not in "iu" for dataset in integer_topology):
                preview_block_reason = (
                    "surface connectivity datasets must use integer dtypes"
                )
            elif neighbour_dataset.dtype.kind != "i":
                preview_block_reason = (
                    "neighbour indices must use a signed integer dtype"
                )
            elif any(
                dataset.is_virtual or dataset.external
                for dataset in integer_topology + (points_dataset,)
            ):
                preview_block_reason = (
                    "virtual or externally stored topology datasets are not previewed"
                )
            elif face_vertices_dataset.ndim != 1:
                preview_block_reason = (
                    "face connectivity must be a one-dimensional array"
                )
            elif n_points is None or n_faces is None or n_cells is None:
                # After the dtype checks above, so an implausible topology
                # dataset still reports its specific defect instead of the
                # missing count it caused.
                preview_block_reason = (
                    "point, face and cell counts must all be declared"
                )
            elif face_offsets_dataset.shape != (n_faces + 1,):
                preview_block_reason = "face offsets do not match the face count"
            elif owner_dataset.shape != (n_faces,) or neighbour_dataset.shape != (
                n_faces,
            ):
                preview_block_reason = (
                    "owner/neighbour arrays do not match the face count"
                )
            elif patch_offsets_dataset.ndim != 1:
                preview_block_reason = "patch offsets are malformed"
            elif patch_ids_dataset.ndim != 1 or patch_offsets_dataset.shape[0] < 2:
                preview_block_reason = "patch face metadata is missing"
            else:
                source_bytes = sum(
                    int(
                        prod(_internal_object(h5, name).shape)
                        * _internal_object(h5, name).dtype.itemsize
                    )
                    for name in preview_datasets
                )
                connectivity_entries = int(face_vertices_dataset.shape[0])
                if source_bytes > 32 * 1024 * 1024:
                    preview_block_reason = (
                        "surface topology exceeds the 32 MiB eager-load budget"
                    )
                elif connectivity_entries > 2_000_000:
                    preview_block_reason = (
                        "surface connectivity exceeds the 2M-entry eager-load budget"
                    )
        preview_supported = preview_block_reason is None
        stat_after = source.stat()
        signature_after = (
            int(stat_after.st_dev),
            int(stat_after.st_ino),
            int(stat_after.st_size),
            int(stat_after.st_mtime_ns),
        )
        if signature_after != signature_before:
            raise RuntimeError("HDF5 file changed during metadata inspection")
        resolved = source.resolve()
        return CaseFileSummary(
            path=resolved if len(str(resolved)) <= _MAX_TEXT else source,
            format=file_format,
            schema_version=schema,
            is_cfdx=is_cfdx,
            has_case_config=config is not None,
            has_project_config=has_project_config,
            has_mesh=has_mesh,
            mesh_counts_complete=(
                not regions_truncated
                and n_points is not None
                and n_faces is not None
                and n_cells is not None
            ),
            preview_supported=preview_supported,
            preview_block_reason=preview_block_reason,
            n_points=n_points,
            n_faces=n_faces,
            n_cells=n_cells,
            regions=regions,
            scalar_fields=scalar_fields,
            vector_fields=vector_fields,
            case_name=(
                config["name"]
                if config
                and isinstance(config.get("name"), str)
                and 0 < len(config["name"]) <= _MAX_TEXT
                else attr_map.get("source_case_name")
            ),
            physics=_config_names(config, "physics"),
            numerics=_config_names(config, "numerics"),
            boundaries=_config_names(config, "boundaries"),
            attributes=attrs,
            datasets=tuple(datasets),
            datasets_truncated=datasets_truncated,
            tree_truncated=tree_truncated,
            attributes_truncated=attributes_truncated,
            regions_truncated=regions_truncated,
            scalar_fields_truncated=scalar_fields_truncated,
            vector_fields_truncated=vector_fields_truncated,
            file_signature=signature_after,
        )
