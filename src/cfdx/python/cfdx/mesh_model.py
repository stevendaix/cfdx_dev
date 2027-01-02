"""Headless mesh catalog for the GUI/TUI application layer.

The reader consumes the CFDX HDF5 mesh interchange layout.  It exposes only
metadata required by the browser and keeps numerical topology owned by C++.
Both legacy single-region files and region-grouped HDF5 cases are supported.
"""

from __future__ import annotations

import os
import re
import unicodedata
from dataclasses import dataclass
from pathlib import Path

import h5py
import numpy as np

from .setup_model import MeshSelection

_PATCH_TYPES = {
    0: "wall",
    1: "inlet",
    2: "outlet",
    3: "symmetry",
    4: "periodic",
    5: "interface",
    6: "empty",
    7: "unknown",
}
_UNSIGNED_DECIMAL = re.compile(r"[0-9]+\Z")
# Bounds mirror the downstream consumers: counts cross into the native
# layer and label formatting as int64, names become stable-id segments
# judged by MeshSelection/the mesh browser (clean, no whitespace, at
# most 4096 chars, at most 100k patches/regions), and the catalog
# materialises one cell-id string per cell, so topology datasets and
# cell counts are capped before anything is loaded or generated.  A
# sparse chunked dataset can otherwise claim 10**12 elements in a few
# kilobytes and turn dataset[:] into a multi-tebibyte allocation, and
# an n_cells attribute alone could generate unbounded synthetic ids.
_MAX_COUNT = 2**63 - 1
_MAX_NAME_CHARS = 4096
_MAX_PATCHES = 100_000
_MAX_REGIONS = 100_000
_MAX_ELEMENTS = 100_000_000
_UNCLEAN_CATEGORIES = frozenset({"Cc", "Cf", "Cs", "Zl", "Zp"})


def _exact_index(index: object, size: int, kind: str) -> int:
    # Never repr the rejected value: a hostile __repr__ must not leak.
    if type(index) is not int or not 0 <= index < size:
        raise IndexError(f"mesh {kind} index out of range")
    return index


def _clean_name(value: object, kind: str) -> str:
    if not isinstance(value, str):
        raise ValueError(f"invalid {kind} name")  # noqa: TRY004
    # Judge the exact stored text; a str subclass may lie about
    # strip/eq/repr, and the rejected value never enters the message.
    exact = str.__str__(value)
    if (
        not exact
        or len(exact) > _MAX_NAME_CHARS
        or any(char.isspace() or char in "/:;" for char in exact)
        or any(unicodedata.category(char) in _UNCLEAN_CATEGORIES for char in exact)
    ):
        raise ValueError(f"invalid {kind} name")
    return exact


def _bounded_decimal(field: str) -> int | None:
    """Exact non-negative int64 from decimal text, or None.

    The digit cap runs before int() so a multi-thousand-digit field is
    rejected by this contract instead of Python's conversion limit.
    """
    if len(field) > 19 or not _UNSIGNED_DECIMAL.match(field):
        return None
    value = int(field)
    return value if value <= _MAX_COUNT else None


@dataclass(frozen=True)
class MeshCell:
    index: int
    stable_id: str

    @property
    def selection(self) -> MeshSelection:
        return MeshSelection("cell", self.index, None, self.stable_id)


@dataclass(frozen=True)
class MeshPatch:
    index: int
    name: str
    type: str
    face_count: int
    region: str = "default"

    @property
    def stable_id(self) -> str:
        prefix = "" if self.region == "default" else f"region:{self.region}/"
        return f"{prefix}patch:{self.name}"

    @property
    def selection(self) -> MeshSelection:
        return MeshSelection("patch", self.index, self.name, self.stable_id)


@dataclass(frozen=True)
class MeshRegion:
    name: str
    n_points: int
    n_faces: int
    n_cells: int
    patches: tuple[MeshPatch, ...]
    cell_ids: tuple[str, ...]

    @property
    def stable_id(self) -> str:
        return f"region:{self.name}"

    def cell(self, index: int) -> MeshCell:
        index = _exact_index(index, len(self.cell_ids), "cell")
        return MeshCell(index, self.cell_ids[index])


@dataclass(frozen=True)
class MeshCatalog:
    n_points: int
    n_faces: int
    n_cells: int
    patches: tuple[MeshPatch, ...]
    regions: tuple[MeshRegion, ...] = ()

    @property
    def patch_names(self) -> tuple[str, ...]:
        return tuple(p.name for p in self.patches)

    @property
    def cell_ids(self) -> tuple[str, ...]:
        if self.regions:
            if len(self.regions) == 1:
                return self.regions[0].cell_ids
            return tuple(
                cell_id for region in self.regions for cell_id in region.cell_ids
            )
        return tuple(f"cell:{i}" for i in range(self.n_cells))

    def cell(self, index: int) -> MeshCell:
        ids = self.cell_ids
        index = _exact_index(index, len(ids), "cell")
        return MeshCell(index, ids[index])

    def patch(self, index: int) -> MeshPatch:
        index = _exact_index(index, len(self.patches), "patch")
        return self.patches[index]


def _attr_n_cells(h5: h5py.Group, region: str) -> int | None:
    if "n_cells" not in h5.attrs:
        return None
    value = h5.attrs["n_cells"]
    if isinstance(value, bytes):
        try:
            value = value.decode("utf-8")
        except UnicodeDecodeError as exc:
            raise ValueError(f"region {region!r} has invalid n_cells") from exc
    if isinstance(value, str):
        result = _bounded_decimal(str.__str__(value))
        if result is None:
            raise ValueError(f"region {region!r} has invalid n_cells")
        return result
    # numpy integers come from HDF5; bool/float/array attributes must not be
    # silently truncated into a cell count.
    if isinstance(value, (int, np.integer)) and not isinstance(value, (bool, np.bool_)):
        result = int(value)
        if not 0 <= result <= _MAX_COUNT:
            raise ValueError(f"region {region!r} has invalid n_cells")
        return result
    raise ValueError(f"region {region!r} has invalid n_cells")


def _dataset(h5: h5py.Group, region: str, name: str) -> h5py.Dataset:
    obj = h5.get(name)
    if not isinstance(obj, h5py.Dataset):
        raise ValueError(  # noqa: TRY004
            f"region {region!r} dataset {name!r} is missing or not a dataset"
        )
    return obj


def _int_dataset(h5: h5py.Group, region: str, name: str) -> h5py.Dataset:
    dataset = _dataset(h5, region, name)
    if dataset.ndim != 1 or dataset.dtype.kind not in "iu":
        raise ValueError(
            f"region {region!r} dataset {name!r} must be a one-dimensional integer array"
        )
    if dataset.shape[0] > _MAX_ELEMENTS:
        raise ValueError(f"region {region!r} dataset {name!r} is too large")
    return dataset


def _int_array(h5: h5py.Group, region: str, name: str) -> np.ndarray:
    return _int_dataset(h5, region, name)[:]


def _validate_index_dataset(
    dataset: h5py.Dataset, region: str, name: str, low: int, high: int
) -> None:
    """Range-check a topology dataset in blocks, without loading it whole."""
    for start in range(0, dataset.shape[0], 1_000_000):
        block = dataset[start : start + 1_000_000]
        if block.size and (int(block.min()) < low or int(block.max()) >= high):
            raise ValueError(
                f"region {region!r} {name} index is outside the cell range"
            )


def _validate_offsets_dataset(dataset: h5py.Dataset, region: str) -> None:
    """cell_offsets must start at zero and be monotonic, checked in blocks."""
    previous: int | None = None
    for start in range(0, dataset.shape[0], 1_000_000):
        block = dataset[start : start + 1_000_000]
        if not block.size:
            continue
        if previous is None:
            if int(block[0]) != 0:
                break
        elif int(block[0]) < previous:
            break
        if block.size > 1 and bool((block[1:] < block[:-1]).any()):
            break
        previous = int(block[-1])
    else:
        if previous is not None:
            return
    raise ValueError(
        f"region {region!r} cell_offsets must start at zero and be monotonic"
    )


def _parse_patch_metadata(raw: object, region: str) -> list[tuple[str, int, int, int]]:
    """Parse ``name:start:count:type`` entries, as the C++ reader does."""
    if isinstance(raw, bytes):
        try:
            raw = raw.decode("utf-8")
        except UnicodeDecodeError as exc:
            raise ValueError(
                f"region {region!r} boundary patch metadata is not UTF-8"
            ) from exc
    if not isinstance(raw, str):
        raise ValueError(  # noqa: TRY004
            f"region {region!r} boundary patch metadata must be text"
        )
    raw = str.__str__(raw)
    if raw == "":
        return []
    if raw.count(";") + 1 > _MAX_PATCHES:
        raise ValueError(f"region {region!r} has too many boundary patches")
    entries: list[tuple[str, int, int, int]] = []
    for item in raw.split(";"):
        fields = item.split(":")
        if len(fields) != 4:
            raise ValueError("invalid boundary patch metadata")
        name = _clean_name(fields[0], "boundary patch")
        numbers = []
        for field in fields[1:]:
            number = _bounded_decimal(field)
            if number is None:
                raise ValueError("invalid boundary patch metadata")
            numbers.append(number)
        start, count, type_code = numbers
        if type_code not in _PATCH_TYPES:
            raise ValueError("invalid boundary patch type code")
        entries.append((name, start, count, type_code))
    return entries


def _region_groups(h5: h5py.File) -> list[tuple[str, h5py.Group]]:
    if "regions" in h5:
        regions = h5["regions"]
        if not isinstance(regions, h5py.Group):
            raise ValueError("CFDX mesh 'regions' entry is not a group")
        if len(regions) > _MAX_REGIONS:
            raise ValueError("CFDX mesh has too many regions")
        groups: list[tuple[str, h5py.Group]] = []
        for name, group in regions.items():
            name = _clean_name(name, "region")
            if not isinstance(group, h5py.Group):
                raise ValueError(f"CFDX mesh region {name!r} is not a group")  # noqa: TRY004
            if name == "default":
                raise ValueError("CFDX mesh region name 'default' is reserved")
            groups.append((name, group))
        if not groups:
            raise ValueError("CFDX mesh contains no readable region")
        return groups
    if "points" in h5:
        return [("default", h5)]
    return []


def _read_cell_ids(h5: h5py.Group, name: str, n_cells: int) -> tuple[str, ...]:
    if "cell_ids" not in h5:
        return tuple(
            f"region:{name}/cell:{i}" if name != "default" else f"cell:{i}"
            for i in range(n_cells)
        )
    dataset = _dataset(h5, name, "cell_ids")
    if dataset.ndim != 1 or len(dataset) != n_cells:
        raise ValueError(f"region {name!r} cell_ids length mismatch")
    ids: list[str] = []
    for value in dataset[:]:
        if isinstance(value, bytes):
            try:
                value = value.decode("utf-8")
            except UnicodeDecodeError as exc:
                raise ValueError(
                    f"region {name!r} contains a non-UTF-8 cell ID"
                ) from exc
        if isinstance(value, (int, np.integer)) and not isinstance(
            value, (bool, np.bool_)
        ):
            if int(value) < 0:
                raise ValueError(f"region {name!r} contains a negative cell ID")
            text = str(int(value))
        elif isinstance(value, str):
            text = _clean_name(value, "cell ID")
        else:
            raise ValueError(  # noqa: TRY004
                f"region {name!r} contains an invalid cell ID"
            )
        ids.append(
            f"region:{name}/cell:{text}" if name != "default" else f"cell:{text}"
        )
    if len(ids) != len(set(ids)):
        raise ValueError(f"region {name!r} cell IDs must be unique")
    return tuple(ids)


def _read_patches(h5: h5py.Group, name: str, n_faces: int) -> tuple[MeshPatch, ...]:
    has_metadata = "boundary_patches" in h5.attrs
    has_ids = "patch_face_ids" in h5
    has_offsets = "patch_face_offsets" in h5
    # The C++ and Python writers omit the whole patch schema when a mesh has
    # no boundary patches; a partial schema is inconsistent.
    if not has_metadata and not has_ids and not has_offsets:
        return ()
    if not (has_ids and has_offsets):
        raise ValueError(f"region {name!r} is missing boundary patch datasets")
    metadata = _parse_patch_metadata(h5.attrs.get("boundary_patches", ""), name)
    offsets_dataset = _int_dataset(h5, name, "patch_face_offsets")
    if offsets_dataset.shape[0] != len(metadata) + 1:
        raise ValueError(
            f"region {name!r} boundary patch metadata/offset count mismatch"
        )
    offsets = [int(value) for value in offsets_dataset[:]]
    face_ids = [int(value) for value in _int_array(h5, name, "patch_face_ids")]
    if not offsets or offsets[0] != 0 or offsets[-1] != len(face_ids):
        raise ValueError(f"region {name!r} patch offsets must span patch_face_ids")
    if any(offsets[i + 1] < offsets[i] for i in range(len(offsets) - 1)):
        raise ValueError(f"region {name!r} patch offsets must be monotonic")
    if any(fid < 0 or fid >= n_faces for fid in face_ids):
        raise ValueError(f"region {name!r} contains an out-of-range patch face ID")
    if len(face_ids) != len(set(face_ids)):
        raise ValueError(f"region {name!r} patch face IDs must be unique")

    names = [item[0] for item in metadata]
    if len(names) != len(set(names)):
        raise ValueError(f"region {name!r} boundary patch names must be unique")

    patches = []
    for i, (patch_name, start, count, type_code) in enumerate(metadata):
        offset_count = offsets[i + 1] - offsets[i]
        # Both writers store the segment's first face id as start.
        if (
            count != offset_count
            or start > n_faces
            or start + count > n_faces
            or (count and start != face_ids[offsets[i]])
        ):
            raise ValueError(
                f"region {name!r} boundary patch {patch_name!r} "
                "face count/range is inconsistent"
            )
        patches.append(MeshPatch(i, patch_name, _PATCH_TYPES[type_code], count, name))
    return tuple(patches)


def _read_region(name: str, h5: h5py.Group) -> MeshRegion:
    if "points" not in h5 or "owner" not in h5 or "neighbour" not in h5:
        raise ValueError(f"region {name!r} is missing mandatory topology datasets")
    points = _dataset(h5, name, "points")
    if points.ndim != 2 or points.shape[1] != 3 or points.dtype.kind not in "fiu":
        raise ValueError(
            f"region {name!r} points must be an (n_points, 3) numeric array"
        )
    n_points = int(points.shape[0])
    if n_points > _MAX_COUNT:
        raise ValueError(f"region {name!r} point count is too large")
    owner = _int_dataset(h5, name, "owner")
    neighbour = _int_dataset(h5, name, "neighbour")
    if owner.shape[0] != neighbour.shape[0]:
        raise ValueError(f"region {name!r} owner/neighbour length mismatch")
    n_faces = int(owner.shape[0])

    attr_n_cells = _attr_n_cells(h5, name)
    if "cell_offsets" in h5:
        cell_offsets = _int_dataset(h5, name, "cell_offsets")
        _validate_offsets_dataset(cell_offsets, name)
        offsets_n_cells = int(cell_offsets.shape[0]) - 1
        if attr_n_cells is not None and attr_n_cells != offsets_n_cells:
            raise ValueError(f"region {name!r} n_cells/cell_offsets count mismatch")
        n_cells = offsets_n_cells
    else:
        n_cells = attr_n_cells if attr_n_cells is not None else 0
    if n_cells > _MAX_ELEMENTS:
        raise ValueError(f"region {name!r} cell count is too large")
    _validate_index_dataset(owner, name, "owner", 0, n_cells)
    _validate_index_dataset(neighbour, name, "neighbour", -1, n_cells)

    ids = _read_cell_ids(h5, name, n_cells)
    patches = _read_patches(h5, name, n_faces)
    return MeshRegion(name, n_points, n_faces, n_cells, patches, ids)


def _checked_mesh_path(value: object) -> Path:
    """Validate a mesh path under the Project ValueError contract.

    Only a bare ``""`` was rejected before: a PathLike resolving to ``""``
    became ``"."`` (IsADirectoryError for the cwd), blank/NUL/surrogate
    text reported a misleading FileNotFoundError, an over-long path a raw
    OSError, and non-text/exotic PathLike results a TypeError where the
    application facade already raises ValueError for the same argument.
    Resolve ``os.fspath`` exactly once; exact ``str`` only, so a hostile
    subclass cannot crash validation itself. The clean-text rules mirror
    ``Project._checked_path``.
    """
    if isinstance(value, (str, os.PathLike)):
        try:
            raw = os.fspath(value)
        except Exception:  # noqa: BLE001 -- a hostile __fspath__ must not leak
            raise ValueError("mesh path must be a string or path") from None
    else:
        raise ValueError("mesh path must be a string or path")  # noqa: TRY004
    if type(raw) is not str:
        raise ValueError("mesh path must be a string or path")
    if not raw.strip():
        raise ValueError("mesh path must be a non-empty string path")
    if len(raw) > 4096:
        raise ValueError("mesh path is too long")
    if any(unicodedata.category(char) in _UNCLEAN_CATEGORIES for char in raw):
        raise ValueError("mesh path must be clean text")
    return Path(raw)


def read_mesh_catalog(path: str | Path) -> MeshCatalog:
    """Read a real CFDX HDF5 mesh, including a multi-region catalog."""
    path = _checked_mesh_path(path)
    if path.is_dir():
        raise IsADirectoryError(path)
    if not path.is_file():
        raise FileNotFoundError(path)
    with h5py.File(path, "r") as h5:
        groups = _region_groups(h5)
        if not groups:
            raise ValueError("CFDX mesh contains no readable region")
        regions = tuple(_read_region(name, group) for name, group in groups)
        if len(regions) == 1 and regions[0].name == "default":
            region = regions[0]
            return MeshCatalog(
                region.n_points, region.n_faces, region.n_cells, region.patches, regions
            )
        patches = tuple(patch for region in regions for patch in region.patches)
        return MeshCatalog(
            sum(region.n_points for region in regions),
            sum(region.n_faces for region in regions),
            sum(region.n_cells for region in regions),
            patches,
            regions,
        )
