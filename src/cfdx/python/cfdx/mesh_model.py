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


def _exact_index(index: object, size: int, kind: str) -> int:
    if type(index) is not int or not 0 <= index < size:
        raise IndexError(f"mesh {kind} index out of range: {index!r}")
    return index


def _clean_name(value: object, kind: str) -> str:
    if (
        not isinstance(value, str)
        or not value
        or value != value.strip()
        or any(char in value for char in "/:;")
        or any(ord(char) < 0x20 or ord(char) == 0x7F for char in value)
    ):
        raise ValueError(f"invalid {kind} name: {value!r}")
    return value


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
        if not _UNSIGNED_DECIMAL.match(value):
            raise ValueError(f"region {region!r} has invalid n_cells: {value!r}")
        return int(value)
    # numpy integers come from HDF5; bool/float/array attributes must not be
    # silently truncated into a cell count.
    if isinstance(value, (int, np.integer)) and not isinstance(value, (bool, np.bool_)):
        result = int(value)
        if result < 0:
            raise ValueError(f"region {region!r} has invalid cell count")
        return result
    raise ValueError(f"region {region!r} has invalid n_cells: {value!r}")


def _dataset(h5: h5py.Group, region: str, name: str) -> h5py.Dataset:
    obj = h5.get(name)
    if not isinstance(obj, h5py.Dataset):
        raise ValueError(  # noqa: TRY004
            f"region {region!r} dataset {name!r} is missing or not a dataset"
        )
    return obj


def _int_array(h5: h5py.Group, region: str, name: str) -> np.ndarray:
    dataset = _dataset(h5, region, name)
    if dataset.ndim != 1 or dataset.dtype.kind not in "iu":
        raise ValueError(
            f"region {region!r} dataset {name!r} must be a one-dimensional integer array"
        )
    return dataset[:]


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
    if raw == "":
        return []
    entries: list[tuple[str, int, int, int]] = []
    for item in raw.split(";"):
        fields = item.split(":")
        if len(fields) != 4:
            raise ValueError(f"invalid boundary patch metadata: {item!r}")
        name = _clean_name(fields[0], "boundary patch")
        numbers = []
        for field in fields[1:]:
            if not _UNSIGNED_DECIMAL.match(field):
                raise ValueError(f"invalid boundary patch metadata: {item!r}")
            numbers.append(int(field))
        start, count, type_code = numbers
        if type_code not in _PATCH_TYPES:
            raise ValueError(f"invalid boundary patch type code: {type_code}")
        entries.append((name, start, count, type_code))
    return entries


def _region_groups(h5: h5py.File) -> list[tuple[str, h5py.Group]]:
    if "regions" in h5:
        regions = h5["regions"]
        if not isinstance(regions, h5py.Group):
            raise ValueError("CFDX mesh 'regions' entry is not a group")
        groups: list[tuple[str, h5py.Group]] = []
        for name, group in regions.items():
            if not isinstance(group, h5py.Group):
                raise ValueError(f"CFDX mesh region {name!r} is not a group")  # noqa: TRY004
            _clean_name(name, "region")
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
                f"region {name!r} contains an invalid cell ID: {value!r}"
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
    offsets = [int(value) for value in _int_array(h5, name, "patch_face_offsets")]
    face_ids = [int(value) for value in _int_array(h5, name, "patch_face_ids")]
    if len(offsets) != len(metadata) + 1:
        raise ValueError(
            f"region {name!r} boundary patch metadata/offset count mismatch"
        )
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
        if count != offset_count or start > n_faces or start + count > n_faces:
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
    owner = _int_array(h5, name, "owner")
    neighbour = _int_array(h5, name, "neighbour")
    if len(owner) != len(neighbour):
        raise ValueError(f"region {name!r} owner/neighbour length mismatch")
    n_faces = len(owner)

    attr_n_cells = _attr_n_cells(h5, name)
    if "cell_offsets" in h5:
        cell_offsets = [int(value) for value in _int_array(h5, name, "cell_offsets")]
        if (
            not cell_offsets
            or cell_offsets[0] != 0
            or any(
                cell_offsets[i + 1] < cell_offsets[i]
                for i in range(len(cell_offsets) - 1)
            )
        ):
            raise ValueError(
                f"region {name!r} cell_offsets must start at zero and be monotonic"
            )
        offsets_n_cells = len(cell_offsets) - 1
        if attr_n_cells is not None and attr_n_cells != offsets_n_cells:
            raise ValueError(f"region {name!r} n_cells/cell_offsets count mismatch")
        n_cells = offsets_n_cells
    else:
        n_cells = attr_n_cells if attr_n_cells is not None else 0
    if any(int(value) < 0 or int(value) >= n_cells for value in owner):
        raise ValueError(f"region {name!r} owner index is outside the cell range")
    if any(int(value) < -1 or int(value) >= n_cells for value in neighbour):
        raise ValueError(f"region {name!r} neighbour index is outside the cell range")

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
        except TypeError:
            raise ValueError("mesh path must be a string or path") from None
    else:
        raise ValueError("mesh path must be a string or path")  # noqa: TRY004
    if type(raw) is not str:
        raise ValueError("mesh path must be a string or path")
    if not raw.strip():
        raise ValueError("mesh path must be a non-empty string path")
    if len(raw) > 4096:
        raise ValueError("mesh path is too long")
    if any(unicodedata.category(char) in {"Cc", "Cf", "Cs"} for char in raw):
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
