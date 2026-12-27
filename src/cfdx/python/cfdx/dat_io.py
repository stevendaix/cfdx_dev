"""Reader/writer for CFDX DAT numerical checkpoints.

DAT checkpoints support both the legacy text representation and an HDF5
container representation. The HDF5 representation keeps the same logical
checkpoint model while allowing large field arrays to be loaded efficiently.
"""

from __future__ import annotations

import math
import operator
import os
import re
from collections.abc import Mapping
from dataclasses import dataclass
from pathlib import Path

import h5py
import numpy as np

_UINT64_MAX = 2**64 - 1
_INT64_MIN = -(2**63)
_INT64_MAX = 2**63 - 1
# Text tokens are written by the native writer (plain decimal) or by hand in
# the same vocabulary. Python's int()/float() would also accept underscores,
# a leading '+', non-ASCII digits and 'nan'/'inf' spellings, none of which
# the native reader accepts, so the grammar is pinned explicitly.
_INT_TOKEN = re.compile(r"-?(?:0|[1-9][0-9]*)\Z")
_FLOAT_TOKEN = re.compile(r"-?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?\Z")
_RESERVED_ATTRIBUTES = frozenset({"format", "version", "cells", "iteration", "time"})


def _strict_int(value: object, label: str) -> int:
    """Exact integer: bool and float lookalikes are not integers here."""
    if isinstance(value, bool):
        raise ValueError(f"{label} must be an integer")  # noqa: TRY004
    try:
        return operator.index(value)  # type: ignore[arg-type]
    except TypeError:
        raise ValueError(f"{label} must be an integer") from None


def _finite_real(value: object, label: str) -> float:
    # Reject non-real scalars up front: float() would turn a boolean into
    # 1.0/0.0, and for np.complex64 (not a Python complex) it silently
    # discards the imaginary part instead of raising. np.bool_ likewise is
    # not a Python bool.
    if isinstance(
        value, (bool, np.bool_, complex, np.complexfloating, str, bytes, np.ndarray)
    ):
        raise ValueError(f"{label} must be a finite number")  # noqa: TRY004
    try:
        result = float(value)  # type: ignore[arg-type]
    except (TypeError, ValueError, OverflowError):
        raise ValueError(f"{label} must be a finite number") from None
    if not math.isfinite(result):
        raise ValueError(f"{label} must be a finite number")
    return result


def _valid_name(name: object, label: str) -> str:
    """Field/attribute names must survive both the text and HDF5 forms.

    A '/' would create nested HDF5 groups the reader then rejects, and
    whitespace or control characters cannot appear in a text token.
    """
    if not isinstance(name, str) or not name or name in (".", ".."):
        raise ValueError(f"invalid {label} name {name!r}")
    for char in name:
        code = ord(char)
        if char == "/" or char.isspace() or code < 0x20 or 0x7F <= code <= 0x9F:
            raise ValueError(f"invalid {label} name {name!r}")
    try:
        name.encode("utf-8")
    except UnicodeEncodeError:
        raise ValueError(f"invalid {label} name {name!r}") from None
    return name


@dataclass(frozen=True)
class DatField:
    name: str
    dimension: int
    values: list[float]

    @property
    def is_vector(self) -> bool:
        return self.dimension > 1

    def component(self, index: int) -> list[float]:
        index = _strict_int(index, "component index")
        dimension = _strict_int(self.dimension, "field dimension")
        if dimension <= 0:
            raise ValueError(f"invalid field {self.name!r}")
        if index < 0 or index >= dimension:
            raise IndexError(index)
        return self.values[index::dimension]


@dataclass(frozen=True)
class DatRestart:
    version: int
    cells: int
    iteration: int
    time: float
    fields: dict[str, DatField]
    # Persistent global cell identities, independent of MPI rank/local ordering.
    cell_ids: tuple[int, ...] | None = None
    # Mesh identity recorded by a native DAT writer, as
    # (n_points, n_faces, n_cells, geometry_checksum). The native C++ restart
    # reader compares it against the mesh it is restarting; this layer has no
    # mesh to compare against and only carries it. Absent for DAT versions
    # before the identity contract.
    mesh_identity: tuple[int, int, int, int] | None = None
    # Facial fields (e.g. the authoritative Rhie-Chow face mass flux "mdot")
    # appended after the cellular optional fields. Their value count is the
    # face count of the writer's mesh, recorded in mesh_identity, not the
    # cell count. None when the checkpoint carries no facial section.
    face_fields: dict[str, DatField] | None = None


# DAT text versions understood by this reader.
#   1 — velocity and pressure only.
#   2 — adds the optional T / k / second turbulence section.
#   3 — adds the mesh identity the native restart reader validates.
#   4 — adds the explicit SST omega field; optional fields remain name-based.
#   5 — adds the optional authoritative face mass-flux section.
DAT_TEXT_IDENTITY_VERSION = 3
DAT_TEXT_SST_VERSION = 4
DAT_TEXT_FACE_FIELDS_VERSION = 5
_SUPPORTED_TEXT_VERSIONS = (
    1,
    2,
    DAT_TEXT_IDENTITY_VERSION,
    DAT_TEXT_SST_VERSION,
    DAT_TEXT_FACE_FIELDS_VERSION,
)


def _validate_fields(fields: object, count: int, label: str) -> dict[str, DatField]:
    if not isinstance(fields, Mapping) or not fields:
        raise ValueError(f"DAT restart contains no {label}")
    for name, field in fields.items():
        _valid_name(name, label)
        if not isinstance(field, DatField) or field.name != name:
            raise ValueError(f"invalid {label} {name!r}")
        dimension = _strict_int(field.dimension, f"{label} {name!r} dimension")
        if dimension <= 0:
            raise ValueError(f"invalid {label} {name!r}")
        if not isinstance(field.values, (list, tuple, np.ndarray)) or (
            isinstance(field.values, np.ndarray) and field.values.ndim != 1
        ):
            raise ValueError(f"{label} {name!r} values must be a sequence")
        if len(field.values) != count * dimension:
            raise ValueError(f"{label} {name!r} has an invalid value count")
        for value in field.values:
            _finite_real(value, f"{label} {name!r} values")
    return fields  # type: ignore[return-value]


def _validate(restart: DatRestart) -> DatRestart:
    if not isinstance(restart, DatRestart):
        raise ValueError("DAT checkpoint must be a DatRestart")  # noqa: TRY004
    version = _strict_int(restart.version, "DAT version")
    if version not in _SUPPORTED_TEXT_VERSIONS:
        raise ValueError(f"unsupported DAT version {restart.version}")
    cells = _strict_int(restart.cells, "DAT cell count")
    iteration = _strict_int(restart.iteration, "DAT iteration")
    if not 1 <= cells <= _UINT64_MAX or not 0 <= iteration <= _UINT64_MAX:
        raise ValueError("invalid DAT checkpoint metadata")
    if _finite_real(restart.time, "time") < 0:
        raise ValueError("time must be finite and nonnegative")
    if restart.mesh_identity is not None:
        if version < DAT_TEXT_IDENTITY_VERSION:
            raise ValueError("DAT mesh identity requires version 3")
        identity = restart.mesh_identity
        if not isinstance(identity, (list, tuple)) or len(identity) != 4:
            raise ValueError("DAT checkpoint mesh identity must have four components")
        components = [
            _strict_int(value, "DAT checkpoint mesh identity") for value in identity
        ]
        if any(not 0 <= value <= _UINT64_MAX for value in components):
            raise ValueError(
                "DAT checkpoint mesh identity must fit unsigned 64-bit integers"
            )
        if components[2] != cells:
            raise ValueError(
                "DAT checkpoint mesh identity cell count differs from cells"
            )
    if restart.cell_ids is not None:
        if not isinstance(restart.cell_ids, (list, tuple, np.ndarray)) or (
            isinstance(restart.cell_ids, np.ndarray) and restart.cell_ids.ndim != 1
        ):
            raise ValueError("DAT checkpoint cell_ids must be a sequence")
        cell_ids = [
            _strict_int(value, "DAT checkpoint cell id") for value in restart.cell_ids
        ]
        if len(cell_ids) != cells:
            raise ValueError("DAT checkpoint cell_ids count differs from cells")
        if len(set(cell_ids)) != len(cell_ids):
            raise ValueError("DAT checkpoint contains duplicate cell ids")
        if any(not 0 <= value <= _UINT64_MAX for value in cell_ids):
            raise ValueError(
                "DAT checkpoint cell ids must fit unsigned 64-bit integers"
            )
    if restart.face_fields is not None:
        if version < DAT_TEXT_FACE_FIELDS_VERSION:
            raise ValueError("DAT face fields require version 5")
        if restart.mesh_identity is None:
            raise ValueError("DAT facial fields require a mesh identity")
        _validate_fields(restart.face_fields, restart.mesh_identity[1], "facial field")
    _validate_fields(restart.fields, cells, "field")
    return restart


def _parse_int_token(token: str, label: str) -> int:
    if not _INT_TOKEN.match(token) or len(token.lstrip("-")) > 20:
        raise ValueError(f"invalid {label}")
    return int(token)


def _parse_float_token(token: str, label: str) -> float:
    if not _FLOAT_TOKEN.match(token):
        raise ValueError(f"invalid {label}")
    value = float(token)
    if not math.isfinite(value):
        raise ValueError(f"invalid {label}")
    return value


def _read_text(path: Path) -> DatRestart:
    try:
        tokens = path.read_text(encoding="utf-8").split()
    except UnicodeDecodeError as exc:
        raise ValueError("DAT restart is not valid UTF-8 text") from exc
    if not tokens:
        raise ValueError("empty DAT restart")
    pos = 0

    def take(label: str) -> str:
        nonlocal pos
        if pos >= len(tokens):
            raise ValueError(f"unexpected end of DAT while reading {label}")
        value = tokens[pos]
        pos += 1
        return value

    if take("DAT magic") != "CFDX-DAT":
        raise ValueError("unsupported DAT format")
    version = _parse_int_token(take("DAT version"), "DAT version")
    if version not in _SUPPORTED_TEXT_VERSIONS:
        raise ValueError(f"unsupported DAT version {version}")

    if take("cells key") != "cells":
        raise ValueError("expected 'cells'")
    cells = _parse_int_token(take("cell count"), "cell count")
    if cells < 1:
        raise ValueError("invalid cell count")

    if take("iteration key") != "iteration":
        raise ValueError("expected 'iteration'")
    iteration = _parse_int_token(take("iteration"), "iteration")
    if iteration < 0:
        raise ValueError("invalid iteration")

    if take("time key") != "time":
        raise ValueError("expected 'time'")
    time = _parse_float_token(take("time"), "time")

    mesh_identity: tuple[int, int, int, int] | None = None
    if version >= DAT_TEXT_IDENTITY_VERSION:
        # The identity the native restart reader validates against. Recorded
        # here, not checked: this layer holds no mesh, so a mismatch is for the
        # caller that has one to detect.
        if take("identity key") != "identity":
            raise ValueError("expected 'identity'")
        components = [
            _parse_int_token(take(label), "DAT mesh identity")
            for label in (
                "identity points",
                "identity faces",
                "identity cells",
                "identity checksum",
            )
        ]
        if components[2] != cells:
            raise ValueError(
                "DAT checkpoint mesh identity cell count differs from cells"
            )
        mesh_identity = (components[0], components[1], components[2], components[3])

    fields: dict[str, DatField] = {}
    face_fields: dict[str, DatField] | None = None
    seen_optional_marker = False
    while pos < len(tokens):
        # The native writer marks the optional-field section between the
        # mandatory fields and the optional ones. It is consumed here wherever
        # it appears, so a checkpoint written by the C++ writer parses; the
        # marker is absent from hand-written DATs, and both forms are accepted.
        # It is a single section marker, not a repeatable separator.
        if tokens[pos] == "optional_fields":
            if seen_optional_marker:
                raise ValueError("duplicate 'optional_fields' marker")
            seen_optional_marker = True
            pos += 1
            continue
        if tokens[pos] == "face_fields":
            if version < DAT_TEXT_FACE_FIELDS_VERSION:
                raise ValueError("DAT face fields require version 5")
            # Facial section appended by writers that persist the face mass
            # flux. The declared count is the writer's face count; it must
            # match the recorded mesh identity before any facial value is
            # consumed, and only facial fields may follow.
            pos += 1
            declared_faces = _parse_int_token(take("face count"), "face count")
            if mesh_identity is None or declared_faces != mesh_identity[1]:
                raise ValueError("DAT face count differs from mesh identity")
            face_fields = {}
            while pos < len(tokens):
                if take("field key") != "field":
                    raise ValueError("expected 'field' in facial section")
                face_name = _valid_name(take("face field name"), "facial field")
                if face_name in face_fields:
                    raise ValueError(f"duplicate facial field name: {face_name!r}")
                face_dimension = _parse_int_token(
                    take(f"{face_name} dimension"),
                    f"dimension for facial field {face_name!r}",
                )
                if face_dimension <= 0:
                    raise ValueError(
                        f"invalid dimension for facial field {face_name!r}"
                    )
                face_values = [
                    _parse_float_token(
                        take(f"{face_name} values"),
                        f"value in facial field {face_name!r}",
                    )
                    for _ in range(declared_faces * face_dimension)
                ]
                face_fields[face_name] = DatField(
                    face_name, face_dimension, face_values
                )
            break
        if take("field key") != "field":
            raise ValueError("expected 'field'")
        name = _valid_name(take("field name"), "field")
        if name in fields:
            raise ValueError(f"duplicate field name: {name!r}")
        dimension = _parse_int_token(
            take(f"{name} dimension"), f"dimension for field {name!r}"
        )
        if dimension <= 0:
            raise ValueError(f"invalid dimension for field {name!r}")
        values = [
            _parse_float_token(take(f"{name} values"), f"value in field {name!r}")
            for _ in range(cells * dimension)
        ]
        fields[name] = DatField(name, dimension, values)

    return _validate(
        DatRestart(
            version, cells, iteration, time, fields, None, mesh_identity, face_fields
        )
    )


def _hdf5_int_attr(h5: h5py.File, name: str, default: int | None = None) -> int:
    if name not in h5.attrs:
        if default is not None:
            return default
        raise ValueError(f"DAT HDF5 checkpoint is missing attribute {name!r}")
    value = h5.attrs[name]
    # int() would truncate 2.9 to 2 and parse "2"; only an integer scalar
    # stored by a DAT writer is a valid count/version.
    if isinstance(value, np.ndarray):
        if value.ndim != 0:
            raise ValueError(f"DAT HDF5 attribute {name!r} must be an integer")
        value = value[()]
    return _strict_int(value, f"DAT HDF5 attribute {name!r}")


def _hdf5_float_attr(h5: h5py.File, name: str) -> float:
    if name not in h5.attrs:
        raise ValueError(f"DAT HDF5 checkpoint is missing attribute {name!r}")
    value = h5.attrs[name]
    if isinstance(value, np.ndarray):
        if value.ndim != 0:
            raise ValueError(f"DAT HDF5 attribute {name!r} must be a number")
        value = value[()]
    return _finite_real(value, f"DAT HDF5 attribute {name!r}")


def _read_hdf5(path: Path) -> DatRestart:
    with h5py.File(path, "r") as h5:
        if h5.attrs.get("format", "") not in ("CFDX-DAT", b"CFDX-DAT"):
            raise ValueError("not a CFDX DAT HDF5 checkpoint")
        version = _hdf5_int_attr(h5, "version", default=2)
        cells = _hdf5_int_attr(h5, "cells")
        iteration = _hdf5_int_attr(h5, "iteration")
        time = _hdf5_float_attr(h5, "time")
        cell_ids: tuple[int, ...] | None = None
        if "cell_ids" in h5:
            dataset = h5["cell_ids"]
            if not isinstance(dataset, h5py.Dataset) or dataset.ndim != 1:
                raise ValueError("DAT HDF5 cell_ids must be a one-dimensional dataset")
            if dataset.dtype.kind not in "iu":
                raise ValueError("DAT HDF5 cell_ids must contain non-negative integers")
            ids = dataset[()]
            if dataset.dtype.kind == "i" and np.any(ids < 0):
                raise ValueError("DAT HDF5 cell_ids must contain non-negative integers")
            cell_ids = tuple(int(value) for value in ids)
        mesh_identity = None
        if "mesh_identity" in h5:
            dataset = h5["mesh_identity"]
            if (
                not isinstance(dataset, h5py.Dataset)
                or dataset.shape != (4,)
                or dataset.dtype.kind not in "iu"
            ):
                raise ValueError("DAT HDF5 mesh identity must contain four integers")
            values = dataset[()]
            if dataset.dtype.kind == "i" and np.any(values < 0):
                raise ValueError("DAT HDF5 mesh identity must contain four integers")
            points, faces, identity_cells, checksum = map(int, values)
            mesh_identity = (points, faces, identity_cells, checksum)
        if "fields" not in h5:
            raise ValueError("DAT HDF5 checkpoint has no fields group")
        fields = _read_hdf5_fields(h5["fields"], cells)
        face_fields = None
        if "face_fields" in h5:
            if mesh_identity is None:
                raise ValueError("DAT facial fields require a mesh identity")
            face_fields = _read_hdf5_fields(h5["face_fields"], mesh_identity[1])
    return _validate(
        DatRestart(
            version,
            cells,
            iteration,
            time,
            fields,
            cell_ids,
            mesh_identity,
            face_fields,
        )
    )


def _read_hdf5_fields(group: h5py.Group, count: int) -> dict[str, DatField]:
    if not isinstance(group, h5py.Group):
        raise ValueError("DAT HDF5 fields must be stored in a group")  # noqa: TRY004
    fields: dict[str, DatField] = {}
    for name, dataset in group.items():
        _valid_name(name, "field")
        if not isinstance(dataset, h5py.Dataset):
            raise ValueError(f"DAT HDF5 field {name!r} is not a dataset")  # noqa: TRY004
        # DAT fields are real physical quantities. Check the on-disk type
        # before a float conversion can discard an imaginary part, parse a
        # numeric string or turn a boolean into 1.0.
        if dataset.dtype.kind not in "fiu":
            raise ValueError(f"field {name!r} must use a real numeric dtype")
        if dataset.ndim not in (1, 2) or dataset.shape[0] != count:
            raise ValueError(f"field {name!r} has an invalid value count")
        dimension = 1 if dataset.ndim == 1 else int(dataset.shape[1])
        if dimension <= 0:
            raise ValueError(f"invalid field {name!r}")
        values = np.asarray(dataset[()], dtype=float).reshape(-1)
        fields[name] = DatField(name, dimension, values.tolist())
    return fields


def _checked_dat_path(value: str | Path) -> Path:
    """Return ``value`` as a Path under the DAT ValueError contract.

    A PathLike whose ``__fspath__`` returns bytes/int passes the isinstance
    check, so converting with ``Path(value)`` leaked a raw TypeError where a
    direct int/bytes argument gets ValueError. Resolve ``os.fspath`` exactly
    once, so callers that also store the path store the file they read.
    """
    if isinstance(value, (str, os.PathLike)):
        try:
            raw = os.fspath(value)
        except TypeError:
            raise ValueError("DAT checkpoint path must be a string or path") from None
    else:
        raise ValueError("DAT checkpoint path must be a string or path")  # noqa: TRY004
    if not isinstance(raw, str):
        raise ValueError("DAT checkpoint path must be a string or path")  # noqa: TRY004
    return Path(raw)


def read_dat_restart(path: str | Path) -> DatRestart:
    """Read a CFDX DAT checkpoint, detecting text or HDF5 representation."""
    path = _checked_dat_path(path)
    if not path.exists():
        raise FileNotFoundError(path)
    if not path.is_file():
        raise ValueError(f"DAT checkpoint is not a file: {path}")
    if h5py.is_hdf5(path):
        return _read_hdf5(path)
    return _read_text(path)


def write_dat_hdf5(
    path: str | Path,
    restart: DatRestart,
    attributes: dict[str, int] | None = None,
) -> Path:
    """Write a CFDX DAT checkpoint as an HDF5 container.

    ``attributes`` carries caller-owned root attributes such as the case
    revision binding. They are written in the same file handle as the
    checkpoint data so a published checkpoint is never observed without the
    metadata that qualifies it.
    """
    path = _checked_dat_path(path)
    _validate(restart)
    # Validate caller attributes before opening the file: opening with "w"
    # truncates an existing checkpoint, and an attribute that then fails
    # (or silently overwrites cells/version/...) must not destroy it.
    checked_attributes: dict[str, int] = {}
    if attributes is not None:
        if not isinstance(attributes, Mapping):
            raise ValueError("DAT checkpoint attributes must be a mapping")
        for name, value in attributes.items():
            _valid_name(name, "attribute")
            if name in _RESERVED_ATTRIBUTES:
                raise ValueError(f"DAT checkpoint attribute {name!r} is reserved")
            checked = _strict_int(value, f"DAT checkpoint attribute {name!r}")
            if not _INT64_MIN <= checked <= _INT64_MAX:
                raise ValueError(
                    f"DAT checkpoint attribute {name!r} must fit a signed 64-bit integer"
                )
            checked_attributes[name] = checked
    path.parent.mkdir(parents=True, exist_ok=True)
    with h5py.File(path, "w") as h5:
        h5.attrs["format"] = "CFDX-DAT"
        h5.attrs["version"] = restart.version
        h5.attrs["cells"] = restart.cells
        h5.attrs["iteration"] = restart.iteration
        h5.attrs["time"] = restart.time
        for name, value in checked_attributes.items():
            h5.attrs[name] = value
        if restart.cell_ids is not None:
            h5.create_dataset(
                "cell_ids", data=np.asarray(restart.cell_ids, dtype=np.uint64)
            )
        if restart.mesh_identity is not None:
            h5.create_dataset(
                "mesh_identity", data=np.asarray(restart.mesh_identity, dtype=np.uint64)
            )
        _write_hdf5_fields(h5.create_group("fields"), restart.fields, restart.cells)
        if restart.face_fields is not None and restart.mesh_identity is not None:
            _write_hdf5_fields(
                h5.create_group("face_fields"),
                restart.face_fields,
                restart.mesh_identity[1],
            )
    return path


def _write_hdf5_fields(
    group: h5py.Group, fields: dict[str, DatField], count: int
) -> None:
    for name, field in fields.items():
        values = np.asarray(field.values, dtype=np.float64).reshape(
            count, field.dimension
        )
        if field.dimension == 1:
            values = values[:, 0]
        group.create_dataset(name, data=values)


def remap_dat_restart(
    restart: DatRestart, target_cell_ids: list[int] | tuple[int, ...]
) -> DatRestart:
    """Reorder checkpoint fields from persistent source IDs to target cell IDs.

    This is rank-independent: the source and target local orderings may differ
    and may represent different MPI decompositions, provided the same global
    cell IDs are present. The mesh identity and any facial fields are not
    carried over: they describe the source mesh ordering, which the remap
    deliberately leaves behind.
    """
    _validate(restart)
    if restart.cell_ids is None:
        raise ValueError("checkpoint has no persistent cell ids")
    if not isinstance(target_cell_ids, (list, tuple)) or not target_cell_ids:
        raise ValueError("target cell ids must be a non-empty sequence")
    target = tuple(_strict_int(value, "target cell id") for value in target_cell_ids)
    if len(set(target)) != len(target):
        raise ValueError("target cell ids contain duplicates")
    if any(not 0 <= value <= _UINT64_MAX for value in target):
        raise ValueError("target cell ids must fit unsigned 64-bit integers")
    source_index = {cell_id: i for i, cell_id in enumerate(restart.cell_ids)}
    missing = [cell_id for cell_id in target if cell_id not in source_index]
    if missing:
        raise ValueError(f"target cell id missing from checkpoint: {missing[0]}")
    fields: dict[str, DatField] = {}
    for name, field in restart.fields.items():
        values: list[float] = []
        for cell_id in target:
            src = source_index[cell_id]
            begin = src * field.dimension
            end = begin + field.dimension
            values.extend(field.values[begin:end])
        fields[name] = DatField(field.name, field.dimension, values)
    return _validate(
        # The mesh identity is deliberately not carried over: the result is
        # reordered onto a different cell set, so the recorded identity no longer
        # describes it and forwarding it would claim a validation that no longer
        # holds.
        DatRestart(
            restart.version,
            len(target),
            restart.iteration,
            restart.time,
            fields,
            target,
        )
    )
