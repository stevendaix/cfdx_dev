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
import stat
import tempfile
import unicodedata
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
_RESERVED_ATTRIBUTES = frozenset(
    {"format", "version", "cells", "iteration", "time", "topology_checksum"}
)
# Same bounds as the neighbouring session/checkpoint contracts: field
# names are displayed (case tree, GUI) and the session caps fields at
# 4096, so a checkpoint the session must reject is rejected here first
# instead of being written to disk. Names/attributes beyond 1024 chars
# also overflow HDF5 object headers with a raw OSError at write time.
_MAX_NAME_CHARS = 1024
_MAX_FIELDS = 4096
_MAX_PATH_CHARS = 4096
_MAX_COMPONENT_BYTES = 255
_UNCLEAN_CATEGORIES = frozenset({"Cc", "Cf", "Cs", "Zl", "Zp"})


def _strict_int(value: object, label: str) -> int:
    """Exact integer: bool and float lookalikes are not integers here.

    A hostile ``__index__`` is invalid input, not a raw crash, and the
    result is normalized to an exact ``int``: consumers (h5py attribute
    writes, int->str formatting) must never see the original object.
    """
    if isinstance(value, bool):
        raise ValueError(f"{label} must be an integer")  # noqa: TRY004
    try:
        result = operator.index(value)  # type: ignore[arg-type]
    except Exception:  # noqa: BLE001 - a hostile __index__ is invalid input
        raise ValueError(f"{label} must be an integer") from None
    if not isinstance(result, int) or isinstance(result, bool):
        raise ValueError(f"{label} must be an integer")  # noqa: TRY004
    return int.__int__(result)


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
    except Exception:  # noqa: BLE001 - a hostile __float__ is invalid input
        raise ValueError(f"{label} must be a finite number") from None
    if not math.isfinite(result):
        raise ValueError(f"{label} must be a finite number")
    return result


def _valid_name(name: object, label: str) -> str:
    """Field/attribute names must survive both the text and HDF5 forms.

    A '/' would create nested HDF5 groups the reader then rejects, and
    whitespace or control characters cannot appear in a text token.
    """
    # Exact str only, bounded, no bidi/format or separator characters:
    # names are displayed by consumers, and the error must not echo an
    # unbounded rejected name back into logs.
    if (
        type(name) is not str
        or not name
        or len(name) > _MAX_NAME_CHARS
        or name in (".", "..")
    ):
        raise ValueError(f"invalid {label} name")
    for char in name:
        if (
            char == "/"
            or char.isspace()
            or unicodedata.category(char) in _UNCLEAN_CATEGORIES
        ):
            raise ValueError(f"invalid {label} name")
    return name


@dataclass(frozen=True)
class DatField:
    name: str
    dimension: int
    values: list[float]

    def __post_init__(self) -> None:
        # Validate and normalize at construction, like the neighbouring
        # session/checkpoint value objects: an unchecked field entered
        # CFDXSession as poison (its dimension/values are never inspected
        # there) and only crashed much later, in consumers.
        object.__setattr__(self, "name", _valid_name(self.name, "field"))
        dimension = _strict_int(self.dimension, "field dimension")
        if dimension <= 0:
            raise ValueError("invalid field dimension")
        object.__setattr__(self, "dimension", dimension)
        raw = self.values
        if type(raw) is np.ndarray:
            # Real numeric dtypes only, checked before any conversion can
            # discard an imaginary part or turn a boolean into 1.0.
            if raw.ndim != 1 or raw.dtype.kind not in "fiu":
                raise ValueError(
                    "field values must be a finite one-dimensional sequence"
                )
            values = [_finite_real(value, "field values") for value in raw.tolist()]
        elif type(raw) in (list, tuple):
            # Exact containers only: a hostile subclass raised raw from
            # iteration during validation. The stored list is a copy of
            # normalized floats, never an alias of the caller's list.
            values = [_finite_real(value, "field values") for value in raw]
        else:
            raise ValueError("field values must be a sequence")
        if not values or len(values) % dimension:
            raise ValueError("field has an invalid value count")
        object.__setattr__(self, "values", values)

    def _revalidated(self) -> DatField:
        # A frozen dataclass can still be mutated through
        # object.__setattr__ or its mutable values list after
        # construction; consumers must never see that poison (a
        # truncated values list returned a short component silently, a
        # negative dimension reported is_vector False).
        if (
            type(self) is not DatField
            or type(getattr(self, "values", None)) is not list
        ):
            raise ValueError("invalid field")
        return DatField(self.name, self.dimension, list(self.values))

    @property
    def is_vector(self) -> bool:
        return self._revalidated().dimension > 1

    def component(self, index: int) -> list[float]:
        index = _strict_int(index, "component index")
        field = self._revalidated()
        if index < 0 or index >= field.dimension:
            raise IndexError(index)
        return field.values[index :: field.dimension]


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
    # Ordered topology identity recorded by a native DAT version 6 writer
    # (split-pressure checkpoint): a checksum over the ordered cell/face
    # connectivity, so a permuted cell ordering is detected. Carried, not
    # checked, like mesh_identity: this layer holds no mesh.
    topology_checksum: int | None = None

    def __post_init__(self) -> None:
        # Every component is validated and normalized to exact types
        # before anything is stored: validation used to accept a
        # Decimal/Fraction time or an __index__ version, which then
        # raised a raw TypeError from h5py after write_dat_hdf5 had
        # already truncated the existing checkpoint.
        version = _strict_int(self.version, "DAT version")
        if version not in _SUPPORTED_TEXT_VERSIONS:
            raise ValueError(f"unsupported DAT version {version}")
        cells = _strict_int(self.cells, "DAT cell count")
        iteration = _strict_int(self.iteration, "DAT iteration")
        if not 1 <= cells <= _UINT64_MAX or not 0 <= iteration <= _UINT64_MAX:
            raise ValueError("invalid DAT checkpoint metadata")
        time = _finite_real(self.time, "time")
        if time < 0:
            raise ValueError("time must be finite and nonnegative")
        # Normalize a signed-zero time; field values keep their sign bit
        # (binary64 face-flux roundtrip is bit-exact by contract).
        time = 0.0 if time == 0 else time
        object.__setattr__(self, "version", version)
        object.__setattr__(self, "cells", cells)
        object.__setattr__(self, "iteration", iteration)
        object.__setattr__(self, "time", time)
        if self.mesh_identity is not None:
            if version < DAT_TEXT_IDENTITY_VERSION:
                raise ValueError("DAT mesh identity requires version 3")
            identity = self.mesh_identity
            if type(identity) not in (list, tuple) or len(identity) != 4:
                raise ValueError(
                    "DAT checkpoint mesh identity must have four components"
                )
            components = tuple(
                _strict_int(value, "DAT checkpoint mesh identity") for value in identity
            )
            if any(not 0 <= value <= _UINT64_MAX for value in components):
                raise ValueError(
                    "DAT checkpoint mesh identity must fit unsigned 64-bit integers"
                )
            if components[2] != cells:
                raise ValueError(
                    "DAT checkpoint mesh identity cell count differs from cells"
                )
            object.__setattr__(self, "mesh_identity", components)
        if self.cell_ids is not None:
            raw_ids = self.cell_ids
            if type(raw_ids) is np.ndarray:
                if raw_ids.ndim != 1 or raw_ids.dtype.kind not in "iu":
                    raise ValueError("DAT checkpoint cell_ids must be a sequence")
                raw_ids = raw_ids.tolist()
            elif type(raw_ids) not in (list, tuple):
                raise ValueError("DAT checkpoint cell_ids must be a sequence")
            cell_ids = tuple(
                _strict_int(value, "DAT checkpoint cell id") for value in raw_ids
            )
            if len(cell_ids) != cells:
                raise ValueError("DAT checkpoint cell_ids count differs from cells")
            if len(set(cell_ids)) != len(cell_ids):
                raise ValueError("DAT checkpoint contains duplicate cell ids")
            if any(not 0 <= value <= _UINT64_MAX for value in cell_ids):
                raise ValueError(
                    "DAT checkpoint cell ids must fit unsigned 64-bit integers"
                )
            object.__setattr__(self, "cell_ids", cell_ids)
        if self.face_fields is not None:
            if version < DAT_TEXT_FACE_FIELDS_VERSION:
                raise ValueError("DAT face fields require version 5")
            if self.mesh_identity is None:
                raise ValueError("DAT facial fields require a mesh identity")
            object.__setattr__(
                self,
                "face_fields",
                _validate_fields(
                    self.face_fields, self.mesh_identity[1], "facial field"
                ),
            )
        if self.topology_checksum is not None:
            if version < DAT_TEXT_COMPENSATED_PRESSURE_VERSION:
                raise ValueError("DAT topology identity requires version 6")
            topology = _strict_int(
                self.topology_checksum, "DAT checkpoint topology checksum"
            )
            if not 0 <= topology <= _UINT64_MAX:
                raise ValueError(
                    "DAT checkpoint topology checksum must fit an unsigned "
                    "64-bit integer"
                )
            object.__setattr__(self, "topology_checksum", topology)
        elif version >= DAT_TEXT_COMPENSATED_PRESSURE_VERSION:
            # The native v6 writer always records identity + topology; a
            # v6 checkpoint without them would lose the ordering guard
            # when canonicalized instead of failing closed.
            raise ValueError("DAT version 6 requires a topology identity")
        if (
            version >= DAT_TEXT_COMPENSATED_PRESSURE_VERSION
            and self.mesh_identity is None
        ):
            raise ValueError("DAT version 6 requires a mesh identity")
        object.__setattr__(
            self, "fields", _validate_fields(self.fields, cells, "field")
        )


# DAT text versions understood by this reader.
#   1 — velocity and pressure only.
#   2 — adds the optional T / k / second turbulence section.
#   3 — adds the mesh identity the native restart reader validates.
#   4 — adds the explicit SST omega field; optional fields remain name-based.
#   5 — adds the optional authoritative face mass-flux section.
#   6 — adds the portable pressure-low field (p_low) and the ordered
#       topology identity of the split-pressure checkpoint.
DAT_TEXT_IDENTITY_VERSION = 3
DAT_TEXT_SST_VERSION = 4
DAT_TEXT_FACE_FIELDS_VERSION = 5
DAT_TEXT_COMPENSATED_PRESSURE_VERSION = 6
_SUPPORTED_TEXT_VERSIONS = (
    1,
    2,
    DAT_TEXT_IDENTITY_VERSION,
    DAT_TEXT_SST_VERSION,
    DAT_TEXT_FACE_FIELDS_VERSION,
    DAT_TEXT_COMPENSATED_PRESSURE_VERSION,
)


def _validate_fields(fields: object, count: int, label: str) -> dict[str, DatField]:
    """Return a fresh dict of fresh DatFields, or reject the whole set.

    Exact dict/DatField only: hostile subclasses raised raw from
    items()/attribute access during validation. Fields are rebuilt so a
    field mutated after its own construction (values list, dimension)
    is rechecked and normalized instead of reaching consumers raw.
    """
    if type(fields) is not dict or not fields or len(fields) > _MAX_FIELDS:
        raise ValueError(f"DAT restart contains no {label} or too many")
    checked: dict[str, DatField] = {}
    for name, field in fields.items():
        _valid_name(name, label)
        if type(field) is not DatField:
            raise ValueError(f"invalid {label}")
        field_name = getattr(field, "name", None)
        if type(field_name) is not str or field_name != name:
            raise ValueError(f"invalid {label}")
        dimension = _strict_int(getattr(field, "dimension", None), f"{label} dimension")
        if dimension <= 0:
            raise ValueError(f"invalid {label}")
        raw_values = getattr(field, "values", None)
        if type(raw_values) is not list:
            raise ValueError(f"{label} values must be a sequence")
        if len(raw_values) != count * dimension:
            raise ValueError(f"{label} has an invalid value count")
        values = [_finite_real(value, f"{label} values") for value in raw_values]
        checked[name] = DatField(name, dimension, values)
    return checked


def _validate(restart: DatRestart) -> DatRestart:
    """Return ``restart`` revalidated as a fresh normalized DatRestart.

    Exact type only: a subclass property could raise raw on field
    access. Components are rechecked because a frozen dataclass can
    still be mutated through ``object.__setattr__`` or its mutable
    fields dict/values lists after construction; callers must use the
    returned copy, never the original, so nothing unnormalized reaches
    h5py after the target file has been opened for writing.
    """
    if type(restart) is not DatRestart:
        raise ValueError("DAT checkpoint must be a DatRestart")
    return DatRestart(
        getattr(restart, "version", None),
        getattr(restart, "cells", None),
        getattr(restart, "iteration", None),
        getattr(restart, "time", None),
        getattr(restart, "fields", None),
        getattr(restart, "cell_ids", None),
        getattr(restart, "mesh_identity", None),
        getattr(restart, "face_fields", None),
        getattr(restart, "topology_checksum", None),
    )


def _parse_int_token(token: str, label: str) -> int:
    if not _INT_TOKEN.match(token) or len(token.lstrip("-")) > 20:
        raise ValueError(f"invalid {label}")
    return int(token)


def _parse_float_token(token: str, label: str) -> float:
    if len(token) > _MAX_NAME_CHARS or not _FLOAT_TOKEN.match(token):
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
    if not 1 <= cells <= _UINT64_MAX:
        raise ValueError("invalid cell count")

    if take("iteration key") != "iteration":
        raise ValueError("expected 'iteration'")
    iteration = _parse_int_token(take("iteration"), "iteration")
    if not 0 <= iteration <= _UINT64_MAX:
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
        if any(not 0 <= value <= _UINT64_MAX for value in components):
            raise ValueError(
                "DAT checkpoint mesh identity must fit unsigned 64-bit integers"
            )
        if components[2] != cells:
            raise ValueError(
                "DAT checkpoint mesh identity cell count differs from cells"
            )
        mesh_identity = (components[0], components[1], components[2], components[3])

    topology_checksum: int | None = None
    if version >= DAT_TEXT_COMPENSATED_PRESSURE_VERSION:
        if take("topology key") != "topology":
            raise ValueError("expected 'topology'")
        topology_checksum = _parse_int_token(
            take("topology checksum"), "DAT topology checksum"
        )
        if not 0 <= topology_checksum <= _UINT64_MAX:
            raise ValueError(
                "DAT checkpoint topology checksum must fit an unsigned 64-bit integer"
            )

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
                if len(face_fields) >= _MAX_FIELDS:
                    raise ValueError("too many facial fields")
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
        if len(fields) >= _MAX_FIELDS:
            raise ValueError("too many fields")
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

    return DatRestart(
        version,
        cells,
        iteration,
        time,
        fields,
        None,
        mesh_identity,
        face_fields,
        topology_checksum,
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


def _internal_object(parent: h5py.Group, name: str, label: str):
    """Return an internal hard-linked object, or reject the checkpoint.

    Soft/external links are not checkpoint data: an external link
    silently read a dataset from another file, and a soft-link cycle
    raised a raw RuntimeError from group traversal. The writers only
    ever create hard links inside the checkpoint file.
    """
    if not isinstance(parent.get(name, getlink=True), h5py.HardLink):
        raise ValueError(  # noqa: TRY004
            f"DAT HDF5 {label} must be stored inside the checkpoint"
        )
    return parent[name]


def _checked_dataset(dataset: object, label: str) -> h5py.Dataset:
    if not isinstance(dataset, h5py.Dataset):
        raise ValueError(f"DAT HDF5 {label} must be a dataset")  # noqa: TRY004
    if dataset.is_virtual or dataset.external:
        raise ValueError(f"DAT HDF5 {label} must be stored inside the checkpoint")
    return dataset


def _read_hdf5(path: Path) -> DatRestart:
    with h5py.File(path, "r") as h5:
        # A non-scalar format attribute (array) made the membership test
        # raise a raw TypeError from numpy instead of this ValueError.
        format_value = h5.attrs.get("format", "")
        if not isinstance(format_value, (str, bytes)) or format_value not in (
            "CFDX-DAT",
            b"CFDX-DAT",
        ):
            raise ValueError("not a CFDX DAT HDF5 checkpoint")
        version = _hdf5_int_attr(h5, "version", default=2)
        if version not in _SUPPORTED_TEXT_VERSIONS:
            raise ValueError(f"unsupported DAT version {version}")
        cells = _hdf5_int_attr(h5, "cells")
        iteration = _hdf5_int_attr(h5, "iteration")
        if not 1 <= cells <= _UINT64_MAX or not 0 <= iteration <= _UINT64_MAX:
            raise ValueError("invalid DAT checkpoint metadata")
        time = _hdf5_float_attr(h5, "time")
        if time < 0:
            raise ValueError("time must be finite and nonnegative")
        cell_ids: tuple[int, ...] | None = None
        if "cell_ids" in h5:
            dataset = _checked_dataset(
                _internal_object(h5, "cell_ids", "cell_ids"), "cell_ids"
            )
            # Shape is judged before loading: a mismatched cell_ids
            # dataset must not be read into memory whole first.
            if dataset.shape != (cells,):
                raise ValueError("DAT HDF5 cell_ids must be a one-dimensional dataset")
            if dataset.dtype.kind not in "iu":
                raise ValueError("DAT HDF5 cell_ids must contain non-negative integers")
            ids = dataset[()]
            if dataset.dtype.kind == "i" and np.any(ids < 0):
                raise ValueError("DAT HDF5 cell_ids must contain non-negative integers")
            cell_ids = tuple(int(value) for value in ids)
        mesh_identity = None
        if "mesh_identity" in h5:
            if version < DAT_TEXT_IDENTITY_VERSION:
                raise ValueError("DAT mesh identity requires version 3")
            dataset = _checked_dataset(
                _internal_object(h5, "mesh_identity", "mesh identity"),
                "mesh identity",
            )
            if dataset.shape != (4,) or dataset.dtype.kind not in "iu":
                raise ValueError("DAT HDF5 mesh identity must contain four integers")
            values = dataset[()]
            if dataset.dtype.kind == "i" and np.any(values < 0):
                raise ValueError("DAT HDF5 mesh identity must contain four integers")
            points, faces, identity_cells, checksum = map(int, values)
            mesh_identity = (points, faces, identity_cells, checksum)
        topology_checksum = None
        if "topology_checksum" in h5.attrs:
            if version < DAT_TEXT_COMPENSATED_PRESSURE_VERSION:
                raise ValueError("DAT topology identity requires version 6")
            topology_checksum = _hdf5_int_attr(h5, "topology_checksum")
            if not 0 <= topology_checksum <= _UINT64_MAX:
                raise ValueError(
                    "DAT checkpoint topology checksum must fit an unsigned "
                    "64-bit integer"
                )
        if "fields" not in h5:
            raise ValueError("DAT HDF5 checkpoint has no fields group")
        fields = _read_hdf5_fields(_internal_object(h5, "fields", "fields"), cells)
        face_fields = None
        if "face_fields" in h5:
            if version < DAT_TEXT_FACE_FIELDS_VERSION:
                raise ValueError("DAT face fields require version 5")
            if mesh_identity is None:
                raise ValueError("DAT facial fields require a mesh identity")
            face_fields = _read_hdf5_fields(
                _internal_object(h5, "face_fields", "facial fields"),
                mesh_identity[1],
            )
    return DatRestart(
        version,
        cells,
        iteration,
        time,
        fields,
        cell_ids,
        mesh_identity,
        face_fields,
        topology_checksum,
    )


def _read_hdf5_fields(group: h5py.Group, count: int) -> dict[str, DatField]:
    if not isinstance(group, h5py.Group):
        raise ValueError("DAT HDF5 fields must be stored in a group")  # noqa: TRY004
    if len(group) > _MAX_FIELDS:
        raise ValueError("too many fields")
    fields: dict[str, DatField] = {}
    for name in group:
        _valid_name(name, "field")
        dataset = _checked_dataset(
            _internal_object(group, name, f"field {name!r}"), f"field {name!r}"
        )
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
    Empty/directory/non-regular targets are rejected before any filesystem
    mutation, like the checkpoint path contract: writing to a directory
    raised a raw IsADirectoryError from h5py, and opening a FIFO for
    writing would block.
    """
    if isinstance(value, (str, os.PathLike)):
        try:
            raw = os.fspath(value)
        except Exception:  # noqa: BLE001 - hostile __fspath__ is invalid input
            raise ValueError("DAT checkpoint path must be a string or path") from None
    else:
        raise ValueError("DAT checkpoint path must be a string or path")  # noqa: TRY004
    if not isinstance(raw, str):
        raise ValueError("DAT checkpoint path must be a string or path")  # noqa: TRY004
    # Judge the stored text through the C slot, not subclass hooks.
    raw = str.__str__(raw)
    if not raw.strip() or "\x00" in raw:
        raise ValueError("DAT checkpoint path must be a non-empty file path")
    if len(raw) > _MAX_PATH_CHARS:
        raise ValueError("DAT checkpoint path is too long")
    if any(unicodedata.category(char) in _UNCLEAN_CATEGORIES for char in raw):
        raise ValueError("DAT checkpoint path must be clean text")
    path = Path(raw)
    if path.name in ("", ".", ".."):
        raise ValueError("DAT checkpoint path must name a file")
    if any(
        len(part.encode("utf-8")) > _MAX_COMPONENT_BYTES
        for part in path.parts
        if part not in (path.anchor, path.drive)
    ):
        raise ValueError("DAT checkpoint path component is too long")
    try:
        mode = path.stat().st_mode
    except OSError:
        # Missing (write creates it, read reports it) or unstat-able:
        # the operation itself surfaces the filesystem error.
        mode = None
    if mode is not None:
        if stat.S_ISDIR(mode):
            raise ValueError("DAT checkpoint path is a directory")
        if not stat.S_ISREG(mode):
            raise ValueError("DAT checkpoint path is not a regular file")
    if path.is_symlink():
        # A symlink loop stat()s as missing: reading it reported a
        # misleading FileNotFoundError and writing it raised a raw
        # OSError from h5py. A dangling link still resolves and is
        # handled by the operation itself.
        try:
            path.resolve()
        except (OSError, RuntimeError) as exc:
            raise ValueError("DAT checkpoint path cannot be resolved") from exc
    return path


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
    # Use the revalidated copy: nothing unnormalized may reach h5py
    # after the target has been opened (and truncated) for writing.
    restart = _validate(restart)
    # Validate caller attributes before opening the file: opening with "w"
    # truncates an existing checkpoint, and an attribute that then fails
    # (or silently overwrites cells/version/...) must not destroy it.
    checked_attributes: dict[str, int] = {}
    if attributes is not None:
        if type(attributes) is not dict or len(attributes) > _MAX_FIELDS:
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
    # Publish by atomic replacement, like the native text writer: opening
    # the target with "w" truncated the existing checkpoint first, so a
    # failed write (disk full, interruption) destroyed it and a concurrent
    # reader could observe a partial checkpoint. A symlink target is
    # resolved first so the link itself keeps pointing at the checkpoint.
    destination = path.resolve() if path.is_symlink() else path
    destination.parent.mkdir(parents=True, exist_ok=True)
    fd, temporary_name = tempfile.mkstemp(
        # Bounded prefix: a name at NAME_MAX is a valid target, but
        # ".{name}." plus the random suffix exceeded it.
        prefix=f".{destination.name[:32]}.",
        suffix=".tmp",
        dir=destination.parent,
    )
    os.close(fd)
    temporary = Path(temporary_name)
    try:
        with h5py.File(temporary, "w") as h5:
            h5.attrs["format"] = "CFDX-DAT"
            h5.attrs["version"] = restart.version
            h5.attrs["cells"] = restart.cells
            h5.attrs["iteration"] = restart.iteration
            h5.attrs["time"] = restart.time
            if restart.topology_checksum is not None:
                h5.attrs["topology_checksum"] = np.uint64(restart.topology_checksum)
            for name, value in checked_attributes.items():
                h5.attrs[name] = value
            if restart.cell_ids is not None:
                h5.create_dataset(
                    "cell_ids", data=np.asarray(restart.cell_ids, dtype=np.uint64)
                )
            if restart.mesh_identity is not None:
                h5.create_dataset(
                    "mesh_identity",
                    data=np.asarray(restart.mesh_identity, dtype=np.uint64),
                )
            _write_hdf5_fields(h5.create_group("fields"), restart.fields, restart.cells)
            if restart.face_fields is not None and restart.mesh_identity is not None:
                _write_hdf5_fields(
                    h5.create_group("face_fields"),
                    restart.face_fields,
                    restart.mesh_identity[1],
                )
        with temporary.open("rb") as stream:
            os.fsync(stream.fileno())
        try:
            mode = stat.S_IMODE(destination.stat().st_mode)
        except OSError:
            mode = None
        if mode is not None:
            temporary.chmod(mode)
        os.replace(temporary, destination)
    except BaseException:
        try:
            temporary.unlink()
        except OSError:
            pass
        raise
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
    restart = _validate(restart)
    if restart.cell_ids is None:
        raise ValueError("checkpoint has no persistent cell ids")
    if type(target_cell_ids) not in (list, tuple) or not target_cell_ids:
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
    # The mesh identity is deliberately not carried over: the result is
    # reordered onto a different cell set, so the recorded identity no longer
    # describes it and forwarding it would claim a validation that no longer
    # holds. The ordered topology identity of a version 6 checkpoint is
    # dropped for the same reason, and without it the result is no longer
    # a version 6 checkpoint.
    return DatRestart(
        min(restart.version, DAT_TEXT_FACE_FIELDS_VERSION),
        len(target),
        restart.iteration,
        restart.time,
        fields,
        target,
    )
