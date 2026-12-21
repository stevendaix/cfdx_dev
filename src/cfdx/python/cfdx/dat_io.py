"""Reader/writer for CFDX DAT numerical checkpoints.

DAT checkpoints support both the legacy text representation and an HDF5
container representation. The HDF5 representation keeps the same logical
checkpoint model while allowing large field arrays to be loaded efficiently.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from pathlib import Path

import h5py
import numpy as np


@dataclass(frozen=True)
class DatField:
    name: str
    dimension: int
    values: list[float]

    @property
    def is_vector(self) -> bool:
        return self.dimension > 1

    def component(self, index: int) -> list[float]:
        if index < 0 or index >= self.dimension:
            raise IndexError(index)
        return self.values[index :: self.dimension]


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
    # DAT6 binds paired pressure and flux to the exact ordered mesh topology.
    # Record the checksum; only a caller with the native mesh can verify it.
    topology_checksum: int | None = None


# DAT text versions understood by this reader.
#   1 — velocity and pressure only.
#   2 — adds the optional T / k / second turbulence section.
#   3 — adds the mesh identity the native restart reader validates.
#   4 — adds the explicit SST omega field; optional fields remain name-based.
#   5 — adds the optional authoritative face mass-flux section.
#   6 — adds ordered topology identity and the low part of paired pressure.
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


def _validate(restart: DatRestart) -> DatRestart:
    if restart.version not in _SUPPORTED_TEXT_VERSIONS:
        raise ValueError(f"unsupported DAT version {restart.version}")
    if restart.cells < 0 or restart.iteration < 0:
        raise ValueError("invalid DAT checkpoint metadata")
    if not math.isfinite(restart.time):
        raise ValueError("time must be finite")
    if not restart.fields:
        raise ValueError("DAT restart contains no fields")
    if restart.mesh_identity is not None:
        if len(restart.mesh_identity) != 4:
            raise ValueError("DAT checkpoint mesh identity must have four components")
        if any(
            isinstance(v, bool) or not isinstance(v, int) for v in restart.mesh_identity
        ):
            raise ValueError("DAT checkpoint mesh identity must be integers")
        if any(not 0 <= v < 2**64 for v in restart.mesh_identity):
            raise ValueError(
                "DAT checkpoint mesh identity must fit unsigned 64-bit integers"
            )
        if restart.mesh_identity[2] != restart.cells:
            raise ValueError(
                "DAT checkpoint mesh identity cell count differs from cells"
            )
    if restart.cell_ids is not None:
        if len(restart.cell_ids) != restart.cells:
            raise ValueError("DAT checkpoint cell_ids count differs from cells")
        if len(set(restart.cell_ids)) != len(restart.cell_ids):
            raise ValueError("DAT checkpoint contains duplicate cell ids")
        if any(cell_id < 0 for cell_id in restart.cell_ids):
            raise ValueError("DAT checkpoint contains negative cell ids")
    if restart.face_fields is not None:
        if restart.version < DAT_TEXT_FACE_FIELDS_VERSION:
            raise ValueError("DAT face fields require version 5")
        if restart.mesh_identity is None:
            raise ValueError("DAT facial fields require a mesh identity")
        face_count = restart.mesh_identity[1]
        for name, field in restart.face_fields.items():
            if not name or field.dimension <= 0:
                raise ValueError(f"invalid facial field {name!r}")
            if len(field.values) != face_count * field.dimension:
                raise ValueError(f"facial field {name!r} has an invalid value count")
            if not all(math.isfinite(v) for v in field.values):
                raise ValueError(f"facial field {name!r} contains non-finite values")
    if restart.version == DAT_TEXT_COMPENSATED_PRESSURE_VERSION:
        checksum = restart.topology_checksum
        if (
            restart.mesh_identity is None
            or isinstance(checksum, bool)
            or not isinstance(checksum, int)
            or not 0 <= checksum < 2**64
        ):
            raise ValueError(
                "DAT6 requires an ordered topology checksum and mesh identity"
            )
        required = (("U", 3), ("p", 1), ("p_low", 1))
        if any(
            name not in restart.fields or restart.fields[name].dimension != dim
            for name, dim in required
        ):
            raise ValueError("DAT6 requires U, p and scalar p_low")
        if (
            not restart.face_fields
            or "mdot" not in restart.face_fields
            or restart.face_fields["mdot"].dimension != 1
        ):
            raise ValueError("DAT6 requires scalar authoritative mdot")
    elif restart.topology_checksum is not None or "p_low" in restart.fields:
        raise ValueError("paired pressure and ordered topology require DAT6")
    for name, field in restart.fields.items():
        if not name or field.dimension <= 0:
            raise ValueError(f"invalid field {name!r}")
        if len(field.values) != restart.cells * field.dimension:
            raise ValueError(f"field {name!r} has an invalid value count")
        if not all(math.isfinite(v) for v in field.values):
            raise ValueError(f"field {name!r} contains non-finite values")
    return restart


def _read_text(path: Path) -> DatRestart:
    tokens = path.read_text(encoding="utf-8").split()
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
    try:
        version = int(take("DAT version"))
    except ValueError as exc:
        raise ValueError("invalid DAT version") from exc
    if version not in _SUPPORTED_TEXT_VERSIONS:
        raise ValueError(f"unsupported DAT version {version}")

    if take("cells key") != "cells":
        raise ValueError("expected 'cells'")
    try:
        cells = int(take("cell count"))
    except ValueError as exc:
        raise ValueError("invalid cell count") from exc

    if take("iteration key") != "iteration":
        raise ValueError("expected 'iteration'")
    try:
        iteration = int(take("iteration"))
    except ValueError as exc:
        raise ValueError("invalid iteration") from exc

    if take("time key") != "time":
        raise ValueError("expected 'time'")
    try:
        time = float(take("time"))
    except ValueError as exc:
        raise ValueError("invalid time") from exc

    mesh_identity: tuple[int, int, int, int] | None = None
    if version >= DAT_TEXT_IDENTITY_VERSION:
        # The identity the native restart reader validates against. Recorded
        # here, not checked: this layer holds no mesh, so a mismatch is for the
        # caller that has one to detect.
        if take("identity key") != "identity":
            raise ValueError("expected 'identity'")
        components: list[int] = []
        for label in (
            "identity points",
            "identity faces",
            "identity cells",
            "identity checksum",
        ):
            try:
                components.append(int(take(label)))
            except ValueError as exc:
                raise ValueError("malformed DAT mesh identity") from exc
        if components[2] != cells:
            raise ValueError(
                "DAT checkpoint mesh identity cell count differs from cells"
            )
        mesh_identity = (components[0], components[1], components[2], components[3])

    topology_checksum = None
    if version == DAT_TEXT_COMPENSATED_PRESSURE_VERSION:
        if take("topology key") != "topology":
            raise ValueError("DAT6 requires 'topology'")
        try:
            topology_checksum = int(take("topology checksum"))
        except ValueError as exc:
            raise ValueError("invalid DAT6 topology checksum") from exc

    fields: dict[str, DatField] = {}
    face_fields: dict[str, DatField] | None = None
    while pos < len(tokens):
        # The native writer marks the optional-field section between the
        # mandatory fields and the optional ones. It is consumed here wherever
        # it appears, so a checkpoint written by the C++ writer parses; the
        # marker is absent from hand-written DATs, and both forms are accepted.
        if tokens[pos] == "optional_fields":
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
            try:
                declared_faces = int(take("face count"))
            except ValueError as exc:
                raise ValueError("invalid face count") from exc
            if mesh_identity is None or declared_faces != mesh_identity[1]:
                raise ValueError("DAT face count differs from mesh identity")
            face_fields = {}
            while pos < len(tokens):
                if take("field key") != "field":
                    raise ValueError("expected 'field' in facial section")
                face_name = take("face field name")
                if face_name in face_fields:
                    raise ValueError(f"duplicate facial field name: {face_name!r}")
                try:
                    face_dimension = int(take(f"{face_name} dimension"))
                except ValueError as exc:
                    raise ValueError(
                        f"invalid dimension for facial field {face_name!r}"
                    ) from exc
                face_values: list[float] = []
                for _ in range(declared_faces * face_dimension):
                    try:
                        face_values.append(float(take(f"{face_name} values")))
                    except ValueError as exc:
                        raise ValueError(
                            f"invalid value in facial field {face_name!r}"
                        ) from exc
                face_fields[face_name] = DatField(
                    face_name, face_dimension, face_values
                )
            break
        if take("field key") != "field":
            raise ValueError("expected 'field'")
        name = take("field name")
        if name in fields:
            raise ValueError(f"duplicate field name: {name!r}")
        try:
            dimension = int(take(f"{name} dimension"))
        except ValueError as exc:
            raise ValueError(f"invalid dimension for field {name!r}") from exc
        values: list[float] = []
        for _ in range(cells * dimension):
            try:
                values.append(float(take(f"{name} values")))
            except ValueError as exc:
                raise ValueError(f"invalid value in field {name!r}") from exc
        fields[name] = DatField(name, dimension, values)

    return _validate(
        DatRestart(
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
    )


def _read_hdf5(path: Path) -> DatRestart:
    with h5py.File(path, "r") as h5:
        if h5.attrs.get("format", "") not in ("CFDX-DAT", b"CFDX-DAT"):
            raise ValueError("not a CFDX DAT HDF5 checkpoint")
        version = int(h5.attrs.get("version", 2))
        cells = int(h5.attrs["cells"])
        iteration = int(h5.attrs["iteration"])
        time = float(h5.attrs["time"])
        cell_ids: tuple[int, ...] | None = None
        if "cell_ids" in h5:
            ids = np.asarray(h5["cell_ids"][()], dtype=np.uint64)
            if ids.ndim != 1:
                raise ValueError("DAT HDF5 cell_ids must be one-dimensional")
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
            points, faces, identity_cells, checksum = map(int, dataset[()])
            mesh_identity = (points, faces, identity_cells, checksum)
        topology_checksum = None
        if "topology_checksum" in h5:
            dataset = h5["topology_checksum"]
            if (
                not isinstance(dataset, h5py.Dataset)
                or dataset.shape != ()
                or dataset.dtype.kind not in "iu"
            ):
                raise ValueError("DAT HDF5 topology checksum must be a scalar integer")
            topology_checksum = int(dataset[()])
        if "fields" not in h5:
            raise ValueError("DAT HDF5 checkpoint has no fields group")
        fields = _read_hdf5_fields(h5["fields"], cells)
        face_fields = None
        if "face_fields" in h5:
            if mesh_identity is None:
                raise ValueError("DAT facial fields require a mesh identity")
            face_fields = _read_hdf5_fields(
                h5["face_fields"], mesh_identity[1], require_real_dtype=True
            )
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
            topology_checksum,
        )
    )


def _read_hdf5_fields(
    group: h5py.Group, count: int, *, require_real_dtype: bool = False
) -> dict[str, DatField]:
    if not isinstance(group, h5py.Group):
        raise TypeError("DAT HDF5 fields must be stored in a group")
    fields: dict[str, DatField] = {}
    for name, dataset in group.items():
        if not isinstance(dataset, h5py.Dataset):
            raise TypeError(f"DAT HDF5 field {name!r} is not a dataset")
        # DAT face data represents real physical quantities. Check the
        # on-disk type before a float conversion can discard information.
        if require_real_dtype and dataset.dtype.kind not in "fiu":
            raise ValueError(f"face field {name!r} must use a real numeric dtype")
        values = np.asarray(dataset[()], dtype=float)
        if values.ndim == 1:
            dimension = 1
            flat = values
        elif values.ndim == 2:
            dimension = int(values.shape[1])
            flat = values.reshape(-1)
        else:
            raise ValueError(f"invalid HDF5 shape for field {name!r}")
        if values.shape[0] != count:
            raise ValueError(f"field {name!r} has an invalid value count")
        fields[name] = DatField(name, dimension, flat.tolist())
    return fields


def read_dat_restart(path: str | Path) -> DatRestart:
    """Read a CFDX DAT checkpoint, detecting text or HDF5 representation."""
    path = Path(path)
    if not path.is_file():
        raise FileNotFoundError(path)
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
    path = Path(path)
    _validate(restart)
    path.parent.mkdir(parents=True, exist_ok=True)
    with h5py.File(path, "w") as h5:
        h5.attrs["format"] = "CFDX-DAT"
        h5.attrs["version"] = restart.version
        h5.attrs["cells"] = restart.cells
        h5.attrs["iteration"] = restart.iteration
        h5.attrs["time"] = restart.time
        for name, value in (attributes or {}).items():
            h5.attrs[name] = value
        if restart.cell_ids is not None:
            h5.create_dataset(
                "cell_ids", data=np.asarray(restart.cell_ids, dtype=np.uint64)
            )
        if restart.mesh_identity is not None:
            h5.create_dataset(
                "mesh_identity", data=np.asarray(restart.mesh_identity, dtype=np.uint64)
            )
        if restart.topology_checksum is not None:
            h5.create_dataset(
                "topology_checksum", data=np.uint64(restart.topology_checksum)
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
    cell IDs are present.
    """
    _validate(restart)
    if restart.version == DAT_TEXT_COMPENSATED_PRESSURE_VERSION:
        # A cell-only reordering cannot maintain an exact face order or
        # regenerate the native ordered topology checksum.
        raise ValueError("DAT6 requires the original ordered cell/face topology")
    if restart.cell_ids is None:
        raise ValueError("checkpoint has no persistent cell ids")
    target = tuple(int(value) for value in target_cell_ids)
    if len(set(target)) != len(target):
        raise ValueError("target cell ids contain duplicates")
    if any(value < 0 for value in target):
        raise ValueError("target cell ids contain negative values")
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
