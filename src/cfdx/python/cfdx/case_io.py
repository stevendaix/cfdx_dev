"""CFDX case/restart artifact persistence.

The HDF5 case is the persistent source of truth. A solver DAT file is kept
as a paired numerical-restart artifact when explicitly saved.
"""

from __future__ import annotations

import hashlib
import json
import math
import operator
import os
import unicodedata
from datetime import datetime, timezone
from pathlib import Path

import h5py

from .case import Case, ExecutionConfig
from .dat_io import read_dat_restart, remap_dat_restart, write_dat_hdf5
from .probe import Probe
from .session import CFDXSession

_FORMAT = "CFDX"
_SCHEMA_VERSION = 1
_CASE_DATASET = "case/config"
_RUNTIME_ROOT = "runtime"
# Top-level names that carry solver runtime state. Numerical iteration/time and
# field state belongs exclusively to the paired DAT artifact, so their presence
# in a .cfdx.h5 bundle means the two artifacts were not separated.
_RUNTIME_STATE_NAMES = frozenset(
    {
        "checkpoint",
        "history",
        "iteration",
        "iterations",
        "monitor",
        "monitor_series",
        "residual",
        "residuals",
        "restart",
        "solution",
        "solution_history",
        "time",
        "times",
    }
)


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _canonical_case_hash(case_data: dict, mesh_hash: str | None = None) -> str:
    """Hash normalized case configuration plus the persisted mesh identity."""
    payload = {"case": case_data, "mesh_hash": mesh_hash}
    encoded = json.dumps(
        payload,
        sort_keys=True,
        separators=(",", ":"),
        ensure_ascii=True,
        allow_nan=False,
    ).encode("utf-8")
    return hashlib.sha256(encoded).hexdigest()


def _strict_int_attr(value: object, name: str) -> int:
    """Return an HDF5 integer attribute without silent truncation.

    ``int(7.9)`` is 7 and ``int(True)`` is 1, so a plain cast let a
    fractional or boolean revision/schema masquerade as a valid one and
    could bind a checkpoint to the wrong case identity.
    """
    if isinstance(value, bool):
        raise ValueError(f"CFDX attribute {name!r} must be an integer")  # noqa: TRY004
    try:
        return operator.index(value)  # type: ignore[arg-type]
    except TypeError as exc:
        raise ValueError(f"CFDX attribute {name!r} must be an integer") from exc


def _clean_text(
    value: object, name: str, *, max_length: int = 4096, allow_newlines: bool = False
) -> str:
    if isinstance(value, bytes):
        try:
            value = bytes.__bytes__(value).decode("utf-8")
        except UnicodeDecodeError as exc:
            raise ValueError(f"CFDX attribute {name!r} must be UTF-8 text") from exc
    if isinstance(value, str):
        # Snapshot through the C slot: a lying subclass __len__/__iter__
        # otherwise validated text other than the text actually stored.
        value = str.__str__(value)
    if (
        not isinstance(value, str)
        or len(value) > max_length
        or any(
            unicodedata.category(char) in {"Cc", "Cf", "Cs"}
            and not (allow_newlines and char in "\n\r\t")
            for char in value
        )
    ):
        raise ValueError(f"CFDX attribute {name!r} must be clean text")
    return value


def _resolved_path(value: object, message: str) -> Path:
    # A PathLike whose __fspath__ returns bytes/int passes isinstance, so
    # Path(value) leaked a raw TypeError where a direct int/bytes argument
    # gets the documented ValueError.
    if isinstance(value, (str, os.PathLike)):
        try:
            raw = os.fspath(value)
        except Exception:  # noqa: BLE001 - hostile __fspath__ hook
            raise ValueError(message) from None
    else:
        raise ValueError(message)  # noqa: TRY004
    if not isinstance(raw, str):
        raise ValueError(message)  # noqa: TRY004
    return Path(str.__str__(raw))


def _validate_path(path: Path) -> Path:
    path = _resolved_path(path, "CFDX case path must be a path")
    _clean_text(str(path), "path")
    if not path.name.lower().endswith(".cfdx.h5") or not path.name[: -len(".cfdx.h5")]:
        raise ValueError("CFDX case must use the canonical .cfdx.h5 extension")
    return path


def _validate_dat_path(path: Path) -> Path:
    path = _resolved_path(path, "DAT checkpoint path must be a path")
    _clean_text(str(path), "path")
    if not path.name:
        raise ValueError("DAT checkpoint path must name a file")
    return path


def _strict_json_loads(raw: object) -> object:
    """Parse persisted case JSON without duplicate keys or NaN/Infinity."""
    if isinstance(raw, bytes):
        try:
            raw = bytes.__bytes__(raw).decode("utf-8")
        except UnicodeDecodeError as exc:
            raise ValueError("case configuration must be UTF-8 text") from exc
    if not isinstance(raw, str):
        raise ValueError("case configuration must be JSON text")  # noqa: TRY004
    raw = str.__str__(raw)
    if len(raw) > 64 * 1024 * 1024:
        raise ValueError("case configuration is too large")

    def no_duplicates(pairs: list) -> dict:
        result = {}
        for key, value in pairs:
            if key in result:
                raise ValueError(f"duplicate case configuration key {key!r}")
            result[key] = value
        return result

    def no_constants(value: str) -> object:
        raise ValueError(f"non-finite case configuration value {value!r}")

    try:
        return json.loads(
            raw, object_pairs_hook=no_duplicates, parse_constant=no_constants
        )
    except RecursionError as exc:
        raise ValueError("case configuration is nested too deeply") from exc


def _paired_dat_path(case_path: Path) -> Path:
    """Return the canonical DAT sibling for case.cfdx.h5."""
    name = case_path.name
    if name.lower().endswith(".cfdx.h5"):
        name = name[: -len(".cfdx.h5")]
    else:
        name = case_path.stem
    return case_path.with_name(f"{name}.dat.h5")


def _validate_case_data(
    value: object, *, _depth: int = 0, _seen: set | None = None
) -> object:
    """Return an exact-type copy of case data, or raise ValueError.

    Sets, cycles, non-string keys, surrogates and non-finite floats all
    either crashed serialization mid-save or persisted a configuration the
    strict reader then refused. Subclass hooks (a lying ``__abs__`` on an
    int, a hostile list ``__iter__``) likewise validated one value while
    ``json.dumps`` serialized another, so every scalar/container is read
    through its C slot and the normalized copy is what gets persisted and
    hashed. The reader runs the same validation, so a crafted artifact
    cannot smuggle in values (``1e999`` -> inf, integers beyond int64,
    over-long keys) the writer would have rejected.
    """
    if _depth > 100:
        raise ValueError("case configuration is nested too deeply")
    if value is None or isinstance(value, bool):
        return value
    if isinstance(value, int):
        exact_int = int.__int__(value)
        if abs(exact_int) > 2**63 - 1:
            raise ValueError("case configuration integer is too large")
        return exact_int
    if isinstance(value, float):
        exact_float = float.__float__(value)
        if not math.isfinite(exact_float):
            raise ValueError("case configuration must contain finite numbers")
        return exact_float
    if isinstance(value, str):
        return _clean_text(
            value, "case value", max_length=1024 * 1024, allow_newlines=True
        )
    if isinstance(value, (list, tuple)):
        seen = _seen if _seen is not None else set()
        if id(value) in seen:
            raise ValueError("case configuration must not be cyclic")
        seen.add(id(value))
        try:
            if isinstance(value, list):
                items = [list.__getitem__(value, i) for i in range(list.__len__(value))]
            else:
                items = [
                    tuple.__getitem__(value, i) for i in range(tuple.__len__(value))
                ]
            return [
                _validate_case_data(item, _depth=_depth + 1, _seen=seen)
                for item in items
            ]
        finally:
            seen.discard(id(value))
    if isinstance(value, dict):
        seen = _seen if _seen is not None else set()
        if id(value) in seen:
            raise ValueError("case configuration must not be cyclic")
        seen.add(id(value))
        try:
            result: dict[str, object] = {}
            for key in dict.__iter__(value):
                exact_key = _clean_text(key, "case key", max_length=4096)
                if exact_key in result:
                    raise ValueError("case configuration has duplicate keys")
                result[exact_key] = _validate_case_data(
                    dict.__getitem__(value, key), _depth=_depth + 1, _seen=seen
                )
            return result
        finally:
            seen.discard(id(value))
    raise ValueError(
        f"case configuration contains an unsupported value: {type(value).__name__}"
    )


def _session_revisions(session: CFDXSession) -> dict[str, int]:
    if not isinstance(session, CFDXSession):
        raise ValueError("case save requires a CFDXSession")  # noqa: TRY004
    try:
        case = session.case
    except Exception:  # noqa: BLE001 - hostile session attribute hook
        raise ValueError("session.case must be a Case") from None
    if not isinstance(case, Case):
        raise ValueError("session.case must be a Case")  # noqa: TRY004
    revisions: dict[str, int] = {}
    for name in (
        "case_revision",
        "mesh_revision",
        "physics_revision",
        "numerics_revision",
    ):
        try:
            value = getattr(session, name, None)
        except Exception:  # noqa: BLE001 - hostile session attribute hook
            raise ValueError(
                f"session field {name!r} must be a non-negative integer"
            ) from None
        # Judge the stored integer, not subclass comparison hooks.
        exact = int.__int__(value) if isinstance(value, int) else None
        if isinstance(value, bool) or exact is None or not 0 <= exact <= 2**63 - 1:
            raise ValueError(f"session field {name!r} must be a non-negative integer")
        revisions[name] = exact
    return revisions


def _existing_case_attributes(path: Path) -> dict[str, object]:
    """Validate an existing artifact before any save mutates it.

    A failed save must leave the previous case intact: serializing after
    deleting ``case/config``, or coercing a malformed ``dimension`` after
    rewriting the identity attributes, destroyed the stored configuration
    on exactly the saves that reported an error.
    """
    preserved: dict[str, object] = {}
    if not path.exists():
        return preserved
    if not path.is_file():
        raise ValueError("CFDX case path is not a file")
    with h5py.File(path, "r") as h5:
        if "case" in h5 and not isinstance(h5["case"], h5py.Group):
            raise ValueError("existing CFDX case member is not a group")
        if "creation_date" in h5.attrs:
            preserved["creation_date"] = _clean_text(
                h5.attrs["creation_date"], "creation_date", max_length=256
            )
        if "dimension" in h5.attrs:
            dimension = h5.attrs["dimension"]
            if isinstance(dimension, (str, bytes)):
                text = _clean_text(dimension, "dimension", max_length=16)
                if text not in {"2", "3"}:
                    raise ValueError("existing CFDX dimension must be 2 or 3")
                preserved["dimension"] = text
            else:
                value = _strict_int_attr(dimension, "dimension")
                if value not in {2, 3}:
                    raise ValueError("existing CFDX dimension must be 2 or 3")
                preserved["dimension"] = value
        for name in ("precision", "endian"):
            if name in h5.attrs:
                text = _clean_text(h5.attrs[name], name, max_length=256)
                if not text.strip():
                    raise ValueError(f"existing CFDX {name} must not be empty")
                preserved[name] = text
        for name in ("mesh_hash", "geometry_hash"):
            if name in h5.attrs:
                text = _clean_text(h5.attrs[name], name, max_length=256)
                if not text.strip():
                    raise ValueError(f"existing CFDX {name} must not be empty")
                preserved[name] = text
    return preserved


def save_case(session: CFDXSession, path: Path) -> Path:
    """Save only the complete case definition to the canonical HDF5 artifact."""
    path = _validate_path(path)
    revisions = _session_revisions(session)
    case_data = session.case.as_dict()
    if not isinstance(case_data, dict):
        raise ValueError("case configuration must be a mapping")  # noqa: TRY004
    # Serialize (strictly) and validate the existing artifact before
    # opening it for writing, so a rejected save changes nothing on disk.
    normalized = _validate_case_data(case_data)
    assert isinstance(normalized, dict)
    case_data = normalized
    # The reader caps the case name at 4096 chars and the whole JSON at
    # 64 MiB; persisting beyond either produced a "successful" save the
    # reader then refused. Reject before touching the existing artifact.
    _clean_text(case_data.get("name"), "name", allow_newlines=True)
    try:
        encoded_case = json.dumps(
            case_data, sort_keys=True, separators=(",", ":"), allow_nan=False
        )
    except (TypeError, ValueError) as exc:
        raise ValueError("case configuration is not JSON serializable") from exc
    if len(encoded_case) > 64 * 1024 * 1024:
        raise ValueError("case configuration is too large")
    preserved = _existing_case_attributes(path)
    mesh_hash = preserved.get("mesh_hash")
    case_hash = _canonical_case_hash(
        case_data, mesh_hash if isinstance(mesh_hash, str) else None
    )
    path.parent.mkdir(parents=True, exist_ok=True)

    # Append to an existing CFDX HDF5 artifact so a mesh/topology written by
    # the native C++ HDF5 layer is never destroyed by a case save.
    with h5py.File(path, "a") as h5:
        h5.attrs["format"] = _FORMAT
        h5.attrs["schema_version"] = _SCHEMA_VERSION
        for name, value in revisions.items():
            h5.attrs[name] = value
        now = datetime.now(timezone.utc).isoformat().replace("+00:00", "Z")
        h5.attrs["creation_date"] = preserved.get("creation_date", now)
        h5.attrs["modification_date"] = now
        h5.attrs["dimension"] = preserved.get("dimension", 3)
        h5.attrs["precision"] = preserved.get("precision", "float64")
        h5.attrs["endian"] = preserved.get("endian", "little")

        case_group = h5.require_group("case")
        if "config" in case_group:
            del case_group["config"]
        case_group.create_dataset("config", data=encoded_case)
        h5.attrs["case_hash"] = case_hash
        if "geometry_hash" in preserved:
            h5.attrs["geometry_hash"] = preserved["geometry_hash"]

        # Numerical iteration/time/field state belongs exclusively to DAT.
        # The case remains the source of truth for setup/definition.

    return path


_CHECKPOINT_REVISION_NAMES = (
    "case_revision",
    "mesh_revision",
    "physics_revision",
    "numerics_revision",
)
_CHECKPOINT_SCHEMA_VERSION = 1


def _checkpoint_revision_attributes(session: CFDXSession) -> dict[str, int]:
    """Build the case identity a canonical checkpoint must be bound to."""
    if not isinstance(session, CFDXSession):
        raise ValueError("checkpoint requires a CFDXSession")  # noqa: TRY004
    attributes = {"checkpoint_schema_version": _CHECKPOINT_SCHEMA_VERSION}
    for name in _CHECKPOINT_REVISION_NAMES:
        try:
            value = getattr(session, name, None)
        except Exception:  # noqa: BLE001 - hostile session attribute hook
            raise ValueError(
                f"checkpoint field {name!r} must be a non-negative integer"
            ) from None
        exact = int.__int__(value) if isinstance(value, int) else None
        if isinstance(value, bool) or exact is None or not 0 <= exact <= 2**63 - 1:
            raise ValueError(
                f"checkpoint field {name!r} must be a non-negative integer"
            )
        attributes[name] = exact
    return attributes


def _validate_checkpoint_revisions(path: Path, session: CFDXSession) -> None:
    """Reject a DAT/HDF5 checkpoint not produced for this case identity.

    A checkpoint that carries no recognised schema is rejected before any
    numerical state is read, so an incompatible artifact is never partially
    consumed.
    """
    expected = _checkpoint_revision_attributes(session)
    with h5py.File(path, "r") as h5:
        try:
            schema = _strict_int_attr(
                h5.attrs.get("checkpoint_schema_version", -1),
                "checkpoint_schema_version",
            )
        except ValueError as exc:
            raise ValueError("unsupported CFDX DAT checkpoint schema") from exc
        if schema != _CHECKPOINT_SCHEMA_VERSION:
            raise ValueError("unsupported CFDX DAT checkpoint schema")
        missing = [name for name in _CHECKPOINT_REVISION_NAMES if name not in h5.attrs]
        if missing:
            raise ValueError(
                "DAT checkpoint is missing compatibility metadata: "
                + ", ".join(missing)
            )
        actual = {}
        for name in _CHECKPOINT_REVISION_NAMES:
            try:
                actual[name] = _strict_int_attr(h5.attrs[name], name)
            except ValueError as exc:
                raise ValueError(
                    f"DAT checkpoint has a non-integer {name!r} binding"
                ) from exc
        mismatches = [
            name
            for name in _CHECKPOINT_REVISION_NAMES
            if actual[name] != expected[name]
        ]
        if mismatches:
            details = ", ".join(
                f"{name}={actual[name]} expected={expected[name]}"
                for name in mismatches
            )
            raise ValueError("incompatible DAT checkpoint revisions: " + details)


def save_case_with_dat(
    session: CFDXSession, path: Path, dat_path: Path
) -> tuple[Path, Path]:
    """Save the case and canonicalize a numerical DAT checkpoint beside it."""
    case_path = _validate_path(path)
    dat_path = _validate_dat_path(dat_path)
    try:
        same_artifact = dat_path.resolve() == case_path.resolve()
    except (OSError, RuntimeError) as exc:
        raise ValueError("DAT checkpoint path cannot be resolved") from exc
    if same_artifact:
        raise ValueError("DAT checkpoint must not be the case artifact itself")
    if not dat_path.is_file():
        raise FileNotFoundError(dat_path)
    # Settle the paired target before saving the case: a directory or
    # dangling symlink at the canonical .dat.h5 path otherwise surfaced
    # only after the case was persisted, leaving a half-paired artifact,
    # and a symlink/hard link from that path back to the case itself let
    # the DAT write truncate and replace the case just saved.
    target_dat = _paired_dat_path(case_path)
    try:
        paired_is_case = target_dat.resolve() == case_path.resolve()
    except (OSError, RuntimeError) as exc:
        raise ValueError("paired DAT checkpoint path cannot be resolved") from exc
    if paired_is_case or (
        case_path.exists()
        and target_dat.exists()
        and os.path.samefile(target_dat, case_path)
    ):
        raise ValueError("paired DAT checkpoint must not be the case artifact itself")
    if (target_dat.exists() or target_dat.is_symlink()) and not target_dat.is_file():
        raise ValueError("paired DAT checkpoint path is not a file")
    # Read and validate the DAT (and the session identity) before saving
    # the case, so an unreadable checkpoint leaves no half-paired case.
    restart = read_dat_restart(dat_path)
    attributes = _checkpoint_revision_attributes(session)
    _session_revisions(session)

    case_path = save_case(session, case_path)
    write_dat_hdf5(target_dat, restart, attributes=attributes)

    return case_path, target_dat


def _read_session(path: Path) -> CFDXSession:
    path = _validate_path(path)
    if not path.is_file():
        raise FileNotFoundError(path)

    with h5py.File(path, "r") as h5:
        try:
            file_format = _clean_text(
                h5.attrs.get("format", ""), "format", max_length=256
            )
        except ValueError:
            file_format = ""
        if file_format != _FORMAT:
            raise ValueError("not a CFDX HDF5 case")
        if (
            _strict_int_attr(h5.attrs.get("schema_version", -1), "schema_version")
            != _SCHEMA_VERSION
        ):
            raise ValueError("unsupported CFDX HDF5 case schema")

        try:
            if _CASE_DATASET not in h5 or not isinstance(
                h5[_CASE_DATASET], h5py.Dataset
            ):
                raise ValueError("case configuration is missing")
            data = _strict_json_loads(h5[_CASE_DATASET][()])
            if not isinstance(data, dict):
                raise ValueError("case configuration must be a mapping")  # noqa: TRY004
            _validate_case_data(data)
            if not isinstance(data.get("execution"), dict):
                raise ValueError("case execution must be a mapping")  # noqa: TRY004
            for section in ("physics", "numerics", "boundaries", "materials"):
                if not isinstance(data.get(section, {}), dict):
                    raise ValueError(f"case {section} must be a mapping")  # noqa: TRY004
            if not isinstance(data.get("probes", []), list) or not all(
                isinstance(item, dict) for item in data.get("probes", [])
            ):
                raise ValueError("case probes must be a list of mappings")
            _clean_text(data.get("name"), "name", allow_newlines=True)
            execution = ExecutionConfig(**data["execution"])
            case = Case(
                name=data["name"],
                physics=dict(data["physics"]),
                numerics=dict(data["numerics"]),
                boundaries=dict(data["boundaries"]),
                materials=dict(data.get("materials", {})),
                execution=execution,
                probes=[Probe.from_dict(item) for item in data.get("probes", [])],
            )
            # Loading a case never consumes numerical restart state.
            revisions = {
                name: _strict_int_attr(h5.attrs[name], name)
                for name in _CHECKPOINT_REVISION_NAMES
            }
            if any(not 0 <= value <= 2**63 - 1 for value in revisions.values()):
                raise ValueError("case revisions must be non-negative")
            session = CFDXSession(case=case, **revisions)
        except (KeyError, TypeError, ValueError, UnicodeDecodeError) as exc:
            raise ValueError("invalid CFDX HDF5 case content") from exc

    return session


def validate_case_bundle(path: Path) -> dict[str, bool]:
    """Validate one self-contained CFDX HDF5 case artifact.

    ``runtime_separated`` reports that the bundle carries setup and mesh only:
    no ``runtime`` subtree and no top-level member named after solver runtime
    state. It recognises the runtime vocabulary this codebase writes, so an
    artifact that invents an unrelated synonym for iteration state would not be
    flagged by it.
    """
    case_path = _validate_path(path)
    if not case_path.is_file():
        raise FileNotFoundError(case_path)
    required_mesh = (
        "points",
        "face_vertices",
        "face_offsets",
        "owner",
        "neighbour",
        "cell_faces",
        "cell_offsets",
    )
    with h5py.File(case_path, "r") as h5:
        try:
            file_format = _clean_text(
                h5.attrs.get("format", ""), "format", max_length=256
            )
        except ValueError:
            file_format = ""
        if file_format != _FORMAT:
            raise ValueError("not a CFDX HDF5 case")
        if (
            _strict_int_attr(h5.attrs.get("schema_version", -1), "schema_version")
            != _SCHEMA_VERSION
        ):
            raise ValueError("unsupported CFDX HDF5 case schema")
        if _CASE_DATASET not in h5 or not isinstance(h5[_CASE_DATASET], h5py.Dataset):
            raise ValueError("case configuration is missing")
        # Presence alone proved nothing: empty groups named like the mesh
        # members validated as a self-contained bundle. Each member must
        # be a non-empty numeric dataset.
        if not all(
            name in h5
            and isinstance(h5[name], h5py.Dataset)
            and h5[name].size > 0
            and h5[name].dtype.kind in "iuf"
            for name in required_mesh
        ):
            raise ValueError("mesh data is missing from the self-contained case")
        if "case_hash" not in h5.attrs:
            raise ValueError("case integrity hash is missing")
        mesh_hash = (
            _clean_text(h5.attrs["mesh_hash"], "mesh_hash", max_length=256)
            if "mesh_hash" in h5.attrs
            else None
        )
        data = _strict_json_loads(h5[_CASE_DATASET][()])
        if not isinstance(data, dict):
            raise ValueError("case configuration must be a mapping")  # noqa: TRY004
        _validate_case_data(data)
        expected_case_hash = _canonical_case_hash(data, mesh_hash)
        recorded_case_hash = _clean_text(
            h5.attrs["case_hash"], "case_hash", max_length=256
        )
        if recorded_case_hash != expected_case_hash:
            raise ValueError("case integrity hash mismatch")
        if (
            "fields" not in h5
            or not isinstance(h5["fields"], h5py.Group)
            or "values" not in h5["fields"]
            or not isinstance(h5["fields/values"], h5py.Dataset)
            or h5["fields/values"].size == 0
            or h5["fields/values"].dtype.kind not in "iuf"
        ):
            raise ValueError("fields data is missing from the self-contained case")
        if not isinstance(data.get("physics"), dict):
            raise ValueError("physics configuration is missing")  # noqa: TRY004
        if not isinstance(data.get("numerics"), dict):
            raise ValueError("numerics configuration is missing")  # noqa: TRY004
        # Numerical iteration/time/field state belongs exclusively to the
        # paired DAT artifact, so a well-formed case never carries runtime
        # state. Checking the two historical checkpoint/restart paths alone only
        # proved those two names were absent: an arbitrary runtime/* group, or
        # a top-level iteration/time/solution dataset, leaked state past it.
        # Any runtime subtree is therefore rejected outright, as is any
        # top-level member named after solver runtime state.
        unexpected_runtime = [
            name
            for name in h5
            if name == _RUNTIME_ROOT or name.rsplit("/", 1)[-1] in _RUNTIME_STATE_NAMES
        ]
        runtime_separated = (
            "case" in h5
            and _CASE_DATASET.rsplit("/", 1)[-1] in h5["case"]
            and not unexpected_runtime
        )
    return {
        "mesh": True,
        "fields": True,
        "physics": True,
        "numerics": True,
        "runtime_separated": runtime_separated,
    }


def read_case(path: Path) -> CFDXSession:
    """Load only the HDF5 case; no solver restart artifact is consumed."""
    return _read_session(path)


def _read_case_cell_ids(path: Path) -> tuple[int, ...] | None:
    """Read persistent mesh cell IDs from the case when they are available."""
    with h5py.File(path, "r") as h5:
        if "cell_ids" not in h5:
            return None
        dataset = h5["cell_ids"]
        if (
            not isinstance(dataset, h5py.Dataset)
            or dataset.ndim != 1
            or dataset.size == 0
            or dataset.dtype.kind not in "iu"
        ):
            # Float/string IDs were silently truncated/coerced by int(),
            # which can bind DAT fields to the wrong cells.
            raise ValueError("case cell_ids must be a one-dimensional integer dataset")
        raw_ids = dataset[()]
    ids = tuple(int(value) for value in raw_ids)
    if len(set(ids)) != len(ids):
        raise ValueError("case contains duplicate cell ids")
    if any(not 0 <= value <= 2**63 - 1 for value in ids):
        raise ValueError("case contains negative cell ids")
    return ids


def read_case_with_dat(
    path: Path, dat_path: Path | None = None
) -> tuple[CFDXSession, Path]:
    """Load a case and restore its numerical state from a DAT checkpoint.

    The DAT field arrays become the session's authoritative in-memory field
    store. When both artifacts expose persistent cell IDs, field values are
    remapped into the case mesh ordering before being attached to the session.
    Without case IDs, DAT values are loaded in their stored order.
    """
    case_path = _validate_path(path)
    session = _read_session(case_path)

    candidate = (
        _validate_dat_path(dat_path)
        if dat_path is not None
        else _paired_dat_path(case_path)
    )
    if not candidate.is_file():
        raise FileNotFoundError(candidate)

    # The case identity is settled before the checkpoint is parsed: an
    # incompatible artifact must be rejected without its numerical state ever
    # entering the session.
    _validate_checkpoint_revisions(candidate, session)
    restart = read_dat_restart(candidate)
    case_cell_ids = _read_case_cell_ids(case_path)
    if case_cell_ids is not None:
        if restart.cell_ids is None:
            raise ValueError(
                "DAT restart has no persistent cell ids; cannot safely map it to the case mesh"
            )
        source_ids = set(restart.cell_ids)
        target_ids = set(case_cell_ids)
        missing = target_ids - source_ids
        extra = source_ids - target_ids
        if missing:
            raise ValueError(f"target cell id missing from checkpoint: {min(missing)}")
        if extra:
            raise ValueError(
                f"checkpoint cell id is absent from target mesh: {min(extra)}"
            )
        restart = remap_dat_restart(restart, case_cell_ids)
    elif restart.cell_ids is not None:
        # Preserve the DAT's explicit ordering when the case does not carry a
        # persistent mesh identity yet.
        session.field_cell_ids = restart.cell_ids

    session.iteration = restart.iteration
    session.time = restart.time
    session.fields = dict(restart.fields)
    if case_cell_ids is not None:
        session.field_cell_ids = case_cell_ids
    return session, candidate
