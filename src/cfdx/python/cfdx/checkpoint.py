"""Versioned, atomic persistence for orchestration checkpoint metadata."""

from __future__ import annotations

import json
import math
import os
import tempfile
from pathlib import Path

from .session import Checkpoint

CHECKPOINT_SCHEMA_VERSION = 1
# A checkpoint payload is a few hundred bytes; anything larger is not one.
MAX_CHECKPOINT_BYTES = 64 * 1024
_MAX_INTEGER = 2**63 - 1
_CHECKPOINT_FIELDS = {
    "schema_version",
    "case_revision",
    "mesh_revision",
    "physics_revision",
    "numerics_revision",
    "iteration",
    "time",
}


def _validate_integer(value: object, field: str) -> int:
    if isinstance(value, bool) or not isinstance(value, int):
        raise ValueError(f"checkpoint field {field!r} must be an integer")  # noqa: TRY004
    if value < 0:
        raise ValueError(f"checkpoint field {field!r} must be non-negative")
    if value > _MAX_INTEGER:
        raise ValueError(f"checkpoint field {field!r} exceeds the int64 range")
    return value


def validate_checkpoint_path(value: object) -> Path:
    """Return ``value`` as a checkpoint file path, or reject it cleanly.

    Empty paths and directories previously reached ``os.replace`` and
    failed with a raw ``OSError`` after a temporary file had been created
    next to them; reject them before any filesystem mutation.
    """
    if isinstance(value, (bytes, bytearray)) or not isinstance(
        value, (str, os.PathLike)
    ):
        raise TypeError("checkpoint path must be a string or path-like object")
    raw = os.fspath(value)
    if not isinstance(raw, str) or not raw.strip() or "\x00" in raw:
        raise ValueError("checkpoint path must be a non-empty file path")
    path = Path(raw)
    if path.name in ("", ".", ".."):
        raise ValueError("checkpoint path must name a file")
    if path.is_dir():
        raise ValueError("checkpoint path is a directory")
    return path


def _validate_time(value: object) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise ValueError("checkpoint field 'time' must be a number")  # noqa: TRY004
    try:
        time = float(value)
    except OverflowError:
        raise ValueError("checkpoint field 'time' must be finite") from None
    if not math.isfinite(time):
        raise ValueError("checkpoint field 'time' must be finite")
    if time < 0:
        raise ValueError("checkpoint field 'time' must be non-negative")
    return time


def save_checkpoint(checkpoint: Checkpoint, path: Path) -> None:
    """Persist checkpoint metadata atomically."""
    if not isinstance(checkpoint, Checkpoint):
        raise TypeError("checkpoint must be a Checkpoint")
    path = validate_checkpoint_path(path)
    payload = {
        "schema_version": CHECKPOINT_SCHEMA_VERSION,
        "case_revision": checkpoint.case_revision,
        "mesh_revision": checkpoint.mesh_revision,
        "physics_revision": checkpoint.physics_revision,
        "numerics_revision": checkpoint.numerics_revision,
        "iteration": checkpoint.iteration,
        "time": checkpoint.time,
    }
    _checkpoint_from_data(payload)
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, temporary_name = tempfile.mkstemp(
        prefix=f".{path.name}.",
        suffix=".tmp",
        dir=path.parent,
        text=True,
    )
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as stream:
            json.dump(payload, stream, indent=2, sort_keys=True)
            stream.write("\n")
            stream.flush()
            os.fsync(stream.fileno())
        os.replace(temporary_name, path)
    except BaseException:
        try:
            os.unlink(temporary_name)
        except FileNotFoundError:
            pass
        raise


def _checkpoint_from_data(data: object) -> Checkpoint:
    if not isinstance(data, dict) or set(data) != _CHECKPOINT_FIELDS:
        raise ValueError("invalid CFDX checkpoint fields")
    schema_version = _validate_integer(data["schema_version"], "schema_version")
    if schema_version != CHECKPOINT_SCHEMA_VERSION:
        raise ValueError(f"unsupported CFDX checkpoint schema version {schema_version}")
    return Checkpoint(
        case_revision=_validate_integer(data["case_revision"], "case_revision"),
        mesh_revision=_validate_integer(data["mesh_revision"], "mesh_revision"),
        physics_revision=_validate_integer(
            data["physics_revision"], "physics_revision"
        ),
        numerics_revision=_validate_integer(
            data["numerics_revision"], "numerics_revision"
        ),
        iteration=_validate_integer(data["iteration"], "iteration"),
        time=_validate_time(data["time"]),
    )


def _object_without_duplicates(pairs: list[tuple[str, object]]) -> dict[str, object]:
    data: dict[str, object] = {}
    for key, value in pairs:
        if key in data:
            raise ValueError(f"duplicate CFDX checkpoint field {key!r}")
        data[key] = value
    return data


def _reject_constant(name: str) -> object:
    raise ValueError(f"invalid CFDX checkpoint constant {name!r}")


def load_checkpoint(path: Path) -> Checkpoint:
    """Load a checkpoint and reject invalid metadata."""
    path = validate_checkpoint_path(path)
    with path.open("rb") as stream:
        raw = stream.read(MAX_CHECKPOINT_BYTES + 1)
    if len(raw) > MAX_CHECKPOINT_BYTES:
        raise ValueError(
            f"CFDX checkpoint exceeds the bounded read ({MAX_CHECKPOINT_BYTES} bytes)"
        )
    try:
        text = raw.decode("utf-8")
    except UnicodeDecodeError:
        raise ValueError("CFDX checkpoint is not valid UTF-8") from None
    try:
        data = json.loads(
            text,
            object_pairs_hook=_object_without_duplicates,
            parse_constant=_reject_constant,
        )
    except RecursionError:
        raise ValueError("CFDX checkpoint is nested too deeply") from None
    return _checkpoint_from_data(data)
