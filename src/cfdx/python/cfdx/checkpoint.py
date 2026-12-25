"""Versioned, atomic persistence for orchestration checkpoint metadata."""

from __future__ import annotations

import json
import math
import os
import tempfile
from pathlib import Path

from .session import Checkpoint

CHECKPOINT_SCHEMA_VERSION = 1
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
    return value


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
    path = Path(path)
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
    path = Path(path)
    try:
        data = json.loads(
            path.read_text(encoding="utf-8"),
            object_pairs_hook=_object_without_duplicates,
            parse_constant=_reject_constant,
        )
    except RecursionError:
        raise ValueError("CFDX checkpoint is nested too deeply") from None
    return _checkpoint_from_data(data)
