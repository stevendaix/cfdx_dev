"""Versioned, atomic persistence for orchestration checkpoint metadata."""

from __future__ import annotations

import json
import math
import os
import stat
import tempfile
import unicodedata
from pathlib import Path

from .session import Checkpoint

CHECKPOINT_SCHEMA_VERSION = 1
# A checkpoint payload is a few hundred bytes; anything larger is not one.
MAX_CHECKPOINT_BYTES = 64 * 1024
_MAX_INTEGER = 2**63 - 1
_MAX_PATH_CHARS = 4096
_MAX_COMPONENT_BYTES = 255
_UNCLEAN_CATEGORIES = frozenset({"Cc", "Cf", "Cs", "Zl", "Zp"})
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
    # Judge the stored value through the C slot: a hostile int subclass
    # overriding comparisons must not raise raw from validation, and the
    # normalized exact int is what gets serialized.
    value = int.__int__(value)
    if value < 0:
        raise ValueError(f"checkpoint field {field!r} must be non-negative")
    if value > _MAX_INTEGER:
        raise ValueError(f"checkpoint field {field!r} exceeds the int64 range")
    return value


def validate_checkpoint_path(value: object) -> Path:
    """Return ``value`` as a checkpoint file path, or reject it cleanly.

    Empty paths and directories previously reached ``os.replace`` and
    failed with a raw ``OSError`` after a temporary file had been created
    next to them; reject them before any filesystem mutation. The same
    applies to hostile text/path-like objects (raw ``RuntimeError`` from
    ``strip``/``__fspath__``), unclean or over-long paths (raw ``OSError``
    from ``is_dir``), and existing non-regular files: loading a FIFO
    blocked forever on ``open`` and saving silently replaced it.
    """
    if isinstance(value, (bytes, bytearray)) or not isinstance(
        value, (str, os.PathLike)
    ):
        raise TypeError("checkpoint path must be a string or path-like object")
    try:
        raw = os.fspath(value)
    except Exception:  # noqa: BLE001 - hostile __fspath__ is invalid input
        raise TypeError(
            "checkpoint path must be a string or path-like object"
        ) from None
    if not isinstance(raw, str):
        raise ValueError("checkpoint path must be a non-empty file path")  # noqa: TRY004
    # Judge the stored text through the C slot, not subclass hooks.
    raw = str.__str__(raw)
    if not raw.strip() or "\x00" in raw:
        raise ValueError("checkpoint path must be a non-empty file path")
    if len(raw) > _MAX_PATH_CHARS:
        raise ValueError("checkpoint path is too long")
    if any(unicodedata.category(char) in _UNCLEAN_CATEGORIES for char in raw):
        raise ValueError("checkpoint path must be clean text")
    path = Path(raw)
    if path.name in ("", ".", ".."):
        raise ValueError("checkpoint path must name a file")
    if any(
        len(part.encode("utf-8")) > _MAX_COMPONENT_BYTES
        for part in path.parts
        if part not in (path.anchor, path.drive)
    ):
        raise ValueError("checkpoint path component is too long")
    try:
        mode = path.stat().st_mode
    except OSError:
        # Missing (save creates it, load reports it) or unstat-able:
        # the operation itself surfaces the filesystem error.
        mode = None
    if mode is not None:
        if stat.S_ISDIR(mode):
            raise ValueError("checkpoint path is a directory")
        if not stat.S_ISREG(mode):
            raise ValueError("checkpoint path is not a regular file")
    return path


def _validate_time(value: object) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise ValueError("checkpoint field 'time' must be a number")  # noqa: TRY004
    try:
        # C slots, not subclass hooks: a hostile __float__/__int__ must
        # not raise raw, and the normalized exact float is serialized.
        time = (
            float.__float__(value)
            if isinstance(value, float)
            else float(int.__int__(value))  # type: ignore[arg-type]
        )
    except OverflowError:
        raise ValueError("checkpoint field 'time' must be finite") from None
    if not math.isfinite(time):
        raise ValueError("checkpoint field 'time' must be finite")
    if time < 0:
        raise ValueError("checkpoint field 'time' must be non-negative")
    return time


def _validated_checkpoint(checkpoint: Checkpoint) -> Checkpoint:
    """Return ``checkpoint`` revalidated, or reject it before any write.

    Exact type: a subclass property could raise raw on field access.
    Fields are revalidated because a frozen dataclass can still be
    mutated through ``object.__setattr__`` after construction.
    """
    if type(checkpoint) is not Checkpoint:
        raise TypeError("checkpoint must be a Checkpoint")
    return _checkpoint_from_data(
        {
            "schema_version": CHECKPOINT_SCHEMA_VERSION,
            "case_revision": checkpoint.case_revision,
            "mesh_revision": checkpoint.mesh_revision,
            "physics_revision": checkpoint.physics_revision,
            "numerics_revision": checkpoint.numerics_revision,
            "iteration": checkpoint.iteration,
            "time": checkpoint.time,
        }
    )


def save_checkpoint(checkpoint: Checkpoint, path: Path) -> None:
    """Persist checkpoint metadata atomically."""
    validated = _validated_checkpoint(checkpoint)
    path = validate_checkpoint_path(path)
    payload = {
        "schema_version": CHECKPOINT_SCHEMA_VERSION,
        "case_revision": validated.case_revision,
        "mesh_revision": validated.mesh_revision,
        "physics_revision": validated.physics_revision,
        "numerics_revision": validated.numerics_revision,
        "iteration": validated.iteration,
        "time": validated.time,
    }
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, temporary_name = tempfile.mkstemp(
        # Bounded prefix: a name at NAME_MAX is a valid target, but
        # ".{name}." plus the random suffix exceeded it and the save
        # failed with ENAMETOOLONG.
        prefix=f".{path.name[:32]}.",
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
    # O_NONBLOCK so a FIFO swapped in after validation cannot block the
    # open forever; the fstat then rejects anything but a regular file.
    fd = os.open(path, os.O_RDONLY | getattr(os, "O_NONBLOCK", 0))
    try:
        if not stat.S_ISREG(os.fstat(fd).st_mode):
            raise ValueError("checkpoint path is not a regular file")
        with os.fdopen(fd, "rb") as stream:
            fd = -1
            raw = stream.read(MAX_CHECKPOINT_BYTES + 1)
    finally:
        if fd >= 0:
            os.close(fd)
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
