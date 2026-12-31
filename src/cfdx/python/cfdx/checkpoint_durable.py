"""Opt-in directory sync for atomic checkpoint metadata on POSIX."""

from __future__ import annotations

import os
from pathlib import Path

from .checkpoint import _validated_checkpoint, save_checkpoint, validate_checkpoint_path
from .session import Checkpoint


class CheckpointDurabilityError(OSError):
    """Replacement succeeded but its directory sync did not."""


def save_checkpoint_durable(checkpoint: Checkpoint, path: Path) -> None:
    """Replace metadata atomically and sync its containing directory.

    The parent directory must already exist and remain stable during the
    operation. The filesystem and storage need to honor both sync requests.
    CheckpointDurabilityError means the new file is visible, but persistence
    after a machine failure is unconfirmed.
    """
    if os.name != "posix" or not hasattr(os, "O_DIRECTORY"):
        raise NotImplementedError("directory sync is unavailable on this platform")
    # Validate the checkpoint itself before opening the directory, so
    # an invalid checkpoint fails the same way whether or not the
    # parent directory already exists.
    _validated_checkpoint(checkpoint)
    path = validate_checkpoint_path(path)
    directory_fd = os.open(path.parent, os.O_RDONLY | os.O_DIRECTORY)
    try:
        save_checkpoint(checkpoint, path)
        try:
            os.fsync(directory_fd)
        except OSError as exc:
            raise CheckpointDurabilityError(
                exc.errno,
                "checkpoint published; directory durability was not confirmed",
                str(path),
            ) from exc
    finally:
        try:
            os.close(directory_fd)
        except OSError:
            # A close failure must not mask the publication result or a
            # CheckpointDurabilityError already on its way out.
            pass
