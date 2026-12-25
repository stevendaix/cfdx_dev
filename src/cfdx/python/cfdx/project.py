"""Project/case lifecycle boundary shared by GUI, TUI and CLI.

A Project owns the canonical CFDX case artifact and its paired numerical DAT
restart artifact. It deliberately does not introduce a project manifest:
.cfdx.h5 remains setup/mesh state and .dat.h5 remains numerical state.
"""

from __future__ import annotations

import os
from dataclasses import dataclass
from pathlib import Path

from .case_io import (
    _paired_dat_path,
    read_case,
    read_case_with_dat,
    save_case,
    save_case_with_dat,
    validate_case_bundle,
)
from .session import CFDXSession


@dataclass(frozen=True)
class Project:
    """Canonical on-disk identity of one CFDX case.

    ``path`` is always the authoritative ``*.cfdx.h5`` setup artifact.
    The numerical restart, when present, is its sibling ``*.dat.h5``.
    """

    path: Path

    def __post_init__(self) -> None:
        path = _checked_path(self.path)
        if not path.name.lower().endswith(".cfdx.h5"):
            raise ValueError(
                "CFDX project case must use the canonical .cfdx.h5 extension"
            )
        if not path.name[: -len(".cfdx.h5")].strip():
            raise ValueError("CFDX project case must have a name before .cfdx.h5")
        if path.exists() and not path.is_file():
            # A directory/FIFO wearing the canonical suffix is not a case
            # artifact; exists() would report False for it and save()
            # would only fail deep inside HDF5.
            raise ValueError("CFDX project case must be a file")
        object.__setattr__(self, "path", path)

    @property
    def dat_path(self) -> Path:
        """Return the canonical sibling numerical checkpoint path."""
        return _paired_dat_path(self.path)

    @property
    def name(self) -> str:
        """Return the project stem without CFDX artifact suffixes."""
        return self.path.name[: -len(".cfdx.h5")]

    def save(self, session: CFDXSession) -> Path:
        """Persist setup/mesh state only; never consumes or writes DAT state."""
        return save_case(session, self.path)

    def save_with_dat(
        self, session: CFDXSession, source_dat: Path
    ) -> tuple[Path, Path]:
        """Persist the case and canonicalize an explicit numerical checkpoint."""
        return save_case_with_dat(session, self.path, _checked_path(source_dat))

    def load(self) -> CFDXSession:
        """Load setup/mesh state without loading numerical restart state."""
        return read_case(self.path)

    def load_with_dat(self, dat_path: Path | None = None) -> tuple[CFDXSession, Path]:
        """Load setup and explicitly restore the paired numerical state."""
        return read_case_with_dat(
            self.path, None if dat_path is None else _checked_path(dat_path)
        )

    def validate(self) -> dict[str, bool]:
        """Validate the self-contained CFDX case artifact."""
        return validate_case_bundle(self.path)

    def exists(self) -> bool:
        return self.path.is_file()

    def has_dat(self) -> bool:
        return self.dat_path.is_file()


def _checked_path(value: Path | str) -> Path:
    """Return ``value`` as a Path, rejecting non-text and unusable paths.

    ``Path(123)``/``Path(b"...")`` raise a raw TypeError and a NUL or lone
    surrogate is only discovered when the artifact is opened; both must
    surface as the documented ValueError at the boundary instead.
    """
    if isinstance(value, (str, os.PathLike)):
        raw = os.fspath(value)
    else:
        raise ValueError("project path must be a string or path")  # noqa: TRY004
    if not isinstance(raw, str) or not raw.strip():
        raise ValueError("project path must be a non-empty string path")
    if "\x00" in raw:
        raise ValueError("project path must not contain NUL")
    try:
        raw.encode("utf-8")
    except UnicodeEncodeError:
        raise ValueError("project path must be encodable text") from None
    return Path(raw)
