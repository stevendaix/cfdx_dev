"""Bounded, deterministic recent-case preferences for Workbench.

This module never opens projects, deserializes executable content, or scans
folders. Only successfully loaded/saved project paths are recorded by Qt.
"""

from __future__ import annotations

import unicodedata
from pathlib import Path

MAX_RECENTS = 8
_MAX_PATH_LENGTH = 4096
_UNCLEAN_CATEGORIES = frozenset({"Cc", "Cf", "Cs", "Zl", "Zp"})


def normalize_recent_projects(
    raw: object, *, require_existing: bool = True
) -> tuple[str, ...]:
    """Deduplicate, validate and bound settings entries without globbing."""
    if type(require_existing) is not bool:
        return ()
    # QSettings may hand back a lone string instead of a one-element list
    # (INI/native formats collapse single-element string lists), so a plain
    # string is one candidate entry, still fully validated below. Exact
    # types only: a subclass can override slicing/len/contains to raise
    # (or lie), and malformed settings must never crash the recent menu.
    if type(raw) is str:
        entries: tuple[object, ...] = (raw,)
    elif type(raw) in (list, tuple):
        entries = tuple(raw[:64])
    else:
        return ()
    selected: list[str] = []
    seen: set[str] = set()
    for value in entries:
        if (
            type(value) is not str
            or not 0 < len(value) <= _MAX_PATH_LENGTH
            # Project paths must be clean text everywhere else in the
            # application: a bidi/control/format character would spoof
            # the Recent menu label/tooltip and then fail to open.
            or any(unicodedata.category(char) in _UNCLEAN_CATEGORIES for char in value)
        ):
            continue
        try:
            # Settings storage (QSettings/JSON) cannot round-trip lone
            # surrogates; never offer an entry that cannot be stored back.
            value.encode("utf-8")
            # expanduser raises RuntimeError for an unknown ~user or an
            # undeterminable home directory: a stale settings entry must be
            # skipped, never crash the recent-projects menu.
            candidate = Path(value).expanduser()
            if not candidate.is_absolute() or candidate.suffix.lower() not in {
                ".h5",
                ".cfdx",
            }:
                continue
            # Never offer symlinks as reusable entry points to a case.
            # require_existing=False tolerates a missing file only: an
            # existing directory/FIFO wearing a project suffix is never
            # a reusable case, whichever mode the caller asked for.
            if (
                candidate.is_symlink()
                or (candidate.exists() and not candidate.is_file())
                or (require_existing and not candidate.is_file())
            ):
                continue
            normalized = str(candidate.resolve(strict=require_existing))
        except (OSError, RuntimeError, UnicodeEncodeError, ValueError):
            continue
        # Judge the offered path too: expanduser/resolve can introduce
        # unclean characters (home directory, parent symlink target)
        # that the stored entry itself did not contain.
        if len(normalized) > _MAX_PATH_LENGTH or any(
            unicodedata.category(char) in _UNCLEAN_CATEGORIES for char in normalized
        ):
            continue
        if normalized not in seen:
            seen.add(normalized)
            selected.append(normalized)
        if len(selected) >= MAX_RECENTS:
            break
    return tuple(selected)


def remember_recent_project(path: str | Path, previous: object) -> tuple[str, ...]:
    """Move a *confirmed* project to the front; ignore invalid targets."""
    try:
        candidate = normalize_recent_projects([str(Path(path))])
    except (TypeError, ValueError, RuntimeError, OSError):
        # A hostile __fspath__ can raise beyond TypeError/ValueError;
        # an unusable target preserves the previous list, never raises.
        candidate = ()
    if not candidate:
        return normalize_recent_projects(previous)
    return normalize_recent_projects([*candidate, *normalize_recent_projects(previous)])
