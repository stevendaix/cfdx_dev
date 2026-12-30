"""Bounded undo/redo history of reversible application edits.

Gap G4 of the Phase 0 audit (docs/gui/PHASE0_AUDIT.md): the Workbench had no
undo. Reversible edits are recorded by the application layer itself — the
same facade serves GUI, CLI, and TUI — so every frontend inherits the same
history semantics. An entry carries the inverse and replay callables of one
edit; recording a new edit clears the redo branch, and the undo depth stays
bounded so a long session cannot grow without limit.

Undo and redo are transactional: an entry only moves between the stacks
after its callable succeeded, so a failing inverse (for example restoring
a value the property contract now rejects) never loses the edit. The
history is not reentrant while an inverse or replay callable runs.
"""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass

MAX_UNDO_DEPTH = 100


def _clean_description(value: object) -> str:
    if not isinstance(value, str):
        raise TypeError("history description must be a string")
    if not value.strip():
        raise ValueError("history description must not be empty")
    if any(ord(char) < 0x20 or 0x7F <= ord(char) < 0xA0 for char in value):
        raise ValueError("history description must not contain control characters")
    try:
        value.encode("utf-8")
    except UnicodeEncodeError as exc:
        raise ValueError("history description must be valid UTF-8 text") from exc
    return value


@dataclass(frozen=True)
class HistoryEntry:
    """One reversible edit: a clear-text label plus inverse and replay."""

    description: str
    undo: Callable[[], None]
    redo: Callable[[], None]

    def __post_init__(self) -> None:
        _clean_description(self.description)
        if not callable(self.undo):
            raise TypeError("history undo must be callable")
        if not callable(self.redo):
            raise TypeError("history redo must be callable")


class EditHistory:
    """Two stacks over reversible edits; a new edit clears the redo branch."""

    def __init__(self, max_depth: int = MAX_UNDO_DEPTH) -> None:
        if isinstance(max_depth, bool) or not isinstance(max_depth, int):
            raise TypeError("max_depth must be an integer")
        if max_depth < 1:
            raise ValueError("max_depth must be at least 1")
        self._max_depth = max_depth
        self._undo_entries: list[HistoryEntry] = []
        self._redo_entries: list[HistoryEntry] = []
        self._busy = False

    @property
    def can_undo(self) -> bool:
        return bool(self._undo_entries)

    @property
    def can_redo(self) -> bool:
        return bool(self._redo_entries)

    def _check_idle(self) -> None:
        if self._busy:
            raise RuntimeError(
                "edit history must not be modified while an undo/redo runs"
            )

    def push(self, entry: HistoryEntry) -> None:
        """Record one reversible edit and drop any obsolete redo branch."""
        self._check_idle()
        if not isinstance(entry, HistoryEntry):
            raise TypeError("entry must be a HistoryEntry")
        self._redo_entries.clear()
        self._undo_entries.append(entry)
        while len(self._undo_entries) > self._max_depth:
            self._undo_entries.pop(0)

    def undo(self) -> str:
        """Revert the most recent edit and return its clear-text label."""
        self._check_idle()
        if not self._undo_entries:
            raise IndexError("nothing to undo")
        entry = self._undo_entries[-1]
        self._busy = True
        try:
            entry.undo()
        finally:
            self._busy = False
        self._undo_entries.pop()
        self._redo_entries.append(entry)
        return entry.description

    def redo(self) -> str:
        """Replay the most recent undone edit and return its label."""
        self._check_idle()
        if not self._redo_entries:
            raise IndexError("nothing to redo")
        entry = self._redo_entries[-1]
        self._busy = True
        try:
            entry.redo()
        finally:
            self._busy = False
        self._redo_entries.pop()
        self._undo_entries.append(entry)
        return entry.description

    def clear(self) -> None:
        """Forget every reversible edit, e.g. when the session is replaced."""
        self._check_idle()
        self._undo_entries.clear()
        self._redo_entries.clear()
