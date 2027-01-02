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

import unicodedata
from collections.abc import Callable
from dataclasses import dataclass

MAX_UNDO_DEPTH = 100

# The label is displayed by every frontend, so it follows the neighbouring
# clean-text contracts (exact str, no Cc/Cf/Cs/Zl/Zp). The bound is wider
# than the 4096-char display cap because the one producer composes the
# label from a bounded key plus the repr of a bounded value
# (``set execution.solver to '...'`` with a 4096-char solver whose repr
# escapes can quadruple it); 32768 still rejects unbounded labels.
_MAX_DESCRIPTION_CHARS = 32768
# A caller-chosen depth far above the default would defeat the bounded
# session guarantee; 4096 mirrors the neighbouring registry caps.
_MAX_DEPTH_LIMIT = 4096
_UNCLEAN_CATEGORIES = frozenset({"Cc", "Cf", "Cs", "Zl", "Zp"})


def _clean_description(value: object) -> str:
    # Exact str only: a hostile subclass overriding strip crashed
    # validation with a raw RuntimeError, and bidi/format or
    # line/paragraph separators were displayed verbatim unlike every
    # neighbouring label.
    if type(value) is not str:
        raise TypeError("history description must be a string")
    if not value.strip():
        raise ValueError("history description must not be empty")
    if len(value) > _MAX_DESCRIPTION_CHARS:
        raise ValueError("history description is too long")
    try:
        value.encode("utf-8")
    except UnicodeEncodeError as exc:
        raise ValueError("history description must be valid UTF-8 text") from exc
    if any(unicodedata.category(char) in _UNCLEAN_CATEGORIES for char in value):
        raise ValueError("history description must not contain control characters")
    return value


def _require_callable(value: object, field: str) -> Callable[[], None]:
    try:
        ok = callable(value)
    except Exception:  # noqa: BLE001 - a hostile __call__ lookup is not callable
        ok = False
    if not ok:
        raise TypeError(f"history {field} must be callable")
    return value  # type: ignore[return-value]


def _validate_entry(entry: object) -> HistoryEntry:
    """Re-check one entry, including frozen fields tampered after creation.

    Exact type only: a subclass can override a field with a hostile
    property, and ``object.__setattr__`` can replace the label or a
    callable on a frozen entry. A tampered entry previously entered the
    history, cleared the redo branch, then poisoned every undo with a
    raw ``TypeError`` while staying on the stack.
    """
    if type(entry) is not HistoryEntry:
        raise TypeError("entry must be a HistoryEntry")
    _clean_description(entry.description)
    _require_callable(entry.undo, "undo")
    _require_callable(entry.redo, "redo")
    return entry


def _require_max_depth(value: object) -> int:
    # Exact int only: a hostile subclass overriding __lt__ crashed
    # construction with a raw RuntimeError.
    if type(value) is not int:
        raise TypeError("max_depth must be an integer")
    if value < 1:
        raise ValueError("max_depth must be at least 1")
    if value > _MAX_DEPTH_LIMIT:
        raise ValueError(f"max_depth must be at most {_MAX_DEPTH_LIMIT}")
    return value


@dataclass(frozen=True)
class HistoryEntry:
    """One reversible edit: a clear-text label plus inverse and replay."""

    description: str
    undo: Callable[[], None]
    redo: Callable[[], None]

    def __post_init__(self) -> None:
        _validate_entry(self)


class EditHistory:
    """Two stacks over reversible edits; a new edit clears the redo branch."""

    def __init__(self, max_depth: int = MAX_UNDO_DEPTH) -> None:
        self._max_depth = _require_max_depth(max_depth)
        self._undo_entries: list[HistoryEntry] = []
        self._redo_entries: list[HistoryEntry] = []
        self._busy = False

    def _validate_state(
        self, *, require_idle: bool
    ) -> tuple[list[HistoryEntry], list[HistoryEntry], int]:
        """Re-check the internal state before any mutation or report.

        The stacks, depth and busy flag are private, but a tampered
        ``_max_depth`` of -1 previously made ``push`` clear the redo
        branch, pop every entry and fail with ``IndexError``; a stack
        replaced by a string made ``can_undo`` lie and ``undo`` crash
        with ``AttributeError``. Validating first fails closed with the
        history untouched.
        """
        if type(self._busy) is not bool:
            raise TypeError("edit history busy flag must be a boolean")
        if require_idle and self._busy:
            raise RuntimeError(
                "edit history must not be modified while an undo/redo runs"
            )
        max_depth = _require_max_depth(self._max_depth)
        for stack in (self._undo_entries, self._redo_entries):
            if type(stack) is not list:
                raise TypeError("edit history stacks must be lists")
            for entry in stack:
                _validate_entry(entry)
        if len(self._undo_entries) + len(self._redo_entries) > max_depth:
            raise ValueError("edit history exceeds its maximum depth")
        return self._undo_entries, self._redo_entries, max_depth

    @property
    def can_undo(self) -> bool:
        undo_entries, _, _ = self._validate_state(require_idle=False)
        return bool(undo_entries)

    @property
    def can_redo(self) -> bool:
        _, redo_entries, _ = self._validate_state(require_idle=False)
        return bool(redo_entries)

    def push(self, entry: HistoryEntry) -> None:
        """Record one reversible edit and drop any obsolete redo branch."""
        undo_entries, redo_entries, max_depth = self._validate_state(require_idle=True)
        _validate_entry(entry)
        redo_entries.clear()
        undo_entries.append(entry)
        while len(undo_entries) > max_depth:
            undo_entries.pop(0)

    def _move_top(
        self,
        entry: HistoryEntry,
        source: list[HistoryEntry],
        target: list[HistoryEntry],
        undo_entries: list[HistoryEntry],
        redo_entries: list[HistoryEntry],
    ) -> str:
        """Move ``entry`` between stacks after its callable succeeded.

        The callable may have tampered with the entry or the stacks;
        re-validate and confirm the entry is still on top before moving
        it, so the returned label is clean and no other entry is moved
        or lost. On any mismatch the history is left as the callable
        left it and the error propagates instead of a false success.
        """
        _validate_entry(entry)
        current_undo, current_redo, _ = self._validate_state(require_idle=False)
        if (
            current_undo is not undo_entries
            or current_redo is not redo_entries
            or not source
            or source[-1] is not entry
        ):
            raise RuntimeError("edit history changed while an undo/redo ran")
        source.pop()
        target.append(entry)
        return entry.description

    def undo(self) -> str:
        """Revert the most recent edit and return its clear-text label."""
        undo_entries, redo_entries, _ = self._validate_state(require_idle=True)
        if not undo_entries:
            raise IndexError("nothing to undo")
        entry = undo_entries[-1]
        self._busy = True
        try:
            entry.undo()
        finally:
            self._busy = False
        return self._move_top(
            entry, undo_entries, redo_entries, undo_entries, redo_entries
        )

    def redo(self) -> str:
        """Replay the most recent undone edit and return its label."""
        undo_entries, redo_entries, _ = self._validate_state(require_idle=True)
        if not redo_entries:
            raise IndexError("nothing to redo")
        entry = redo_entries[-1]
        self._busy = True
        try:
            entry.redo()
        finally:
            self._busy = False
        return self._move_top(
            entry, redo_entries, undo_entries, undo_entries, redo_entries
        )

    def clear(self) -> None:
        """Forget every reversible edit, e.g. when the session is replaced."""
        if type(self._busy) is not bool:
            raise TypeError("edit history busy flag must be a boolean")
        if self._busy:
            raise RuntimeError(
                "edit history must not be modified while an undo/redo runs"
            )
        # Replace rather than clear in place: forgetting must also work
        # when a stack object itself was replaced by something else.
        self._undo_entries = []
        self._redo_entries = []
