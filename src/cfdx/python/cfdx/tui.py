"""Dependency-free TUI renderer for CFDX sessions."""

from __future__ import annotations

import math
import unicodedata

from .session import CFDXSession, SimulationState

_MAX_NAME_CHARS = 200
_MAX_INTEGER = 2**63 - 1
# Whitespace that survives sanitising and is therefore trimmed from the
# ends of the display name.  Control whitespace (tab, newline, NEL, ...)
# and the line/paragraph separators are replaced by "?" first, so they
# block trimming exactly as they did when the whole name was sanitised
# before stripping.
_TRIMMABLE = " \u00a0\u1680\u2000\u2001\u2002\u2003\u2004\u2005\u2006\u2007\u2008\u2009\u200a\u202f\u205f\u3000"


def _display_name(value: object) -> str:
    """Return a terminal-safe, bounded case name.

    The case name is user-controlled text printed to a terminal: control
    and format characters (escape sequences, bidi overrides, zero-width
    marks) and line/paragraph separators must not reach the output,
    where they could clear the screen, reorder the name or forge extra
    status lines.  The stored text is read through the ``str`` C slot
    so a hostile subclass hook (``__iter__``/``strip``/``encode``)
    never runs, and only the displayed prefix is sanitised character by
    character: sanitising is one-for-one, so the trimmed length decides
    truncation without walking a potentially huge name in Python.
    """
    if not isinstance(value, str):
        raise ValueError("case name must be text")  # noqa: TRY004
    core = str.__str__(value).strip(_TRIMMABLE)
    if not core:
        return "untitled"
    truncated = len(core) > _MAX_NAME_CHARS
    shown = core[: _MAX_NAME_CHARS - 1] if truncated else core
    cleaned = "".join(
        "?" if unicodedata.category(char) in {"Cc", "Cf", "Cs", "Zl", "Zp"} else char
        for char in shown
    )
    if truncated:
        cleaned = cleaned.rstrip(_TRIMMABLE) + "…"
    return cleaned


def _counter(value: object, field: str) -> int:
    if isinstance(value, bool) or not isinstance(value, int):
        raise ValueError(f"{field} must be a non-negative integer")  # noqa: TRY004
    # Judge and render the stored integer, not a subclass hook: a lying
    # __lt__/__gt__/__format__ must not smuggle a negative or huge
    # counter past the bound or into the display.
    exact = int.__int__(value)
    if exact < 0 or exact > _MAX_INTEGER:
        raise ValueError(f"{field} must be a non-negative integer")
    return exact


def _time(value: object) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise ValueError("time must be a non-negative finite number")  # noqa: TRY004
    try:
        # Stored value through the C slots, as in _counter.
        time = (
            float.__float__(value)
            if isinstance(value, float)
            else float(int.__int__(value))
        )
    except OverflowError:
        raise ValueError("time must be a non-negative finite number") from None
    if not math.isfinite(time) or time < 0:
        raise ValueError("time must be a non-negative finite number")
    return 0.0 if time == 0 else time


class TuiRenderer:
    """Render application state without requiring a terminal UI framework."""

    @staticmethod
    def render(session: CFDXSession) -> str:
        if not isinstance(session, CFDXSession):
            raise TypeError("session must be a CFDXSession")
        if not isinstance(session.state, SimulationState):
            raise ValueError("state must be a SimulationState")  # noqa: TRY004
        iteration = _counter(session.iteration, "iteration")
        revisions = {
            field: _counter(getattr(session, field), field)
            for field in (
                "case_revision",
                "mesh_revision",
                "physics_revision",
                "numerics_revision",
            )
        }
        time = _time(session.time)
        if not isinstance(session.requires_restart, bool):
            raise ValueError("requires_restart must be a bool")  # noqa: TRY004
        try:
            case_name = session.case.name
        except Exception:  # noqa: BLE001 - mutated/hostile case object
            raise ValueError("case must be a Case with a name") from None
        lines = [
            f"CFDX | Case: {_display_name(case_name)}",
            f"State: {session.state.value}",
            f"Iteration: {iteration} | Time: {time:g}",
            (
                f"Revision: case={revisions['case_revision']} "
                f"mesh={revisions['mesh_revision']} "
                f"physics={revisions['physics_revision']} "
                f"numerics={revisions['numerics_revision']}"
            ),
            "[RUN] [PAUSE] [STOP] [EDIT] [CHECKPOINT]",
        ]
        if session.requires_restart:
            lines.append("WARNING: restart/rebuild required before continuing.")
        return "\n".join(lines)
