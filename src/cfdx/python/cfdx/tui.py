"""Dependency-free TUI renderer for CFDX sessions."""

from __future__ import annotations

import math

from .session import CFDXSession, SimulationState

_MAX_NAME_CHARS = 200
_MAX_INTEGER = 2**63 - 1


def _display_name(value: object) -> str:
    """Return a terminal-safe, bounded case name.

    The case name is user-controlled text printed to a terminal: control
    characters (escape sequences, newlines) must not reach the output,
    where they could clear the screen or forge extra status lines.
    """
    if not isinstance(value, str):
        raise ValueError("case name must be text")  # noqa: TRY004
    cleaned = "".join(
        "?" if ord(char) < 0x20 or 0x7F <= ord(char) < 0xA0 else char for char in value
    )
    # Lone surrogates cannot be encoded for the terminal either.
    cleaned = cleaned.encode("utf-8", "replace").decode("utf-8")
    cleaned = cleaned.strip() or "untitled"
    if len(cleaned) > _MAX_NAME_CHARS:
        cleaned = cleaned[: _MAX_NAME_CHARS - 1].rstrip() + "…"
    return cleaned


def _counter(value: object, field: str) -> int:
    if isinstance(value, bool) or not isinstance(value, int):
        raise ValueError(f"{field} must be a non-negative integer")  # noqa: TRY004
    if value < 0 or value > _MAX_INTEGER:
        raise ValueError(f"{field} must be a non-negative integer")
    return value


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
        if isinstance(session.time, bool) or not isinstance(session.time, (int, float)):
            raise ValueError("time must be a non-negative finite number")  # noqa: TRY004
        try:
            time = float(session.time)
        except OverflowError:
            raise ValueError("time must be a non-negative finite number") from None
        if not math.isfinite(time) or time < 0:
            raise ValueError("time must be a non-negative finite number")
        if not isinstance(session.requires_restart, bool):
            raise ValueError("requires_restart must be a bool")  # noqa: TRY004
        lines = [
            f"CFDX | Case: {_display_name(session.case.name)}",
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
