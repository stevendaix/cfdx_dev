"""Presentation mapping for solver and simulation states (P0 review).

The GUI must distinguish RUNNING, CONVERGED, STAGNATED, DIVERGED and STOPPED
at a glance, and RUNNING must never be presented as established convergence.
Source strings come from the session ``SimulationState`` or from the solver's
``to_string(convergence_status)``; the GUI never guesses. Unrecognized values
are surfaced verbatim through ``unknown_state_view`` instead of being coerced
to a nearby state. Token names reference theme TOKENS keys, not raw colors,
so this module stays Qt-free and testable headlessly.
"""

from __future__ import annotations

import unicodedata
from collections.abc import Mapping
from dataclasses import dataclass
from types import MappingProxyType

_MAX_UNKNOWN_LENGTH = 256


def _clean_text(value: object, name: str) -> str:
    if not isinstance(value, str):
        raise TypeError(f"solver state {name} must be text")
    if not value:
        raise ValueError(f"solver state {name} must be non-empty text")
    try:
        value.encode("utf-8")
    except UnicodeEncodeError:
        raise ValueError(f"solver state {name} must be encodable text") from None
    if any(unicodedata.category(char) == "Cc" for char in value):
        raise ValueError(f"solver state {name} must not contain control characters")
    return value


@dataclass(frozen=True)
class SolverStateView:
    key: str
    label: str
    marker: str
    token: str
    converged: bool = False
    terminal: bool = False

    def __post_init__(self) -> None:
        for name in ("key", "label", "marker", "token"):
            _clean_text(getattr(self, name), name)
        if any(char.isspace() for char in self.token):
            raise ValueError("solver state token must be a theme token name")
        if not isinstance(self.converged, bool) or not isinstance(self.terminal, bool):
            raise TypeError("solver state converged/terminal must be bool")
        # The core presentation contract: only CONVERGED may claim
        # convergence (an unknown view may still display that text without
        # claiming it), and a converged view is terminal.
        if self.converged and self.key != "CONVERGED":
            raise ValueError("only the CONVERGED state may be marked converged")
        if self.converged and not self.terminal:
            raise ValueError("a converged state is terminal")


SESSION_STATE_VIEWS: Mapping[str, SolverStateView] = MappingProxyType(
    {
        "CREATED": SolverStateView("CREATED", "Created", "○", "text.muted"),
        "VALIDATING": SolverStateView("VALIDATING", "Validating", "◌", "status.info"),
        "READY": SolverStateView("READY", "Ready", "✓", "status.success"),
        "RUNNING": SolverStateView(
            "RUNNING",
            "Running — convergence not established",
            "●",
            "accent.primary",
        ),
        "PAUSED": SolverStateView("PAUSED", "Paused", "⏸", "status.warning"),
        "STOPPED": SolverStateView(
            "STOPPED", "Stopped by user", "■", "status.warning", terminal=True
        ),
        "CONVERGED": SolverStateView(
            "CONVERGED",
            "Converged",
            "✓",
            "status.success",
            converged=True,
            terminal=True,
        ),
        "FAILED": SolverStateView(
            "FAILED", "Failed", "✕", "status.error", terminal=True
        ),
    }
)

CONVERGENCE_STATUS_VIEWS: Mapping[str, SolverStateView] = MappingProxyType(
    {
        "RUNNING": SESSION_STATE_VIEWS["RUNNING"],
        "CONVERGED": SESSION_STATE_VIEWS["CONVERGED"],
        "STAGNATED": SolverStateView(
            "STAGNATED", "Stagnated", "≈", "status.warning", terminal=True
        ),
        "DIVERGED": SolverStateView(
            "DIVERGED", "Diverged", "↗", "status.error", terminal=True
        ),
        "MAX_ITERATIONS": SolverStateView(
            "MAX_ITERATIONS",
            "Maximum iterations reached",
            "#",
            "status.warning",
            terminal=True,
        ),
        "STOPPED": SESSION_STATE_VIEWS["STOPPED"],
    }
)


def session_state_view(value: object) -> SolverStateView:
    if isinstance(value, str):
        view = SESSION_STATE_VIEWS.get(value)
        if view is not None:
            return view
    return unknown_state_view(value)


def convergence_status_view(value: object) -> SolverStateView:
    if isinstance(value, str):
        view = CONVERGENCE_STATUS_VIEWS.get(value)
        if view is not None:
            return view
    return unknown_state_view(value)


def unknown_state_view(value: object) -> SolverStateView:
    """Surface an unrecognized solver value instead of guessing a state.

    The value is shown verbatim except that control/unencodable characters
    are replaced and the text is bounded, so a malformed solver string can
    neither crash nor corrupt the presentation; it is never converged.
    """
    try:
        text = value if isinstance(value, str) else str(value)
    except Exception:  # noqa: BLE001 - a hostile __str__ must not break the GUI
        text = "<unprintable state>"
    cleaned = "".join(
        char
        if unicodedata.category(char) != "Cc" and not 0xD800 <= ord(char) <= 0xDFFF
        else "\ufffd"
        for char in text
    )
    if not cleaned:
        cleaned = "<empty>"
    if len(cleaned) > _MAX_UNKNOWN_LENGTH:
        cleaned = cleaned[: _MAX_UNKNOWN_LENGTH - 1] + "…"
    return SolverStateView(cleaned, cleaned, "?", "status.warning")
