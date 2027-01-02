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

import re
import unicodedata
from collections.abc import Mapping
from dataclasses import dataclass
from types import MappingProxyType

_TOKEN_RE = re.compile(r"^[a-z][a-z0-9_]*(\.[a-z][a-z0-9_]*)+$")
_MAX_UNKNOWN_LENGTH = 128
_MAX_TOKEN_LENGTH = 256
# Categories that can corrupt or spoof a one-line GUI label.
_UNSAFE_CATEGORIES = frozenset({"Cc", "Cf", "Cs", "Zl", "Zp"})


def _exact_text(value: object) -> str | None:
    """Stored text of a str (subclass) value, ignoring overridden methods."""
    if not isinstance(value, str):
        return None
    return str.__str__(value)


def _clean_text(value: object, name: str, limit: int) -> str:
    exact = _exact_text(value)
    if exact is None or not exact.strip() or exact != exact.strip():
        raise ValueError(f"solver state {name} must be a non-empty string")
    if len(exact) > limit:
        raise ValueError(f"solver state {name} is too long")
    if any(unicodedata.category(char) in _UNSAFE_CATEGORIES for char in exact):
        raise ValueError(f"solver state {name} must not contain control characters")
    return exact


@dataclass(frozen=True)
class SolverStateView:
    key: str
    label: str
    marker: str
    token: str
    converged: bool = False
    terminal: bool = False

    def __post_init__(self) -> None:
        for name, limit in (
            ("key", _MAX_UNKNOWN_LENGTH),
            ("label", 256),
            ("marker", 4),
        ):
            object.__setattr__(
                self, name, _clean_text(getattr(self, name), name, limit)
            )
        token = _exact_text(self.token)
        if (
            token is None
            or len(token) > _MAX_TOKEN_LENGTH
            or not _TOKEN_RE.fullmatch(token)
        ):
            raise ValueError("solver state token must be a dotted theme token name")
        object.__setattr__(self, "token", token)
        for name, value in (
            ("converged", self.converged),
            ("terminal", self.terminal),
        ):
            if type(value) is not bool:
                raise ValueError(f"solver state {name} must be a bool")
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
    if type(value) is str:
        view = SESSION_STATE_VIEWS.get(value)
        if view is not None:
            return view
    return unknown_state_view(value)


def convergence_status_view(value: object) -> SolverStateView:
    if type(value) is str:
        view = CONVERGENCE_STATUS_VIEWS.get(value)
        if view is not None:
            return view
    return unknown_state_view(value)


def unknown_state_view(value: object) -> SolverStateView:
    """Surface an unrecognized solver value instead of guessing a state.

    The text is shown as received, except that control, format, surrogate
    and line/paragraph separator characters (which could corrupt or spoof
    the GUI label) are replaced,
    overlong values are truncated, and non-string values never crash the
    lookup; an unrecognized state is never converged.
    """
    exact = _exact_text(value)
    if exact is not None:
        text = exact
    else:
        try:
            # __str__ may return a str subclass; judge its stored text.
            text = str.__str__(str(value))
        except Exception:  # noqa: BLE001 -- a broken __str__ must not crash the GUI
            try:
                name = _exact_text(type(value).__name__)
            except Exception:  # noqa: BLE001 -- nor may a broken type name
                name = None
            text = f"<{name or 'unknown'}>"
    # Only the displayed prefix is ever shown, so scan just past it
    # instead of walking an arbitrarily long unrecognized value.
    text = text.strip()[: _MAX_UNKNOWN_LENGTH + 1]
    cleaned = "".join(
        "\ufffd" if unicodedata.category(char) in _UNSAFE_CATEGORIES else char
        for char in text
    )
    if len(cleaned) > _MAX_UNKNOWN_LENGTH:
        cleaned = cleaned[: _MAX_UNKNOWN_LENGTH - 1] + "\u2026"
    if not cleaned:
        cleaned = "(empty)"
    return SolverStateView(cleaned, cleaned, "?", "status.warning")
