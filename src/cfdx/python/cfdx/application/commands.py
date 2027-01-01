"""Explicit application commands used by GUI, TUI, and CLI frontends."""

from __future__ import annotations

import unicodedata
from dataclasses import dataclass
from typing import TYPE_CHECKING, Any, Protocol

from ..case import Case
from ..probe import Probe, ProbeCatalog
from ..session import CFDXSession, ChangeImpact, SimulationState
from ..setup_model import ChangeImpact as SetupChangeImpact
from .properties import set_property

if TYPE_CHECKING:
    from ..execution import ExecutionController


class CommandContext(Protocol):
    session: CFDXSession
    controller: ExecutionController | None

    def ensure_controller(self) -> ExecutionController: ...


_MAX_KEY_CHARS = 1024
_MAX_REVISION = 2**64 - 1
_UNCLEAN_CATEGORIES = frozenset({"Cc", "Cf", "Cs", "Zl", "Zp"})


def _require_key(key: Any) -> str:
    """A command key routes into case state; it must be usable text.

    Exact ``str`` only: a hostile subclass overriding ``strip`` crashed
    validation with a raw ``RuntimeError``, and a bidi/format character
    was stored verbatim in the case numerics unlike every neighbouring
    contract, which rejects Cc/Cf/Cs/Zl/Zp and bounds text at 1024.
    Whitespace anywhere is rejected here instead of only later, in
    ``session.edit``, after the command was already constructed.
    """
    if type(key) is not str or not key.strip():
        raise ValueError("command key must be a non-empty string")
    if (
        len(key) > _MAX_KEY_CHARS
        or any(char.isspace() for char in key)
        or any(unicodedata.category(char) in _UNCLEAN_CATEGORIES for char in key)
    ):
        raise ValueError("command key must be clean bounded text without whitespace")
    return key


def _normalize_impact(impact: Any) -> ChangeImpact:
    """Map either ChangeImpact enum onto the session contract.

    The setup/property layer (``cfdx.setup_model``) and the session layer
    (``cfdx.session``) each declare a ``ChangeImpact`` enum with different
    members. Comparing a setup impact against the session enum by identity
    silently treats even a HOT property edit as restart-requiring, so both
    spellings are accepted here and normalized; anything else is rejected
    instead of being read as "not HOT, therefore restart".
    """
    if isinstance(impact, ChangeImpact):
        return impact
    if isinstance(impact, SetupChangeImpact):
        return {
            SetupChangeImpact.HOT: ChangeImpact.HOT,
            SetupChangeImpact.REQUIRES_RESTART: ChangeImpact.RESTART,
            SetupChangeImpact.REQUIRES_REBUILD: ChangeImpact.REBUILD,
        }[impact]
    raise TypeError("impact must be a ChangeImpact")


def _require_session(context: Any) -> CFDXSession:
    try:
        session = getattr(context, "session", None)
    except Exception as exc:
        raise TypeError("command context must carry a CFDXSession") from exc
    if type(session) is not CFDXSession:
        raise TypeError("command context must carry a CFDXSession")
    return session


def _require_editable(session: CFDXSession) -> int:
    """Validate the session *before* any mutation; return its revision.

    The session fields are public and mutable, so a corrupt state, case
    or revision must be rejected up front: previously a garbage state
    bypassed the active-session guard, a non-Case case was written to,
    and a corrupt ``case_revision`` raised only after the property or
    probe edit had already been applied. The revision must leave room
    for the increment within the native UInt64 range.
    """
    if type(session.state) is not SimulationState:
        raise TypeError("session state must be a SimulationState")
    if session.state in {SimulationState.RUNNING, SimulationState.VALIDATING}:
        raise RuntimeError("case edits are not allowed while the session is active")
    if type(session.case) is not Case:
        raise TypeError("session case must be a Case")
    revision = session.case_revision
    if type(revision) is not int or not 0 <= revision < _MAX_REVISION:
        raise ValueError("session case_revision must be an integer in native range")
    return revision


class Command:
    """A user intent that is independent from Qt widgets."""

    def execute(self, context: CommandContext) -> None:
        raise NotImplementedError


@dataclass(frozen=True)
class SetNumericalOption(Command):
    key: str
    value: Any
    impact: ChangeImpact = ChangeImpact.HOT

    def __post_init__(self) -> None:
        _require_key(self.key)
        object.__setattr__(self, "impact", _normalize_impact(self.impact))

    def execute(self, context: CommandContext) -> None:
        session = _require_session(context)
        _require_editable(session)
        # Revalidate: frozen fields can still be tampered with through
        # object.__setattr__ after construction.
        session.edit(_require_key(self.key), self.value, _normalize_impact(self.impact))


@dataclass(frozen=True)
class SetProperty(Command):
    key: str
    value: Any

    def __post_init__(self) -> None:
        _require_key(self.key)

    def execute(self, context: CommandContext) -> None:
        session = _require_session(context)
        # Block active-session edits up front: applying the property first
        # and only then discovering (in mark_restart_required) that the
        # session is running would mutate the case and bump the revision
        # while still raising to the caller.
        revision = _require_editable(session)
        impact = _normalize_impact(
            set_property(session.case, _require_key(self.key), self.value)
        )
        session.case_revision = revision + 1
        if impact is not ChangeImpact.HOT:
            session.mark_restart_required()


@dataclass(frozen=True)
class ConfigureProbes(Command):
    """Replace the case's probe catalogue as a reversible setup action.

    Adding or removing probes only reconfigures solver instrumentation (it does
    not alter the discretisation), so the impact is ``HOT`` and no restart is
    required. The catalogue is forwarded to the solver as ``--probe``/``--probe``
    arguments by the execution backend.
    """

    catalog: ProbeCatalog

    def __post_init__(self) -> None:
        if type(self.catalog) is not ProbeCatalog:
            raise TypeError("catalog must be a ProbeCatalog")

    def execute(self, context: CommandContext) -> None:
        session = _require_session(context)
        revision = _require_editable(session)
        if type(self.catalog) is not ProbeCatalog:
            raise TypeError("catalog must be a ProbeCatalog")
        probes = self.catalog.probes
        # A hostile list/tuple subclass is judged on its stored items
        # through the exact slots, never its overridden iteration.
        if isinstance(probes, list):
            items = [list.__getitem__(probes, i) for i in range(list.__len__(probes))]
        elif isinstance(probes, tuple):
            items = [tuple.__getitem__(probes, i) for i in range(tuple.__len__(probes))]
        else:
            raise TypeError("catalog probes must be a list of Probe")
        if not all(type(probe) is Probe for probe in items):
            raise TypeError("catalog probes must be a list of Probe")
        self.catalog.validate()
        session.case.probes = items
        session.case_revision = revision + 1


class _ControllerCommand(Command):
    _action = ""

    def _controller_action(self, context: CommandContext):
        """Resolve the controller action once, so execute never re-reads
        a hostile property that validated differently the first time."""
        try:
            controller = getattr(context, "controller", None)
            has_slot = context is not None and hasattr(context, "controller")
        except Exception as exc:
            raise TypeError("command context must carry a controller slot") from exc
        if not has_slot:
            raise TypeError("command context must carry a controller slot")
        if controller is None:
            # The Application owns controller construction through
            # ``ensure_controller``, which builds the canonical solver command
            # from the case config and, when a DAT restart is loaded, from the
            # checkpoint path. A controller command must therefore be able to
            # construct the controller on demand rather than requiring the
            # caller to have pre-built one.
            try:
                ensure = getattr(context, "ensure_controller", None)
            except Exception as exc:
                raise TypeError("command context must carry a controller slot") from exc
            if not callable(ensure):
                raise RuntimeError("an execution controller is required")
            controller = ensure()
        try:
            action = getattr(controller, self._action, None)
        except Exception as exc:
            raise TypeError(
                f"execution controller must provide a callable {self._action}()"
            ) from exc
        if not callable(action):
            raise TypeError(
                f"execution controller must provide a callable {self._action}()"
            )
        return action


class RunSolver(_ControllerCommand):
    _action = "start"

    def execute(self, context: CommandContext) -> None:
        self._controller_action(context)()


class PauseSolver(_ControllerCommand):
    _action = "pause"

    def execute(self, context: CommandContext) -> None:
        self._controller_action(context)()


class ResumeSolver(_ControllerCommand):
    _action = "resume"

    def execute(self, context: CommandContext) -> None:
        self._controller_action(context)()


class StopSolver(_ControllerCommand):
    _action = "stop"

    def execute(self, context: CommandContext) -> None:
        self._controller_action(context)()


class ValidateCase(Command):
    def __init__(self, validator, mesh=None) -> None:
        if not callable(validator):
            raise TypeError("validator must be callable")
        self.validator = validator
        self.mesh = mesh
        self.report = None

    def execute(self, context: CommandContext) -> None:
        session = _require_session(context)
        if not callable(self.validator):
            raise TypeError("validator must be callable")
        # Clear first: a failed validation must not leave a stale report
        # from an earlier successful run looking current.
        self.report = None
        self.report = self.validator(session.case, self.mesh)
