"""Explicit application commands used by GUI, TUI, and CLI frontends."""

from __future__ import annotations

from dataclasses import dataclass
from typing import TYPE_CHECKING, Any, Protocol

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


def _require_key(key: Any) -> str:
    """A command key routes into case state; it must be usable text."""
    if not isinstance(key, str) or not key.strip():
        raise ValueError("command key must be a non-empty string")
    if key != key.strip() or any(ord(char) < 0x20 or ord(char) == 0x7F for char in key):
        raise ValueError("command key must not contain whitespace padding or controls")
    try:
        key.encode("utf-8")
    except UnicodeEncodeError as exc:
        raise ValueError("command key must be encodable as UTF-8") from exc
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
    raise TypeError(f"impact must be a ChangeImpact, got {type(impact).__name__}")


def _require_session(context: Any) -> CFDXSession:
    session = getattr(context, "session", None)
    if not isinstance(session, CFDXSession):
        raise TypeError("command context must carry a CFDXSession")
    return session


def _require_editable(session: CFDXSession) -> None:
    """Reject case edits while active *before* any mutation happens."""
    if session.state in {SimulationState.RUNNING, SimulationState.VALIDATING}:
        raise RuntimeError("case edits are not allowed while the session is active")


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
        _require_session(context).edit(self.key, self.value, self.impact)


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
        _require_editable(session)
        impact = _normalize_impact(set_property(session.case, self.key, self.value))
        session.case_revision += 1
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
        if not isinstance(self.catalog, ProbeCatalog):
            raise TypeError("catalog must be a ProbeCatalog")

    def execute(self, context: CommandContext) -> None:
        session = _require_session(context)
        _require_editable(session)
        probes = self.catalog.probes
        if not isinstance(probes, (list, tuple)) or not all(
            isinstance(probe, Probe) for probe in probes
        ):
            raise TypeError("catalog probes must be a list of Probe")
        self.catalog.validate()
        session.case.probes = list(probes)
        session.case_revision += 1


class _ControllerCommand(Command):
    _action = ""

    def _controller(self, context: CommandContext) -> ExecutionController:
        if context is None or not hasattr(context, "controller"):
            raise TypeError("command context must carry a controller slot")
        controller = context.controller
        if controller is None:
            # The Application owns controller construction through
            # ``ensure_controller``, which builds the canonical solver command
            # from the case config and, when a DAT restart is loaded, from the
            # checkpoint path. A controller command must therefore be able to
            # construct the controller on demand rather than requiring the
            # caller to have pre-built one.
            ensure = getattr(context, "ensure_controller", None)
            if not callable(ensure):
                raise RuntimeError("an execution controller is required")
            controller = ensure()
        if not callable(getattr(controller, self._action, None)):
            raise TypeError(
                f"execution controller must provide a callable {self._action}()"
            )
        return controller


class RunSolver(_ControllerCommand):
    _action = "start"

    def execute(self, context: CommandContext) -> None:
        self._controller(context).start()


class PauseSolver(_ControllerCommand):
    _action = "pause"

    def execute(self, context: CommandContext) -> None:
        self._controller(context).pause()


class ResumeSolver(_ControllerCommand):
    _action = "resume"

    def execute(self, context: CommandContext) -> None:
        self._controller(context).resume()


class StopSolver(_ControllerCommand):
    _action = "stop"

    def execute(self, context: CommandContext) -> None:
        self._controller(context).stop()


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
