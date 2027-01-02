"""Application facade shared by CFDX frontends."""

from __future__ import annotations

import os
import unicodedata
from collections.abc import Iterable, Mapping
from pathlib import Path
from typing import Any

from ..case import validated_mpi_ranks
from ..case_inspector import CaseFileSummary, inspect_cfdx_file
from ..dat_io import DatRestart, _checked_dat_path, read_dat_restart
from ..execution import ExecutionController
from ..mesh_model import MeshCatalog, read_mesh_catalog
from ..probe import ProbeCatalog
from ..probe_stream import ProbeStreamSample
from ..probe_validation import (
    ProbeSeries,
    read_probe_csv,
    write_probe_csv,
    write_probe_json,
)
from ..project import Project
from ..results_series import ResultSeries, discover_result_series
from ..runner import SolverRunner
from ..session import CFDXSession, ChangeImpact
from ..setup_schema import SetupSchema, build_setup_schema
from ..validation import validate_case as _validate_case
from .commands import (
    Command,
    ConfigureProbes,
    PauseSolver,
    ResumeSolver,
    RunSolver,
    SetNumericalOption,
    SetProperty,
    StopSolver,
)
from .events import (
    ApplicationStateChanged,
    EventBus,
    ProbeSampleReceived,
    ResultsChanged,
    SelectionChanged,
)
from .history import EditHistory, HistoryEntry
from .properties import PropertyState, get_property, properties_for_selection
from .results import ResultsState, build_results_state
from .run_center import RunCenterModel
from .state import ApplicationState, SelectionState, build_application_state

_MAX_ENTRIES = 4096
_MAX_TEXT_CHARS = 4096
_UNCLEAN_CATEGORIES = frozenset({"Cc", "Cf", "Cs", "Zl", "Zp"})


def _bounded_items(value: Iterable[Any], what: str) -> tuple[Any, ...]:
    """Materialise a facade collection under the snapshot entry cap.

    ``tuple(value)`` on an unbounded/hostile iterable materialised it
    whole (100k capabilities/diagnostics were stored, then every
    ``state`` build failed on the cap, bricking the application), and a
    hostile iterator leaked its raw error. Judge at most cap+1 items.
    """
    if value is None or isinstance(value, (str, bytes, Mapping)):
        raise ValueError(f"{what} must be an iterable of entries, not a string")
    items: list[Any] = []
    try:
        for item in value:
            items.append(item)
            if len(items) > _MAX_ENTRIES:
                break
    except Exception:  # noqa: BLE001 - hostile iterator is invalid input
        raise ValueError(f"{what} must be an iterable of entries") from None
    if len(items) > _MAX_ENTRIES:
        raise ValueError(f"{what} has too many entries")
    return tuple(items)


def _checked_capabilities(capabilities: Iterable[str]) -> tuple[str, ...]:
    """Capability names under the snapshot text contract, at construction.

    Only non-emptiness was checked (through the subclass ``strip``, so a
    hostile subclass raised raw); bidi/over-long names and unbounded
    collections were stored and failed only in ``state`` afterwards.
    """
    items = _bounded_items(capabilities, "capabilities")
    for name in items:
        if type(name) is not str or not name.strip():
            raise ValueError("capabilities must be non-empty strings")
        if len(name) > _MAX_TEXT_CHARS:
            raise ValueError("capability is too long")
        if any(unicodedata.category(char) in _UNCLEAN_CATEGORIES for char in name):
            raise ValueError("capability must be clean text")
    return items


def _require_session(session: CFDXSession | None) -> CFDXSession:
    """Exact session type, as the command layer already requires.

    ``session or CFDXSession()`` stored a junk truthy value (42) that
    failed only in ``state``, silently replaced a falsy one (0), and a
    subclass would pass here yet be rejected by every command.
    """
    if session is None:
        return CFDXSession()
    if type(session) is not CFDXSession:
        raise TypeError("session must be a CFDXSession")
    return session


def _require_bool(value: Any, what: str) -> bool:
    if type(value) is not bool:
        raise TypeError(f"{what} must be a bool")
    return value


def _checked_project_path(value: str | Path | None) -> Path | None:
    """Validate a project identity through the canonical Project boundary.

    Storing the raw argument let construction succeed with an int/bytes/
    non-canonical path that only failed later in ``state`` (TypeError), and
    ``set_project_path``/``replace_session`` mutated the application before
    that failure surfaced. Project already owns the ValueError contract.
    """
    return None if value is None else Project(value).path


def _checked_path(value: str | Path, label: str) -> Path:
    """Validate a facade path argument under the Project ValueError contract.

    Pre-wrapping in ``Path()`` turned ``""`` into ``"."`` (``open_results``
    silently opened the current directory, the file methods reported a
    directory/missing ``"."``), leaked a raw TypeError for int/bytes and
    exotic PathLike results, a UnicodeEncodeError for lone surrogates and
    an OSError for over-long paths, and ``set_results`` stored ``str()``
    of any object as the results directory. Resolve ``os.fspath`` exactly
    once so the path validated is the path used/stored. The clean-text
    rules mirror ``Project._checked_path``.
    """
    if isinstance(value, (str, os.PathLike)):
        try:
            raw = os.fspath(value)
        except Exception:  # noqa: BLE001 - hostile __fspath__ is invalid input
            raise ValueError(f"{label} must be a string or path") from None
    else:
        raise ValueError(f"{label} must be a string or path")  # noqa: TRY004
    if not isinstance(raw, str):
        raise ValueError(f"{label} must be a non-empty string path")  # noqa: TRY004
    # Judge the stored text through the C slot: a hostile str subclass
    # overriding strip/iteration must not raise raw from validation.
    raw = str.__str__(raw)
    if not raw.strip():
        raise ValueError(f"{label} must be a non-empty string path")
    if len(raw) > _MAX_TEXT_CHARS:
        raise ValueError(f"{label} is too long")
    if any(unicodedata.category(char) in _UNCLEAN_CATEGORIES for char in raw):
        raise ValueError(f"{label} must be clean text")
    return Path(raw)


def _clean_execution_text(value: object, label: str) -> str:
    """Solver text as stored on the execution config (stripped, clean)."""
    if not isinstance(value, str):
        raise ValueError(f"a bare DAT restart requires a non-empty {label}")  # noqa: TRY004
    text = str.__str__(value).strip()
    if not text:
        raise ValueError(f"a bare DAT restart requires a non-empty {label}")
    if len(text) > _MAX_TEXT_CHARS or any(
        unicodedata.category(char) in _UNCLEAN_CATEGORIES for char in text
    ):
        raise ValueError(f"a bare DAT restart requires a clean-text {label}")
    return text


def _checked_execution_path(value: str | Path, label: str) -> str:
    """Mesh/output-dir text as stored on the execution config."""
    if isinstance(value, (str, os.PathLike)):
        try:
            raw = os.fspath(value)
        except Exception:  # noqa: BLE001 - hostile __fspath__ is invalid input
            raw = None
    else:
        raw = None
    if not isinstance(raw, str):
        raise ValueError(f"a bare DAT restart requires a non-empty {label}")  # noqa: TRY004  # noqa: TRY004
    raw = str.__str__(raw)
    if not raw.strip():
        raise ValueError(f"a bare DAT restart requires a non-empty {label}")
    if len(raw) > _MAX_TEXT_CHARS or any(
        unicodedata.category(char) in _UNCLEAN_CATEGORIES for char in raw
    ):
        raise ValueError(f"a bare DAT restart requires a clean-text {label}")
    return str(Path(raw))


class Application:
    """Application API boundary between frontends and CFDX orchestration."""

    def __init__(
        self,
        session: CFDXSession | None = None,
        *,
        controller: ExecutionController | None = None,
        project_path: str | Path | None = None,
        capabilities: Iterable[str] = (),
    ) -> None:
        self.capabilities = _checked_capabilities(capabilities)
        checked_project_path = _checked_project_path(project_path)
        self.session = _require_session(session)
        self.controller = controller
        self._controller_signature: tuple | None = None
        self.project_path: Path | None = checked_project_path
        self.selection = SelectionState()
        self.diagnostics: tuple[Any, ...] = ()
        self.dirty = False
        # Read-only provenance for setup checks. Direct editing widgets signal
        # changes through set_project_path(dirty=True), invalidating this scope.
        self._edit_generation = 0
        self._validation_signature = None
        self._validation_with_mesh = False
        self.events = EventBus()
        self.history = EditHistory()
        self.results = ResultsState()
        self._restart_dat: Path | None = None
        self.mesh_catalog: MeshCatalog | None = None
        if controller is not None:
            self._check_controller_session(controller)
        self.run_center = RunCenterModel(controller) if controller is not None else None
        if self.run_center is not None:
            self._wire_run_center(self.run_center)
        # A duck-typed controller whose snapshot inputs are unreadable
        # must fail construction (detaching the run center again), not
        # produce an application whose every ``state`` build raises.
        try:
            self._trial_state()
        except Exception:
            if self.run_center is not None:
                self.run_center.close()
            raise

    def _case_signature(self) -> tuple[int, int, int, int, int, int]:
        session = self.session
        return (
            id(session),
            session.case_revision,
            session.mesh_revision,
            session.physics_revision,
            session.numerics_revision,
            self._edit_generation,
        )

    @property
    def state(self) -> ApplicationState:
        checked = self._validation_signature is not None
        return build_application_state(
            self.session,
            project_path=self.project_path,
            dirty=self.dirty,
            selection=self.selection,
            controller=self.controller,
            capabilities=self.capabilities,
            diagnostics=self.diagnostics,
            results=self.results,
            validation_performed=checked,
            validation_current=checked
            and self._validation_signature == self._case_signature(),
            validation_with_mesh=self._validation_with_mesh if checked else False,
        )

    def _trial_state(self, **overrides: Any) -> ApplicationState:
        """Build the snapshot a candidate mutation would publish.

        Mutators validate through this before committing, so a rejected
        candidate leaves the application exactly as it was instead of
        storing a value every later ``state`` build rejects.
        """
        checked = self._validation_signature is not None
        values: dict[str, Any] = {
            "session": self.session,
            "project_path": self.project_path,
            "dirty": self.dirty,
            "selection": self.selection,
            "controller": self.controller,
            "capabilities": self.capabilities,
            "diagnostics": self.diagnostics,
            "results": self.results,
            "validation_performed": checked,
            "validation_current": checked
            and self._validation_signature == self._case_signature(),
            "validation_with_mesh": self._validation_with_mesh if checked else False,
        }
        values.update(overrides)
        session = values.pop("session")
        return build_application_state(session, **values)

    def _check_controller_session(self, controller: ExecutionController) -> None:
        try:
            controller_session = getattr(controller, "session", None)
        except Exception:  # noqa: BLE001 - hostile property is invalid input
            raise TypeError("controller session must be readable") from None
        if controller_session is not None and controller_session is not self.session:
            raise ValueError("controller is bound to a different session")

    def execute(self, command: Command) -> ApplicationState:
        if not isinstance(command, Command):
            raise TypeError("command must be a Command")
        command.execute(self)
        if isinstance(command, (ConfigureProbes, SetNumericalOption, SetProperty)):
            self.dirty = True
            self._edit_generation += 1
        return self._publish_state()

    def _publish_state(self) -> ApplicationState:
        snapshot = self.state
        self.events.publish(ApplicationStateChanged(snapshot))
        return snapshot

    def _publish_probe_sample(self, sample: ProbeStreamSample) -> None:
        self.events.publish(ProbeSampleReceived(self.state, sample))

    def _wire_run_center(self, run_center: RunCenterModel) -> None:
        run_center.on_change = lambda _state: self._publish_state()
        run_center.on_probe_sample = self._publish_probe_sample

    def attach_controller(self, controller: ExecutionController) -> ApplicationState:
        # Build and validate the replacement before closing the current
        # run center: a junk controller previously left the old model
        # closed, the junk stored, and ``ensure_controller`` returning it.
        self._check_controller_session(controller)
        run_center = RunCenterModel(controller)
        self._wire_run_center(run_center)
        try:
            self._trial_state(controller=controller)
        except Exception:
            run_center.close()
            raise
        if self.run_center is not None:
            self.run_center.close()
        self.controller = controller
        self._controller_signature = None
        self.run_center = run_center
        return self._publish_state()

    def replace_session(
        self, session: CFDXSession, *, project_path: str | Path | None = None
    ) -> ApplicationState:
        # Validate before touching the current session/controller/history:
        # a rejected path or session must leave the application exactly
        # as it was (a junk session previously replaced the old one and
        # cleared the history before ``state`` rejected it).
        checked_project_path = _checked_project_path(project_path)
        session = _require_session(session)
        try:
            runner = (
                getattr(self.controller, "runner", None)
                if self.controller is not None
                else None
            )
            running = getattr(runner, "running", False)
        except Exception:  # noqa: BLE001 - hostile property is invalid input
            raise TypeError("controller runner must be readable") from None
        if running:
            raise RuntimeError("cannot replace an active session")
        self._trial_state(
            session=session,
            project_path=checked_project_path,
            dirty=False,
            selection=SelectionState(),
            controller=None,
            diagnostics=(),
            results=ResultsState(),
            validation_performed=False,
            validation_current=False,
            validation_with_mesh=False,
        )
        if self.run_center is not None:
            self.run_center.close()
        self.session = session
        self.controller = None
        self._controller_signature = None
        self.run_center = None
        self.project_path = checked_project_path
        self.selection = SelectionState()
        self.diagnostics = ()
        self.results = ResultsState()
        self._restart_dat = None
        self.mesh_catalog = None
        self.dirty = False
        self._edit_generation = 0
        self._validation_signature = None
        self._validation_with_mesh = False
        # Undo entries reference values of the replaced case; they would be
        # incoherent across sessions, so the history is reset with the rest.
        self.history.clear()
        snapshot = self._publish_state()
        # A project switch invalidates the *visual* results and selection too;
        # clients subscribed only to ResultsChanged must clear old frames.
        self.events.publish(ResultsChanged(snapshot))
        self.events.publish(SelectionChanged(snapshot))
        return snapshot

    def open_project(
        self,
        path: str | Path,
        *,
        with_dat: bool = False,
        dat_path: str | Path | None = None,
    ) -> ApplicationState:
        """Open a canonical CFDX project through the shared case lifecycle."""
        _require_bool(with_dat, "with_dat")
        if dat_path is not None and not with_dat:
            raise ValueError("dat_path requires with_dat=True")
        project = Project(path)
        restart_path: Path | None = None
        if with_dat:
            session, restart_path = project.load_with_dat(dat_path)
        else:
            session = project.load()
        state = self.replace_session(session, project_path=project.path)
        if restart_path is not None:
            self._restart_dat = restart_path
            state = self._publish_state()
        return state

    @property
    def restart_dat(self) -> Path | None:
        """Return the explicitly selected numerical checkpoint, if any."""
        return self._restart_dat

    def new_project(self) -> ApplicationState:
        """Create a new in-memory project through the shared lifecycle."""
        return self.replace_session(CFDXSession())

    def save_project(self, path: str | Path | None = None) -> ApplicationState:
        """Save the current setup/mesh state without consuming DAT state."""
        target = path if path is not None else self.project_path
        if target is None:
            raise ValueError("a .cfdx.h5 project path is required")
        project = Project(target)
        if self._restart_dat is not None:
            _, canonical_dat = project.save_with_dat(self.session, self._restart_dat)
            self._restart_dat = canonical_dat
        else:
            project.save(self.session)
        return self.set_project_path(project.path, dirty=False)

    def save_project_with_dat(
        self, source_dat: str | Path, path: str | Path | None = None
    ) -> ApplicationState:
        """Save setup plus an explicit numerical checkpoint as a paired DAT."""
        target = path if path is not None else self.project_path
        if target is None:
            raise ValueError("a .cfdx.h5 project path is required")
        project = Project(target)
        _, canonical_dat = project.save_with_dat(self.session, source_dat)
        self._restart_dat = canonical_dat
        return self.set_project_path(project.path, dirty=False)

    def load_dat(
        self, path: str | Path, *, use_for_restart: bool = False
    ) -> DatRestart:
        """Read a numerical DAT artifact without involving a frontend renderer."""
        _require_bool(use_for_restart, "use_for_restart")
        if self.project_path is None:
            raise ValueError("load a CFDX case before loading a DAT file")
        # Resolve once under the dat_io ValueError contract: pre-wrapping in
        # Path() leaked a raw TypeError for int/bytes, and converting twice
        # could store a different file than the one read.
        checked_path = _checked_dat_path(path)
        restart = read_dat_restart(checked_path)
        if use_for_restart:
            self._restart_dat = checked_path
            self._publish_state()
        return restart

    def clear_restart(self) -> ApplicationState:
        """Clear the selected numerical restart without changing case setup."""
        self._restart_dat = None
        return self._publish_state()

    def load_restart(
        self,
        dat_path: str | Path,
        *,
        solver: str | None = None,
        mesh: str | Path | None = None,
        output_dir: str | Path | None = None,
    ) -> DatRestart:
        """Load a bare DAT checkpoint as the solver restart state.

        The production solver writes a standalone ``restart.dat`` next to its
        output directory; the GUI must be able to open that file directly and
        have it become the solver's restart state, without requiring the
        caller to first save a paired ``.cfdx.h5`` project. The DAT is read
        through the existing ``dat_io`` contract, so the numerical values are
        validated exactly as they would be for a paired checkpoint.

        The production solver requires ``--mesh`` and ``--output-dir`` even
        when restarting from a checkpoint, so a bare DAT restart must carry
        those options alongside the checkpoint path. They are stored on the
        session's execution config rather than on the DAT itself, because the
        DAT carries numerical state only.
        """
        # Validate every argument under its boundary contract before reading
        # or mutating anything: Path()/str() coercion leaked raw TypeErrors
        # for int/bytes paths and stored a non-text solver on the execution
        # config, which only failed when state was published afterwards.
        path = _checked_dat_path(dat_path)
        execution = self.session.case.execution
        updates = {}
        if solver is not None:
            updates["solver"] = _clean_execution_text(solver, "solver")
        else:
            try:
                _clean_execution_text(execution.solver, "solver")
            except ValueError:
                raise ValueError(
                    "a bare DAT restart requires a configured execution.solver"
                ) from None
        if mesh is not None:
            updates["mesh"] = _checked_execution_path(mesh, "mesh")
        if output_dir is not None:
            updates["output_dir"] = _checked_execution_path(output_dir, "output_dir")
        # Existence/file checks belong to read_dat_restart: a directory is
        # its ValueError, not a FileNotFoundError for a path that exists.
        restart = read_dat_restart(path)
        # Writing execution config is a case edit: it must dirty the project
        # and invalidate any validation performed on the previous setup.
        changed = any(
            getattr(execution, key) != value for key, value in updates.items()
        )
        for key, value in updates.items():
            setattr(execution, key, value)
        if changed:
            self.dirty = True
            self._edit_generation += 1
        self._restart_dat = path
        self._publish_state()
        return restart

    def ensure_controller(self) -> ExecutionController:
        """Construct the canonical solver execution controller on demand.

        Two paths are supported:

        * A saved ``.cfdx.h5`` project: the solver command carries the
          project path and, if a paired DAT was loaded, the restart option and
          checkpoint path.
        * A bare DAT restart loaded through :meth:`load_restart`: the solver
          command carries the DAT path directly through the case-configured
          restart option. The DAT has no case setup of its own, so the command
          is built from the DAT path and the configured solver rather than
          from a project path.
        """
        if self.controller is not None:
            # A controller built here carries a frozen command. If a
            # command input changed since (project path, restart selection,
            # solver/mesh/output config, probes, ranks) and no run is
            # active, rebuild instead of silently re-running the old
            # command. Externally attached controllers are left alone.
            if self._controller_signature is not None and (
                self._controller_signature != self._command_signature()
            ):
                runner = getattr(self.controller, "runner", None)
                if getattr(runner, "running", False):
                    return self.controller
                if self.run_center is not None:
                    self.run_center.close()
                self.controller = None
                self._controller_signature = None
                self.run_center = None
            else:
                return self.controller
        solver = self.session.case.execution.solver
        if not isinstance(solver, str) or not solver.strip():
            raise ValueError("execution.solver must be configured before Run")
        restart_option = self.session.case.execution.restart_option
        if self._restart_dat is not None and (
            not isinstance(restart_option, str) or not restart_option.strip()
        ):
            raise ValueError(
                "a DAT checkpoint is loaded but no restart option is configured"
            )
        if self.project_path is not None:
            command: list[str] = [solver, str(self.project_path)]
            cwd = Path(self.project_path).parent
            if self._restart_dat is not None:
                command.extend([restart_option, str(self._restart_dat)])
        elif self._restart_dat is not None:
            # A bare DAT restart: the solver consumes the checkpoint
            # directly, so the command carries the DAT path through the
            # restart option alongside the mesh and output-dir the solver
            # requires even when restarting from a checkpoint.
            mesh = self.session.case.execution.mesh
            output_dir = self.session.case.execution.output_dir
            if not isinstance(mesh, str) or not mesh.strip():
                raise ValueError(
                    "a bare DAT restart requires a configured execution.mesh"
                )
            if not isinstance(output_dir, str) or not output_dir.strip():
                raise ValueError(
                    "a bare DAT restart requires a configured execution.output_dir"
                )
            command = [solver, "--mesh", mesh]
            command += ["--output-dir", output_dir]
            command += [restart_option, str(self._restart_dat)]
            cwd = Path(self._restart_dat).parent
        else:
            raise ValueError("save the case before starting the solver")
        probe_catalog = ProbeCatalog(self.session.case.probes)
        if probe_catalog.probes:
            for spec in probe_catalog.specs():
                command += ["--probe", spec]
            command += [
                "--probe-csv",
                str(probe_catalog.csv_path(self.project_path or self._restart_dat)),
                "--probe-stream",
            ]
        mpi_ranks = validated_mpi_ranks(self.session.case.execution)
        if mpi_ranks > 1:
            command = ["mpiexec", "-n", str(mpi_ranks), *command]
        controller = ExecutionController(
            self.session,
            SolverRunner(command, cwd=cwd),
        )
        self.attach_controller(controller)
        self._controller_signature = self._command_signature()
        return controller

    def _command_signature(self) -> tuple:
        execution = self.session.case.execution
        probe_catalog = ProbeCatalog(self.session.case.probes)
        return (
            execution.solver,
            execution.restart_option,
            execution.mesh,
            execution.output_dir,
            validated_mpi_ranks(execution),
            str(self.project_path) if self.project_path is not None else None,
            str(self._restart_dat) if self._restart_dat is not None else None,
            tuple(probe_catalog.specs()) if probe_catalog.probes else (),
        )

    def validate_case(self, mesh=None) -> ApplicationState:
        """Validate the current case through the shared application contract."""
        return self.validate(_validate_case, mesh)

    def set_project_path(
        self, path: str | Path | None, *, dirty: bool | None = None
    ) -> ApplicationState:
        # Re-setting the current path object is how frontends signal a setup
        # edit (dirty=True); it must not re-stat an artifact that may have
        # vanished since it was validated. Any new identity is validated
        # before assignment, so a rejection changes nothing.
        if dirty is not None:
            _require_bool(dirty, "dirty")
        if path is not self.project_path:
            path = _checked_project_path(path)
        # A non-bool dirty was stored before the snapshot rejected it,
        # bricking every later state build; validate the candidate first.
        self._trial_state(
            project_path=path, dirty=self.dirty if dirty is None else dirty
        )
        self.project_path = path
        if dirty is not None:
            self.dirty = dirty
            if dirty:
                self._edit_generation += 1
        return self._publish_state()

    def set_numerical_option(
        self, key: str, value: Any, impact: ChangeImpact = ChangeImpact.HOT
    ) -> ApplicationState:
        return self.execute(SetNumericalOption(key, value, impact))

    def setup_schema(self) -> SetupSchema:
        """Return the headless schema for the current case."""
        return build_setup_schema(self.session.case)

    def properties(self) -> tuple[PropertyState, ...]:
        return properties_for_selection(
            self.session.case,
            self.selection.stable_id,
            catalog=self.mesh_catalog,
        )

    def set_property(self, key: str, value: Any) -> ApplicationState:
        """Apply one routed property and record it as a reversible edit.

        The previous value is captured through the symmetric ``get_property``
        contract before the edit runs, and the undo entry is recorded after
        it. The state is published once more after recording so availability
        computed from the history (Undo/Redo actions) sees the new entry.
        """
        previous = get_property(self.session.case, key)
        state = self.execute(SetProperty(key, value))
        if value != previous:
            self.history.push(
                HistoryEntry(
                    description=f"set {key} to {value!r}",
                    undo=lambda: self.execute(SetProperty(key, previous)),
                    redo=lambda: self.execute(SetProperty(key, value)),
                )
            )
            state = self._publish_state()
        return state

    def can_undo(self) -> bool:
        """Report whether a reversible edit is available to undo."""
        return self.history.can_undo

    def can_redo(self) -> bool:
        """Report whether an undone edit is available to redo."""
        return self.history.can_redo

    def undo(self) -> str:
        """Revert the most recent reversible edit and return its label."""
        description = self.history.undo()
        self._publish_state()
        return description

    def redo(self) -> str:
        """Replay the most recently undone edit and return its label."""
        description = self.history.redo()
        self._publish_state()
        return description

    def set_diagnostics(self, diagnostics: Iterable[Any]) -> ApplicationState:
        # Bounded and trial-built before committing: an over-cap or
        # unreadable entry set was stored first, then every later
        # ``state`` build failed on it.
        entries = _bounded_items(diagnostics, "diagnostics")
        self._trial_state(diagnostics=entries)
        # Unsolicited diagnostics are useful, but they are NOT evidence that
        # validate_case ran on the currently displayed setup.
        self.diagnostics = entries
        if self._validation_signature is not None:
            self._edit_generation += 1
        return self._publish_state()

    def validate(self, validator, mesh=None) -> ApplicationState:
        if not callable(validator):
            raise TypeError("validator must be callable")
        report = validator(self.session.case, mesh)
        try:
            report_diagnostics = report.diagnostics
        except Exception:  # noqa: BLE001 - hostile property is invalid input
            raise TypeError("validator must return a report with diagnostics") from None
        entries = _bounded_items(report_diagnostics, "validator diagnostics")
        # Trial-build before committing diagnostics/provenance: a huge
        # or unreadable report was stored with a fresh signature, then
        # every later ``state`` build failed on it.
        self._trial_state(
            diagnostics=entries,
            validation_performed=True,
            validation_current=True,
            validation_with_mesh=mesh is not None,
        )
        # Commit diagnostics and provenance in the same event; no intermediate
        # snapshot may claim that a successful check is still pending.
        self.diagnostics = entries
        self._validation_signature = self._case_signature()
        self._validation_with_mesh = mesh is not None
        return self._publish_state()

    def read_probe_results(self, path: str | Path) -> tuple[ProbeSeries, ...]:
        """Read native solver probe history through the shared application API."""
        return read_probe_csv(_checked_path(path, "probe results path"))

    def export_probe_results(
        self, path: str | Path, series: Iterable[ProbeSeries]
    ) -> Path:
        """Export probe history using the canonical native CSV schema."""
        destination = _checked_path(path, "probe export path")
        return write_probe_csv(destination, tuple(series))

    def export_probe_results_json(
        self,
        path: str | Path,
        series: Iterable[ProbeSeries],
        *,
        max_samples_per_probe: int | None = None,
    ) -> Path:
        """Export probe histories as versioned JSON, optionally identifying a live buffer."""
        destination = _checked_path(path, "probe export path")
        return write_probe_json(
            destination, tuple(series), max_samples_per_probe=max_samples_per_probe
        )

    def set_results(
        self, series: ResultSeries | None, *, directory: str | Path | None = None
    ) -> ApplicationState:
        checked = (
            None if directory is None else _checked_path(directory, "results directory")
        )
        self.results = build_results_state(series, directory=checked)
        self.events.publish(ResultsChanged(self.state))
        return self.state

    def open_results(self, directory: str | Path) -> ApplicationState:
        path = _checked_path(directory, "results directory")
        return self.set_results(
            discover_result_series(path, inspect_fields=True), directory=path
        )

    def inspect_case_file(
        self, path: str | Path, *, max_datasets: int = 300
    ) -> CaseFileSummary:
        """Inspect CFDX HDF5 metadata without materializing scientific arrays."""
        return inspect_cfdx_file(
            _checked_path(path, "case file path"), max_datasets=max_datasets
        )

    def load_mesh(self, path: str | Path) -> MeshCatalog:
        """Load a CFDX mesh and reset selection tied to the previous catalog."""
        self.mesh_catalog = read_mesh_catalog(_checked_path(path, "mesh path"))
        self.selection = SelectionState()
        self.events.publish(SelectionChanged(self.state))
        return self.mesh_catalog

    def clear_mesh_catalog(self) -> ApplicationState:
        """Clear mesh-dependent context when a file cannot be loaded for preview."""
        self.mesh_catalog = None
        self.selection = SelectionState()
        snapshot = self.state
        self.events.publish(SelectionChanged(snapshot))
        return snapshot

    def read_dat_restart(self, path: str | Path) -> DatRestart:
        """Read a numerical DAT artifact via the application facade."""
        return read_dat_restart(path)

    def select_result_frame(self, stable_id: str) -> ApplicationState:
        if stable_id not in {frame.stable_id for frame in self.results.frames}:
            raise KeyError(stable_id)
        self.results = ResultsState(
            self.results.directory,
            self.results.frames,
            stable_id,
            self.results.selected_field,
        )
        self.events.publish(ResultsChanged(self.state))
        return self.state

    def select_result_field(self, field: str) -> ApplicationState:
        if field not in self.results.field_names:
            raise KeyError(field)
        self.results = ResultsState(
            self.results.directory,
            self.results.frames,
            self.results.selected_frame_id,
            field,
        )
        self.events.publish(ResultsChanged(self.state))
        return self.state

    def run(self) -> ApplicationState:
        """Start the configured solver through the shared application facade."""
        self.ensure_controller()
        return self.execute(RunSolver())

    def pause(self) -> ApplicationState:
        return self.execute(PauseSolver())

    def resume(self) -> ApplicationState:
        return self.execute(ResumeSolver())

    def stop(self) -> ApplicationState:
        return self.execute(StopSolver())

    def select(
        self, stable_id: str | None, kind: str | None, label: str | None
    ) -> ApplicationState:
        self.selection = SelectionState(stable_id, kind, label)
        snapshot = self.state
        self.events.publish(SelectionChanged(snapshot))
        return snapshot
