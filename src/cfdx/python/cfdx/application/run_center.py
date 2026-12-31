"""Headless Run Center state fed by the existing execution controller."""

from __future__ import annotations

import unicodedata
from collections.abc import Callable
from dataclasses import dataclass
from math import isfinite
from typing import Any

from ..convergence_evidence import ConvergenceEvidence
from ..execution import ExecutionController
from ..metrics import SolverMetrics
from ..probe_stream import ProbeStreamSample
from ..runner import ProcessResult
from ..session import SimulationState

# The transcript is rendered by every frontend, so it follows the
# neighbouring snapshot contracts: at most 4096 entries (the default
# keeps 2000), each a clean bounded line. A solver line longer than
# the cap is truncated for display instead of rejected, because
# rejecting it would drop the rest of the runner's output stream.
_MAX_OUTPUT_LINES = 4096
_MAX_LINE_CHARS = 16384
_MAX_COUNT = 2**64 - 1
_UNCLEAN_CATEGORIES = frozenset({"Cc", "Cf", "Cs", "Zl", "Zp"})
_CALLBACK_NAMES = ("on_output", "on_metrics", "on_probe_sample", "on_complete")


def _is_unclean(char: str, *, allow_newlines: bool = False) -> bool:
    return unicodedata.category(char) in _UNCLEAN_CATEGORIES and not (
        char == "\t" or (allow_newlines and char in "\n\r")
    )


def _require_clean_text(value: Any, what: str, *, allow_newlines: bool = False) -> str:
    if type(value) is not str:
        raise TypeError(f"{what} must be text")
    if len(value) > _MAX_LINE_CHARS:
        raise ValueError(f"{what} is too long")
    if any(_is_unclean(char, allow_newlines=allow_newlines) for char in value):
        raise ValueError(f"{what} must be clean text")
    return value


def _validate_metrics(value: Any) -> SolverMetrics | None:
    if value is None:
        return None
    if type(value) is not SolverMetrics:
        raise TypeError("latest_metrics must be a SolverMetrics")
    # Re-validate: a frozen record tampered with after construction
    # must not enter the snapshot verbatim.
    value.__post_init__()
    return value


def _validate_evidence(value: Any) -> ConvergenceEvidence | None:
    if value is None:
        return None
    if type(value) is not ConvergenceEvidence:
        raise TypeError("convergence_evidence must be a ConvergenceEvidence")
    value.__post_init__()
    return value


@dataclass(frozen=True)
class RunCenterState:
    simulation_state: SimulationState
    iteration: int
    time: float
    latest_metrics: SolverMetrics | None
    output: tuple[str, ...]
    error: object | None
    convergence_verdict: bool | None = None
    convergence_evidence: ConvergenceEvidence | None = None
    convergence_evidence_error: str | None = None

    def __post_init__(self) -> None:
        if type(self.simulation_state) is not SimulationState:
            raise TypeError("simulation_state must be a SimulationState")
        # Exact int only: a hostile subclass overriding __lt__ crashed
        # validation raw, and an unbounded count crashed int->str
        # formatting in the panel.
        if (
            type(self.iteration) is not int
            or self.iteration < 0
            or self.iteration > _MAX_COUNT
        ):
            raise ValueError("iteration must be a non-negative integer")
        if type(self.time) not in (int, float):
            raise TypeError("time must be a number")
        try:
            time_value = float(self.time)
        except OverflowError:
            raise ValueError("time must be finite") from None
        if not isfinite(time_value) or time_value < 0:
            raise ValueError("time must be a non-negative finite number")
        object.__setattr__(self, "time", 0.0 if time_value == 0 else time_value)
        _validate_metrics(self.latest_metrics)
        if type(self.output) not in (tuple, list):
            raise TypeError("output must be a tuple of lines")
        if len(self.output) > _MAX_OUTPUT_LINES:
            raise ValueError("output has too many lines")
        object.__setattr__(
            self,
            "output",
            tuple(_require_clean_text(line, "output line") for line in self.output),
        )
        if self.convergence_verdict is not None and (
            type(self.convergence_verdict) is not bool
        ):
            raise TypeError("convergence_verdict must be a bool")
        _validate_evidence(self.convergence_evidence)
        if self.convergence_evidence_error is not None:
            _require_clean_text(
                self.convergence_evidence_error,
                "convergence_evidence_error",
                allow_newlines=True,
            )


def _read_attr(owner: Any, name: str, what: str) -> Any:
    # A hostile property must fail as a clean TypeError, not leak a raw
    # RuntimeError into a frontend refresh or the runner thread.
    try:
        return getattr(owner, name, None)
    except Exception:  # noqa: BLE001 - hostile property is invalid input
        raise TypeError(f"{what} must be readable") from None


def _require_callback(value: Any, what: str) -> Any:
    if value is not None and not callable(value):
        raise TypeError(f"{what} must be callable")
    return value


class RunCenterModel:
    """Presentation state for output, metrics and run controls.

    The controller remains the sole owner of process execution. This model only
    subscribes to its existing callbacks and keeps a bounded output transcript.
    """

    def __init__(
        self, controller: ExecutionController, *, max_output_lines: int = 2000
    ) -> None:
        if (
            type(max_output_lines) is not int
            or max_output_lines < 0
            or max_output_lines > _MAX_OUTPUT_LINES
        ):
            raise ValueError("max_output_lines must be a non-negative integer")
        if controller is None:
            raise TypeError("controller must be an execution controller")
        # Read and validate everything before attaching, so a junk
        # controller cannot leave a half-attached model behind.
        latest_metrics = _validate_metrics(
            _read_attr(controller, "latest_metrics", "controller latest_metrics")
        )
        previous = {
            name: _require_callback(
                _read_attr(controller, name, f"controller {name}"), name
            )
            for name in _CALLBACK_NAMES
        }
        self.controller = controller
        self.max_output_lines = max_output_lines
        self.output: list[str] = []
        self._latest_metrics = latest_metrics
        self.on_change: Callable[[RunCenterState], None] | None = None
        self.on_probe_sample: Callable[[ProbeStreamSample], None] | None = None
        self._previous_output = previous["on_output"]
        self._previous_metrics = previous["on_metrics"]
        self._previous_probe_sample = previous["on_probe_sample"]
        self._previous_complete = previous["on_complete"]
        self._closed = False
        # Keep the exact bound-method objects attached to the
        # controller: each attribute access creates a new bound
        # method, so identity checks in close()/rollback need these.
        self._callbacks = {name: getattr(self, f"_{name}") for name in _CALLBACK_NAMES}
        attached: list[str] = []
        try:
            for name in _CALLBACK_NAMES:
                setattr(controller, name, self._callbacks[name])
                attached.append(name)
        except Exception:  # noqa: BLE001 - hostile setter, rolled back below
            for name in attached:
                try:
                    if (
                        _read_attr(controller, name, f"controller {name}")
                        is self._callbacks[name]
                    ):
                        setattr(controller, name, previous[name])
                except Exception:  # noqa: BLE001, S110 - best-effort rollback
                    pass
            raise TypeError("controller callbacks must be assignable") from None

    @property
    def state(self) -> RunCenterState:
        session = _read_attr(self.controller, "session", "controller session")
        if session is None:
            raise TypeError("controller session must be readable")
        if type(self.output) is not list or len(self.output) > _MAX_OUTPUT_LINES:
            raise TypeError("output must be a bounded list of lines")
        evidence_error = _read_attr(
            self.controller,
            "convergence_evidence_error",
            "controller convergence_evidence_error",
        )
        if isinstance(evidence_error, str):
            # Judge the stored text, like execution does for output
            # lines: a hostile subclass must not raise from validation.
            evidence_error = str.__str__(evidence_error)
        return RunCenterState(
            _read_attr(session, "state", "session state"),
            _read_attr(session, "iteration", "session iteration"),
            _read_attr(session, "time", "session time"),
            self._latest_metrics,
            tuple(self.output),
            _read_attr(self.controller, "error", "controller error"),
            _read_attr(
                self.controller, "convergence_verdict", "controller convergence_verdict"
            ),
            _read_attr(
                self.controller,
                "convergence_evidence",
                "controller convergence_evidence",
            ),
            evidence_error,
        )

    def clear(self) -> RunCenterState:
        if type(self.output) is not list:
            raise TypeError("output must be a bounded list of lines")
        self.output.clear()
        self._changed()
        return self.state

    def close(self) -> None:
        """Detach without taking ownership of the controller callbacks.

        Only restore a callback that still points at this model: a stale or
        repeated close must not clobber a newer model attached to the same
        controller in the meantime. Restoring also skips over models that
        were already closed, so a closed model never receives callbacks
        again through the chain.
        """
        self._closed = True
        failed = False
        for name in _CALLBACK_NAMES:
            ours = self._callbacks[name]
            previous = getattr(self, f"_previous_{name.removeprefix('on_')}")
            try:
                # Identity, not equality: a replaced callback with a
                # hostile __eq__ must not abort detaching the rest.
                if _read_attr(self.controller, name, f"controller {name}") is ours:
                    setattr(
                        self.controller, name, self._resolve_previous(name, previous)
                    )
            except Exception:  # noqa: BLE001 - keep detaching the rest
                failed = True
        if failed:
            raise TypeError("controller callbacks must be assignable")

    @staticmethod
    def _resolve_previous(name: str, callback):
        while True:
            try:
                owner = getattr(callback, "__self__", None)
            except Exception:  # noqa: BLE001 - unreadable owner, keep as-is
                return callback
            if not (isinstance(owner, RunCenterModel) and owner._closed is True):
                return callback
            callback = getattr(owner, f"_previous_{name.removeprefix('on_')}")

    def _forward(self, name: str, *args: Any) -> None:
        previous = self._resolve_previous(
            name, getattr(self, f"_previous_{name.removeprefix('on_')}")
        )
        if previous is not None:
            _require_callback(previous, name)(*args)

    def _on_output(self, line: str, is_stderr: bool) -> None:
        if not isinstance(line, str):
            raise TypeError("output line must be text")
        # Judge and forward the stored text: a hostile subclass must
        # not raise raw from formatting or hide its real content.
        line = str.__str__(line)
        if type(is_stderr) is not bool:
            raise TypeError("is_stderr must be a bool")
        if self._closed is True:
            self._forward("on_output", line, is_stderr)
            return
        if type(self.output) is not list or (
            type(self.max_output_lines) is not int
            or not 0 <= self.max_output_lines <= _MAX_OUTPUT_LINES
        ):
            raise TypeError("output must be a bounded list of lines")
        # Sanitize and bound the stored line instead of rejecting it:
        # a bidi/control character would spoof the panel log, and a
        # huge line would flood every frontend, but raising here
        # would drop the rest of the solver's output stream.
        prefix = "STDERR | " if is_stderr else ""
        budget = _MAX_LINE_CHARS - len(prefix)
        stored = "".join(
            "\ufffd" if _is_unclean(char) else char for char in line[:budget]
        )
        if len(line) > budget:
            stored = stored[: budget - 1] + "…"
        self.output.append(prefix + stored)
        if len(self.output) > self.max_output_lines:
            del self.output[: len(self.output) - self.max_output_lines]
        self._forward("on_output", line, is_stderr)
        self._changed()

    def _on_metrics(self, metrics: SolverMetrics) -> None:
        if type(metrics) is not SolverMetrics:
            raise TypeError("metrics must be a SolverMetrics")
        metrics.__post_init__()
        if self._closed is not True:
            self._latest_metrics = metrics
        self._forward("on_metrics", metrics)
        if self._closed is not True:
            self._changed()

    def _on_probe_sample(self, sample: ProbeStreamSample) -> None:
        if type(sample) is not ProbeStreamSample:
            raise TypeError("probe sample must be a ProbeStreamSample")
        sample.__post_init__()
        self._forward("on_probe_sample", sample)
        if self._closed is not True and self.on_probe_sample is not None:
            _require_callback(self.on_probe_sample, "on_probe_sample")(sample)

    def _on_complete(self, result: ProcessResult) -> None:
        if type(result) is not ProcessResult:
            raise TypeError("process result must be a ProcessResult")
        result.__post_init__()
        self._forward("on_complete", result)
        if self._closed is not True:
            self._changed()

    def _changed(self) -> None:
        if self.on_change is not None:
            _require_callback(self.on_change, "on_change")(self.state)
