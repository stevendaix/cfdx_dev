"""Headless Run Center state fed by the existing execution controller."""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass

from ..convergence_evidence import ConvergenceEvidence
from ..execution import ExecutionController
from ..metrics import SolverMetrics
from ..probe_stream import ProbeStreamSample
from ..runner import ProcessResult
from ..session import SimulationState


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


class RunCenterModel:
    """Presentation state for output, metrics and run controls.

    The controller remains the sole owner of process execution. This model only
    subscribes to its existing callbacks and keeps a bounded output transcript.
    """

    def __init__(
        self, controller: ExecutionController, *, max_output_lines: int = 2000
    ) -> None:
        if (
            isinstance(max_output_lines, bool)
            or not isinstance(max_output_lines, int)
            or max_output_lines < 0
        ):
            raise ValueError("max_output_lines must be a non-negative integer")
        self.controller = controller
        self.max_output_lines = max_output_lines
        self.output: list[str] = []
        self._latest_metrics = getattr(controller, "latest_metrics", None)
        self.on_change: Callable[[RunCenterState], None] | None = None
        self.on_probe_sample: Callable[[ProbeStreamSample], None] | None = None
        self._previous_output = getattr(controller, "on_output", None)
        self._previous_metrics = getattr(controller, "on_metrics", None)
        self._previous_probe_sample = getattr(controller, "on_probe_sample", None)
        self._previous_complete = getattr(controller, "on_complete", None)
        self._closed = False
        controller.on_output = self._on_output
        controller.on_metrics = self._on_metrics
        controller.on_probe_sample = self._on_probe_sample
        controller.on_complete = self._on_complete

    @property
    def state(self) -> RunCenterState:
        session = self.controller.session
        return RunCenterState(
            session.state,
            session.iteration,
            session.time,
            self._latest_metrics,
            tuple(self.output),
            getattr(self.controller, "error", None),
            getattr(self.controller, "convergence_verdict", None),
            getattr(self.controller, "convergence_evidence", None),
            getattr(self.controller, "convergence_evidence_error", None),
        )

    def clear(self) -> RunCenterState:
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
        for name, ours, previous in (
            ("on_output", self._on_output, self._previous_output),
            ("on_metrics", self._on_metrics, self._previous_metrics),
            ("on_probe_sample", self._on_probe_sample, self._previous_probe_sample),
            ("on_complete", self._on_complete, self._previous_complete),
        ):
            if getattr(self.controller, name, None) == ours:
                setattr(self.controller, name, self._resolve_previous(name, previous))

    @staticmethod
    def _resolve_previous(name: str, callback):
        while isinstance(getattr(callback, "__self__", None), RunCenterModel) and (
            callback.__self__._closed
        ):
            callback = getattr(
                callback.__self__, f"_previous_{name.removeprefix('on_')}"
            )
        return callback

    def _on_output(self, line: str, is_stderr: bool) -> None:
        self.output.append(f"STDERR | {line}" if is_stderr else line)
        if len(self.output) > self.max_output_lines:
            del self.output[: len(self.output) - self.max_output_lines]
        previous = self._resolve_previous("on_output", self._previous_output)
        if previous:
            previous(line, is_stderr)
        self._changed()

    def _on_metrics(self, metrics: SolverMetrics) -> None:
        self._latest_metrics = metrics
        previous = self._resolve_previous("on_metrics", self._previous_metrics)
        if previous:
            previous(metrics)
        self._changed()

    def _on_probe_sample(self, sample: ProbeStreamSample) -> None:
        previous = self._resolve_previous(
            "on_probe_sample", self._previous_probe_sample
        )
        if previous:
            previous(sample)
        if self.on_probe_sample:
            self.on_probe_sample(sample)

    def _on_complete(self, result: ProcessResult) -> None:
        previous = self._resolve_previous("on_complete", self._previous_complete)
        if previous:
            previous(result)
        self._changed()

    def _changed(self) -> None:
        if self.on_change:
            self.on_change(self.state)
