"""Execution controller connecting the session, runner and progress parser."""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path
from threading import Lock

from .boundary_setup import validate_boundary_definition
from .convergence_evidence import (
    ConvergenceEvidence,
    EvidenceError,
    baseline_signatures,
    load_run_evidence,
)
from .metrics import SolverMetrics, SolverMetricsParser
from .monitors import MonitorSample, MonitorSeries
from .probe_stream import ProbeStreamSample, parse_probe_stream_line
from .runner import (
    ProcessResult,
    SolverRunner,
    validate_command,
    validate_path,
    validate_restart_option,
    validate_timeout,
)
from .session import CFDXSession, SimulationState


@dataclass(frozen=True)
class ExecutionError:
    returncode: int
    command: tuple[str, ...]

    def __post_init__(self) -> None:
        if isinstance(self.returncode, bool) or not isinstance(self.returncode, int):
            raise TypeError("returncode must be an integer")
        # Store the exact int, like ProcessResult: a hostile subclass
        # would otherwise raise raw on the first consumer comparison.
        object.__setattr__(self, "returncode", int.__int__(self.returncode))
        object.__setattr__(self, "command", validate_command(self.command))


class ExecutionController:
    """Drive solver execution without blocking the caller."""

    def __init__(self, session: CFDXSession, runner: SolverRunner) -> None:
        if not isinstance(session, CFDXSession):
            raise TypeError("session must be a CFDXSession")
        if not isinstance(runner, SolverRunner):
            raise TypeError("runner must be a SolverRunner")
        self.session = session
        self.runner = runner
        self.parser = SolverMetricsParser()
        self.latest_metrics: SolverMetrics | None = None
        self.monitor_series = MonitorSeries("solver", [])
        self.error: ExecutionError | None = None
        self.convergence_verdict: bool | None = None
        self.convergence_evidence: ConvergenceEvidence | None = None
        self.convergence_evidence_error: str | None = None
        self._run_output_dir: Path | None = None
        self._run_evidence_baseline: dict = {}
        self.on_output: Callable[[str, bool], None] | None = None
        self.on_metrics: Callable[[SolverMetrics], None] | None = None
        self.on_probe_sample: Callable[[ProbeStreamSample], None] | None = None
        self.on_complete: Callable[[ProcessResult], None] | None = None
        self.latest_probe_samples: dict[str, ProbeStreamSample] = {}
        self.probe_stream_error: str | None = None
        self._stop_requested = False
        self._monitor_lock = Lock()

    def _require_session_runner(self) -> None:
        # The public session/runner may have been mutated after
        # construction; every entry point rejects that cleanly instead
        # of leaking AttributeError or half-applying a transition.
        if not isinstance(self.session, CFDXSession):
            raise TypeError("session must be a CFDXSession")
        if not isinstance(self.runner, SolverRunner):
            raise TypeError("runner must be a SolverRunner")

    def _require_callback(self, name: str) -> Callable | None:
        callback = getattr(self, name)
        if callback is not None and not callable(callback):
            raise TypeError(f"{name} must be callable or None")
        return callback

    def _require_probe_samples(self) -> dict[str, ProbeStreamSample]:
        if not isinstance(self.latest_probe_samples, dict):
            raise TypeError("latest_probe_samples must be a mapping")
        return self.latest_probe_samples

    def _prepare_run_evidence(self) -> Path | None:
        """Resolve the actual configured output folder before subprocess launch.

        The CLI may specify --output-dir even when the case model does not.
        Do not guess a directory from the current working directory.
        """
        candidate = self.session.case.execution.output_dir
        directory: Path | None = None
        if candidate is not None:
            # Judge the stored path, not str(candidate): a hostile
            # __str__/__fspath__ must not leak raw or hide a blank path.
            try:
                directory = validate_path(candidate, "output_dir")
            except (TypeError, ValueError):
                raise ValueError(
                    "case execution output_dir must be a non-blank path"
                ) from None
        if directory is None:
            # Revalidate: a mutated command must not be scanned (or later
            # exec'd) as something other than an argument tuple.
            command = validate_command(self.runner.command)
            for index, arg in enumerate(command):
                if arg == "--":
                    # Past the option terminator the solver sees
                    # positional arguments, not options.
                    break
                if arg == "--output-dir":
                    if index + 1 >= len(command) or command[index + 1].startswith("-"):
                        raise ValueError("--output-dir requires a directory value")
                    candidate = command[index + 1]
                elif arg.startswith("--output-dir="):
                    candidate = arg.split("=", 1)[1]
                    if not candidate.strip():
                        raise ValueError("--output-dir requires a directory value")
            directory = Path(candidate) if candidate else None
        if (
            directory is not None
            and not directory.is_absolute()
            and self.runner.cwd is not None
        ):
            directory = validate_path(self.runner.cwd, "cwd") / directory
        # Snapshot the baseline before publishing the directory: a
        # rejected output dir must not become the run's evidence root.
        baseline = baseline_signatures(directory)
        self._run_output_dir = directory
        self._run_evidence_baseline = baseline
        self.convergence_evidence = None
        self.convergence_evidence_error = None
        return directory

    def _assert_native_boundary_ready(self) -> None:
        """Block unrepresentable staged fields even when Run bypasses Validate.

        The editable Python case and C++ CaseSetup JSON are distinct formats.
        This check prevents known loss of multiple fields on direct Run/Restart;
        it does not claim that a native bridge exists for legacy boundaries.
        """
        boundaries = self.session.case.boundaries
        if not isinstance(boundaries, dict):
            raise TypeError("case boundaries must be a mapping")
        # Snapshot through the dict C slots: a subclass whose items()
        # lies must not hide an unrepresentable boundary from the check,
        # and the name in the message is the stored text, not a repr()
        # a hostile subclass can make raise.
        try:
            snapshot = [
                (name, dict.__getitem__(boundaries, name))
                for name in dict.__iter__(boundaries)
            ]
        except Exception:  # noqa: BLE001 - hostile key hash/eq
            raise TypeError("case boundaries must be a mapping") from None
        for name, boundary in snapshot:
            label = (
                str.__str__(name)
                if isinstance(name, str)
                else f"<{type(name).__name__}>"
            )
            try:
                validate_boundary_definition(boundary)
            except (ValueError, KeyError, TypeError) as exc:
                raise ValueError(
                    f"boundary {label!r} cannot be sent to the native solver: {exc}"
                ) from exc

    def _assert_launchable(self, restart_option: str | None = None) -> None:
        # The public session/runner may have been mutated after
        # construction; reject cleanly instead of AttributeError deep
        # in the launch path.
        self._require_session_runner()
        # A mutated samples mapping would otherwise raise only after
        # session.run(), leaving the session RUNNING with no solver.
        self._require_probe_samples()
        # A terminal/active state cannot launch: reject before evidence
        # preparation clears the previous run's state (session.run()
        # would raise only after that clearing).
        state = self.session.state
        if type(state) is not SimulationState or state not in {
            SimulationState.CREATED,
            SimulationState.READY,
            SimulationState.PAUSED,
            SimulationState.STOPPED,
        }:
            label = (
                state.value if type(state) is SimulationState else type(state).__name__
            )
            raise RuntimeError(f"cannot run from state {label}")
        for name in ("on_output", "on_metrics", "on_probe_sample", "on_complete"):
            self._require_callback(name)
        # Validate the launch configuration before the session moves or
        # any previous run state is cleared: the runner's public command
        # and cwd may have been mutated after construction, and a bad
        # restart option is a configuration error, not a failed run.
        validate_command(self.runner.command)
        if self.runner.cwd is not None:
            validate_path(self.runner.cwd, "cwd")
        validate_restart_option(restart_option)
        if self.runner.running:
            # Do not move the session to FAILED for a process that is
            # still running under this runner.
            raise RuntimeError("solver is already running")

    def restart(self, dat_path: str | Path) -> None:
        """Restart through the runner using the case-configured checkpoint option."""
        try:
            # Judge the stored path (validate_path), then absolutize:
            # the file is checked in the caller's cwd but the solver
            # runs in runner.cwd, so a relative name would be
            # reinterpreted there and open a different file.
            path = validate_path(dat_path, "dat_path").absolute()
        except (TypeError, ValueError):
            raise TypeError("dat_path must be a non-blank path") from None
        if not path.is_file():
            raise FileNotFoundError(path)
        if not isinstance(self.session, CFDXSession):
            raise TypeError("session must be a CFDXSession")
        if self.session.state is SimulationState.RUNNING or (
            self.session.state is SimulationState.PAUSED
        ):
            raise RuntimeError("cannot restart an active session")
        restart_option = self.session.case.execution.restart_option
        if restart_option is None:
            raise ValueError(
                "A DAT restart is loaded but no solver restart option is configured"
            )
        self._assert_launchable(restart_option)
        self._assert_native_boundary_ready()
        output_dir = self._prepare_run_evidence()
        self.session.run()
        self.error = None
        self.convergence_verdict = None
        self.latest_metrics = None
        self.latest_probe_samples.clear()
        self.probe_stream_error = None
        with self._monitor_lock:
            self.monitor_series = MonitorSeries("solver", [])
        self._stop_requested = False
        try:
            self.runner.start(
                self._output,
                self._complete,
                restart_path=path,
                restart_option=restart_option,
                output_dir=output_dir,
            )
        except (OSError, RuntimeError, TypeError, ValueError):
            self.session.state = SimulationState.FAILED
            raise

    def start(self) -> None:
        self._assert_launchable()
        self._assert_native_boundary_ready()
        output_dir = self._prepare_run_evidence()
        self.session.run()
        self.error = None
        self.convergence_verdict = None
        self.latest_metrics = None
        self.latest_probe_samples.clear()
        self.probe_stream_error = None
        with self._monitor_lock:
            self.monitor_series = MonitorSeries("solver", [])
        self._stop_requested = False
        try:
            self.runner.start(
                self._output,
                self._complete,
                output_dir=output_dir,
            )
        except (OSError, RuntimeError, TypeError, ValueError):
            self.session.state = SimulationState.FAILED
            raise

    def _output(self, line: str, is_stderr: bool) -> None:
        if not isinstance(line, str):
            raise TypeError("output line must be text")
        # Judge and forward the stored text: the metrics parser
        # requires exact str, and a hostile subclass must not raise
        # raw from __eq__/startswith or hide a probe record.
        line = str.__str__(line)
        if not isinstance(is_stderr, bool):
            raise TypeError("is_stderr must be a bool")
        is_probe_stream_line = not is_stderr and (
            line == "CFDX_PROBE_SAMPLE_V1" or line.startswith("CFDX_PROBE_SAMPLE_V1\t")
        )
        stream_warning: str | None = None
        if is_probe_stream_line:
            samples = self._require_probe_samples()
            try:
                sample = parse_probe_stream_line(line)
                assert sample is not None
                # Through the dict C slots: a subclass whose get()
                # lies must not hide the previous sample.
                previous = (
                    dict.__getitem__(samples, sample.name)
                    if dict.__contains__(samples, sample.name)
                    else None
                )
                if previous is not None and (
                    sample.iteration <= previous.iteration
                    or sample.time < previous.time
                ):
                    raise ValueError(f"probe {sample.name!r} samples are not monotonic")
            except ValueError as exc:
                self.probe_stream_error = str(exc)
                stream_warning = f"Probe stream warning: {exc}"
            else:
                dict.__setitem__(samples, sample.name, sample)
                self.probe_stream_error = None
                on_probe_sample = self._require_callback("on_probe_sample")
                if on_probe_sample is not None:
                    on_probe_sample(sample)

        metrics = self.parser.parse(line)
        if metrics is not None:
            self.latest_metrics = metrics
            if metrics.iteration is not None:
                self.session.iteration = metrics.iteration
            if metrics.time is not None:
                self.session.time = metrics.time
            if (
                metrics.iteration is not None
                or metrics.time is not None
                or metrics.cfl is not None
                or metrics.residuals
            ):
                with self._monitor_lock:
                    iteration = (
                        metrics.iteration
                        if metrics.iteration is not None
                        else (
                            self.monitor_series.samples[-1].iteration
                            if self.monitor_series.samples
                            else 0
                        )
                    )
                    time_value = (
                        metrics.time
                        if metrics.time is not None
                        else (
                            self.monitor_series.samples[-1].time
                            if self.monitor_series.samples
                            else 0.0
                        )
                    )
                    values = {name: value for name, value in metrics.residuals}
                    if metrics.cfl is not None:
                        values["CFL"] = metrics.cfl
                    self.monitor_series.upsert(
                        MonitorSample(iteration, time_value, values)
                    )
            on_metrics = self._require_callback("on_metrics")
            if on_metrics is not None:
                on_metrics(metrics)
        on_output = self._require_callback("on_output")
        if on_output is not None and stream_warning:
            on_output(stream_warning, True)
        if on_output is not None and not is_probe_stream_line:
            on_output(line, is_stderr)

    def _complete(self, result: ProcessResult) -> None:
        """Never equate clean process exit with scientific convergence.

        Exit code 1 means nonconvergence only when the native execution JSON
        proves it. Otherwise unknown nonzero returns are execution errors.
        """
        self.convergence_evidence = None
        self.convergence_verdict = None
        self.convergence_evidence_error = None
        try:
            if not isinstance(result, ProcessResult):
                raise TypeError("result must be a ProcessResult")
            result = ProcessResult(
                result.returncode, result.command, output_dir=result.output_dir
            )
        except (TypeError, ValueError) as exc:
            self.convergence_evidence_error = f"invalid process result: {exc}"
            self.session.state = SimulationState.FAILED
            on_complete = self._require_callback("on_complete")
            if on_complete is not None:
                on_complete(result)
            return
        if self._stop_requested:
            self.session.state = SimulationState.STOPPED
        elif result.returncode in (0, 1) and result.output_dir is not None:
            try:
                certificate = load_run_evidence(
                    result.output_dir,
                    process_exit_code=result.returncode,
                    baseline=self._run_evidence_baseline,
                )
            except (EvidenceError, OSError, ValueError) as exc:
                self.convergence_evidence_error = str(exc)
            else:
                self.convergence_evidence = certificate
                self.convergence_verdict = certificate.overall_converged

            if self.convergence_verdict is True:
                self.session.state = SimulationState.CONVERGED
            elif self.convergence_verdict is False:
                self.session.state = SimulationState.STOPPED
            elif result.returncode == 0:
                # Legacy or invalid artifact: no certified convergence.
                self.session.state = SimulationState.STOPPED
            else:
                self.error = ExecutionError(result.returncode, result.command)
                self.session.state = SimulationState.FAILED
        elif result.returncode == 0:
            self.convergence_evidence_error = "no output directory attached to this run"
            self.session.state = SimulationState.STOPPED
        else:
            self.error = ExecutionError(result.returncode, result.command)
            self.session.state = SimulationState.FAILED
        on_complete = self._require_callback("on_complete")
        if on_complete is not None:
            on_complete(result)

    def pause(self) -> None:
        self._require_session_runner()
        if self.session.state is not SimulationState.RUNNING:
            raise RuntimeError("pause requires a running session")
        self.runner.pause()
        self.session.pause()

    def resume(self) -> None:
        self._require_session_runner()
        if self.session.state is not SimulationState.PAUSED:
            raise RuntimeError("resume requires a paused session")
        self.runner.resume()
        self.session.run()

    def stop(self, timeout: float = 5.0) -> None:
        # Validate first: an invalid timeout must not leave
        # _stop_requested set, or a later natural completion would be
        # misreported as a user stop.
        timeout = validate_timeout(timeout)
        # Same reason: a mutated runner must not leave _stop_requested
        # armed behind a raw AttributeError.
        self._require_session_runner()
        if self.session.state not in {SimulationState.RUNNING, SimulationState.PAUSED}:
            return
        self._stop_requested = True
        self.runner.stop(timeout)
        self.session.stop()
