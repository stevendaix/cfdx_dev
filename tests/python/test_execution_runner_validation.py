"""Strict contracts for the execution controller, runner and Slurm backend."""

from __future__ import annotations

import sys
import time
from pathlib import Path

import pytest
from cfdx.execution import ExecutionError
from cfdx.execution_backend import SlurmConfig
from cfdx.runner import ProcessResult

from cfdx import CFDXSession, ExecutionController, SolverRunner


def test_empty_paths_do_not_become_current_directory() -> None:
    for bad in ["", "   "]:
        with pytest.raises(ValueError):
            SolverRunner(["echo"], cwd=bad)
        with pytest.raises(ValueError):
            ProcessResult(0, ("echo",), output_dir=bad)


def test_unencodable_command_argument_rejected_before_launch() -> None:
    with pytest.raises(ValueError):
        SolverRunner(["echo", "\ud800"])


def test_runner_revalidates_mutated_command_and_cwd() -> None:
    runner = SolverRunner([sys.executable, "-c", "pass"])
    runner.command = "echo hi"  # type: ignore[assignment]
    with pytest.raises(ValueError):
        runner.start()
    assert not runner.running
    runner = SolverRunner([sys.executable, "-c", "pass"])
    runner.cwd = 42  # type: ignore[assignment]
    with pytest.raises(TypeError):
        runner.start()
    assert not runner.running


def test_restart_option_must_be_an_option_token(tmp_path: Path) -> None:
    dat = tmp_path / "checkpoint.dat"
    dat.write_text("dat\n", encoding="utf-8")
    for bad in ["foo", "--restart=now", "-", "--", "--re start"]:
        runner = SolverRunner([sys.executable, "-c", "pass"])
        with pytest.raises(ValueError):
            runner.start(restart_path=dat, restart_option=bad)
        assert not runner.running
    runner = SolverRunner([sys.executable, "-c", "pass"])
    with pytest.raises(FileNotFoundError):
        runner.start(restart_path=tmp_path, restart_option="--restart")


@pytest.mark.parametrize(
    "time_limit", ["0", "0:00", "00:00:00", "1:60", "1:99", "1:02:60"]
)
def test_slurm_zero_or_out_of_range_time_limit_rejected(time_limit: str) -> None:
    with pytest.raises(ValueError):
        SlurmConfig(time_limit=time_limit)


@pytest.mark.parametrize("time_limit", ["90", "90:30", "1:59", "2-00:00:00"])
def test_slurm_valid_time_limits_kept(time_limit: str) -> None:
    assert SlurmConfig(time_limit=time_limit).time_limit == time_limit


def test_controller_rejects_wrong_session_or_runner() -> None:
    with pytest.raises(TypeError):
        ExecutionController(None, SolverRunner(["echo"]))  # type: ignore[arg-type]
    with pytest.raises(TypeError):
        ExecutionController(CFDXSession(), None)  # type: ignore[arg-type]
    with pytest.raises(TypeError):
        ExecutionError("x", ("echo",))  # type: ignore[arg-type]


@pytest.mark.parametrize(
    "command",
    [
        [sys.executable, "-c", "pass", "--output-dir="],
        [sys.executable, "-c", "pass", "--output-dir"],
        [sys.executable, "-c", "pass", "--output-dir", "--verbose"],
    ],
)
def test_output_dir_without_value_rejected(command: list[str]) -> None:
    controller = ExecutionController(CFDXSession(), SolverRunner(command))
    with pytest.raises(ValueError):
        controller.start()
    assert controller.session.state.value != "RUNNING"


def test_case_output_dir_must_be_a_non_blank_path() -> None:
    controller = ExecutionController(CFDXSession(), SolverRunner(["echo"]))
    controller.session.case.execution.output_dir = 42  # type: ignore[assignment]
    with pytest.raises(ValueError):
        controller.start()
    controller.session.case.execution.output_dir = "   "
    with pytest.raises(ValueError):
        controller.start()


def test_restart_path_must_be_a_non_blank_path() -> None:
    controller = ExecutionController(CFDXSession(), SolverRunner(["echo"]))
    for bad in [None, 42, ""]:
        with pytest.raises(TypeError):
            controller.restart(bad)  # type: ignore[arg-type]


def test_invalid_stop_timeout_does_not_flag_a_user_stop() -> None:
    controller = ExecutionController(
        CFDXSession(),
        SolverRunner([sys.executable, "-c", "import time; time.sleep(30)"]),
    )
    controller.start()
    deadline = time.monotonic() + 5
    while not controller.runner.running and time.monotonic() < deadline:
        time.sleep(0.01)
    try:
        with pytest.raises(ValueError):
            controller.stop(timeout=float("nan"))
        assert controller.session.state.value == "RUNNING"
        assert controller.runner.running
        assert not controller._stop_requested
    finally:
        controller.stop(timeout=2.0)
    assert controller.session.state.value == "STOPPED"


def test_bad_callback_rejected_before_launch() -> None:
    controller = ExecutionController(
        CFDXSession(), SolverRunner([sys.executable, "-c", "pass"])
    )
    controller.on_output = "not callable"  # type: ignore[assignment]
    with pytest.raises(TypeError):
        controller.start()
    assert not controller.runner.running


def test_controller_rejects_mutated_runner_config_before_launch(
    tmp_path: Path,
) -> None:
    # Launch configuration is validated before the session moves or any
    # previous run state is cleared: a mutated cwd/command must not leave
    # the session RUNNING (or FAILED) with no process behind it.
    for mutate, error in [
        (lambda runner: setattr(runner, "cwd", 42), TypeError),
        (lambda runner: setattr(runner, "cwd", "   "), ValueError),
        (lambda runner: setattr(runner, "command", (123,)), TypeError),
    ]:
        controller = ExecutionController(
            CFDXSession(), SolverRunner([sys.executable, "-c", "pass"])
        )
        # A configured output_dir skips the command scan in evidence
        # preparation, so the mutated command reaches the runner.
        controller.session.case.execution.output_dir = str(tmp_path)
        controller.probe_stream_error = "previous"
        mutate(controller.runner)
        with pytest.raises(error):
            controller.start()
        assert controller.session.state.value == "CREATED"
        assert controller.probe_stream_error == "previous"
        assert not controller.runner.running


def test_controller_rejects_bad_restart_option_before_launch(
    tmp_path: Path,
) -> None:
    dat = tmp_path / "checkpoint.dat"
    dat.write_text("dat\n", encoding="utf-8")
    controller = ExecutionController(
        CFDXSession(), SolverRunner([sys.executable, "-c", "pass"])
    )
    controller.session.case.execution.restart_option = "foo"
    controller.probe_stream_error = "previous"
    with pytest.raises(ValueError):
        controller.restart(dat)
    assert controller.session.state.value == "CREATED"
    assert controller.probe_stream_error == "previous"
    assert not controller.runner.running


def test_complete_with_mutated_result_fails_closed() -> None:
    controller = ExecutionController(CFDXSession(), SolverRunner(["echo"]))
    result = ProcessResult(0, ("echo",))
    object.__setattr__(result, "returncode", True)
    controller._complete(result)
    assert controller.session.state.value == "FAILED"
    assert controller.convergence_verdict is None


class _HostileStr(str):
    def strip(self, *args: object) -> str:
        raise RuntimeError("strip")

    def startswith(self, *args: object) -> bool:
        raise RuntimeError("startswith")


class _LyingStr(str):
    """Reports a valid option token whatever text is actually stored."""

    def __len__(self) -> int:
        return 9

    def startswith(self, *args: object) -> bool:
        return True

    def __contains__(self, item: object) -> bool:
        return False

    def __iter__(self):  # type: ignore[no-untyped-def]
        return iter("--restart")

    def strip(self, *args: object) -> str:
        return "x"


def test_validate_path_judges_stored_text() -> None:
    from cfdx.runner import validate_path

    # A hostile subclass must not leak RuntimeError, and a lying one
    # must not smuggle a blank or NUL path past the checks.
    assert validate_path(_HostileStr("/tmp/x"), "cwd") == Path("/tmp/x")
    for bad in [_LyingStr("   "), _LyingStr("/tmp/a\x00b")]:
        with pytest.raises(ValueError):
            validate_path(bad, "cwd")

    class _RaisingPathLike:
        def __fspath__(self) -> str:
            raise RuntimeError("fspath")

    class _BytesPathLike:
        def __fspath__(self) -> bytes:
            return b"/tmp/x"

    for bad in [_RaisingPathLike(), _BytesPathLike()]:
        with pytest.raises(TypeError):
            validate_path(bad, "cwd")  # type: ignore[arg-type]


def test_validate_restart_option_judges_stored_text() -> None:
    from cfdx.runner import validate_restart_option

    exact = validate_restart_option(_HostileStr("--restart"))
    assert exact == "--restart"
    assert type(exact) is str
    for bad in ["x", "--restart=now", "--re start", "--ok\x00", "--ok\u2028"]:
        with pytest.raises(ValueError):
            validate_restart_option(_LyingStr(bad))


def test_process_result_returncode_stored_exact() -> None:
    class _HostileInt(int):
        def __eq__(self, other: object) -> bool:
            raise RuntimeError("eq")

        __hash__ = None  # type: ignore[assignment]

    result = ProcessResult(_HostileInt(3), ("echo",))
    assert type(result.returncode) is int
    assert result.returncode == 3


def test_execution_error_returncode_stored_exact() -> None:
    class _HostileInt(int):
        def __eq__(self, other: object) -> bool:
            raise RuntimeError("eq")

        __hash__ = None  # type: ignore[assignment]

    error = ExecutionError(_HostileInt(3), ("echo",))
    assert type(error.returncode) is int
    assert error.returncode == 3


def test_falsy_callable_callbacks_are_still_called() -> None:
    class _FalsyCallable:
        def __init__(self) -> None:
            self.calls: list[tuple] = []

        def __bool__(self) -> bool:
            return False

        def __call__(self, *args: object) -> None:
            self.calls.append(args)

    controller = ExecutionController(
        CFDXSession(), SolverRunner([sys.executable, "-c", "pass"])
    )
    on_output, on_metrics, on_probe, on_complete = (_FalsyCallable() for _ in range(4))
    controller.on_output = on_output  # type: ignore[assignment]
    controller.on_metrics = on_metrics  # type: ignore[assignment]
    controller.on_probe_sample = on_probe  # type: ignore[assignment]
    controller.on_complete = on_complete  # type: ignore[assignment]
    controller._output("Iteration 1 Time = 0.1", False)
    controller._output(
        "CFDX_PROBE_SAMPLE_V1\t70726f6265\tp\tPa\t1\t0.0\t101325.0", False
    )
    controller._complete(ProcessResult(0, ("echo",)))
    assert len(on_output.calls) == 1
    assert len(on_metrics.calls) == 1
    assert len(on_probe.calls) == 1
    assert len(on_complete.calls) == 1


def test_output_line_judged_by_stored_text() -> None:
    class _HostileLine(str):
        def __eq__(self, other: object) -> bool:
            raise RuntimeError("eq")

        def startswith(self, *args: object) -> bool:  # type: ignore[override]
            raise RuntimeError("startswith")

        __hash__ = None  # type: ignore[assignment]

    controller = ExecutionController(
        CFDXSession(), SolverRunner([sys.executable, "-c", "pass"])
    )
    output: list[tuple[str, bool]] = []
    controller.on_output = lambda line, is_stderr: output.append((line, is_stderr))
    controller._output(_HostileLine("Iteration 4 Time = 0.25"), False)
    assert controller.session.iteration == 4
    assert output == [("Iteration 4 Time = 0.25", False)]
    assert type(output[0][0]) is str


def test_case_output_dir_and_restart_path_judge_stored_values(
    tmp_path: Path,
) -> None:
    import os

    class _RaisingStr(str):
        def __str__(self) -> str:
            raise RuntimeError("str")

    class _RaisingPathLike(os.PathLike):  # type: ignore[type-arg]
        def __fspath__(self) -> str:
            raise RuntimeError("fspath")

    class _BytesPathLike(os.PathLike):  # type: ignore[type-arg]
        def __fspath__(self) -> bytes:
            return b"/tmp/x"

    controller = ExecutionController(CFDXSession(), SolverRunner(["echo"]))
    # A legitimate str subclass keeps its stored content.
    controller.session.case.execution.output_dir = _RaisingStr(str(tmp_path))  # type: ignore[assignment]
    assert controller._prepare_run_evidence() == tmp_path
    for bad in [_RaisingPathLike(), _BytesPathLike()]:
        controller.session.case.execution.output_dir = bad  # type: ignore[assignment]
        with pytest.raises(ValueError):
            controller._prepare_run_evidence()
        with pytest.raises(TypeError):
            controller.restart(bad)  # type: ignore[arg-type]


def test_restart_relative_dat_path_resolves_before_runner_cwd(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # The DAT file is checked in the caller's cwd; the solver runs in
    # runner.cwd, so it must receive that same file, not a relative
    # name reinterpreted under the runner's cwd.
    script = tmp_path / "solver.py"
    script.write_text(
        "import os, sys\n"
        "assert os.path.samefile(sys.argv[2], os.environ['EXPECTED_DAT']), sys.argv\n",
        encoding="utf-8",
    )
    dat = tmp_path / "checkpoint.dat"
    dat.write_text("CFDX DAT restart\n", encoding="utf-8")
    elsewhere = tmp_path / "elsewhere"
    elsewhere.mkdir()
    monkeypatch.chdir(tmp_path)
    monkeypatch.setenv("EXPECTED_DAT", str(dat))
    controller = ExecutionController(
        CFDXSession(), SolverRunner([sys.executable, str(script)], cwd=elsewhere)
    )
    controller.restart("checkpoint.dat")
    assert controller.runner._thread is not None
    controller.runner._thread.join(timeout=5)
    assert controller.session.state.value == "STOPPED"
    assert controller.error is None


def test_boundary_check_snapshots_stored_mapping() -> None:
    class _LyingDict(dict):  # type: ignore[type-arg]
        def items(self):  # type: ignore[no-untyped-def]
            return []

    class _HostileName(str):
        def __repr__(self) -> str:
            raise RuntimeError("repr")

    controller = ExecutionController(CFDXSession(), SolverRunner(["echo"]))
    controller.session.case.boundaries = _LyingDict(
        {_HostileName("wall"): {"type": "bogus"}}
    )
    with pytest.raises(ValueError, match="wall"):
        controller._assert_native_boundary_ready()


def test_start_from_terminal_state_preserves_previous_run_state() -> None:
    from cfdx.session import SimulationState

    for state in (SimulationState.FAILED, SimulationState.CONVERGED):
        controller = ExecutionController(
            CFDXSession(), SolverRunner([sys.executable, "-c", "pass"])
        )
        controller.session.state = state
        controller.convergence_evidence_error = "previous"
        with pytest.raises(RuntimeError):
            controller.start()
        assert controller.session.state is state
        assert controller.convergence_evidence_error == "previous"
        assert not controller.runner.running


def test_mutated_session_or_runner_rejected_before_launch() -> None:
    controller = ExecutionController(CFDXSession(), SolverRunner(["echo"]))
    controller.runner = None  # type: ignore[assignment]
    with pytest.raises(TypeError):
        controller.start()
    controller = ExecutionController(CFDXSession(), SolverRunner(["echo"]))
    controller.session = None  # type: ignore[assignment]
    with pytest.raises(TypeError):
        controller.start()


def test_mutated_probe_samples_rejected_before_session_moves() -> None:
    controller = ExecutionController(
        CFDXSession(), SolverRunner([sys.executable, "-c", "pass"])
    )
    controller.latest_probe_samples = 42  # type: ignore[assignment]
    with pytest.raises(TypeError, match="latest_probe_samples"):
        controller.start()
    # The session must not be left RUNNING with no solver behind it.
    assert controller.session.state.value == "CREATED"
    assert not controller.runner.running


def test_mutated_probe_samples_rejected_on_output() -> None:
    controller = ExecutionController(
        CFDXSession(), SolverRunner([sys.executable, "-c", "pass"])
    )
    controller.latest_probe_samples = []  # type: ignore[assignment]
    with pytest.raises(TypeError, match="latest_probe_samples"):
        controller._output(
            "CFDX_PROBE_SAMPLE_V1\t70726f6265\tp\tPa\t1\t0.0\t101325.0", False
        )


def test_stop_with_mutated_runner_does_not_arm_stop_flag() -> None:
    from cfdx.session import SimulationState

    controller = ExecutionController(
        CFDXSession(), SolverRunner([sys.executable, "-c", "pass"])
    )
    controller.session.state = SimulationState.RUNNING
    controller.runner = object()  # type: ignore[assignment]
    with pytest.raises(TypeError, match="runner"):
        controller.stop()
    # A later natural completion must not be misreported as a user stop.
    assert controller._stop_requested is False
    assert controller.session.state is SimulationState.RUNNING


def test_pause_resume_with_mutated_session_or_runner_fail_cleanly() -> None:
    from cfdx.session import SimulationState

    controller = ExecutionController(
        CFDXSession(), SolverRunner([sys.executable, "-c", "pass"])
    )
    controller.session = "x"  # type: ignore[assignment]
    with pytest.raises(TypeError, match="session"):
        controller.pause()
    controller = ExecutionController(
        CFDXSession(), SolverRunner([sys.executable, "-c", "pass"])
    )
    controller.session.state = SimulationState.PAUSED
    controller.runner = object()  # type: ignore[assignment]
    with pytest.raises(TypeError, match="runner"):
        controller.resume()
    assert controller.session.state is SimulationState.PAUSED


def test_mutated_callbacks_fail_cleanly_on_output_and_complete() -> None:
    controller = ExecutionController(
        CFDXSession(), SolverRunner([sys.executable, "-c", "pass"])
    )
    controller.on_output = 42  # type: ignore[assignment]
    with pytest.raises(TypeError, match="on_output"):
        controller._output("hello", False)
    controller = ExecutionController(
        CFDXSession(), SolverRunner([sys.executable, "-c", "pass"])
    )
    controller.on_complete = 42  # type: ignore[assignment]
    with pytest.raises(TypeError, match="on_complete"):
        controller._complete(ProcessResult(0, ("echo",)))


def test_output_dir_after_option_terminator_is_not_scanned(tmp_path: Path) -> None:
    # After "--" the solver sees positional arguments, not options: the
    # evidence root must not be taken from there.
    controller = ExecutionController(
        CFDXSession(),
        SolverRunner(
            [sys.executable, "-c", "pass", "--", "--output-dir", str(tmp_path)]
        ),
    )
    assert controller._prepare_run_evidence() is None
    assert controller._run_output_dir is None
