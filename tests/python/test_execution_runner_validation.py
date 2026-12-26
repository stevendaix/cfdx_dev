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
    for bad in ["foo", "--restart=now", "-", "--re start"]:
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
