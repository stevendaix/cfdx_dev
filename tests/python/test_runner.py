from __future__ import annotations

import sys
import threading
import time

import pytest
from cfdx.runner import SolverRunner


def test_runner_streams_stdout_and_stderr() -> None:
    command = [
        sys.executable,
        "-u",
        "-c",
        "import sys; print('out', flush=True); print('err', file=sys.stderr, flush=True)",
    ]
    output: list[tuple[str, bool]] = []
    completed = []
    # `running` tracks the child process, not completion of the monitor callback.
    completion_event = threading.Event()

    def on_complete(result) -> None:
        completed.append(result)
        completion_event.set()

    runner = SolverRunner(command)
    runner.start(
        on_output=lambda line, is_stderr: output.append((line, is_stderr)),
        on_complete=on_complete,
    )
    assert completion_event.wait(timeout=5.0), (
        "runner did not report process completion"
    )

    assert sorted(output) == [("err", True), ("out", False)]
    assert len(completed) == 1
    assert completed[0].returncode == 0


def test_runner_rejects_empty_command() -> None:
    with pytest.raises(ValueError):
        SolverRunner([])


def test_runner_rejects_concurrent_start() -> None:
    command = [sys.executable, "-u", "-c", "import time; time.sleep(30)"]
    runner = SolverRunner(command)
    runner.start()
    try:
        with pytest.raises(RuntimeError):
            runner.start()
    finally:
        runner.stop()


def test_runner_stop_terminates_process() -> None:
    command = [sys.executable, "-u", "-c", "import time; time.sleep(30)"]
    runner = SolverRunner(command)
    runner.start()
    deadline = time.monotonic() + 5
    while not runner.running and time.monotonic() < deadline:
        time.sleep(0.01)
    assert runner.running
    runner.stop()
    assert not runner.running


@pytest.mark.skipif(
    __import__("os").name != "posix",
    reason="POSIX process groups provide pause semantics",
)
def test_runner_pause_and_resume() -> None:
    command = [
        sys.executable,
        "-u",
        "-c",
        "import time; [print(i, flush=True) or time.sleep(0.05) for i in range(1000)]",
    ]
    output: list[str] = []
    runner = SolverRunner(command)
    runner.start(on_output=lambda line, is_stderr: output.append(line))
    deadline = time.monotonic() + 5
    while len(output) < 3 and time.monotonic() < deadline:
        time.sleep(0.01)
    assert len(output) >= 3
    runner.pause()
    assert runner.paused
    paused_count = len(output)
    time.sleep(0.2)
    assert len(output) == paused_count
    runner.resume()
    assert not runner.paused
    deadline = time.monotonic() + 5
    while len(output) == paused_count and time.monotonic() < deadline:
        time.sleep(0.01)
    assert len(output) > paused_count
    runner.stop()


def test_runner_rejects_bare_string_command() -> None:
    with pytest.raises(ValueError):
        SolverRunner("echo hi")  # type: ignore[arg-type]


def test_runner_streams_non_utf8_output() -> None:
    command = [
        sys.executable,
        "-u",
        "-c",
        "import sys; sys.stdout.buffer.write(b'caf\\xe9\\n'); sys.stdout.buffer.flush()",
    ]
    output: list[str] = []
    completion_event = threading.Event()
    runner = SolverRunner(command)
    runner.start(
        on_output=lambda line, is_stderr: output.append(line),
        on_complete=lambda result: completion_event.set(),
    )
    assert completion_event.wait(timeout=5.0)
    assert output == ["caf�"]


def test_runner_rejects_coerced_command_items() -> None:
    for bad in [[None], [42], [b"echo"], [""], ["echo", "a\x00b"], {"echo": 1}]:
        with pytest.raises((TypeError, ValueError)):
            SolverRunner(bad)  # type: ignore[arg-type]
    with pytest.raises(TypeError):
        SolverRunner(["echo"], cwd=42)  # type: ignore[arg-type]


def test_runner_start_validates_before_launching() -> None:
    runner = SolverRunner([sys.executable, "-c", "pass"])
    with pytest.raises(TypeError):
        runner.start(on_output="not-callable")  # type: ignore[arg-type]
    with pytest.raises(ValueError):
        runner.start(restart_path=42, restart_option="")  # type: ignore[arg-type]
    assert not runner.running


@pytest.mark.filterwarnings("ignore::pytest.PytestUnhandledThreadExceptionWarning")
def test_runner_output_callback_failure_does_not_deadlock() -> None:
    command = [
        sys.executable,
        "-u",
        "-c",
        "for i in range(200000): print('x' * 80, flush=True)",
    ]
    completed = []
    completion_event = threading.Event()

    def boom(line, is_stderr) -> None:
        raise RuntimeError("callback boom")

    def on_complete(result) -> None:
        completed.append(result)
        completion_event.set()

    runner = SolverRunner(command)
    runner.start(on_output=boom, on_complete=on_complete)
    assert completion_event.wait(timeout=10.0)
    assert completed[0].returncode == 0
    # The monitor then surfaces the callback error on its own thread.
    assert runner._thread is not None
    runner._thread.join(timeout=5.0)


@pytest.mark.skipif(
    __import__("os").name != "posix",
    reason="POSIX process groups provide descendant stop semantics",
)
def test_runner_stop_kills_descendants_holding_pipes_after_leader_exit() -> None:
    # The leader exits but a descendant inherits stdout and keeps the
    # pipe open: completion is (correctly) still pending, so stop()
    # must signal the remaining process group instead of returning
    # just because the leader is gone. The descendant ignores SIGTERM
    # to also cover the SIGKILL escalation.
    child = (
        "import signal, time; "
        "signal.signal(signal.SIGTERM, signal.SIG_IGN); "
        "print('child ready', flush=True); time.sleep(30)"
    )
    command = [
        sys.executable,
        "-u",
        "-c",
        (
            "import subprocess, sys; "
            f"subprocess.Popen([sys.executable, '-u', '-c', {child!r}]); "
            "print('leader done', flush=True)"
        ),
    ]
    output: list[str] = []
    completion_event = threading.Event()
    runner = SolverRunner(command)
    runner.start(
        on_output=lambda line, is_stderr: output.append(line),
        on_complete=lambda result: completion_event.set(),
    )
    deadline = time.monotonic() + 5
    while "child ready" not in output and time.monotonic() < deadline:
        time.sleep(0.01)
    assert "child ready" in output
    deadline = time.monotonic() + 5
    while runner.running and time.monotonic() < deadline:
        time.sleep(0.01)
    assert not runner.running
    assert not completion_event.is_set()
    runner.stop(timeout=1.0)
    assert completion_event.wait(timeout=5.0), (
        "stop() did not unblock completion held by a descendant"
    )
    assert runner._thread is not None
    runner._thread.join(timeout=5.0)
    assert not runner._thread.is_alive()


def test_runner_stop_validates_timeout_before_signalling() -> None:
    runner = SolverRunner([sys.executable, "-c", "import time; time.sleep(30)"])
    runner.start()
    try:
        for bad in [float("nan"), float("inf"), -1, True, "5", 10**400]:
            with pytest.raises((TypeError, ValueError)):
                runner.stop(timeout=bad)  # type: ignore[arg-type]
            assert runner.running
    finally:
        runner.stop(timeout=2.0)
    assert not runner.running
    with pytest.raises(ValueError):
        runner.stop(timeout=float("nan"))
