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
