"""Non-blocking local solver runner for CFDX orchestration."""

from __future__ import annotations

import math
import os
import signal
import subprocess
import threading
import unicodedata
from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass
from pathlib import Path

# A stop grace period beyond a year cannot be honoured by the underlying
# wait primitives (they overflow on huge timeouts) and is never a real
# shutdown budget, so reject it up front instead of after signalling.
_MAX_TIMEOUT_SECONDS = 31_536_000.0


def validate_command(command: Sequence[str]) -> tuple[str, ...]:
    """Return *command* as a tuple of argument strings, or raise.

    A bare string/bytes value would otherwise be split into characters,
    a mapping would silently contribute only its keys, and non-string
    items used to be coerced (``None`` became the argument ``"None"``).
    """
    if isinstance(command, (str, bytes, bytearray, Mapping, set, frozenset)):
        raise ValueError(  # noqa: TRY004 - same contract as an empty sequence
            "command must be a non-empty sequence of arguments"
        )
    try:
        raw_items = tuple(command)
    except Exception:  # noqa: BLE001 - a hostile __iter__ is invalid input
        raise ValueError("command must be a non-empty sequence of arguments") from None
    if not raw_items:
        raise ValueError("command must be a non-empty sequence of arguments")
    # Judge and return exact str copies: __contains__/__bool__/__len__ on
    # a hostile subclass can hide a NUL byte or an empty executable from
    # the checks while exec receives the stored text.
    items: list[str] = []
    for item in raw_items:
        if not isinstance(item, str):
            raise TypeError("command arguments must be strings")
        exact = str.__str__(item)
        if "\x00" in exact:
            raise ValueError("command arguments must not contain NUL bytes")
        try:
            os.fsencode(exact)
        except UnicodeEncodeError:
            raise ValueError("command arguments must be encodable for exec") from None
        items.append(exact)
    if not items[0]:
        raise ValueError("command executable must not be empty")
    return tuple(items)


def validate_timeout(timeout: float) -> float:
    """Return *timeout* as a finite, non-negative number of seconds."""
    if isinstance(timeout, bool) or not isinstance(timeout, (int, float)):
        raise TypeError("timeout must be a number of seconds")
    try:
        # Exact slot: a hostile __float__ must not raise raw or make a
        # negative/NaN stored value look like a valid timeout.
        value = (
            float.__float__(timeout)
            if isinstance(timeout, float)
            else int.__float__(timeout)
        )
    except OverflowError:
        raise ValueError("timeout is too large") from None
    if not math.isfinite(value) or value < 0.0 or value > _MAX_TIMEOUT_SECONDS:
        raise ValueError("timeout must be finite and non-negative")
    return value


def validate_path(value: Path | str | os.PathLike[str], name: str) -> Path:
    label = str.__str__(name) if isinstance(name, str) else "path"
    if isinstance(value, (bytes, bytearray)) or not isinstance(
        value, (str, os.PathLike)
    ):
        raise TypeError(f"{label} must be a path")
    if isinstance(value, str):
        raw: object = value
    else:
        try:
            raw = os.fspath(value)
        except Exception:  # noqa: BLE001 - a hostile __fspath__ is invalid input
            raise TypeError(f"{label} must be a path") from None
    if not isinstance(raw, str):
        raise TypeError(f"{label} must be a path")
    # Judge the stored text: strip/__contains__ on a hostile subclass can
    # raise raw or hide a blank/NUL path. Path("") is Path("."), so check
    # the raw text first: an empty cwd or output_dir must not silently
    # become the current directory.
    exact = str.__str__(raw)
    if not exact.strip():
        raise ValueError(f"{label} must not be empty or blank")
    path = Path(exact)
    if not str(path).strip() or "\x00" in str(path):
        raise ValueError(f"{label} must not be empty or contain NUL bytes")
    try:
        os.fsencode(str(path))
    except UnicodeEncodeError:
        raise ValueError(f"{label} must be encodable for exec") from None
    return path


# Backwards-compatible private alias.
_validate_path = validate_path


def validate_restart_option(restart_option: str | None) -> str | None:
    """Return *restart_option* if it is a single option token, or raise.

    ``"foo"`` would become a positional argument and ``"--x=y"`` would
    leave the restart path as a stray positional; the path is always
    appended as the following argument. ``"--"`` is the conventional
    end-of-options marker, so it would likewise demote the path to a
    positional instead of naming the restart option.
    """
    if restart_option is None:
        return None
    if not isinstance(restart_option, str):
        raise ValueError(  # noqa: TRY004 - same contract as a bad token
            "restart_option must be a single option token"
        )
    # Judge and return the stored text: len/startswith/__contains__/
    # __iter__ on a hostile subclass can report a valid token while exec
    # receives "x", "--x=y z" or a NUL byte.
    exact = str.__str__(restart_option)
    if (
        len(exact) < 2
        or exact == "--"
        or not exact.startswith("-")
        or "=" in exact
        or any(
            char.isspace()
            or unicodedata.category(char) in {"Cc", "Cf", "Cs", "Zl", "Zp"}
            for char in exact
        )
    ):
        raise ValueError("restart_option must be a single option token")
    return exact


@dataclass(frozen=True)
class ProcessResult:
    returncode: int
    command: tuple[str, ...]
    output_dir: Path | None = None

    def __post_init__(self) -> None:
        if isinstance(self.returncode, bool) or not isinstance(self.returncode, int):
            raise TypeError("returncode must be an integer")
        # Store the exact int: a hostile subclass would otherwise raise
        # raw on the first comparison or hash by a consumer.
        object.__setattr__(self, "returncode", int.__int__(self.returncode))
        object.__setattr__(self, "command", validate_command(self.command))
        if self.output_dir is not None:
            object.__setattr__(
                self, "output_dir", validate_path(self.output_dir, "output_dir")
            )


OutputCallback = Callable[[str, bool], None]
CompletionCallback = Callable[[ProcessResult], None]


class SolverRunner:
    """Own a local solver subprocess without blocking the application thread.

    stdout and stderr are consumed independently. On POSIX systems the solver
    is placed in its own process group so pause/resume/stop also apply to MPI
    children. Windows exposes the lifecycle contract but reports pause/resume
    as unsupported until a native process-suspension backend is added.
    """

    def __init__(self, command: Sequence[str], cwd: Path | None = None) -> None:
        self.command = validate_command(command)
        self.cwd = None if cwd is None else validate_path(cwd, "cwd")
        self._process: subprocess.Popen[str] | None = None
        self._thread: threading.Thread | None = None
        self._readers: list[threading.Thread] = []
        self._lock = threading.Lock()
        self._paused = False

    @property
    def running(self) -> bool:
        process = self._process
        return process is not None and process.poll() is None

    @property
    def paused(self) -> bool:
        return self._paused and self.running

    @property
    def supports_pause(self) -> bool:
        return os.name == "posix"

    def start(
        self,
        on_output: OutputCallback | None = None,
        on_complete: CompletionCallback | None = None,
        restart_path: Path | None = None,
        restart_option: str | None = "--restart",
        output_dir: Path | None = None,
    ) -> None:
        # Validate everything before launching: a bad callback or restart
        # argument must not leave a solver running without its consumer.
        for name, callback in (
            ("on_output", on_output),
            ("on_complete", on_complete),
        ):
            if callback is not None and not callable(callback):
                raise TypeError(f"{name} must be callable or None")
        if restart_path is not None and restart_option is None:
            raise ValueError("restart_option must be configured for a restart")
        restart_option = validate_restart_option(restart_option)
        checked_output_dir = (
            None if output_dir is None else validate_path(output_dir, "output_dir")
        )
        # Revalidate in case the public attributes were mutated after
        # construction (a bare string command would otherwise be exec'd
        # as a program name).
        self.command = validate_command(self.command)
        self.cwd = None if self.cwd is None else validate_path(self.cwd, "cwd")
        command = self.command
        if restart_path is not None:
            assert restart_option is not None
            checked_restart = validate_path(restart_path, "restart_path")
            if not checked_restart.is_file():
                raise FileNotFoundError(checked_restart)
            command = command + (restart_option, str(checked_restart))
        with self._lock:
            if self.running:
                raise RuntimeError("solver is already running")
            if (
                self._thread is not None
                and self._thread.is_alive()
                and threading.current_thread() is not self._thread
            ):
                # The previous process exited but its monitor is still
                # draining output / delivering completion; starting now
                # would interleave two runs' callbacks and lifecycle.
                # (Restarting from the completion callback itself is safe:
                # the readers have already been joined by then.)
                raise RuntimeError("previous solver run has not finished")
            kwargs = {}
            if os.name == "posix":
                kwargs["start_new_session"] = True
            process = subprocess.Popen(
                command,
                cwd=self.cwd,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                text=True,
                # Solver output is not guaranteed UTF-8; a strict decode
                # error would kill the reader thread and lose the line.
                errors="replace",
                bufsize=1,
                **kwargs,
            )
            self._process = process
            self._paused = False
            self._readers = []

            callback_errors: list[Exception] = []

            def consume(stream, is_stderr: bool) -> None:
                deliver = on_output
                try:
                    for line in iter(stream.readline, ""):
                        if deliver is not None:
                            try:
                                deliver(line.rstrip("\r\n"), is_stderr)
                            except Exception as exc:  # noqa: BLE001 - consumer error, surfaced later
                                # A failing consumer must not kill the
                                # reader: the pipe would fill, the solver
                                # would block on write, and completion
                                # would never be delivered. Keep draining,
                                # drop further delivery on this stream, and
                                # surface the error from the monitor thread
                                # once the run has completed.
                                callback_errors.append(exc)
                                deliver = None
                finally:
                    stream.close()

            def monitor() -> None:
                assert process.stdout is not None
                assert process.stderr is not None
                readers = [
                    threading.Thread(
                        target=consume,
                        args=(process.stdout, False),
                        name="cfdx-solver-stdout",
                        daemon=True,
                    ),
                    threading.Thread(
                        target=consume,
                        args=(process.stderr, True),
                        name="cfdx-solver-stderr",
                        daemon=True,
                    ),
                ]
                self._readers = readers
                for reader in readers:
                    reader.start()
                returncode = process.wait()
                for reader in readers:
                    reader.join()
                if on_complete:
                    on_complete(
                        ProcessResult(
                            returncode, command, output_dir=checked_output_dir
                        )
                    )
                if callback_errors:
                    raise callback_errors[0]

            self._thread = threading.Thread(
                target=monitor, name="cfdx-solver-monitor", daemon=True
            )
            self._thread.start()

    def _send_group_signal(self, sig: int) -> bool:
        """Signal the process group; False if it already exited."""
        process = self._process
        if process is None or process.poll() is not None:
            raise RuntimeError("solver is not running")
        if os.name != "posix":
            raise NotImplementedError("pause/resume is not supported on Windows")
        try:
            os.killpg(process.pid, sig)
        except ProcessLookupError:
            # Exited between the poll above and the signal.
            return False
        return True

    def pause(self) -> None:
        if not self.supports_pause:
            raise NotImplementedError("pause/resume is not supported on Windows")
        if not self.paused and self._send_group_signal(signal.SIGSTOP):
            self._paused = True

    def resume(self) -> None:
        if not self.supports_pause:
            raise NotImplementedError("pause/resume is not supported on Windows")
        if not self._paused:
            return
        if not self.running:
            # Died while paused: nothing to continue, clear the stale flag.
            self._paused = False
            return
        self._send_group_signal(signal.SIGCONT)
        self._paused = False

    def stop(self, timeout: float = 5.0) -> None:
        # Validate before signalling: an invalid timeout used to raise
        # after SIGTERM was already sent, leaving the run half-stopped.
        timeout = validate_timeout(timeout)
        process = self._process
        if process is None:
            self._paused = False
            return
        if process.poll() is not None:
            # The leader exited, but descendants (e.g. MPI children) may
            # still hold the output pipes open, keeping the monitor
            # blocked in the reader joins and completion undelivered.
            # Stop must still reach the remaining process group instead
            # of returning just because the leader is gone; without
            # this, no later start() can proceed either.
            thread = self._thread
            current = threading.current_thread()
            if thread is None or not thread.is_alive() or thread is current:
                self._paused = False
                return
            if os.name == "posix":
                try:
                    os.killpg(process.pid, signal.SIGTERM)
                    if self._paused:
                        # A stopped process cannot act on SIGTERM until
                        # continued.
                        os.killpg(process.pid, signal.SIGCONT)
                except ProcessLookupError:
                    pass
            self._paused = False
            if current in self._readers:
                # Called from an output callback: the monitor joins the
                # reader threads, so joining it here would deadlock.
                # The signal above lets the pipes reach EOF.
                return
            thread.join(timeout=timeout)
            if thread.is_alive() and os.name == "posix":
                try:
                    os.killpg(process.pid, signal.SIGKILL)
                except ProcessLookupError:
                    pass
                thread.join(timeout=timeout)
            return
        if os.name == "posix":
            try:
                os.killpg(process.pid, signal.SIGTERM)
                if self._paused:
                    # A stopped process cannot act on SIGTERM until continued.
                    os.killpg(process.pid, signal.SIGCONT)
            except ProcessLookupError:
                pass
        else:
            process.terminate()
        try:
            process.wait(timeout=timeout)
        except subprocess.TimeoutExpired:
            if os.name == "posix":
                try:
                    os.killpg(process.pid, signal.SIGKILL)
                except ProcessLookupError:
                    pass
            else:
                process.kill()
            process.wait()
        self._paused = False
        thread = self._thread
        current = threading.current_thread()
        if (
            thread is not None
            and thread is not current
            # Called from an output callback: the monitor joins the reader
            # threads, so joining it here would deadlock until timeout.
            and current not in self._readers
        ):
            thread.join(timeout=timeout)
