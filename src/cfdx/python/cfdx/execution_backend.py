"""Execution backend contracts for local and scheduler-based runs."""

from __future__ import annotations

import re
import shlex
from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Protocol

from .runner import SolverRunner, validate_command, validate_timeout


class ExecutionBackend(Protocol):
    def start(self) -> None: ...
    def stop(self, timeout: float = 5.0) -> None: ...


class LocalExecutionBackend:
    def __init__(self, command: Sequence[str], cwd: Path | None = None) -> None:
        self.runner = SolverRunner(command, cwd)

    def start(self) -> None:
        self.runner.start()

    def stop(self, timeout: float = 5.0) -> None:
        self.runner.stop(validate_timeout(timeout))


_PARTITION = re.compile(r"[A-Za-z0-9_][A-Za-z0-9_.\-]*(,[A-Za-z0-9_][A-Za-z0-9_.\-]*)*")
# Slurm --time forms: minutes, minutes:seconds, hours:minutes:seconds,
# days-hours[:minutes[:seconds]], plus the unlimited keywords.
_TIME_LIMIT = re.compile(
    r"(UNLIMITED|INFINITE|\d{1,9}(:\d{1,2}(:\d{1,2})?|-\d{1,2}(:\d{1,2}(:\d{1,2})?)?)?)"
)


def _valid_time_limit(value: str) -> bool:
    """Reject zero durations and minute/second fields of 60 or more."""
    if value in {"UNLIMITED", "INFINITE"}:
        return True
    days, _, rest = value.partition("-")
    fields = (rest or days).split(":")
    numbers = [int(field) for field in fields]
    if rest:
        numbers.insert(0, int(days))
    if not any(numbers):
        return False
    # Trailing fields are minutes/seconds in every colon form; a lone
    # minutes count may exceed 59.
    return all(number < 60 for number in numbers[1:]) if len(fields) > 1 else True


def _validate_count(value: int, name: str) -> int:
    """Exact positive count; hostile subclasses must not reach the argv.

    ``str()`` on an int subclass with a hostile ``__str__`` would inject
    an extra sbatch option as the ``--nodes``/``--ntasks`` value, so the
    ``__index__`` result itself must be an exact int (same contract as
    ``validated_mpi_ranks``).
    """
    if isinstance(value, bool):
        raise TypeError(f"{name} must be an integer")
    try:
        number = value.__index__()
    except Exception:  # noqa: BLE001 - a hostile __index__ is invalid input
        raise TypeError(f"{name} must be an integer") from None
    if type(number) is not int:
        raise TypeError(f"{name} must be an integer")
    if number < 1 or number > 2**31 - 1:
        raise ValueError(f"{name} must be a positive count")
    return number


@dataclass(frozen=True)
class SlurmConfig:
    partition: str | None = None
    nodes: int = 1
    tasks: int = 1
    time_limit: str | None = None

    def __post_init__(self) -> None:
        # Normalize to exact int/str so a hostile subclass cannot change
        # its rendering between validation and the sbatch argv.
        object.__setattr__(self, "nodes", _validate_count(self.nodes, "nodes"))
        object.__setattr__(self, "tasks", _validate_count(self.tasks, "tasks"))
        if self.partition is not None and (
            not isinstance(self.partition, str)
            or len(self.partition) > 255
            or _PARTITION.fullmatch(self.partition) is None
        ):
            raise ValueError("partition must be a Slurm partition name")
        if self.time_limit is not None and (
            not isinstance(self.time_limit, str)
            or _TIME_LIMIT.fullmatch(self.time_limit) is None
            or not _valid_time_limit(self.time_limit)
        ):
            raise ValueError(
                "time_limit must be a Slurm duration "
                "(minutes, HH:MM:SS, D-HH:MM:SS, or UNLIMITED)"
            )
        if self.partition is not None:
            object.__setattr__(self, "partition", str.__str__(self.partition))
        if self.time_limit is not None:
            object.__setattr__(self, "time_limit", str.__str__(self.time_limit))


def slurm_command(command: Sequence[str], config: SlurmConfig) -> tuple[str, ...]:
    """Build an sbatch command without submitting it."""
    if not isinstance(config, SlurmConfig):
        raise TypeError("config must be a SlurmConfig")
    # Revalidate in case a frozen instance was mutated behind the dataclass,
    # and build the argv from the normalized copy, not the raw fields.
    checked_config = SlurmConfig(
        partition=config.partition,
        nodes=config.nodes,
        tasks=config.tasks,
        time_limit=config.time_limit,
    )
    checked = validate_command(command)
    result = [
        "sbatch",
        "--wait",
        "--nodes",
        str(checked_config.nodes),
        "--ntasks",
        str(checked_config.tasks),
    ]
    if checked_config.partition:
        result += ["--partition", checked_config.partition]
    if checked_config.time_limit:
        result += ["--time", checked_config.time_limit]
    # --wrap takes a shell command line: quote each argument so spaces or
    # shell metacharacters in an argument stay part of that argument
    # instead of splitting it or injecting extra shell commands. Plain
    # str copies first: shlex.quote calls replace(), which a hostile str
    # subclass could override to break out of the quoting.
    result += ["--wrap", shlex.join(str.__str__(item) for item in checked)]
    return tuple(result)
