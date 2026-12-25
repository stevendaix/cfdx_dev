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
    if isinstance(value, bool) or not isinstance(value, int):
        raise TypeError(f"{name} must be an integer")
    if value < 1 or value > 2**31 - 1:
        raise ValueError(f"{name} must be a positive count")
    return value


@dataclass(frozen=True)
class SlurmConfig:
    partition: str | None = None
    nodes: int = 1
    tasks: int = 1
    time_limit: str | None = None

    def __post_init__(self) -> None:
        _validate_count(self.nodes, "nodes")
        _validate_count(self.tasks, "tasks")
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


def slurm_command(command: Sequence[str], config: SlurmConfig) -> tuple[str, ...]:
    """Build an sbatch command without submitting it."""
    if not isinstance(config, SlurmConfig):
        raise TypeError("config must be a SlurmConfig")
    # Revalidate in case a frozen instance was mutated behind the dataclass.
    SlurmConfig(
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
        str(config.nodes),
        "--ntasks",
        str(config.tasks),
    ]
    if config.partition:
        result += ["--partition", config.partition]
    if config.time_limit:
        result += ["--time", config.time_limit]
    # --wrap takes a shell command line: quote each argument so spaces or
    # shell metacharacters in an argument stay part of that argument
    # instead of splitting it or injecting extra shell commands.
    result += ["--wrap", shlex.join(checked)]
    return tuple(result)
