from __future__ import annotations

import copy
import os
import subprocess
from collections.abc import Mapping
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

from .probe import Probe


@dataclass
class ExecutionConfig:
    policy: str = "AUTO"
    solver: str | None = None
    mesh: str | None = None
    output_dir: str | None = None
    mpi_ranks: int = 1
    deterministic: bool = True
    restart_option: str | None = "--restart"


def _is_argv_text(value: object) -> bool:
    """Non-blank text usable as one argv token (no NUL/surrogate)."""
    if not isinstance(value, str) or not value.strip() or "\x00" in value:
        return False
    try:
        value.encode("utf-8")
    except UnicodeEncodeError:
        return False
    return True


def validated_mpi_ranks(execution: object) -> int:
    """Exact positive rank count for the mpiexec argv, or ValueError.

    Every command builder (Case.run, Application, GUI) must go through
    this: consuming ``execution.mpi_ranks`` raw let a float/hostile
    ``__index__`` reach ``mpiexec -n 3.5``/``-n True``, silently ran
    serial for 0/negative/bool, and crashed on str/None.
    """
    ranks = getattr(execution, "mpi_ranks", None)
    value: int | None = None
    if not isinstance(ranks, bool):
        try:
            value = ranks.__index__()
        except Exception:  # noqa: BLE001 - a hostile __index__ is invalid input
            value = None
    # The __index__ result itself must be an exact int.
    if type(value) is not int or value < 1:
        raise ValueError("execution.mpi_ranks must be a positive integer")
    return value


@dataclass
class Case:
    """Python-side case orchestration; numerical kernels remain in C++."""

    name: str = "untitled"
    physics: dict[str, Any] = field(default_factory=dict)
    numerics: dict[str, Any] = field(default_factory=dict)
    boundaries: dict[str, Any] = field(default_factory=dict)
    materials: dict[str, Any] = field(default_factory=dict)
    execution: ExecutionConfig = field(default_factory=ExecutionConfig)
    probes: list[Probe] = field(default_factory=list)

    def enable(self, model: str) -> Case:
        if not isinstance(model, str) or not model.strip():
            raise ValueError("physics model name must be non-blank text")
        if not isinstance(self.physics, dict):
            raise ValueError("case physics must be a mapping")  # noqa: TRY004
        existing = self.physics.get(model)
        if existing is None and model not in self.physics:
            self.physics[model] = {"enabled": True}
        elif isinstance(existing, dict):
            # Preserve parameters already configured for the model;
            # replacing the mapping silently discarded them.
            existing["enabled"] = True
        else:
            raise ValueError(f"physics definition for {model!r} must be a mapping")
        return self

    def set_numerics(self, **values: Any) -> Case:
        self.numerics.update(values)
        return self

    def set_boundary(
        self, name: str, *boundary: Mapping[Any, Any], **values: Any
    ) -> Case:
        """Store a boundary definition, from kwargs and/or one mapping.

        The positional mapping form carries keys ``**`` unpacking cannot:
        a stored patch may hold metadata under ``name`` (which would
        collide with this method's own argument) or a non-text key, and
        the boundary editors preserve such metadata losslessly. Passing
        the definition as ``set_boundary(name, **definition)`` therefore
        raised ``TypeError`` before anything was written. Keyword values
        override mapping entries; the stored dict is a fresh copy.
        """
        if len(boundary) > 1:
            raise TypeError("set_boundary takes at most one boundary mapping")
        merged: dict[Any, Any] = {}
        if boundary:
            if not isinstance(boundary[0], Mapping):
                raise TypeError("boundary definition must be a mapping")
            merged.update(boundary[0])
        merged.update(values)
        self.boundaries[name] = merged
        return self

    def as_dict(self) -> dict[str, Any]:
        # Deep copies: mutating the returned document (e.g. while
        # preparing a save) must not mutate the live case sections.
        return {
            "name": self.name,
            "physics": copy.deepcopy(self.physics),
            "numerics": copy.deepcopy(self.numerics),
            "boundaries": copy.deepcopy(self.boundaries),
            "materials": copy.deepcopy(self.materials),
            "probes": [probe.to_dict() for probe in self.probes],
            "execution": {
                "policy": self.execution.policy,
                "solver": self.execution.solver,
                "mesh": self.execution.mesh,
                "output_dir": self.execution.output_dir,
                "mpi_ranks": self.execution.mpi_ranks,
                "deterministic": self.execution.deterministic,
                "restart_option": self.execution.restart_option,
            },
        }

    def run(self, case_file: Path, extra_args: list[str] | None = None) -> int:
        execution = self.execution
        solver = getattr(execution, "solver", None)
        if solver is None or (isinstance(solver, str) and not solver.strip()):
            raise ValueError("execution.solver must be set before run()")
        if not _is_argv_text(solver):
            raise ValueError("execution.solver must be a non-blank string")
        if isinstance(case_file, bytes) or not isinstance(
            case_file, (str, os.PathLike)
        ):
            raise ValueError("case_file must be a path")  # noqa: TRY004
        case_path = os.fspath(case_file)
        if not _is_argv_text(case_path):
            raise ValueError("case_file must be a non-blank path")
        if extra_args is None:
            extra: list[str] = []
        elif isinstance(extra_args, (list, tuple)) and all(
            _is_argv_text(arg) or arg == "" for arg in extra_args
        ):
            # A bare string here was extended character by character
            # into the solver argv ("--fast" -> "-", "-", "f", ...).
            extra = list(extra_args)
        else:
            raise ValueError("extra_args must be a list of strings")
        mpi_ranks = validated_mpi_ranks(execution)

        from .native_solver_preflight import (
            is_native_production_solver,
            native_production_command,
        )

        if is_native_production_solver(solver):
            if not isinstance(self.numerics, dict):
                raise ValueError("case numerics must be a mapping")
            command = native_production_command(
                solver,
                Path(case_path),
                output_dir=execution.output_dir or Path(case_path).parent / "results",
                max_iterations=self.numerics.get("max_iterations", 500),
            )
        else:
            command = [solver, case_path]
        command.extend(extra)
        if mpi_ranks > 1:
            command = ["mpiexec", "-n", str(mpi_ranks), *command]
        return subprocess.call(command)
