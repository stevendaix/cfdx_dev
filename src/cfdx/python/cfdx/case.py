from __future__ import annotations

import copy
import os
import subprocess
import unicodedata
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


def _exact_text(value: object) -> str | None:
    """Exact ``str`` copy of a string, read through the C slot.

    A subclass may carry hostile ``strip``/``__iter__``/``encode``/
    ``__hash__`` hooks; the stored text is what counts, so legitimate
    subclasses keep their content and hostile hooks never run (same
    boundary rule as validation/setup_model).
    """
    if not isinstance(value, str):
        return None
    return str.__str__(value)


def _is_clean_text(value: object) -> bool:
    """Non-blank text free of control/format characters and surrogates."""
    exact = _exact_text(value)
    if exact is None or not exact.strip():
        return False
    return not any(
        unicodedata.category(char) in {"Cc", "Cf", "Cs"} or char in {"\u2028", "\u2029"}
        for char in exact
    )


def _is_argv_text(value: object) -> bool:
    """Clean non-blank text usable as one argv token.

    Same clean-text rule as validation: a solver/path token carrying a
    control or bidi/format character is rejected here instead of
    reaching the solver argv.
    """
    return _is_clean_text(value)


def _snapshot_mapping(value: object) -> dict[Any, Any] | None:
    """Exact dict copy of a dict, read through the C slots.

    String keys are normalized to exact ``str`` so later lookups never
    run subclass hooks; a hostile key hash/eq is a clean rejection.
    """
    if not isinstance(value, dict):
        return None
    try:
        snapshot: dict[Any, Any] = {}
        for key in dict.__iter__(value):
            exact_key = _exact_text(key)
            snapshot[exact_key if exact_key is not None else key] = dict.__getitem__(
                value, key
            )
        return snapshot
    except Exception:  # noqa: BLE001 - hostile key hash/eq
        return None


def _deepcopy_exact(value: Any, memo: dict[int, Any] | None = None) -> Any:
    """Deep copy of JSON-like sections without running subclass hooks.

    ``copy.deepcopy`` on a dict/list subclass runs its ``__deepcopy__``/
    ``items`` hooks; containers are snapshotted through the C slots
    instead (string keys normalized, cycles preserved). Non-container
    values keep the historical deepcopy behavior.
    """
    if memo is None:
        memo = {}
    if isinstance(value, dict):
        if id(value) in memo:
            return memo[id(value)]
        snapshot = _snapshot_mapping(value)
        if snapshot is None:
            raise ValueError("case section must be a mapping")
        result: dict[Any, Any] = {}
        memo[id(value)] = result
        for key, item in snapshot.items():
            result[key] = _deepcopy_exact(item, memo)
        return result
    if isinstance(value, (list, tuple)):
        if id(value) in memo:
            return memo[id(value)]
        if isinstance(value, list):
            items = [list.__getitem__(value, i) for i in range(list.__len__(value))]
            result_list: list[Any] = []
            memo[id(value)] = result_list
            result_list.extend(_deepcopy_exact(item, memo) for item in items)
            return result_list
        items = [tuple.__getitem__(value, i) for i in range(tuple.__len__(value))]
        result_tuple = tuple(_deepcopy_exact(item, memo) for item in items)
        memo[id(value)] = result_tuple
        return result_tuple
    if isinstance(value, (set, frozenset)):
        try:
            iterator = (
                set.__iter__(value)
                if isinstance(value, set)
                else frozenset.__iter__(value)
            )
            items = list(iterator)
        except Exception:  # noqa: BLE001 - hostile element hash/eq
            raise ValueError("case section must be a mapping") from None
        copied = [_deepcopy_exact(item, memo) for item in items]
        return set(copied) if isinstance(value, set) else frozenset(copied)
    exact = _exact_text(value)
    if exact is not None:
        return exact
    return copy.deepcopy(value, memo)


def _section(case: Case, attribute: str) -> dict[Any, Any]:
    """Live exact-dict section of ``case``, or ValueError.

    An exact dict is mutated in place (callers may hold a reference);
    a dict subclass is replaced by its exact snapshot first, so its
    hooks never run and the stored contents are what gets mutated.
    """
    value = getattr(case, attribute, None)
    if type(value) is dict:
        return value
    snapshot = _snapshot_mapping(value)
    if snapshot is None:
        raise ValueError(f"case {attribute} must be a mapping")
    setattr(case, attribute, snapshot)
    return snapshot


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
        exact_model = _exact_text(model)
        if exact_model is None or not _is_clean_text(exact_model):
            raise ValueError("physics model name must be non-blank text")
        physics = _section(self, "physics")
        if exact_model not in physics:
            physics[exact_model] = {"enabled": True}
            return self
        existing = physics[exact_model]
        if type(existing) is dict:
            # Preserve parameters already configured for the model;
            # replacing the mapping silently discarded them.
            existing["enabled"] = True
            return self
        snapshot = _snapshot_mapping(existing)
        if snapshot is None:
            raise ValueError("physics definition must be a mapping")
        snapshot["enabled"] = True
        physics[exact_model] = snapshot
        return self

    def set_numerics(self, **values: Any) -> Case:
        _section(self, "numerics").update(values)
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
        exact_name = _exact_text(name)
        if exact_name is None or not _is_clean_text(exact_name):
            raise ValueError("boundary name must be non-blank text")
        merged: dict[Any, Any] = {}
        if boundary:
            snapshot = _snapshot_mapping(boundary[0])
            if snapshot is not None:
                merged.update(snapshot)
            elif isinstance(boundary[0], Mapping):
                try:
                    merged.update(dict(boundary[0]))
                except Exception:  # noqa: BLE001 - hostile generic mapping
                    raise TypeError("boundary definition must be a mapping") from None
            else:
                raise TypeError("boundary definition must be a mapping")
        merged.update(values)
        _section(self, "boundaries")[exact_name] = merged
        return self

    def as_dict(self) -> dict[str, Any]:
        # Deep copies of exact snapshots: mutating the returned document
        # (e.g. while preparing a save) must not mutate the live case
        # sections, and subclass hooks never run while reading them.
        sections: dict[str, dict[Any, Any]] = {}
        for attribute in ("physics", "numerics", "boundaries", "materials"):
            snapshot = _snapshot_mapping(getattr(self, attribute, None))
            if snapshot is None:
                raise ValueError(f"case {attribute} must be a mapping")
            sections[attribute] = _deepcopy_exact(snapshot)
        probes = self.probes
        if isinstance(probes, list):
            probe_items = [
                list.__getitem__(probes, i) for i in range(list.__len__(probes))
            ]
        elif isinstance(probes, tuple):
            probe_items = [
                tuple.__getitem__(probes, i) for i in range(tuple.__len__(probes))
            ]
        else:
            raise ValueError("case probes must be a list")  # noqa: TRY004
        execution = self.execution

        def _text(attribute: str) -> str | None:
            value = getattr(execution, attribute, None)
            exact = _exact_text(value)
            return exact if exact is not None else value

        return {
            "name": _exact_text(self.name) if isinstance(self.name, str) else self.name,
            "physics": sections["physics"],
            "numerics": sections["numerics"],
            "boundaries": sections["boundaries"],
            "materials": sections["materials"],
            "probes": [probe.to_dict() for probe in probe_items],
            "execution": {
                "policy": _text("policy"),
                "solver": _text("solver"),
                "mesh": _text("mesh"),
                "output_dir": _text("output_dir"),
                "mpi_ranks": getattr(execution, "mpi_ranks", None),
                "deterministic": getattr(execution, "deterministic", None),
                "restart_option": _text("restart_option"),
            },
        }

    def run(self, case_file: Path, extra_args: list[str] | None = None) -> int:
        execution = self.execution
        solver = _exact_text(getattr(execution, "solver", None))
        # A non-text solver keeps the historical distinction below:
        # only None/blank is "must be set", the rest "must be a
        # non-blank string".
        if (solver is None and getattr(execution, "solver", None) is None) or (
            solver is not None and not solver.strip()
        ):
            raise ValueError("execution.solver must be set before run()")
        if solver is None or not _is_argv_text(solver):
            raise ValueError("execution.solver must be a non-blank string")
        if isinstance(case_file, bytes) or not isinstance(
            case_file, (str, os.PathLike)
        ):
            raise ValueError("case_file must be a path")  # noqa: TRY004
        try:
            raw_path = os.fspath(case_file)
        except Exception:  # noqa: BLE001 - hostile __fspath__
            raise ValueError("case_file must be a path") from None
        case_path = _exact_text(raw_path)
        if case_path is None or not _is_argv_text(case_path):
            raise ValueError("case_file must be a non-blank path")
        if extra_args is None:
            extra: list[str] = []
        elif isinstance(extra_args, (list, tuple)):
            # Snapshot through the C slots: a hostile list/tuple subclass
            # must not leak, and a bare string (rejected below) was
            # extended character by character into the solver argv
            # ("--fast" -> "-", "-", "f", ...).
            if isinstance(extra_args, list):
                items = [
                    list.__getitem__(extra_args, i)
                    for i in range(list.__len__(extra_args))
                ]
            else:
                items = [
                    tuple.__getitem__(extra_args, i)
                    for i in range(tuple.__len__(extra_args))
                ]
            extra = []
            for arg in items:
                exact_arg = _exact_text(arg)
                if exact_arg is None or not (
                    exact_arg == "" or _is_argv_text(exact_arg)
                ):
                    raise ValueError("extra_args must be a list of strings")
                extra.append(exact_arg)
        else:
            raise ValueError("extra_args must be a list of strings")
        mpi_ranks = validated_mpi_ranks(execution)

        from .native_solver_preflight import (
            is_native_production_solver,
            native_production_command,
        )

        if is_native_production_solver(solver):
            numerics = _snapshot_mapping(self.numerics)
            if numerics is None:
                raise ValueError("case numerics must be a mapping")
            output_dir = _exact_text(getattr(execution, "output_dir", None))
            if getattr(execution, "output_dir", None) is not None and (
                output_dir is None or not _is_argv_text(output_dir)
            ):
                raise ValueError("execution.output_dir must be non-blank text or None")
            command = native_production_command(
                solver,
                Path(case_path),
                output_dir=output_dir or Path(case_path).parent / "results",
                max_iterations=numerics.get("max_iterations", 500),
            )
        else:
            command = [solver, case_path]
        command.extend(extra)
        if mpi_ranks > 1:
            command = ["mpiexec", "-n", str(mpi_ranks), *command]
        return subprocess.call(command)
