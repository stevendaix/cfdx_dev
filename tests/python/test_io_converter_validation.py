"""Strict validation for the canonical io.converter boundary.

The canonical result is what every adapter normalises into: hostile or
corrupt adapter output (subclass hooks, unbounded text/collections, a
gap report at its findings cap) must become bounded findings or clean
validation errors, never raw hook errors, unbounded copies, or a crash
in the very handler recording the failure.
"""

from __future__ import annotations

import json
import os
from pathlib import Path

import numpy as np
import pytest
from cfdx.io.converter import (
    AdapterConverter,
    ConversionResult,
    SolverConverter,
    _copy_gap,
    _load_gap_json,
    _normalize,
    convert,
    detect_solver,
    get_converter,
    register_converter,
)
from cfdx.io.gap_analysis import GapAnalysis
from cfdx.io.interfaces import ConversionResult as AdapterResult
from cfdx.io.schema import CaseSetup, SourceInfo


class _EvilStr(str):
    def strip(self, *args: object) -> str:  # type: ignore[override]
        raise RuntimeError("strip boom")


class _EvilText:
    def __str__(self) -> str:
        raise RuntimeError("str boom")


def test_result_rejects_unknown_and_hostile_assignments() -> None:
    result = ConversionResult()
    with pytest.raises(AttributeError):
        result.bogus = 123  # type: ignore[attr-defined]
    with pytest.raises((TypeError, ValueError)):
        result.fields = [(_EvilStr("p"), np.array([1.0]))]  # type: ignore[list-item]
    with pytest.raises((TypeError, ValueError)):
        result.fields = [("x" * 5000, np.array([1.0]))]
    with pytest.raises((TypeError, ValueError)):
        result.fields = [("a\nb", np.array([1.0]))]
    with pytest.raises((TypeError, ValueError)):
        result.fields = [(f"f{i}", np.array([1.0])) for i in range(100_001)]

    class EvilList(list):
        def __iter__(self):  # type: ignore[override]
            raise RuntimeError("iter boom")

    with pytest.raises((TypeError, ValueError)):
        result.fields = EvilList([("p", np.array([1.0]))])  # type: ignore[assignment]

    class EvilArray:
        def __array__(self, dtype: object = None) -> np.ndarray:
            raise RuntimeError("array boom")

    with pytest.raises((TypeError, ValueError)):
        result.fields = [("p", EvilArray())]  # type: ignore[list-item]
    with pytest.raises((TypeError, ValueError)):
        result.solver_settings = {"k" * 5000: 1}
    with pytest.raises((TypeError, ValueError)):
        result.output_path = "x" * 5000
    with pytest.raises((TypeError, ValueError)):
        result.find_field(_EvilStr("p"))  # type: ignore[arg-type]


def test_result_snapshots_nested_containers() -> None:
    nested = {"a": [1]}
    result = ConversionResult(solver_settings={"x": nested})
    nested["a"].append(2)
    assert result.solver_settings == {"x": {"a": [1]}}

    cells = {"tet": [1, 2]}
    result = ConversionResult(mesh={"points": np.zeros((1, 3)), "cells": cells})
    cells["tet"].append(3)
    assert result.mesh is not None
    assert result.mesh["cells"] == {"tet": [1, 2]}


def test_summary_and_success_fail_closed_on_mutated_state() -> None:
    class EvilLen:
        def __len__(self) -> int:
            raise RuntimeError("len boom")

    result = ConversionResult(
        mesh={
            "points": np.zeros((2, 3)),
            "cells": {"tet": EvilLen(), "hex": [1]},
            "n_cells": 10**100000,
        }
    )
    summary = result.summary()
    json.dumps(summary)
    assert summary["mesh"]["cells"] == 1

    object.__setattr__(result, "gap_analysis", None)
    assert result.success is False
    json.dumps(result.summary())


def test_gap_copy_and_load_are_cap_safe() -> None:
    src = GapAnalysis()
    for _ in range(100_000):
        src.supported("c", "f", "d")
    dst = GapAnalysis()
    dst.supported("a", "b", "c")
    _copy_gap(src, dst)
    assert len(dst.findings) <= 100_000

    long_src = GapAnalysis()
    long_src.supported("c", "f", "d")
    object.__setattr__(long_src.findings[0], "detail", "x" * 100_000)
    _copy_gap(long_src, GapAnalysis())

    evil_src = GapAnalysis()
    evil_src.supported("c", "f", "d")
    object.__setattr__(evil_src.findings[0], "detail", _EvilText())
    _copy_gap(evil_src, GapAnalysis())

    gap = GapAnalysis()
    _load_gap_json(
        json.dumps(
            {
                "findings": [
                    {
                        "severity": "supported",
                        "category": "x" * 5000,
                        "feature": "f",
                        "detail": "x" * 20000,
                    }
                ]
            }
        ),
        gap,
    )
    assert gap.findings

    many = GapAnalysis()
    _load_gap_json(
        json.dumps(
            {
                "findings": [
                    {
                        "severity": "unsupported_blocking",
                        "category": "c",
                        "feature": "f",
                        "detail": "d",
                    }
                ]
                * 100_001
            }
        ),
        many,
    )
    assert len(many.findings) <= 100_000
    assert many.has_blocking()


def test_normalize_contains_mutated_adapter_output() -> None:
    legacy = AdapterResult(source=SourceInfo())
    legacy.scalar_fields.extend([("p", np.array([1.0]))] * 100_002)
    result = _normalize(legacy, Path("x.cas"), "Fluent")
    assert result.field_names == ["p"]
    assert len(result.gap_analysis.findings) <= 100_000

    setup = CaseSetup()
    setup.boundary_conditions.append(object())  # type: ignore[arg-type]
    object.__setattr__(setup.source, "format", _EvilText())
    legacy = AdapterResult(source=SourceInfo(), setup=setup)
    legacy.available_fields.update({f"k{i}": ["x"] * 10 for i in range(50_000)})
    object.__setattr__(legacy, "field_data_source", "x" * 1_000_000)
    result = _normalize(legacy, Path("x.cas"), "Fluent")
    assert result.boundaries == []
    assert result.success is False
    available = result.solver_settings.get("available_fields", {})
    assert sum(len(v) for v in available.values()) <= 100_000
    assert len(result.solver_settings.get("field_data_source", "")) <= 4096


def test_adapter_evil_exception_becomes_finding(tmp_path: Path) -> None:
    class BadAdapter:
        def convert(self, path: str, legacy: AdapterResult) -> None:
            class EvilError(Exception):
                def __str__(self) -> str:
                    raise RuntimeError("str boom")

            raise EvilError()

    class BadConverter(AdapterConverter):
        solver_name = "Bad"
        adapter_class = BadAdapter

    source = tmp_path / "case.cas"
    source.write_text("x", encoding="utf-8")
    result = BadConverter().read(source)
    assert result.success is False


def test_registry_arguments_are_exact_and_bounded() -> None:
    with pytest.raises((TypeError, ValueError)):
        get_converter(_EvilStr("fluent"))  # type: ignore[arg-type]
    with pytest.raises(ValueError) as excinfo:
        get_converter("x" * 1_000_000)
    assert len(str(excinfo.value)) < 1000
    with pytest.raises((TypeError, ValueError)):
        register_converter("y" * 5000, SolverConverter)
    with pytest.raises((TypeError, ValueError)):
        register_converter("a\nb", SolverConverter)


def test_detect_solver_does_not_open_fifo(tmp_path: Path) -> None:
    if not hasattr(os, "mkfifo"):
        pytest.skip("no mkfifo")
    fifo = tmp_path / "case"
    os.mkfifo(fifo)
    assert detect_solver(fifo) is None


def test_convert_refuses_to_overwrite_source(tmp_path: Path) -> None:
    source = tmp_path / "case.su2"
    source.write_text("NDIME= 2\n", encoding="utf-8")
    with pytest.raises(ValueError, match="overwrite"):
        convert(source, output=source)
    assert source.read_text(encoding="utf-8") == "NDIME= 2\n"
