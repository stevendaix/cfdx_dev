"""Confirmed-error regressions for the native OpenFOAM case reader.

The reader used to load dictionary/field files without any byte bound,
silently skip present-but-non-regular dictionaries and fields, accept
unbounded/control text and huge integer tokens (raw Python conversion
errors, giant echoes), let dictionary nesting bypass its depth cap when
a value preceded each nested block, treat an ``internalField`` mentioned
as another entry's value as the field values, coerce wrong-typed path /
time / field-name arguments, and expand a uniform field to an unbounded
``cell_count`` (a bare ``MemoryError``).
"""

from __future__ import annotations

import os

import numpy as np
import pytest
from cfdx.io.openfoam_case_reader import (
    OpenFOAMCaseSummary,
    OpenFOAMFieldSummary,
    inspect_openfoam_case,
    read_openfoam_dictionaries,
    read_openfoam_field,
    read_openfoam_time_fields,
)

from cfdx.io import openfoam_case_reader as reader

_FIELD = """FoamFile { version 2.0; format ascii; class volScalarField; object p; }
dimensions [0 2 -2 0 0 0 0];
internalField uniform 1.5;
boundaryField { inlet { type fixedValue; value uniform 2; } }
"""


def _case(tmp_path, times=("0",)):
    (tmp_path / "system").mkdir(exist_ok=True)
    (tmp_path / "system" / "controlDict").write_text("application simpleFoam;\n")
    for time in times:
        directory = tmp_path / time
        directory.mkdir(exist_ok=True)
        (directory / "p").write_text(_FIELD)
    return tmp_path


class _StrSubclass(str):
    pass


class _IntSubclass(int):
    pass


# --------------------------------------------------------------------------
# Argument types and bounds
# --------------------------------------------------------------------------


@pytest.mark.parametrize(
    "case_path",
    [123, b"/tmp", None, "", "   ", "x" * 5000, "a\nb", "\ud800", _StrSubclass("x")],
)
def test_case_path_exact_bounded_clean(tmp_path, case_path):
    with pytest.raises((TypeError, ValueError)):
        inspect_openfoam_case(case_path)


def test_hostile_pathlike_fails_closed():
    class Hostile(os.PathLike):
        def __fspath__(self):
            raise RuntimeError("boom")

    class WrongType(os.PathLike):
        def __fspath__(self):
            return 123

    with pytest.raises(TypeError):
        inspect_openfoam_case(Hostile())
    with pytest.raises(TypeError):
        inspect_openfoam_case(WrongType())


@pytest.mark.parametrize(
    "time",
    [True, 10**400, "9" * 5000, _StrSubclass("latest"), _IntSubclass(0), object()],
)
def test_time_argument_exact_bounded(tmp_path, time):
    with pytest.raises((TypeError, ValueError)) as excinfo:
        read_openfoam_field(_case(tmp_path), time, "p")
    assert len(str(excinfo.value)) < 500


@pytest.mark.parametrize(
    "field_name", [_StrSubclass("p"), "p\n", "p" * 5000, " ", "\ud800"]
)
def test_field_name_exact_bounded_clean(tmp_path, field_name):
    with pytest.raises(ValueError):
        read_openfoam_field(_case(tmp_path), "0", field_name)


@pytest.mark.parametrize("cell_count", [_IntSubclass(2), 100_000_001, 10**12])
def test_cell_count_bounded_exact(tmp_path, cell_count):
    with pytest.raises((TypeError, ValueError)):
        read_openfoam_time_fields(_case(tmp_path), "0", cell_count=cell_count)


def test_cell_count_numpy_integer_still_accepted(tmp_path):
    fields = read_openfoam_time_fields(_case(tmp_path), "0", cell_count=np.int64(2))
    assert fields["p"]["internal"].tolist() == [1.5, 1.5]


# --------------------------------------------------------------------------
# Bounded regular-file reads, fail-closed presence
# --------------------------------------------------------------------------


def test_dictionary_file_size_bounded(tmp_path, monkeypatch):
    case = _case(tmp_path)
    monkeypatch.setattr(reader, "_MAX_DICTIONARY_FILE_BYTES", 16)
    with pytest.raises(ValueError, match="exceeds"):
        read_openfoam_dictionaries(case)


def test_field_file_size_bounded(tmp_path, monkeypatch):
    case = _case(tmp_path)
    monkeypatch.setattr(reader, "_MAX_FIELD_FILE_BYTES", 16)
    with pytest.raises(ValueError, match="exceeds"):
        read_openfoam_field(case, "0", "p")


@pytest.mark.skipif(not hasattr(os, "mkfifo"), reason="FIFO not supported")
def test_present_fifo_dictionary_not_silently_skipped(tmp_path):
    case = _case(tmp_path)
    os.mkfifo(case / "system" / "fvSchemes")
    with pytest.raises(ValueError):
        read_openfoam_dictionaries(case)


@pytest.mark.skipif(not hasattr(os, "mkfifo"), reason="FIFO not supported")
def test_present_fifo_control_dict_not_silently_skipped(tmp_path):
    case = _case(tmp_path)
    (case / "system" / "controlDict").unlink()
    os.mkfifo(case / "system" / "controlDict")
    with pytest.raises(ValueError):
        inspect_openfoam_case(case)


@pytest.mark.skipif(not hasattr(os, "mkfifo"), reason="FIFO not supported")
def test_present_fifo_field_not_silently_skipped(tmp_path):
    case = _case(tmp_path)
    os.mkfifo(case / "0" / "U")
    with pytest.raises(ValueError):
        read_openfoam_time_fields(case, "0")


def test_broken_symlink_field_not_silently_skipped(tmp_path):
    case = _case(tmp_path)
    (case / "0" / "U").symlink_to(case / "0" / "missing")
    with pytest.raises(ValueError):
        read_openfoam_time_fields(case, "0")


def test_bom_field_and_dictionary_accepted(tmp_path):
    case = _case(tmp_path)
    (case / "0" / "p").write_bytes(b"\xef\xbb\xbf" + _FIELD.encode())
    (case / "system" / "controlDict").write_bytes(
        b"\xef\xbb\xbfapplication simpleFoam;\n"
    )
    assert read_openfoam_field(case, "0", "p")["internal"] == pytest.approx(1.5)
    assert inspect_openfoam_case(case).application == "simpleFoam"


# --------------------------------------------------------------------------
# Parsing bounds and clean errors
# --------------------------------------------------------------------------


def test_dictionary_nesting_depth_not_bypassed_by_values(tmp_path):
    case = _case(tmp_path)
    deep = "".join(f"a{i} {{ x 1; " for i in range(300))
    deep += "leaf 1; " + "} " * 300
    (case / "system" / "controlDict").write_text(deep)
    with pytest.raises(ValueError, match="nesting"):
        read_openfoam_dictionaries(case)


@pytest.mark.parametrize(
    "control",
    [
        "application " + "x" * 5000 + ";\n",
        "application simpleFoam; big " + "9" * 5000 + ";\n",
        "application simpleFoam; note " + '"' + "z" * 100_000 + '";\n',
        "k" * 5000 + " 1;\n",
    ],
)
def test_dictionary_text_and_numbers_bounded(tmp_path, control):
    case = _case(tmp_path)
    (case / "system" / "controlDict").write_text(control)
    with pytest.raises(ValueError) as excinfo:
        read_openfoam_dictionaries(case)
    assert len(str(excinfo.value)) < 1000


def test_application_with_control_rejected_by_inspect(tmp_path):
    case = _case(tmp_path)
    (case / "system" / "controlDict").write_text('application "a\\nb";\n')
    # A newline is a legal dictionary string value, but not an
    # application name.
    assert (
        read_openfoam_dictionaries(case)["system/controlDict"]["application"] == "a\nb"
    )
    with pytest.raises(ValueError):
        inspect_openfoam_case(case)


def test_dictionary_token_count_bounded(tmp_path, monkeypatch):
    case = _case(tmp_path)
    monkeypatch.setattr(reader, "_MAX_DICTIONARY_TOKENS", 2)
    with pytest.raises(ValueError, match="token"):
        read_openfoam_dictionaries(case)


def test_entry_value_tokens_bounded_but_internal_field_exempt(tmp_path, monkeypatch):
    case = _case(tmp_path)
    monkeypatch.setattr(reader, "_MAX_VALUE_TOKENS", 9)
    # internalField carries far more than 9 tokens and must still parse:
    # its values are read from the raw tokens, not stored as an entry.
    (case / "0" / "p").write_text(
        _FIELD.replace("uniform 1.5", "nonuniform List<scalar> 5 (1 2 3 4 5)")
    )
    assert read_openfoam_field(case, "0", "p")["internal"].tolist() == [
        1.0,
        2.0,
        3.0,
        4.0,
        5.0,
    ]
    (case / "0" / "p").write_text(
        _FIELD.replace("[0 2 -2 0 0 0 0]", "[" + "1 " * 50 + "]")
    )
    with pytest.raises(ValueError) as excinfo:
        read_openfoam_field(case, "0", "p")
    assert len(str(excinfo.value)) < 1000


def test_fake_internal_field_as_value_rejected(tmp_path):
    case = _case(tmp_path)
    (case / "0" / "p").write_text(
        _FIELD.replace("internalField uniform 1.5;", "note internalField uniform 9;")
    )
    with pytest.raises(ValueError, match="internalField"):
        read_openfoam_field(case, "0", "p")


@pytest.mark.parametrize(
    "text",
    [
        _FIELD.replace("inlet", "x" * 5000),
        _FIELD.replace("fixedValue", "y" * 5000),
        _FIELD.replace("nonuniform", "nonuniform").replace(
            "uniform 1.5", "nonuniform List<scalar> " + "9" * 5000 + " (1)"
        ),
    ],
)
def test_field_names_and_counts_bounded(tmp_path, text):
    case = _case(tmp_path)
    (case / "0" / "p").write_text(text)
    with pytest.raises(ValueError) as excinfo:
        read_openfoam_field(case, "0", "p")
    assert len(str(excinfo.value)) < 1000


def test_nonuniform_declared_count_capped(tmp_path, monkeypatch):
    case = _case(tmp_path)
    monkeypatch.setattr(reader, "_MAX_FIELD_ELEMENTS", 2)
    (case / "0" / "p").write_text(
        _FIELD.replace("uniform 1.5", "nonuniform List<scalar> 3 (1 2 3)")
    )
    with pytest.raises(ValueError):
        read_openfoam_field(case, "0", "p")


def test_uniform_expansion_element_cap(tmp_path, monkeypatch):
    case = _case(tmp_path)
    monkeypatch.setattr(reader, "_MAX_FIELD_ELEMENTS", 2)
    with pytest.raises(ValueError):
        read_openfoam_time_fields(case, "0", cell_count=3)


# --------------------------------------------------------------------------
# Directory scans bounded, summaries validated and copied
# --------------------------------------------------------------------------


def test_case_root_scan_bounded(tmp_path, monkeypatch):
    case = _case(tmp_path)
    monkeypatch.setattr(reader, "_MAX_DIR_ENTRIES", 1)
    with pytest.raises(ValueError, match="entries"):
        inspect_openfoam_case(case)


def test_time_directory_scan_bounded(tmp_path, monkeypatch):
    case = _case(tmp_path)
    monkeypatch.setattr(reader, "_MAX_DIR_ENTRIES", 1)
    (case / "0" / "q").write_text(_FIELD)
    with pytest.raises(ValueError, match="entries"):
        read_openfoam_time_fields(case, "0")


def test_dictionary_scan_bounded(tmp_path, monkeypatch):
    case = _case(tmp_path)
    monkeypatch.setattr(reader, "_MAX_DIR_ENTRIES", 1)
    (case / "system" / "fvSchemes").write_text("ddtSchemes { default Euler; }\n")
    with pytest.raises(ValueError, match="entries"):
        inspect_openfoam_case(case)


def test_summary_dataclasses_validated_and_copied(tmp_path):
    with pytest.raises((TypeError, ValueError)):
        OpenFOAMFieldSummary(name=123, dimensions=None, boundary_types={})
    with pytest.raises((TypeError, ValueError)):
        OpenFOAMFieldSummary(name="p", dimensions=(1, 2), boundary_types={})
    with pytest.raises((TypeError, ValueError)):
        OpenFOAMFieldSummary(name="p", dimensions=None, boundary_types=[])
    with pytest.raises((TypeError, ValueError)):
        OpenFOAMCaseSummary(
            path=tmp_path, application="x" * 5000, times=(), dictionaries=()
        )
    boundary = {"inlet": "fixedValue"}
    summary = OpenFOAMFieldSummary(
        name="p", dimensions=(0, 2, -2, 0, 0, 0, 0), boundary_types=boundary
    )
    boundary["evil"] = "x"
    assert summary.boundary_types == {"inlet": "fixedValue"}


def test_valid_case_still_inspected(tmp_path):
    case = _case(tmp_path, times=("0", "1"))
    summary = inspect_openfoam_case(case)
    assert summary.application == "simpleFoam"
    assert [t.name for t in summary.times] == ["0", "1"]
    assert summary.times[0].fields[0].boundary_types == {"inlet": "fixedValue"}
    assert "system/controlDict" in summary.dictionaries
