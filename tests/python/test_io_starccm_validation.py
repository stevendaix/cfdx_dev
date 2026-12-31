"""Validation regressions for the STAR-CCM+ adapter.

Confirmed by execution on the previous head: a surrogate or overlong
case path leaked a raw ``ValueError``/``OSError`` (and a control or
format character in an existing file name crashed on the schema's
text contract), a directory holding thousands of .sim files crashed
building the gap detail, 60k boundary zones crashed on the gap
findings cap, repeated physics strings were retained without bound,
a lying ``int`` subclass made ``_extract_ascii_strings`` yield empty
strings, ``_iter_ascii_strings`` lost a run longer than the chunk
when ``min_len`` exceeded it, hostile ``rules``/``info``/``result``
subclasses leaked their own errors, ``import_results`` accepted any
path type, and ``result.source`` aliased the adapter's source while a
failed re-conversion left the previous setup on the result.
"""

from __future__ import annotations

import array
import io
import os
from pathlib import Path

import pytest
from cfdx.io.adapters import starccm
from cfdx.io.adapters.starccm import (
    StarCCMAdapter,
    _extract_ascii_strings,
    _iter_ascii_strings,
)
from cfdx.io.interfaces import ConversionResult, SourceInfo
from cfdx.io.mapping_rules import MappingRules


def _sim(tmp_path: Path, content: bytes, name: str = "case.sim") -> Path:
    path = tmp_path / name
    path.write_bytes(content)
    return path


def _convert(adapter: StarCCMAdapter, path):
    result = ConversionResult(source=SourceInfo())
    return adapter.convert(path, result), result


# ------------------------------------------------------------------ paths


@pytest.mark.parametrize(
    "path",
    [
        "   ",
        "a\x00b.sim",
        "a\nb.sim",
        "a\tb.sim",
        "a\u202eb.sim",
        "\ud800.sim",
        "a" * 5000 + ".sim",
    ],
)
def test_case_path_must_be_clean_bounded_text(path: str) -> None:
    adapter = StarCCMAdapter()
    with pytest.raises((TypeError, ValueError)):
        adapter.detect_source(path, SourceInfo())
    with pytest.raises((TypeError, ValueError)):
        adapter.convert(path, ConversionResult(source=SourceInfo()))


def test_case_path_rejects_str_subclass_and_accepts_pathlike(
    tmp_path: Path,
) -> None:
    case = _sim(tmp_path, b"STAR\x00wall\x00")

    class StrSubclass(str):
        pass

    class PathLike:
        def __fspath__(self) -> str:
            return str(case)

    class HostilePathLike:
        def __fspath__(self) -> str:
            raise RuntimeError("boom")

    class BytesPathLike:
        def __fspath__(self) -> bytes:
            return b"case.sim"

    adapter = StarCCMAdapter()
    with pytest.raises(TypeError):
        adapter.convert(StrSubclass(str(case)), ConversionResult(source=SourceInfo()))
    with pytest.raises(TypeError):
        adapter.convert(HostilePathLike(), ConversionResult(source=SourceInfo()))
    with pytest.raises(TypeError):
        adapter.convert(BytesPathLike(), ConversionResult(source=SourceInfo()))
    assert adapter.detect_source(PathLike(), SourceInfo())
    ok, _result = _convert(adapter, PathLike())
    assert not ok  # blocking topology gap, but the scan ran
    assert [bc.patch_name for bc in adapter.setup.boundary_conditions] == ["wall"]


def test_unclean_candidate_name_fails_closed(tmp_path: Path) -> None:
    # The directory argument is clean; the .sim inside it is not
    # representable in the setup schema (control / surrogate name).
    for index, raw_name in enumerate((b"a\nb.sim", b"case\xff.sim")):
        directory = tmp_path / f"clean{index}"
        directory.mkdir()
        with open(os.path.join(os.fsencode(directory), raw_name), "wb") as stream:
            stream.write(b"STAR\x00wall\x00")
        adapter = StarCCMAdapter()
        info = SourceInfo()
        assert not adapter.detect_source(str(directory), info)
        assert info.solver == ""
        ok, result = _convert(adapter, directory)
        assert not ok
        assert result.gap_report.has_blocking()
        assert adapter.setup.boundary_conditions == []


def test_many_sim_candidates_bounded_gap_detail(tmp_path: Path) -> None:
    for index in range(1000):
        _sim(tmp_path, b"STAR", f"case_{index:05d}_{'x' * 50}.sim")
    ok, result = _convert(StarCCMAdapter(), tmp_path)
    assert not ok
    details = [finding.detail for finding in result.gap_report.findings]
    assert any("Multiple STAR-CCM+ .sim files" in detail for detail in details)
    assert all(len(detail) <= 16384 for detail in details)


# ------------------------------------------------------------- exact types


def test_rules_info_result_must_be_exact_types(tmp_path: Path) -> None:
    case = _sim(tmp_path, b"STAR\x00opening1\x00")

    class EvilRules(MappingRules):
        def map_boundary_type(self, name):
            raise RuntimeError("boom")

    class EvilInfo(SourceInfo):
        def __setattr__(self, name, value):
            raise RuntimeError("boom")

    class EvilResult(ConversionResult):
        armed = False

        def __setattr__(self, name, value):
            if self.armed and name == "source":
                raise RuntimeError("boom")
            super().__setattr__(name, value)

    with pytest.raises(TypeError):
        StarCCMAdapter(rules=EvilRules())
    with pytest.raises(TypeError):
        StarCCMAdapter().detect_source(str(case), EvilInfo())
    evil_result = EvilResult(source=SourceInfo())
    object.__setattr__(evil_result, "armed", True)
    with pytest.raises(TypeError):
        StarCCMAdapter().convert(case, evil_result)
    with pytest.raises(TypeError):
        StarCCMAdapter().import_results(str(case), evil_result)


def test_import_results_validates_path(tmp_path: Path) -> None:
    adapter = StarCCMAdapter()
    for bad in (123, None, b"case.sim", "", "a\x00b.sim", "\ud800.sim"):
        with pytest.raises((TypeError, ValueError)):
            adapter.import_results(bad, ConversionResult(source=SourceInfo()))
    assert not adapter.import_results(
        str(tmp_path / "case.sim"), ConversionResult(source=SourceInfo())
    )


# ------------------------------------------------------- result ownership


def test_result_source_not_aliased_and_failed_reconvert_clears(
    tmp_path: Path,
) -> None:
    case = _sim(tmp_path, b"STAR\x00wall\x00air\x00")
    adapter = StarCCMAdapter()
    result = ConversionResult(source=SourceInfo())
    adapter.convert(case, result)
    assert result.source is not adapter.setup.source
    adapter.setup.source.version = "MUTATED"
    assert result.source.version != "MUTATED"
    assert not adapter.convert(tmp_path / "missing.sim", result)
    assert result.setup is None
    assert result.source.solver == "STAR-CCM+"


# ------------------------------------------------------------ scan bounds


def test_many_zones_do_not_crash_gap_report(tmp_path: Path) -> None:
    content = b"STAR\x00" + b"\x00".join(b"wall%d" % i for i in range(60000)) + b"\x00"
    adapter = StarCCMAdapter()
    ok, result = _convert(adapter, _sim(tmp_path, content))
    assert not ok
    assert len(adapter.setup.boundary_conditions) == 60000
    assert len(result.gap_report.findings) <= 100000
    assert result.gap_report.has_blocking()


def test_zone_cap_truncates_with_finding(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setattr(starccm, "_MAX_ZONES", 3)
    content = b"STAR\x00wall1\x00wall2\x00wall3\x00wall4\x00wall5\x00"
    adapter = StarCCMAdapter()
    _ok, result = _convert(adapter, _sim(tmp_path, content))
    assert len(adapter.setup.boundary_conditions) == 3
    features = [finding.feature for finding in result.gap_report.findings]
    assert "zone_truncation" in features


def test_repeated_physics_strings_not_retained(tmp_path: Path) -> None:
    case = _sim(tmp_path, b"STAR\x00" + b"steady\x00" * 5000)
    adapter = StarCCMAdapter()
    _convert(adapter, case)
    assert adapter._physics == {"steady": "steady"}
    assert len(adapter._all_strings) <= 2


def test_convert_with_nearly_full_gap_report(tmp_path: Path) -> None:
    case = _sim(tmp_path, b"STAR\x00wall\x00air\x00")
    result = ConversionResult(source=SourceInfo())
    for index in range(99999):
        result.gap_report.supported("x", f"f{index}")
    assert not StarCCMAdapter().convert(case, result)


# --------------------------------------------------------- string helpers


def test_extract_ascii_strings_exact_bounded_inputs() -> None:
    class LyingInt(int):
        def __new__(cls):
            return super().__new__(cls, 0)

        def __lt__(self, other):
            return False

        def __index__(self) -> int:
            return 3

    class EvilInt(int):
        def __new__(cls):
            return super().__new__(cls, 3)

        def __lt__(self, other):
            raise RuntimeError("boom")

    class BytesSubclass(bytes):
        pass

    assert _extract_ascii_strings(b"hi hello", min_len=3) == ["hi hello"]
    assert _extract_ascii_strings(b"hello", min_len=10**30) == []
    for make in (
        lambda: _extract_ascii_strings(b"hello", min_len=LyingInt()),
        lambda: _extract_ascii_strings(b"hello", min_len=EvilInt()),
        lambda: _extract_ascii_strings(BytesSubclass(b"hello")),
        lambda: _extract_ascii_strings(memoryview(array.array("I", [1]))),
    ):
        with pytest.raises((TypeError, ValueError)):
            make()
    view = memoryview(b"hello")
    view.release()
    with pytest.raises((TypeError, ValueError)):
        _extract_ascii_strings(view)
    assert _extract_ascii_strings(bytearray(b"hello\x00world")) == [
        "hello",
        "world",
    ]
    assert _extract_ascii_strings(memoryview(b"hello\x00world")) == [
        "hello",
        "world",
    ]


def test_iter_ascii_strings_exact_bounded_inputs() -> None:
    class EvilInt(int):
        def __new__(cls):
            return super().__new__(cls, 300)

        def __lt__(self, other):
            raise RuntimeError("boom")

    class StrStream:
        def read(self, size: int = -1) -> str:
            return "hello"

    class RaisingStream:
        def read(self, size: int = -1) -> bytes:
            raise RuntimeError("boom")

    # A run longer than the chunk is not lost when min_len > chunk_size.
    assert list(
        _iter_ascii_strings(io.BytesIO(b"a" * 2000), min_len=1000, chunk_size=256)
    )
    assert _extract_ascii_strings(b"a" * 2000, min_len=1000) == ["a" * 2000]
    for make in (
        lambda: list(_iter_ascii_strings(io.BytesIO(b"hello"), chunk_size=EvilInt())),
        lambda: list(_iter_ascii_strings(io.BytesIO(b"hello"), chunk_size=10**30)),
        lambda: list(_iter_ascii_strings(io.BytesIO(b"hello"), min_len=True)),
        lambda: list(_iter_ascii_strings(StrStream())),
        lambda: list(_iter_ascii_strings(RaisingStream())),
    ):
        with pytest.raises((TypeError, ValueError)):
            make()
