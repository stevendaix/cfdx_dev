"""Validation regressions for the I/O CLI and the STAR-CCM+ adapter.

Confirmed by execution on master: duplicated ``--output``/``--solver``
were silently last-wins, a surrogate in ``--solver`` crashed the CLI
with ``UnicodeEncodeError``, non-string argv items crashed with
``AttributeError``, ``convert ""`` converted the current directory,
``.SIM`` files were rejected although pipeline detection claims them,
a directory holding one .sim converted but did not detect, a Fluent
``.cas`` path detected as STAR-CCM+ when a sibling .sim existed, the
version field promoted any "star" substring (e.g. "restart") plus the
whole 64-byte header blob, ``seawall_inlet`` classified as a wall,
camelCase zones were missed, case-variant zones duplicated, the
sim_topology gap was recorded twice, a failed re-conversion left the
previous file's zones on the adapter, and the whole .sim file was
loaded into memory to scan it.
"""

from __future__ import annotations

import io
import random
from pathlib import Path

import pytest
from cfdx.io.adapters.starccm import (
    StarCCMAdapter,
    _extract_ascii_strings,
    _iter_ascii_strings,
)
from cfdx.io.interfaces import ConversionResult, SourceInfo
from cfdx.io.schema import BCType, BCValueType

from cfdx.io import cli


def _sim(tmp_path: Path, content: bytes, name: str = "case.sim") -> Path:
    path = tmp_path / name
    path.write_bytes(content)
    return path


def _convert(adapter: StarCCMAdapter, path: Path | str):
    result = ConversionResult(source=SourceInfo())
    ok = adapter.convert(path, result)
    return ok, result


# ---------------------------------------------------------------- CLI


@pytest.mark.parametrize(
    "argv",
    [
        "convert",
        [123],
        ["convert", 123],
        ["convert", b"case.su2"],
        ["convert", ""],
        ["convert", "a\x00b.su2"],
        ["convert", "case.su2", "--output", "a", "--output", "b"],
        ["convert", "case.su2", "--solver", "su2", "--solver", "fluent"],
        ["convert", "case.su2", "--output=a", "--output", "b"],
        ["convert", "case.su2", "--solver", "   "],
        ["convert", "case.su2", "--solver", "su2\x01"],
        ["convert", "case.su2", "--output", "a\x00b"],
        ["--help", "extra"],
        ["convert", "--help", "extra"],
    ],
)
def test_cli_rejects_malformed_arguments(argv, capsys) -> None:
    assert cli.main(argv) == 1
    assert "Conversion completed successfully" not in capsys.readouterr().out


def test_cli_surrogate_solver_is_an_error_not_a_crash(capsys) -> None:
    assert cli.main(["convert", "case.su2", "--solver", "\ud800"]) == 1
    assert "Error:" in capsys.readouterr().out


def test_cli_double_dash_allows_dash_prefixed_case_path(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    case = tmp_path / "-weird.su2"
    case.write_text(
        "NDIME= 2\nNELEM= 1\n5 0 1 2 0\nNPOIN= 3\n"
        "0.0 0.0 0\n1.0 0.0 1\n0.0 1.0 2\nNMARK= 0\n",
        encoding="utf-8",
    )
    monkeypatch.chdir(tmp_path)
    assert cli.main(["convert", "--", "-weird.su2"]) == 0


def test_cli_solver_whitespace_is_normalized(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    captured: dict[str, object] = {}

    def fake_convert(case_path, output_path=None, solver=None, include_results=False):
        captured["solver"] = solver
        raise ValueError("stop here")

    monkeypatch.setattr(cli, "convert", fake_convert)
    assert cli.main(["convert", "case.su2", "--solver", " su2 "]) == 1
    assert captured["solver"] == "su2"


# ------------------------------------------------------------ STAR-CCM+


def test_uppercase_sim_extension_detects_and_converts(tmp_path: Path) -> None:
    case = _sim(tmp_path, b"STAR-CCM+ 19.02\x00inlet_wall\x00air\x00", "CASE.SIM")
    adapter = StarCCMAdapter()
    info = SourceInfo()
    assert adapter.detect_source(str(case), info)
    assert info.case_name == "CASE"
    _convert(adapter, case)
    assert [bc.patch_name for bc in adapter.setup.boundary_conditions] == ["inlet_wall"]
    assert adapter.setup.source.version == "STAR-CCM+ 19.02"


def test_directory_with_one_sim_detects_and_converts(tmp_path: Path) -> None:
    _sim(tmp_path, b"STAR\x00wall\x00", "ONLY.SIM")
    adapter = StarCCMAdapter()
    assert adapter.detect_source(str(tmp_path), SourceInfo())
    _convert(adapter, tmp_path)
    assert adapter.setup.source.case_name == "ONLY"


def test_other_solver_extension_never_claims_sibling_sim(tmp_path: Path) -> None:
    _sim(tmp_path, b"STAR\x00wall\x00", "case.sim")
    fluent = tmp_path / "case.cas"
    fluent.write_bytes(b"(fluent)")
    adapter = StarCCMAdapter()
    assert not adapter.detect_source(str(fluent), SourceInfo())
    ok, result = _convert(adapter, fluent)
    assert not ok
    assert result.gap_report.has_blocking()


def test_extensionless_path_resolves_sibling_sim(tmp_path: Path) -> None:
    _sim(tmp_path, b"STAR\x00wall\x00", "case.SIM")
    adapter = StarCCMAdapter()
    assert adapter.detect_source(str(tmp_path / "case"), SourceInfo())
    _convert(adapter, tmp_path / "case")
    assert adapter.setup.source.case_name == "case"


def test_version_is_leading_marker_only(tmp_path: Path) -> None:
    adapter = StarCCMAdapter()
    _convert(adapter, _sim(tmp_path, b"restart data\x00wall\x00", "a.sim"))
    assert adapter.setup.source.version == "unknown"
    _convert(
        adapter,
        _sim(tmp_path, b"STAR\x01\x02 version\nINJECTED\x00wall\x00", "b.sim"),
    )
    assert adapter.setup.source.version == "STAR"
    assert "\x00" not in adapter.setup.source.version


def test_zone_classification_matches_whole_tokens(tmp_path: Path) -> None:
    names = [
        b"seawall_inlet",
        b"wallpaper_inlet",
        b"far-field",
        b"symmetryPlane",
        b"velocityInlet",
        b"pressureOutlet",
        b"inlet_wall",
    ]
    case = _sim(tmp_path, b"STAR\x00" + b"\x00".join(names) + b"\x00")
    adapter = StarCCMAdapter()
    _convert(adapter, case)
    by_name = {
        bc.patch_name: (bc.type, bc.value_type)
        for bc in adapter.setup.boundary_conditions
    }
    assert by_name["seawall_inlet"] == (BCType.INLET, BCValueType.FIXED)
    assert by_name["wallpaper_inlet"] == (BCType.INLET, BCValueType.FIXED)
    assert by_name["far-field"] == (BCType.OUTLET, BCValueType.FIXED)
    assert by_name["symmetryPlane"] == (BCType.SYMMETRY, BCValueType.ZERO_GRADIENT)
    assert by_name["velocityInlet"] == (BCType.INLET, BCValueType.FIXED)
    assert by_name["pressureOutlet"] == (
        BCType.PRESSURE_OUTLET,
        BCValueType.OUTLET_PRESSURE,
    )
    assert by_name["inlet_wall"] == (BCType.WALL, BCValueType.WALL_NO_SLIP)


def test_zones_and_materials_deduplicate_case_insensitively(
    tmp_path: Path,
) -> None:
    case = _sim(
        tmp_path,
        b"STAR\x00Inlet_Wall\x00inlet_wall\x00INLET_WALL\x00 air\x00AIR\x00",
    )
    adapter = StarCCMAdapter()
    _convert(adapter, case)
    assert [bc.patch_name for bc in adapter.setup.boundary_conditions] == ["Inlet_Wall"]
    assert [m.name for m in adapter.setup.materials] == ["air"]


def test_sim_topology_gap_recorded_once(tmp_path: Path) -> None:
    case = _sim(tmp_path, b"STAR\x00wall\x00inlet\x00air\x00")
    _ok, result = _convert(StarCCMAdapter(), case)
    features = [f.feature for f in result.gap_report.findings]
    assert features.count("sim_topology") == 1


def test_failed_reconversion_clears_previous_state(tmp_path: Path) -> None:
    adapter = StarCCMAdapter()
    _convert(adapter, _sim(tmp_path, b"STAR\x00wall\x00air\x00"))
    assert adapter.setup.boundary_conditions
    ok, _result = _convert(adapter, tmp_path / "missing.sim")
    assert not ok
    assert adapter.setup.boundary_conditions == []
    assert adapter.setup.materials == []


@pytest.mark.parametrize(
    "make",
    [
        lambda: StarCCMAdapter(rules="x"),
        lambda: StarCCMAdapter(rules=0),
        lambda: StarCCMAdapter().detect_source(123, SourceInfo()),
        lambda: StarCCMAdapter().detect_source("case.sim", None),
        lambda: StarCCMAdapter().convert(123, ConversionResult(source=SourceInfo())),
        lambda: StarCCMAdapter().convert(
            b"case.sim", ConversionResult(source=SourceInfo())
        ),
        lambda: StarCCMAdapter().convert("case.sim", None),
        lambda: StarCCMAdapter().import_results("case.sim", None),
        lambda: _extract_ascii_strings("hello"),
        lambda: _extract_ascii_strings(b"hello", min_len=0),
        lambda: _extract_ascii_strings(b"hello", min_len="3"),
        lambda: list(_iter_ascii_strings(io.BytesIO(b"hello"), chunk_size=8)),
    ],
)
def test_starccm_rejects_wrong_types(make) -> None:
    with pytest.raises((TypeError, ValueError)):
        make()


def test_streaming_string_scan_matches_whole_buffer() -> None:
    rng = random.Random(42)
    for _ in range(100):
        data = bytes(
            rng.choice(b"abc XYZ_-\x00\x01\xff\n")
            for _ in range(rng.randrange(0, 5000))
        )
        for min_len in (1, 3, 4):
            assert list(
                _iter_ascii_strings(io.BytesIO(data), min_len=min_len, chunk_size=256)
            ) == _extract_ascii_strings(data, min_len=min_len)


def test_streaming_scan_finds_physics_in_long_run(tmp_path: Path) -> None:
    content = b"STAR\x00" + b"a" * 300_000 + b" k-epsilon " + b"b" * 1000
    content += b"\x00wall\x00"
    adapter = StarCCMAdapter()
    _convert(adapter, _sim(tmp_path, content))
    assert adapter.setup.turbulence_model == "k_epsilon"
    assert [bc.patch_name for bc in adapter.setup.boundary_conditions] == ["wall"]
