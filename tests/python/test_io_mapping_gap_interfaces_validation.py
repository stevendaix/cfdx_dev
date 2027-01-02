"""Validation contracts for io/mapping_rules, io/gap_analysis, io/interfaces.

Confirmed by execution before the fix:
- a Fluent ``slip-wall`` mapped to WALL with value_type UNKNOWN and no
  patch type (the slip condition was silently lost); several other
  BC-mapped vendor strings had the same hole;
- ``add_*_mapping`` stored anything (str enum names, ``None``, patch
  ``-1``/``True``/``2.9``/``999``), lookups crashed on unhashable
  vendor values, and the class-level default tables were mutable, so
  one caller could rewrite every later ``load_default()``;
- ``load_from_file`` raised raw YAML/Unicode/OS errors on a malformed
  file despite its "malformed entries are ignored, never fatal"
  policy, and the no-PyYAML fallback misparsed quoted ``:`` keys,
  inline comments, section comments and ``3_0`` patch values;
- a ``Finding`` could be mutated back to an invalid severity after
  validation, surrogate text crashed the UTF-8 report write, and raw
  control characters corrupted the Markdown table;
- ``ConversionResult`` accepted ``source=None``/``gap_report=None``
  (then ``success`` crashed), aliased the caller's field lists, and
  ``mesh_has_points`` claimed masked coordinates were finite points.
"""

from __future__ import annotations

import dataclasses

import numpy as np
import pytest
from cfdx.io.gap_analysis import Finding, GapAnalysis, GapAnalysisReport
from cfdx.io.interfaces import ConversionResult, mesh_has_points
from cfdx.io.mapping_rules import MappingRules
from cfdx.io.schema import BCType, BCValueType, Severity, SourceInfo


class TestDefaultCoherence:
    def test_slip_wall_keeps_slip_condition(self):
        rules = MappingRules.load_default()
        assert rules.map_boundary_type("slip-wall") == BCType.WALL
        assert rules.map_bc_value_type("slip-wall") == BCValueType.WALL_SLIP
        assert rules.map_patch_type("slip-wall") == 0

    @pytest.mark.parametrize(
        ("vendor", "value_type", "patch"),
        [
            ("radial-inlet", BCValueType.FIXED, 1),
            ("vacuum-pressure", BCValueType.OUTLET_PRESSURE, 2),
            (" inlet", BCValueType.FIXED, 1),
            ("far", BCValueType.ZERO_GRADIENT, 2),
            ("neumann", BCValueType.ZERO_GRADIENT, 2),
            ("Free Stream", BCValueType.FIXED, 1),
            ("Opening", BCValueType.OUTLET_PRESSURE, 2),
            ("mappedWall", BCValueType.WALL_NO_SLIP, 0),
            ("symmetryPlane", BCValueType.ZERO_GRADIENT, 3),
            ("processor", BCValueType.MIXED, 5),
            ("overset", BCValueType.MIXED, 5),
            ("internal", BCValueType.MIXED, 5),
        ],
    )
    def test_bc_mapped_vendors_have_value_type_and_patch(
        self, vendor, value_type, patch
    ):
        rules = MappingRules.load_default()
        assert rules.map_bc_value_type(vendor) == value_type
        assert rules.map_patch_type(vendor) == patch


class TestMappingValidation:
    @pytest.mark.parametrize("bad", [None, 123, b"wall", ["wall"], {"a": 1}, True])
    def test_lookups_of_non_text_are_unmapped_not_crashes(self, bad):
        rules = MappingRules.load_default()
        assert rules.map_boundary_type(bad) == BCType.UNKNOWN
        assert rules.map_bc_value_type(bad) == BCValueType.UNKNOWN
        assert rules.map_turbulence(bad) == ""
        assert rules.map_scheme(bad) == ""
        assert rules.map_patch_type(bad) == -1
        assert rules.has_bc_mapping(bad) is False

    def test_add_rejects_wrong_value_types(self):
        rules = MappingRules()
        with pytest.raises(TypeError):
            rules.add_bc_mapping("x", "INLET")
        with pytest.raises(TypeError):
            rules.add_bcvt_mapping("x", "FIXED")
        with pytest.raises(TypeError):
            rules.add_turbulence_mapping("x", None)
        with pytest.raises(TypeError):
            rules.add_scheme_mapping("x", 123)
        assert rules.map_boundary_type("x") == BCType.UNKNOWN

    @pytest.mark.parametrize("bad_patch", [-1, 8, 999])
    def test_add_patch_rejects_out_of_range(self, bad_patch):
        with pytest.raises(ValueError):
            MappingRules().add_patch_mapping("x", bad_patch)

    @pytest.mark.parametrize("bad_patch", [True, 2.9, "0", None])
    def test_add_patch_rejects_non_int(self, bad_patch):
        with pytest.raises(TypeError):
            MappingRules().add_patch_mapping("x", bad_patch)

    @pytest.mark.parametrize("bad_vendor", [None, 1, "", "  ", "a\nb", "\ud800"])
    def test_add_rejects_bad_vendor(self, bad_vendor):
        with pytest.raises((TypeError, ValueError)):
            MappingRules().add_bc_mapping(bad_vendor, BCType.WALL)

    @pytest.mark.parametrize("bad_name", ["", "  ", " k_epsilon ", "k\nepsilon"])
    def test_add_rejects_empty_or_padded_canonical_name(self, bad_name):
        with pytest.raises(ValueError):
            MappingRules().add_turbulence_mapping("x", bad_name)

    def test_default_tables_are_immutable(self):
        with pytest.raises(TypeError):
            MappingRules._DEFAULT_BC["wall"] = "INLET"  # type: ignore[index]
        assert MappingRules.load_default().map_boundary_type("wall") == BCType.WALL

    def test_valid_custom_mappings_still_work(self):
        rules = MappingRules()
        rules.add_bc_mapping("my wall", BCType.WALL)
        rules.add_patch_mapping("my wall", 7)
        rules.add_turbulence_mapping("MYTURB", "k_epsilon")
        assert rules.map_boundary_type("my wall") == BCType.WALL
        assert rules.map_patch_type("my wall") == 7
        assert rules.map_turbulence("MYTURB") == "k_epsilon"


class TestLoadFromFile:
    @pytest.mark.parametrize(
        "content",
        [
            'bc:\n  "x": [WALL\n',  # YAML syntax error
            'bc:\n\t"x": WALL\n',  # tab indentation
            "bc: " + "[" * 5000 + "]" * 5000 + "\n",  # pathological nesting
        ],
    )
    def test_malformed_yaml_falls_back_to_defaults(self, tmp_path, content):
        path = tmp_path / "rules.yaml"
        path.write_text(content)
        rules = MappingRules.load_from_file(path)
        assert rules.map_boundary_type("wall") == BCType.WALL

    def test_invalid_utf8_and_directory_fall_back_to_defaults(self, tmp_path):
        path = tmp_path / "rules.yaml"
        path.write_bytes(b'bc:\n  "x\xff": WALL\n')
        assert MappingRules.load_from_file(path).map_boundary_type("wall") == (
            BCType.WALL
        )
        assert MappingRules.load_from_file(tmp_path).map_boundary_type("wall") == (
            BCType.WALL
        )

    @pytest.mark.parametrize("bad_path", [None, 123, b"rules.yaml"])
    def test_bad_path_type_is_a_clean_type_error(self, bad_path):
        with pytest.raises(TypeError, match="path must be"):
            MappingRules.load_from_file(bad_path)

    def test_malformed_entries_skipped_valid_ones_kept(self, tmp_path):
        path = tmp_path / "rules.yaml"
        path.write_text(
            "bc:\n"
            '  "": WALL\n'
            '  "mywall": WALL\n'
            "turbulence:\n"
            '  "x": ""\n'
            '  "y": "  "\n'
            '  "z": k_epsilon\n'
            "patches:\n"
            '  "mywall": 999\n'
            '  "other": 3\n'
        )
        rules = MappingRules.load_from_file(str(path))
        assert rules.has_bc_mapping("") is False
        assert rules.map_boundary_type("mywall") == BCType.WALL
        assert rules.map_turbulence("x") == ""
        assert rules.map_turbulence("y") == ""
        assert rules.map_turbulence("z") == "k_epsilon"
        assert rules.map_patch_type("mywall") == -1
        assert rules.map_patch_type("other") == 3


class TestSimpleYamlFallback:
    def load(self, tmp_path, content):
        path = tmp_path / "rules.yaml"
        path.write_text(content)
        return MappingRules._load_from_simple_yaml(path, MappingRules())

    def test_quoted_colon_key_and_inline_comment(self, tmp_path):
        rules = self.load(tmp_path, 'bc:\n  "a:b": WALL # a wall\n')
        assert rules.map_boundary_type("a:b") == BCType.WALL

    def test_section_header_with_comment(self, tmp_path):
        rules = self.load(tmp_path, 'bc: # boundaries\n  "x": WALL\n')
        assert rules.map_boundary_type("x") == BCType.WALL

    def test_flow_section_does_not_leak_into_previous(self, tmp_path):
        rules = self.load(
            tmp_path, 'turbulence:\n  "y": k_epsilon\nbc: {}\n  "x": WALL\n'
        )
        assert rules.map_boundary_type("x") == BCType.WALL
        assert rules.map_turbulence("x") == ""

    @pytest.mark.parametrize("bad", ["+3", "03", "3_0", "0x3", "-1", "8"])
    def test_patch_values_are_plain_decimal(self, tmp_path, bad):
        rules = self.load(tmp_path, f'patches:\n  "x": {bad}\n')
        assert rules.map_patch_type("x") == -1


class TestGapAnalysisValidation:
    def test_finding_is_frozen_after_validation(self):
        gap = GapAnalysis()
        gap.supported("mesh", "cells")
        with pytest.raises(dataclasses.FrozenInstanceError):
            gap.findings[0].severity = "bogus"  # type: ignore[misc]
        assert gap.findings[0].severity is Severity.SUPPORTED

    def test_surrogate_text_rejected_at_insertion(self):
        gap = GapAnalysis()
        with pytest.raises(ValueError, match="UTF-8"):
            gap.supported("mesh", "cells", "bad \ud800")
        assert gap.findings == []

    def test_markdown_escapes_controls_and_line_separators(self):
        gap = GapAnalysis()
        gap.supported("cat", "feat", "a\x00b\x07c\u2028d")
        markdown = GapAnalysisReport(gap).to_markdown()
        rows = [line for line in markdown.splitlines() if "feat" in line]
        assert rows == [r"| cat | feat | a\x00b\x07c<br>d | — |"]
        markdown.encode("utf-8")

    @pytest.mark.parametrize("bad_gap", [None, [], "gap"])
    def test_report_requires_a_gap_analysis(self, bad_gap):
        with pytest.raises(TypeError, match="GapAnalysis"):
            GapAnalysisReport(bad_gap)

    def test_empty_category_still_round_trips(self):
        # Stored gap JSON may carry empty text; recording it must not
        # crash the reload path.
        finding = Finding(Severity.SUPPORTED, "", "")
        assert finding.category == ""


class TestConversionResultValidation:
    def test_wrong_field_types_rejected_at_construction(self):
        with pytest.raises(TypeError):
            ConversionResult(source=None)  # type: ignore[arg-type]
        with pytest.raises(TypeError):
            ConversionResult(source=SourceInfo(), gap_report=None)  # type: ignore[arg-type]
        with pytest.raises(TypeError):
            ConversionResult(source=SourceInfo(), mesh=[1])  # type: ignore[arg-type]
        with pytest.raises(TypeError):
            ConversionResult(source=SourceInfo(), setup={})  # type: ignore[arg-type]
        with pytest.raises(TypeError):
            ConversionResult(source=SourceInfo(), scalar_fields="p")  # type: ignore[arg-type]
        with pytest.raises(TypeError):
            ConversionResult(source=SourceInfo(), available_fields=[])  # type: ignore[arg-type]
        with pytest.raises(TypeError):
            ConversionResult(source=SourceInfo(), field_data_source=123)  # type: ignore[arg-type]

    def test_assignment_is_validated_too(self):
        result = ConversionResult(source=SourceInfo())
        with pytest.raises(TypeError):
            result.gap_report = None  # type: ignore[assignment]
        assert result.success is True
        result.mesh = {"points": [[0.0, 0.0, 0.0]]}
        assert result.has_mesh is True

    def test_field_lists_are_not_aliased(self):
        fields = [("p", np.zeros(1))]
        result = ConversionResult(source=SourceInfo(), scalar_fields=fields)
        result.scalar_fields.append(("T", np.zeros(1)))
        assert len(fields) == 1
        available = {"10": ["p"]}
        result.available_fields = available
        result.available_fields["10"].append("U")
        assert available == {"10": ["p"]}

    @pytest.mark.parametrize(
        "bad_fields",
        [[("p",)], [("", np.zeros(1))], [(123, np.zeros(1))], ["p"]],
    )
    def test_malformed_field_entries_rejected(self, bad_fields):
        with pytest.raises(TypeError):
            ConversionResult(source=SourceInfo(), scalar_fields=bad_fields)

    def test_path_field_data_source_is_normalised_to_str(self):
        from pathlib import Path

        result = ConversionResult(source=SourceInfo())
        result.field_data_source = Path("/tmp/solution.dat.h5")  # type: ignore[assignment]
        assert result.field_data_source == "/tmp/solution.dat.h5"

    def test_masked_points_are_not_finite_points(self):
        masked = np.ma.array([[1.0, 0.0, 0.0]], mask=[[True, False, False]])
        assert mesh_has_points({"points": masked}) is False
        assert mesh_has_points({"points": [[1.0, 0.0, 0.0]]}) is True


class TestInterfacesExactBounded:
    """Hostile/subclass/unbounded inputs must fail closed, not leak."""

    def test_mesh_has_points_hostile_and_longdouble(self):
        class HostileDict(dict):
            def get(self, *args):
                raise RuntimeError("boom")

        class HostileArray:
            def __array__(self, *args, **kwargs):
                raise RuntimeError("boom")

        assert mesh_has_points(HostileDict(points=[[1.0, 0.0, 0.0]])) is False
        assert mesh_has_points({"points": HostileArray()}) is False
        huge = np.array([[np.longdouble(10) ** 4000, 0, 0]], dtype=np.longdouble)
        assert mesh_has_points({"points": huge}) is True
        broadcast = np.broadcast_to(np.array([1.0, 0.0, 0.0]), (40_000_000, 3))
        assert mesh_has_points({"points": broadcast}) is False

    def test_field_entries_exact_bounded_clean(self):
        class EvilStr(str):
            def encode(self, *args, **kwargs):
                raise RuntimeError("boom")

        bad = [
            [(EvilStr("p"), np.zeros(1))],
            [("p" * 5000, np.zeros(1))],
            [("p\x00\x1b\u202e", np.zeros(1))],
            [("p", np.zeros(1))] * 100_001,
        ]
        for fields in bad:
            with pytest.raises((TypeError, ValueError)):
                ConversionResult(source=SourceInfo(), scalar_fields=fields)
        with pytest.raises(ValueError) as excinfo:
            ConversionResult(
                source=SourceInfo(),
                scalar_fields=[("\ud800" + "x" * 100_000, np.zeros(1))],
            )
        assert len(str(excinfo.value)) < 500

    def test_available_fields_exact_bounded_clean(self):
        for available in (
            {"": ["p"]},
            {"scalar": [""]},
            {"scalar": ["p\x1b"]},
            {"c" * 5000: ["p"]},
            {"scalar": ["p"] * 100_001},
        ):
            with pytest.raises((TypeError, ValueError)):
                ConversionResult(source=SourceInfo(), available_fields=available)

    def test_exact_component_types_and_no_mesh_alias(self):
        class GapSub(GapAnalysis):
            def has_blocking(self):
                raise RuntimeError("boom")

        normalised = ConversionResult(source=SourceInfo(), gap_report=GapSub())
        assert type(normalised.gap_report) is GapAnalysis
        assert normalised.success is True
        mesh = {"points": [[0.0, 0.0, 0.0]]}
        result = ConversionResult(source=SourceInfo(), mesh=mesh)
        mesh["points"] = None
        assert result.has_mesh is True
        with pytest.raises(AttributeError):
            result.succes = True  # type: ignore[attr-defined]

    def test_field_data_source_pathlike_and_bounds(self):
        import os

        class GenericPath(os.PathLike):
            def __fspath__(self):
                return "/tmp/solution.dat"

        class BytesPath(os.PathLike):
            def __fspath__(self):
                return b"/tmp/solution.dat"

        class HostilePath(os.PathLike):
            def __fspath__(self):
                raise RuntimeError("boom")

        result = ConversionResult(source=SourceInfo())
        result.field_data_source = GenericPath()  # type: ignore[assignment]
        assert result.field_data_source == "/tmp/solution.dat"
        for bad in (BytesPath(), HostilePath(), "x" * 5000, "a\x00"):
            with pytest.raises((TypeError, ValueError)):
                result.field_data_source = bad  # type: ignore[assignment]
