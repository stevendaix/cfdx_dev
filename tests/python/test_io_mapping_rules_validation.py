"""Exact bounded validation contracts for io/mapping_rules.

Confirmed by execution before the fix: ``str``/``int`` subclasses with
hostile hooks leaked raw ``RuntimeError`` from lookups and modifiers (a
lying ``str`` subclass could even answer for another vendor), unbounded
vendor/mapped text was stored and echoed whole into error messages,
format characters were accepted in lookup keys, a hostile ``PathLike``
or an over-long path leaked raw errors despite the "malformed file is
ignored, never fatal" policy, and a rules file could carry an unbounded
number of entries / mapped names into memory.
"""

from __future__ import annotations

import os

import pytest
from cfdx.io.mapping_rules import MappingRules
from cfdx.io.schema import BCType, BCValueType


class _EvilStr(str):
    def __hash__(self) -> int:
        raise RuntimeError("hash boom")


class _LyingStr(str):
    def __eq__(self, other: object) -> bool:
        return True

    def __hash__(self) -> int:
        return hash("wall")


class _EvilInt(int):
    def __ge__(self, other: object) -> bool:
        raise RuntimeError("ge boom")


class TestExactBoundedText:
    def test_lookups_of_str_subclass_are_unmapped_not_crashes(self):
        rules = MappingRules.load_default()
        assert rules.map_boundary_type(_EvilStr("wall")) == BCType.UNKNOWN
        assert rules.map_bc_value_type(_EvilStr("wall")) == BCValueType.UNKNOWN
        assert rules.map_turbulence(_EvilStr("SA")) == ""
        assert rules.map_scheme(_EvilStr("MUSCL")) == ""
        assert rules.map_patch_type(_EvilStr("wall")) == -1
        assert rules.has_bc_mapping(_EvilStr("wall")) is False

    def test_add_rejects_str_subclasses(self):
        rules = MappingRules()
        with pytest.raises(TypeError):
            rules.add_bc_mapping(_EvilStr("x"), BCType.WALL)
        with pytest.raises(TypeError):
            rules.add_bc_mapping(_LyingStr("zzz"), BCType.WALL)
        with pytest.raises(TypeError):
            rules.add_turbulence_mapping("x", _EvilStr("k_epsilon"))
        assert rules.n_bc_mappings() == 0
        assert rules.map_boundary_type("wall") == BCType.UNKNOWN

    @pytest.mark.parametrize(
        "bad_vendor",
        ["x" * 4097, "a\u202eb", "a\u200bb", "a\u2028b", "a\x7fb"],
    )
    def test_add_rejects_overlong_or_format_vendor(self, bad_vendor):
        with pytest.raises(ValueError):
            MappingRules().add_bc_mapping(bad_vendor, BCType.WALL)

    @pytest.mark.parametrize("bad_name", ["y" * 4097, "k\u202eepsilon"])
    def test_add_rejects_overlong_or_format_mapped_name(self, bad_name):
        with pytest.raises(ValueError):
            MappingRules().add_turbulence_mapping("x", bad_name)
        with pytest.raises(ValueError):
            MappingRules().add_scheme_mapping("x", bad_name)

    def test_error_messages_do_not_echo_unbounded_text(self):
        with pytest.raises(ValueError) as excinfo:
            MappingRules().add_bc_mapping("x" * 50_000 + "\n", BCType.WALL)
        assert len(str(excinfo.value)) < 200

    def test_boundary_length_text_still_works(self):
        rules = MappingRules()
        vendor = "v" * 4096
        rules.add_turbulence_mapping(vendor, "k" * 4096)
        assert rules.map_turbulence(vendor) == "k" * 4096


class TestExactValues:
    def test_add_patch_rejects_int_subclass(self):
        rules = MappingRules()
        with pytest.raises(TypeError):
            rules.add_patch_mapping("x", _EvilInt(3))
        with pytest.raises(TypeError):
            rules.add_patch_mapping("x", type("I", (int,), {})(3))
        assert rules.map_patch_type("x") == -1

    def test_add_patch_huge_int_error_is_bounded(self):
        with pytest.raises(ValueError) as excinfo:
            MappingRules().add_patch_mapping("x", 10**5000)
        assert len(str(excinfo.value)) < 200


class TestLoadFromFileBounds:
    def test_hostile_pathlike_is_clean_type_error(self):
        class EvilPath(os.PathLike):
            def __fspath__(self) -> str:
                raise RuntimeError("fspath boom")

        class BytesPath(os.PathLike):
            def __fspath__(self) -> bytes:
                return b"/tmp/x.yaml"

        for bad in (EvilPath(), BytesPath(), type("S", (str,), {})("/tmp/x.yaml")):
            with pytest.raises(TypeError, match="path must be"):
                MappingRules.load_from_file(bad)

    def test_overlong_path_is_bounded_value_error(self):
        with pytest.raises(ValueError, match="path exceeds"):
            MappingRules.load_from_file("/" + "x" * 5000)

    def test_oversized_file_falls_back_to_defaults(self, tmp_path):
        path = tmp_path / "rules.yaml"
        path.write_text(
            "turbulence:\n  x: k_epsilon\n# " + "p" * (16 * 1024 * 1024) + "\n"
        )
        rules = MappingRules.load_from_file(path)
        assert rules.map_boundary_type("wall") == BCType.WALL
        assert rules.map_turbulence("x") == ""

    def test_entry_count_is_capped(self, tmp_path):
        path = tmp_path / "rules.yaml"
        path.write_text(
            "bc:\n" + "\n".join(f'  "v{i}": WALL' for i in range(100_005)) + "\n"
        )
        rules = MappingRules.load_from_file(path)
        assert rules.has_bc_mapping("v0") is True
        assert rules.has_bc_mapping("v100004") is False

    def test_overlong_mapped_name_in_file_is_skipped(self, tmp_path):
        path = tmp_path / "rules.yaml"
        path.write_text("turbulence:\n  x: " + "y" * 5000 + "\n  z: k_epsilon\n")
        rules = MappingRules.load_from_file(path)
        assert rules.map_turbulence("x") == ""
        assert rules.map_turbulence("z") == "k_epsilon"

    def test_simple_yaml_fallback_shares_the_bounds(self, tmp_path):
        path = tmp_path / "rules.yaml"
        path.write_text("turbulence:\n  x: " + "y" * 5000 + "\n  z: k_epsilon\n")
        rules = MappingRules._load_from_simple_yaml(path, MappingRules())
        assert rules.map_turbulence("x") == ""
        assert rules.map_turbulence("z") == "k_epsilon"
