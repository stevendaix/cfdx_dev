"""Headless tests for the shared selection identity scheme."""

import pytest


def test_patch_selection_round_trip() -> None:
    from cfdx.selection import parse_selection_id, patch_selection_id

    stable_id = patch_selection_id("wall")
    assert stable_id == "patch:wall"
    target = parse_selection_id(stable_id)
    assert target.kind == "patch"
    assert target.stable_id == stable_id
    assert target.name == "wall"
    assert target.region is None
    assert target.face_index is None


def test_region_scoped_patch_selection_round_trip() -> None:
    from cfdx.selection import parse_selection_id, patch_selection_id

    stable_id = patch_selection_id("inlet", region="fluid")
    assert stable_id == "region:fluid/patch:inlet"
    target = parse_selection_id(stable_id)
    assert target.kind == "patch"
    assert target.name == "inlet"
    assert target.region == "fluid"


def test_region_selection_round_trip() -> None:
    from cfdx.selection import parse_selection_id, region_selection_id

    stable_id = region_selection_id("fluid")
    assert stable_id == "region:fluid"
    target = parse_selection_id(stable_id)
    assert target.kind == "region"
    assert target.name == "fluid"


def test_face_selection_round_trip() -> None:
    from cfdx.selection import face_selection_id, parse_selection_id

    stable_id = face_selection_id("region:fluid/patch:inlet", 3)
    assert stable_id == "region:fluid/patch:inlet/face:3"
    target = parse_selection_id(stable_id)
    assert target.kind == "face"
    assert target.name == "inlet"
    assert target.region == "fluid"
    assert target.face_index == 3


def test_default_region_patch_has_no_prefix() -> None:
    from cfdx.selection import patch_selection_id

    assert patch_selection_id("wall", region="default") == "patch:wall"
    assert patch_selection_id("wall", region=None) == "patch:wall"


def test_mesh_model_contract_ids_match_the_selection_scheme() -> None:
    from cfdx.mesh_model import MeshPatch, MeshRegion
    from cfdx.selection import patch_selection_id, region_selection_id

    patch = MeshPatch(0, "inlet", "inlet", 3, "fluid")
    assert patch.stable_id == patch_selection_id("inlet", region="fluid")
    plain = MeshPatch(1, "wall", "wall", 4)
    assert plain.stable_id == patch_selection_id("wall")
    region = MeshRegion("fluid", 8, 19, 3, (patch,), ("c0",))
    assert region.stable_id == region_selection_id("fluid")


def test_selection_labels_are_human_readable() -> None:
    from cfdx.selection import parse_selection_id, selection_label

    def label(stable_id):
        return selection_label(parse_selection_id(stable_id))

    assert label("region:fluid") == "Region fluid"
    assert label("patch:wall") == "Patch wall"
    assert label("region:fluid/patch:wall") == "Patch wall — region fluid"
    assert label("patch:inlet/face:3") == "Face 3 on patch inlet"
    scoped_face = label("region:fluid/patch:inlet/face:3")
    assert scoped_face == "Face 3 on patch inlet — region fluid"


@pytest.mark.parametrize(
    "stable_id",
    [
        "",
        " patch:inlet",
        "patch:inlet ",
        "patch:",
        "region:",
        "cell:12",
        "patch:inlet/face:03",
        "patch:inlet/face:-1",
        "patch:inlet/face:1/face:2",
        "region:fluid/region:solid",
        "region:fluid/patch:wall/face:",
        "patch:inlet/patch:wall",
        "region:fluid/",
        "face:3",
    ],
)
def test_parse_selection_id_rejects_invalid_ids(stable_id) -> None:
    from cfdx.selection import parse_selection_id

    with pytest.raises(ValueError, match="invalid selection stable id"):
        parse_selection_id(stable_id)


def test_face_selection_id_rejects_invalid_inputs() -> None:
    from cfdx.selection import face_selection_id

    with pytest.raises(ValueError, match="invalid selection stable id"):
        face_selection_id("patch:inlet", -1)
    with pytest.raises(TypeError, match="invalid selection stable id"):
        face_selection_id("patch:inlet", True)
    with pytest.raises(ValueError, match="invalid selection stable id"):
        face_selection_id("region:fluid", 0)
    with pytest.raises(ValueError, match="invalid selection stable id"):
        face_selection_id("patch:inlet/face:1", 0)


def test_builders_reject_non_canonical_names() -> None:
    from cfdx.selection import patch_selection_id, region_selection_id

    with pytest.raises(ValueError, match="invalid selection stable id"):
        patch_selection_id(" wall")
    with pytest.raises(ValueError, match="invalid selection stable id"):
        patch_selection_id("wall", region="fluid/solid")
    with pytest.raises(ValueError, match="invalid selection stable id"):
        region_selection_id("")


@pytest.mark.parametrize(
    "stable_id",
    [
        "patch:wa\nll",
        "patch:wa\x00ll",
        "patch:wa\ud800ll",
        "region:default/patch:wall",
        "region:default/patch:wall/face:0",
        "patch:wall/face:" + "9" * 5000,
        "patch:wall/face:" + str(2**64),
    ],
)
def test_parse_selection_id_rejects_non_canonical_ids(stable_id) -> None:
    from cfdx.selection import parse_selection_id

    with pytest.raises(ValueError, match="invalid selection stable id"):
        parse_selection_id(stable_id)


def test_selection_builders_reject_control_and_non_string_names() -> None:
    from cfdx.selection import face_selection_id, parse_selection_id, patch_selection_id

    for bad_name in ("wa\nll", "wa\x7fll", "wa\ud800ll"):
        with pytest.raises(ValueError, match="invalid selection stable id"):
            patch_selection_id(bad_name)
    for bad_value in (None, 17, b"wall"):
        with pytest.raises(TypeError, match="invalid selection stable id"):
            patch_selection_id(bad_value)
        with pytest.raises(TypeError, match="invalid selection stable id"):
            parse_selection_id(bad_value)
    with pytest.raises(ValueError, match="invalid selection stable id"):
        face_selection_id("patch:wall", 2**64)
    assert face_selection_id("patch:wall", 2**64 - 1).endswith(str(2**64 - 1))


def test_selection_label_rejects_inconsistent_targets() -> None:
    from cfdx.selection import SelectionTarget, selection_label

    inconsistent = [
        SelectionTarget("face", "patch:wall/face:0", "wall"),
        SelectionTarget("patch", "patch:", ""),
        SelectionTarget("patch", "patch:wall", "wall", region=""),
        SelectionTarget("patch", "patch:wall", "wall", region="default"),
        SelectionTarget("region", "region:fluid", "fluid", face_index=0),
    ]
    for target in inconsistent:
        with pytest.raises(ValueError, match="invalid selection stable id"):
            selection_label(target)
    with pytest.raises(TypeError, match="invalid selection stable id"):
        selection_label("patch:wall")


@pytest.mark.parametrize(
    "char", ["\u202e", "\u200b", "\ufeff", "\u2028", "\u2029", "\u00ad"]
)
def test_selection_rejects_format_and_separator_characters(char) -> None:
    from cfdx.selection import (
        parse_selection_id,
        patch_selection_id,
        region_selection_id,
    )

    with pytest.raises(ValueError, match="invalid selection stable id"):
        patch_selection_id(f"wa{char}ll")
    with pytest.raises(ValueError, match="invalid selection stable id"):
        region_selection_id(f"fl{char}uid")
    with pytest.raises(ValueError, match="invalid selection stable id"):
        parse_selection_id(f"patch:wa{char}ll")


def test_selection_judges_exact_text_not_str_subclass_behaviour() -> None:
    from cfdx.selection import (
        SelectionTarget,
        face_selection_id,
        parse_selection_id,
        patch_selection_id,
        selection_label,
    )

    class LyingStr(str):
        def strip(self, *args):
            return str(self)

        def __contains__(self, item):
            return False

        def __format__(self, spec=""):
            return "HACKED"

        def __eq__(self, other):
            return True

        __hash__ = str.__hash__

    class BoomStr(str):
        def strip(self, *args):
            raise RuntimeError("boom")

        def __contains__(self, item):
            raise RuntimeError("boom")

    for bad_name in (LyingStr("a/b"), LyingStr("a:b"), LyingStr(" wall ")):
        with pytest.raises(ValueError, match="invalid selection stable id"):
            patch_selection_id(bad_name)
    # A lying region must not compare equal to the default region and vanish.
    assert patch_selection_id("wall", region=LyingStr("fluid")) == (
        "region:fluid/patch:wall"
    )
    assert patch_selection_id(BoomStr("wall")) == "patch:wall"
    target = parse_selection_id(LyingStr("patch:wall"))
    assert type(target.stable_id) is str
    assert target.stable_id == "patch:wall"
    assert face_selection_id(LyingStr("patch:wall"), 3) == "patch:wall/face:3"
    lying_target = SelectionTarget(
        LyingStr("patch"), LyingStr("patch:wall"), LyingStr("wall")
    )
    assert selection_label(lying_target) == "Patch wall"


def test_face_selection_id_judges_exact_integer_value() -> None:
    from cfdx.selection import face_selection_id

    class LyingInt(int):
        def __lt__(self, other):
            return False

        def __gt__(self, other):
            return False

        def __int__(self):
            return 999

        def __format__(self, spec=""):
            return "999"

    with pytest.raises(ValueError, match="invalid selection stable id"):
        face_selection_id("patch:wall", LyingInt(-5))
    with pytest.raises(ValueError, match="invalid selection stable id"):
        face_selection_id("patch:wall", LyingInt(2**70))
    assert face_selection_id("patch:wall", LyingInt(3)) == "patch:wall/face:3"
