import json

import h5py
import pytest

from scripts.verify_th03_sst_pair import ATTR, SETTING, verify


@pytest.fixture
def pair(tmp_path):
    a, b = tmp_path / "off.h5", tmp_path / "on.h5"
    for path in (a, b):
        with h5py.File(path, "w") as file:
            file["points"] = [[0.0, 0.0, -0.0]]
            file.attrs["n_cells"] = "1"
            raw = {SETTING: "true"} if path == b else {}
            file.attrs[ATTR] = json.dumps({"numerics": {"raw_settings": raw}})
    return a, b


def test_identical_mesh_different_single_flag(pair):
    proof = verify(*pair)
    assert proof["scope"] == "CONFIGURATION_ONLY"
    assert proof["matched_arrays"] == 1
    assert proof["control_sha256"] != proof["experiment_sha256"]


def test_reject_signed_zero_array_change(pair):
    with h5py.File(pair[1], "r+") as file:
        file["points"][0, 2] = 0.0
    with pytest.raises(ValueError, match="mesh array differs"):
        verify(*pair)


def test_reject_duplicate_option(pair):
    with h5py.File(pair[1], "r+") as file:
        file.attrs.modify(
            ATTR,
            f'{{"numerics":{{"raw_settings":{{"{SETTING}":"false","{SETTING}":"true"}}}}}}',
        )
    with pytest.raises(ValueError, match="duplicate JSON key"):
        verify(*pair)


def test_reject_other_setting(pair):
    with h5py.File(pair[1], "r+") as file:
        data = json.loads(file.attrs[ATTR])
        data["numerics"]["raw_settings"]["sst_transport_tolerance"] = "1e-2"
        file.attrs.modify(ATTR, json.dumps(data))
    with pytest.raises(ValueError, match="metadata differs"):
        verify(*pair)


def test_reject_external_link_without_opening_it(pair):
    with h5py.File(pair[1], "r+") as file:
        del file["points"]
        file["points"] = h5py.ExternalLink("must_not_open.h5", "/points")
    with pytest.raises(TypeError, match="linked dataset"):
        verify(*pair)


def test_compare_entire_attribute_not_string_preview(pair):
    for path in pair:
        with h5py.File(path, "r+") as file:
            values = [0] * 2000
            if path == pair[1]:
                values[1000] = 1
            file.attrs["witness"] = values
    with pytest.raises(ValueError, match="root attribute differs"):
        verify(*pair)


def test_reject_same_overflowing_json_number_in_both_inputs(pair):
    for index, path in enumerate(pair):
        raw = {SETTING: "true"} if index else {}
        with h5py.File(path, "r+") as file:
            file.attrs[ATTR] = (
                '{"numerics":{"raw_settings":' + json.dumps(raw) + '},"rho":1e999}'
            )
    with pytest.raises(ValueError, match="nonfinite JSON value"):
        verify(*pair)


def test_reject_same_nonstring_raw_setting_in_both_inputs(pair):
    for index, path in enumerate(pair):
        raw = {"max_iter": True}
        if index:
            raw[SETTING] = "true"
        with h5py.File(path, "r+") as file:
            file.attrs[ATTR] = json.dumps({"numerics": {"raw_settings": raw}})
    with pytest.raises(TypeError, match="raw settings must map strings to strings"):
        verify(*pair)


def test_compare_every_slab_of_large_mesh_array(pair, monkeypatch):
    from scripts import verify_th03_sst_pair as checker

    # Exercise multiple slabs without allocating a large fixture.
    monkeypatch.setattr(checker, "MAX_ARRAY_BYTES", 64)
    for path in pair:
        with h5py.File(path, "r+") as file:
            file["cell_faces"] = list(range(100))
    assert verify(*pair)["matched_arrays"] == 2
    with h5py.File(pair[1], "r+") as file:
        file["cell_faces"][-1] = 123
    with pytest.raises(ValueError, match="mesh array differs"):
        verify(*pair)


def test_compare_multirow_points_preserves_signed_zero(pair, monkeypatch):
    from scripts import verify_th03_sst_pair as checker

    monkeypatch.setattr(checker, "MAX_ARRAY_BYTES", 48)
    for path in pair:
        with h5py.File(path, "r+") as file:
            del file["points"]
            file["points"] = [[1.0, 0.0, -0.0]] * 5
    assert verify(*pair)["matched_arrays"] == 1
    with h5py.File(pair[1], "r+") as file:
        file["points"][-1, -1] = 0.0
    with pytest.raises(ValueError, match="mesh array differs"):
        verify(*pair)
