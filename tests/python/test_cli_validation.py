"""CLI entry points must reject malformed input without destroying files."""

from __future__ import annotations

import json

import h5py
import numpy as np
import pytest
from cfdx.cli import application_cli
from cfdx.cli.application_cli import build_parser
from cfdx.cli.convert_cli import build_summary, normalize_cli, write_cfdx_h5
from cfdx.cli.convert_cli import main as convert_main
from cfdx.io.interfaces import ConversionResult
from cfdx.io.schema import SourceInfo


def _result(**overrides) -> ConversionResult:
    result = ConversionResult(source=SourceInfo(solver="SU2"))
    for key, value in overrides.items():
        # Bypass assignment validation: these tests exercise the write-side
        # validation against results that slipped past construction.
        object.__setattr__(result, key, value)
    return result


@pytest.mark.parametrize(
    "overrides",
    [
        {"scalar_fields": [("p", np.zeros(2)), ("p", np.zeros(2))]},
        {"scalar_fields": [("a/b", np.zeros(2))]},
        {"scalar_fields": [("p", np.array([np.nan]))]},
        {"scalar_fields": [("p", np.array([True]))]},
        {"scalar_fields": [("p", np.zeros((2, 2)))]},
        {"vec_fields": [("U", np.zeros(3))]},
        {"mesh": {"points": [[0, 0, 0]], "cells": {"tetra": [[0, 1, 2, 3]]}}},
        {"mesh": {"cells": {"tetra": np.zeros((1, 4), dtype=int)}}},
        {"mesh": {"points": np.zeros((4, 4)), "cells": {}}},
        {"gap_report": None},
        {"available_fields": {"scalar": "pressure"}},
    ],
)
def test_write_cfdx_h5_rejects_malformed_result_before_truncating(tmp_path, overrides):
    out = tmp_path / "out.h5"
    out.write_bytes(b"PREVIOUS")
    with pytest.raises(ValueError):
        write_cfdx_h5(_result(**overrides), out)
    assert out.read_bytes() == b"PREVIOUS"


def test_write_cfdx_h5_accepts_list_points_and_roundtrips(tmp_path):
    result = _result(
        mesh={
            "points": [[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]],
            "cells": {"tetra": [[0, 1, 2, 3]]},
        },
        scalar_fields=[("p", [1.0, 2.0])],
        vec_fields=[("U", [[1, 0, 0]])],
    )
    out = tmp_path / "out.h5"
    write_cfdx_h5(result, out)
    with h5py.File(out) as f:
        assert f["mesh/topology"].attrs["cell_count"] == 1
        assert list(f["fields/scalar"].keys()) == ["p"]
    summary = build_summary(result, out)
    assert summary["mesh"] == {
        "points": 4,
        "cells": 1,
        "dimension": 3,
        "cell_types": ["tetra"],
    }
    json.dumps(summary, allow_nan=False)


def test_build_summary_rejects_garbage_cleanly(tmp_path):
    with pytest.raises(ValueError):
        build_summary(_result(mesh={"points": "nope"}), tmp_path / "x.h5")
    with pytest.raises(ValueError):
        build_summary("not a result", tmp_path / "x.h5")


def test_normalize_preserves_attrs_and_links(tmp_path):
    src = tmp_path / "src.h5"
    out = tmp_path / "out.h5"
    with h5py.File(src, "w") as f:
        f.attrs["root"] = "r"
        group = f.create_group("g")
        group.attrs["ga"] = "keep"
        dataset = group.create_dataset("d", data=[1, 2])
        dataset.attrs["da"] = "keep2"
        f["hard"] = dataset
        f["soft"] = h5py.SoftLink("/g/d")
        f["ext"] = h5py.ExternalLink("other.h5", "/x")
        f.create_group("empty")
    assert normalize_cli(str(src), str(out)) == 0
    with h5py.File(out) as f:
        assert f.attrs["root"] == "r"
        assert f["g"].attrs["ga"] == "keep"
        assert f["g/d"].attrs["da"] == "keep2"
        assert f["hard"].id == f["g/d"].id
        assert isinstance(f.get("soft", getlink=True), h5py.SoftLink)
        assert isinstance(f.get("ext", getlink=True), h5py.ExternalLink)
        assert "empty" in f


def test_normalize_rejects_same_path_and_empty_paths(tmp_path):
    src = tmp_path / "a.cfdx.h5"
    with h5py.File(src, "w") as f:
        f.create_dataset("d", data=[1])
    before = src.read_bytes()
    assert normalize_cli(str(src), str(src)) == 1
    assert normalize_cli(str(src), str(tmp_path / "." / "a.cfdx.h5")) == 1
    assert src.read_bytes() == before
    assert convert_main(["convert", "", str(tmp_path / "o.h5")]) == 1
    assert convert_main(["convert", str(src), ""]) == 1


def test_convert_main_argv_validation():
    assert convert_main("convert") == 1
    assert convert_main(["convert", 123, "out"]) == 1
    assert convert_main(["list-adapters", "junk"]) == 1
    assert convert_main(["--help"]) == 0
    assert convert_main([]) == 1


@pytest.mark.parametrize("bad", ["1_0", " +5 ", "+5", "nan", "inf", "0", "-1", "1e400"])
def test_application_timeout_spelling_is_strict(bad):
    with pytest.raises(SystemExit):
        build_parser().parse_args(
            ["run", "--solver", "s", "--timeout", bad, "case.cfdx.h5"]
        )


def test_application_timeout_accepts_plain_durations():
    for text, expected in [("2.5", 2.5), (".5", 0.5), ("1e2", 100.0), ("5.", 5.0)]:
        args = build_parser().parse_args(
            ["run", "--solver", "s", "--timeout", text, "case.cfdx.h5"]
        )
        assert args.timeout == expected


def test_application_duplicate_options_are_rejected():
    with pytest.raises(SystemExit):
        build_parser().parse_args(
            ["run", "--solver", "a", "--solver", "b", "case.cfdx.h5"]
        )
    with pytest.raises(SystemExit):
        build_parser().parse_args(
            ["status", "case.cfdx.h5", "--dat", "a", "--dat", "b"]
        )


def test_application_main_argv_validation(capsys):
    assert application_cli.main("status") == 2
    assert application_cli.main([123]) == 2
    assert "argv" in capsys.readouterr().err
