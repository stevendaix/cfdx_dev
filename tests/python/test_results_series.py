from __future__ import annotations

from typing import ClassVar

import pytest
from cfdx.results_series import (
    discover_result_series,
    validate_physical_time_provenance,
)

MINIMAL_VTU = (
    '<?xml version="1.0"?>\n'
    '<VTKFile type="UnstructuredGrid" version="0.1" byte_order="LittleEndian">\n'
    "  <UnstructuredGrid>\n"
    '    <Piece NumberOfPoints="1" NumberOfCells="0"/>\n'
    "  </UnstructuredGrid>\n"
    "</VTKFile>\n"
)


def test_result_series_discovers_and_orders_vtk_files(tmp_path):
    for name in ("10.vtu", "2.vtu", "1.vtu", "scratch.txt", "latest.tmp"):
        (tmp_path / name).write_text("")
    series = discover_result_series(tmp_path)
    assert [p.name for p in series.paths] == ["1.vtu", "2.vtu", "10.vtu"]
    assert series.is_transient
    assert series.frame(1).time == 2.0


def test_result_series_ignores_unsupported_files(tmp_path):
    (tmp_path / "solution.vtu").write_text("")
    (tmp_path / "solution.csv").write_text("")
    series = discover_result_series(tmp_path)
    assert len(series.frames) == 1
    assert series.frame(0).time is None


def test_empty_result_files_are_retained_as_incomplete(tmp_path):
    (tmp_path / "step_0.vtu").write_text("", encoding="utf-8")
    (tmp_path / "step_1.vtu").write_text(MINIMAL_VTU, encoding="utf-8")
    series = discover_result_series(tmp_path)
    assert [f.path.name for f in series.frames] == ["step_0.vtu", "step_1.vtu"]
    assert series.frames[0].complete is False
    assert series.frames[1].complete is True


def test_structurally_invalid_file_is_incomplete_without_inspection(tmp_path):
    """Default discovery must not certify a file it never read.

    The header probe is what runs when inspect_fields is off, so a non-empty
    file that is not a VTK document has to be reported incomplete rather than
    being carried through as usable.
    """
    (tmp_path / "step_0.vtu").write_text("<dummy>", encoding="utf-8")
    series = discover_result_series(tmp_path)
    assert series.frames[0].complete is False


def test_truncated_legacy_vtk_is_incomplete_without_inspection(tmp_path):
    (tmp_path / "step_0.vtk").write_bytes(b"\x00\x01\x02 partial write")
    assert discover_result_series(tmp_path).frames[0].complete is False


def test_legacy_vtk_header_is_accepted(tmp_path):
    (tmp_path / "step_0.vtk").write_text(
        "# vtk DataFile Version 3.0\nstep_0\nASCII\nDATASET POLYDATA\n",
        encoding="utf-8",
    )
    assert discover_result_series(tmp_path).frames[0].complete is True


def test_unreadable_latest_frame_is_marked_incomplete(tmp_path):
    (tmp_path / "step_0.vtu").write_text("<not-a-vtk-file>", encoding="utf-8")
    series = discover_result_series(tmp_path, inspect_fields=True)
    assert len(series.frames) == 1
    assert series.frames[0].complete is False


def test_header_only_vtu_is_incomplete_once_a_reader_inspects_it(tmp_path):
    """The cheap probe passes; only a reader can catch a body that never arrived."""
    (tmp_path / "step_0.vtu").write_text('<?xml version="1.0"?>', encoding="utf-8")
    assert discover_result_series(tmp_path).frames[0].complete is True
    series = discover_result_series(tmp_path, inspect_fields=True)
    assert series.frames[0].complete is False


def test_zero_length_result_is_reported_as_incomplete(tmp_path):
    path = tmp_path / "2.vtu"
    path.write_bytes(b"")
    series = discover_result_series(tmp_path)
    assert len(series.frames) == 1
    assert series.frames[0].complete is False


def test_filename_number_is_explicit_fallback_time(tmp_path):
    path = tmp_path / "step_12.vtu"
    path.write_text(MINIMAL_VTU, encoding="utf-8")
    frame = discover_result_series(tmp_path).frames[0]
    assert frame.time == 12.0
    assert frame.time_source == "filename"
    assert frame.iteration is None


def test_vtk_metadata_overrides_filename_time(monkeypatch, tmp_path):
    path = tmp_path / "step_12.vtu"
    path.write_text(MINIMAL_VTU, encoding="utf-8")

    class Array:
        def __init__(self, value):
            self.value = value

        def reshape(self, _shape):
            return [self.value]

        def __len__(self):
            return 1

        def __getitem__(self, index):
            return self.value

    class Data:
        point_data: ClassVar[dict] = {}
        cell_data: ClassVar[dict] = {}
        field_data: ClassVar[dict] = {"time": Array(0.125), "iteration": Array(42)}

    class PV:
        @staticmethod
        def read(_path):
            return Data()

    monkeypatch.setitem(__import__("sys").modules, "pyvista", PV)
    frame = discover_result_series(tmp_path, inspect_fields=True).frames[0]
    assert frame.time == 0.125
    assert frame.time_source == "metadata"
    assert frame.iteration == 42


def test_physical_time_acceptance_rejects_filename_fallback(tmp_path):
    series = discover_result_series(tmp_path)
    assert series.frames == ()
    # A readable frame on purpose: an unreadable one is incomplete, and the
    # acceptance gate only governs frames discovery could actually load.
    (tmp_path / "step_1.vtu").write_text(MINIMAL_VTU, encoding="utf-8")
    series = discover_result_series(tmp_path)
    with pytest.raises(ValueError, match="authoritative physical-time"):
        validate_physical_time_provenance(series)


def test_physical_time_acceptance_can_be_requested_during_discovery(
    monkeypatch, tmp_path
):
    path = tmp_path / "step_12.vtu"
    path.write_text(MINIMAL_VTU, encoding="utf-8")

    class Array:
        def __init__(self, value):
            self.value = value

        def reshape(self, _shape):
            return [self.value]

        def __len__(self):
            return 1

        def __getitem__(self, index):
            return self.value

    class Data:
        point_data: ClassVar[dict] = {}
        cell_data: ClassVar[dict] = {}
        field_data: ClassVar[dict] = {
            "physical_time": Array(0.25),
            "iteration": Array(12),
        }

    class PV:
        @staticmethod
        def read(_path):
            return Data()

    monkeypatch.setitem(__import__("sys").modules, "pyvista", PV)
    series = discover_result_series(
        tmp_path, inspect_fields=True, require_physical_time=True
    )
    assert series.frames[0].time == 0.25
    assert series.frames[0].time_source == "metadata"


def test_physical_time_acceptance_rejects_unusable_metadata_claims():
    from pathlib import Path

    from cfdx.results_series import ResultFrame, ResultSeries

    # Unusable metadata claims are now rejected at ResultFrame
    # construction; a filename-sourced complete frame is constructible
    # but still fails physical-time acceptance.
    for bad_time in (None, float("nan"), float("inf"), -1.0, True, "0.5"):
        with pytest.raises(ValueError, match="result frame time"):
            ResultFrame(Path("step_1.vtu"), 0, bad_time, True, (), None, "metadata")
    frame = ResultFrame(Path("step_1.vtu"), 0, 0.5, True, (), None, "filename")
    with pytest.raises(ValueError, match="authoritative physical-time"):
        validate_physical_time_provenance(ResultSeries((frame,)))


def test_physical_time_acceptance_ignores_incomplete_frames():
    from pathlib import Path

    from cfdx.results_series import ResultFrame, ResultSeries

    usable = ResultFrame(Path("step_1.vtu"), 0, 0.25, True, (), 1, "metadata")
    partial = ResultFrame(Path("step_2.vtu"), 1, 2.0, False, (), None, "filename")
    validate_physical_time_provenance(ResultSeries((usable, partial)))


def test_utf8_bom_xml_header_is_recognised(tmp_path):
    (tmp_path / "step_1.vtu").write_bytes(b"\xef\xbb\xbf" + MINIMAL_VTU.encode("utf-8"))
    assert discover_result_series(tmp_path).frames[0].complete is True


def test_malformed_metadata_does_not_crash_inspection(monkeypatch, tmp_path):
    path = tmp_path / "step_12.vtu"
    path.write_text(MINIMAL_VTU, encoding="utf-8")

    class Data:
        point_data: ClassVar[dict] = {}
        cell_data: ClassVar[dict] = {}
        field_data: ClassVar[dict] = {
            "physical_time": [10**400],
            "time": [True],
            "iteration": [-7],
        }
        n_points = 1
        n_cells = 1

    class PV:
        @staticmethod
        def read(_path):
            return Data()

    monkeypatch.setitem(__import__("sys").modules, "pyvista", PV)
    frame = discover_result_series(tmp_path, inspect_fields=True).frames[0]
    assert frame.complete is True
    assert frame.time == 12.0
    assert frame.time_source == "filename"
    assert frame.iteration is None


def test_vanishing_frame_is_flagged_incomplete(monkeypatch, tmp_path):
    from pathlib import Path

    (tmp_path / "step_1.vtu").write_text(MINIMAL_VTU, encoding="utf-8")
    real_stat = Path.stat
    calls = {"count": 0}

    def flaky_stat(self, *args, **kwargs):
        if self.name == "step_1.vtu":
            calls["count"] += 1
            # Listing (is_file) succeeds; the size probe then loses the race.
            if calls["count"] > 1:
                raise FileNotFoundError(self)
        return real_stat(self, *args, **kwargs)

    monkeypatch.setattr(Path, "stat", flaky_stat)
    series = discover_result_series(tmp_path)
    assert len(series.frames) == 1
    assert series.frames[0].complete is False


def test_frame_index_must_be_an_exact_integer(tmp_path):
    (tmp_path / "step_1.vtu").write_text(MINIMAL_VTU, encoding="utf-8")
    series = discover_result_series(tmp_path)
    for bad_index in (True, 0.0, "0"):
        with pytest.raises(TypeError, match="must be an integer"):
            series.frame(bad_index)


def test_discover_rejects_malformed_directory_at_the_boundary(tmp_path, monkeypatch):
    # A frame in the cwd proves "" must not silently discover ".".
    (tmp_path / "1.vtu").write_text(MINIMAL_VTU, encoding="utf-8")
    monkeypatch.chdir(tmp_path)

    class _PathLike:
        def __init__(self, value):
            self.value = value

        def __fspath__(self):
            return self.value

    class _HostileStr(str):
        def strip(self, *args):
            raise RuntimeError("hostile strip")

    for bad in (
        "",
        "   ",
        123,
        None,
        b"/tmp/results",
        _PathLike(b"/tmp/results"),
        _PathLike(123),
        _PathLike(""),
        "a\x00b",
        "a\nb",
        "a\u202eb",
        "a\ud800b",
        "a" * 5000,
        _HostileStr(str(tmp_path)),
    ):
        with pytest.raises(ValueError, match="results directory"):
            discover_result_series(bad)
    # An existing directory whose name is not clean text only failed later,
    # when build_results_state rejected the frame paths discovery produced.
    newline_dir = tmp_path / "a\nb"
    newline_dir.mkdir()
    with pytest.raises(ValueError, match="results directory"):
        discover_result_series(newline_dir)
    # Well-formed but missing/wrong-kind keeps the OSError contract, and a
    # clean str/Path still discovers.
    with pytest.raises(NotADirectoryError):
        discover_result_series(tmp_path / "missing")
    with pytest.raises(NotADirectoryError):
        discover_result_series(tmp_path / "1.vtu")
    assert len(discover_result_series(str(tmp_path)).frames) == 1
    assert len(discover_result_series(tmp_path).frames) == 1


def test_direct_frame_construction_rejects_invalid_values():
    # ResultFrame had no validation at all: invalid values were stored
    # verbatim and only failed (or silently coerced) in build_results_state,
    # the results panel or validate_physical_time_provenance, each with a
    # different contract. Construction now enforces their union.
    from pathlib import Path

    from cfdx.results_series import ResultFrame

    good = Path("step_0.vtu")
    for bad_path in (
        123,
        "step_0.vtu",
        b"step_0.vtu",
        None,
        Path(""),
        Path("/"),
        Path("a\nb_0.vtu"),
        Path("a\ud800b.vtu"),
        Path("a\u202eb.vtu"),
        Path("x" * 4097 + ".vtu"),
        Path("   "),
    ):
        with pytest.raises(ValueError, match="result frame path"):
            ResultFrame(bad_path, 0)  # type: ignore[arg-type]
    for bad_sequence in (-1, True, 1.5, "0", None):
        with pytest.raises(ValueError, match="sequence"):
            ResultFrame(good, bad_sequence)  # type: ignore[arg-type]
    for bad_time in (float("nan"), float("inf"), -1.0, True, "0.5", 10**400):
        with pytest.raises(ValueError, match="result frame time"):
            ResultFrame(good, 0, bad_time)  # type: ignore[arg-type]
    for bad_complete in ("yes", 1, 0, None):
        with pytest.raises(ValueError, match="complete"):
            ResultFrame(good, 0, None, bad_complete)  # type: ignore[arg-type]
    for bad_fields in ("pressure", ("p", "p"), (" ",), ("a\nb",), (42,), ("a\ud800b",)):
        with pytest.raises(ValueError, match="fields"):
            ResultFrame(good, 0, None, True, bad_fields)  # type: ignore[arg-type]
    for bad_iteration in (-1, True, 1.5, "3"):
        with pytest.raises(ValueError, match="iteration"):
            ResultFrame(good, 0, None, True, (), bad_iteration)  # type: ignore[arg-type]
    for bad_source in ("m", 42, True):
        with pytest.raises(ValueError, match="time source"):
            ResultFrame(good, 0, 0.0, True, (), None, bad_source)  # type: ignore[arg-type]
    with pytest.raises(ValueError, match="time source"):
        ResultFrame(good, 0, None, True, (), None, "metadata")
    # Valid forms keep working; list fields and int time are normalised
    # like the application contracts normalise them.
    frame = ResultFrame(good, 0, 2, True, ["p", "U"], 3, "filename")
    assert frame.time == 2.0
    assert frame.fields == ("p", "U")
    assert ResultFrame(good, 0).time is None


def test_direct_series_construction_rejects_invalid_frames():
    from pathlib import Path

    from cfdx.results_series import ResultFrame, ResultSeries

    frame = ResultFrame(Path("step_0.vtu"), 0)
    for bad_frames in ("frames", None, 123, (object(),), iter([frame])):
        with pytest.raises(ValueError, match="result series frames"):
            ResultSeries(bad_frames)  # type: ignore[arg-type]
    # Sequence must match position (discovery invariant the panel already
    # enforced); duplicates are the special case build_results_state caught.
    with pytest.raises(ValueError, match="sequence"):
        ResultSeries((ResultFrame(Path("step_5.vtu"), 5),))
    with pytest.raises(ValueError, match="sequence"):
        ResultSeries((frame, ResultFrame(Path("step_0b.vtu"), 0)))
    series = ResultSeries([frame, ResultFrame(Path("step_1.vtu"), 1)])
    assert isinstance(series.frames, tuple)
    assert series.paths == (Path("step_0.vtu"), Path("step_1.vtu"))
    with pytest.raises(ValueError, match="result series"):
        validate_physical_time_provenance(None)  # type: ignore[arg-type]


def test_discover_rejects_non_boolean_flags(tmp_path):
    # Truthy non-booleans silently enabled inspection / physical-time
    # acceptance ("false" inspected, "no" required metadata time), and an
    # object whose __bool__ raises leaked a raw RuntimeError.
    (tmp_path / "step_0.vtu").write_text(MINIMAL_VTU, encoding="utf-8")

    class Boom:
        def __bool__(self):
            raise RuntimeError("boom bool")

    for flag in ("inspect_fields", "require_physical_time"):
        for bad in ("false", "no", 1, 0, None, Boom()):
            with pytest.raises(ValueError, match=flag):
                discover_result_series(tmp_path, **{flag: bad})
    assert len(discover_result_series(tmp_path, inspect_fields=False).frames) == 1


def test_discover_overlong_component_is_not_a_directory(tmp_path):
    # A component beyond NAME_MAX made Path.is_dir() leak a raw
    # ENAMETOOLONG OSError instead of the NotADirectoryError contract
    # well-formed missing directories already get.
    with pytest.raises(NotADirectoryError):
        discover_result_series(tmp_path / ("x" * 300))


def test_discover_skips_unclean_filenames_instead_of_losing_series(tmp_path):
    # One file whose name cannot be represented in a ResultFrame (newline /
    # bidi control) crashed the whole discovery, losing every good frame in
    # the live watcher refresh. It is skipped like other unusable entries.
    (tmp_path / "good_0.vtu").write_text(MINIMAL_VTU, encoding="utf-8")
    (tmp_path / "a\nb_1.vtu").write_text(MINIMAL_VTU, encoding="utf-8")
    (tmp_path / "a\u202eb_2.vtu").write_text(MINIMAL_VTU, encoding="utf-8")
    series = discover_result_series(tmp_path)
    assert [f.path.name for f in series.frames] == ["good_0.vtu"]


def test_inspection_drops_unusable_field_names_and_flags_frame(monkeypatch, tmp_path):
    # A field name the frame contract rejects (newline, bidi, non-text)
    # crashed discovery from ResultFrame construction, outside the reader
    # error handling. Valid fields survive; the frame is flagged incomplete
    # because its field list is not the file's.
    (tmp_path / "step_1.vtu").write_text(MINIMAL_VTU, encoding="utf-8")

    class Data:
        n_points = 1
        n_cells = 1
        point_data: ClassVar[dict] = {"pressure": 1, "a\nb": 2, "a\u202eb": 3, 123: 4}
        cell_data: ClassVar[dict] = {"velocity": 5}
        field_data: ClassVar[dict] = {}

    class PV:
        @staticmethod
        def read(_path):
            return Data()

    monkeypatch.setitem(__import__("sys").modules, "pyvista", PV)
    frame = discover_result_series(tmp_path, inspect_fields=True).frames[0]
    assert frame.fields == ("pressure", "velocity")
    assert frame.complete is False


def test_frame_fields_are_bounded_clean_names():
    from pathlib import Path

    from cfdx.results_series import ResultFrame

    good = Path("step_0.vtu")
    for bad_fields in (
        ("a\u202eb",),
        ("x" * 1025,),
        tuple(f"f{i}" for i in range(4097)),
    ):
        with pytest.raises(ValueError, match="fields"):
            ResultFrame(good, 0, None, True, bad_fields)
    frame = ResultFrame(good, 0, None, True, ("x" * 1024,))
    assert len(frame.fields[0]) == 1024


def test_metadata_boolean_and_exact_iteration(monkeypatch, tmp_path):
    # pyvista hands back numpy scalars: a boolean physical_time is a
    # numpy bool, not a Python bool, so the isinstance guard never fired
    # and True was trusted as metadata time 1.0. The native iteration is
    # UInt64; routing it through float rounded 2**53+1 and rejected
    # 2**64-1 outright.
    (tmp_path / "step_12.vtu").write_text(MINIMAL_VTU, encoding="utf-8")

    class _Dtype:
        kind = "b"

    class BoolScalar:
        dtype = _Dtype()

        def __float__(self):
            return 1.0

    class Data:
        n_points = 1
        n_cells = 1
        point_data: ClassVar[dict] = {}
        cell_data: ClassVar[dict] = {}
        field_data: ClassVar[dict] = {
            "physical_time": [BoolScalar()],
            "iteration": [2**64 - 1],
        }

    class PV:
        @staticmethod
        def read(_path):
            return Data()

    monkeypatch.setitem(__import__("sys").modules, "pyvista", PV)
    frame = discover_result_series(tmp_path, inspect_fields=True).frames[0]
    assert frame.time == 12.0
    assert frame.time_source == "filename"
    assert frame.iteration == 2**64 - 1

    Data.field_data = {"iteration": [2**53 + 1]}
    frame = discover_result_series(tmp_path, inspect_fields=True).frames[0]
    assert frame.iteration == 2**53 + 1


def test_direct_frame_rejects_hostile_counts_and_duplicate_paths():
    import math
    from pathlib import Path

    from cfdx.results_series import ResultFrame, ResultSeries

    class EvilInt(int):
        def __format__(self, spec=""):
            raise RuntimeError("evil format")

    good = Path("step_0.vtu")
    # An int subclass was stored verbatim and crashed build_results_state
    # formatting the stable id; counts are exact ints now.
    with pytest.raises(ValueError, match="sequence"):
        ResultFrame(good, EvilInt(0))  # type: ignore[arg-type]
    with pytest.raises(ValueError, match="iteration"):
        ResultFrame(good, 0, None, True, (), EvilInt(3))  # type: ignore[arg-type]
    with pytest.raises(ValueError, match="iteration"):
        ResultFrame(good, 0, None, True, (), 2**64)
    # -0.0 is normalised like the other time contracts.
    frame = ResultFrame(good, 0, -0.0)
    assert math.copysign(1.0, frame.time) == 1.0
    # The same file twice is not a series discovery could produce.
    with pytest.raises(ValueError, match="duplicate"):
        ResultSeries((frame, ResultFrame(good, 1)))
    # A hostile __index__ leaks TypeError, not its RuntimeError.
    series = ResultSeries((frame,))

    class Boom:
        def __index__(self):
            raise RuntimeError("boom index")

    with pytest.raises(TypeError, match="must be an integer"):
        series.frame(Boom())  # type: ignore[arg-type]
