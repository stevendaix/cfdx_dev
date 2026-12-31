import pytest
from cfdx.probe import (
    Probe,
    ProbeCatalog,
    ProbeField,
    nearest_probe,
)


def test_nearest_probe() -> None:
    assert nearest_probe(((0, 0), (2, 0), (0, 2)), (1, 4, 8), (1.8, 0.1)) == 4.0


def test_probe_validates_alignment() -> None:
    with pytest.raises(ValueError):
        nearest_probe(((0,),), (), (0,))


def test_probe_field_cli_matches_solver_option() -> None:
    assert ProbeField.PRESSURE.cli == "p"
    assert ProbeField.U_MAGNITUDE.cli == "u_mag"
    assert ProbeField.from_cli("p") is ProbeField.PRESSURE
    assert ProbeField.from_cli("u_x") is ProbeField.U_X
    assert ProbeField.from_cli("u_mag") is ProbeField.U_MAGNITUDE
    with pytest.raises(ValueError):
        ProbeField.from_cli("bogus")


def test_probe_spec_matches_solver_cli_format() -> None:
    probe = Probe("pressure", 0.5, 0.0, 1.0, ProbeField.PRESSURE)
    assert probe.spec() == "pressure:0.5,0.0,1.0:p"


def test_probe_rejects_empty_name_and_non_finite_coords() -> None:
    with pytest.raises(ValueError):
        Probe("", 0, 0, 0)
    with pytest.raises(ValueError):
        Probe("ok", float("nan"), 0, 0)


def test_probe_rejects_name_with_comma() -> None:
    with pytest.raises(ValueError):
        Probe("bad,name", 0, 0, 0)


def test_probe_catalog_specs_and_csv_path(tmp_path) -> None:
    catalog = ProbeCatalog(
        [
            Probe("p_wall", 1.0, 2.0, 3.0, ProbeField.PRESSURE),
            Probe("u_inlet", 0.0, 0.0, 0.0, ProbeField.U_X),
        ]
    )
    assert catalog.specs() == ["p_wall:1.0,2.0,3.0:p", "u_inlet:0.0,0.0,0.0:u_x"]
    case_file = tmp_path / "case.cfdx.h5"
    assert catalog.csv_path(case_file) == tmp_path / "case.cfdx.probes.csv"
    assert catalog.csv_path(case_file).parent.exists()


def test_probe_catalog_rejects_duplicate_names() -> None:
    catalog = ProbeCatalog()
    catalog.add(Probe("p", 0, 0, 0, ProbeField.PRESSURE))
    with pytest.raises(ValueError):
        catalog.add(Probe("p", 1, 1, 1, ProbeField.U_X))


def test_probe_catalog_remove() -> None:
    catalog = ProbeCatalog([Probe("a", 0, 0, 0), Probe("b", 1, 1, 1)])
    assert catalog.remove("a") is True
    assert catalog.names() == ["b"]
    assert catalog.remove("missing") is False


def test_probe_name_rejects_spec_separators():
    for name in ("a:b", "a\tb", "a,b", ""):
        with pytest.raises(ValueError):
            Probe(name, 0.0, 0.0, 0.0)


def test_probe_coordinate_must_be_finite_number():
    for bad in (True, "1", float("nan"), float("inf")):
        with pytest.raises(ValueError):
            Probe("ok", bad, 0.0, 0.0)  # type: ignore[arg-type]


def test_probe_rejects_malformed_definitions() -> None:
    with pytest.raises(ValueError):
        Probe("a", 10**400, 0, 0)  # type: ignore[arg-type]
    with pytest.raises(ValueError):
        Probe("a", 0, 0, 0, field="p")  # type: ignore[arg-type]
    for bad_name in ("  ", " padded", "a\x00b", "a\ud800"):
        with pytest.raises(ValueError):
            Probe(bad_name, 0, 0, 0)
    with pytest.raises(ValueError):
        ProbeField.from_cli(123)  # type: ignore[arg-type]
    with pytest.raises(ValueError):
        Probe.from_dict({"name": "a", "x": True, "y": 0, "z": 0})
    with pytest.raises(ValueError):
        Probe.from_dict({"name": "a", "x": "1.5", "y": 0, "z": 0})
    with pytest.raises(ValueError):
        Probe.from_dict({"name": "a", "y": 0, "z": 0})
    with pytest.raises(ValueError):
        Probe.from_dict({"name": "a", "x": 0, "y": 0, "z": 0, "extra": 1})
    assert Probe.from_dict({"name": "a", "x": 1, "y": 2, "z": 3}).spec() == (
        "a:1.0,2.0,3.0:p"
    )


def test_nearest_probe_rejects_non_finite_and_survives_extremes() -> None:
    with pytest.raises(ValueError):
        nearest_probe([(0.0,), (float("nan"),)], [1.0, 2.0], (0.0,))
    with pytest.raises(ValueError):
        nearest_probe([(0.0,)], [float("inf")], (0.0,))
    with pytest.raises(ValueError):
        nearest_probe(["ab"], [1.0], "ab")  # type: ignore[arg-type]
    # Squared distances overflow float range here; the nearer sample wins.
    assert nearest_probe([(1e308,), (0.0,)], [1.0, 2.0], (-1e308,)) == 2.0


def test_probe_name_matches_csv_and_stream_contracts() -> None:
    # A leading '#' would turn the CSV data row into a comment (the CSV
    # writer already rejects it), C1/line-separator characters split the
    # CSV rows and are rejected by the live-stream sample contract, and a
    # name over 4096 UTF-8 bytes is rejected by the stream name encoding:
    # the definition must reject all of these up front instead of letting
    # a run silently lose every sample of such a probe.
    for bad_name in ("#wall", "a\x85b", "a\u2028b", "a\u2029b", "a" * 4097, "α" * 2049):
        with pytest.raises(ValueError):
            Probe(bad_name, 0.0, 0.0, 0.0)
    # Boundaries and interior characters stay accepted.
    assert Probe("a" * 4096, 0.0, 0.0, 0.0).name == "a" * 4096
    assert Probe("α" * 2048, 0.0, 0.0, 0.0).name == "α" * 2048
    assert Probe("wall #1", 0.0, 0.0, 0.0).name == "wall #1"


def test_probe_catalog_validates_on_construction_without_aliasing() -> None:
    with pytest.raises(ValueError):
        ProbeCatalog([Probe("a", 0, 0, 0), Probe("a", 1, 1, 1)])
    with pytest.raises(ValueError):
        ProbeCatalog(["x"])  # type: ignore[list-item]
    source = [Probe("a", 0, 0, 0)]
    catalog = ProbeCatalog(source)
    catalog.add(Probe("b", 1, 1, 1))
    assert [probe.name for probe in source] == ["a"]
    with pytest.raises(ValueError):
        catalog.csv_path("")
    with pytest.raises(ValueError):
        catalog.csv_path("case\x00.h5")


def test_probe_normalizes_hostile_subclasses_to_stored_values(tmp_path) -> None:
    class HostileStr(str):
        def strip(self, *args):  # type: ignore[override]
            raise RuntimeError("strip boom")

        def __iter__(self):  # type: ignore[override]
            raise RuntimeError("iter boom")

        def encode(self, *args, **kwargs):  # type: ignore[override]
            raise RuntimeError("encode boom")

    class HostileFloat(float):
        def __float__(self):  # type: ignore[override]
            raise RuntimeError("float boom")

        def __format__(self, spec=""):  # type: ignore[override]
            raise RuntimeError("format boom")

    class HostileInt(int):
        def __float__(self):  # type: ignore[override]
            raise RuntimeError("int float boom")

    probe = Probe(HostileStr("wall"), HostileFloat(1.5), HostileInt(2), 0)
    assert type(probe.name) is str
    assert type(probe.x) is float
    assert probe.spec() == "wall:1.5,2.0,0.0:p"
    assert ProbeField.from_cli(HostileStr(" u_x ")) is ProbeField.U_X
    # Integer coordinates serialize identically before and after a
    # case-file round trip.
    assert Probe("a", 1, 2, 3).spec() == "a:1.0,2.0,3.0:p"
    assert Probe.from_dict(Probe("a", 1, 2, 3).to_dict()).spec() == "a:1.0,2.0,3.0:p"
    # Format/bidi characters would spoof the CSV/stream framing.
    for bad_name in ("a\u202eb", "a\u200bb", "a\ufeffb"):
        with pytest.raises(ValueError):
            Probe(bad_name, 0.0, 0.0, 0.0)
    catalog = ProbeCatalog([probe])
    assert catalog.csv_path(HostileStr(str(tmp_path / "case.h5"))) == (
        tmp_path / "case.probes.csv"
    )


def test_probe_catalog_and_dict_judge_stored_contents() -> None:
    class HostileList(list):
        def __iter__(self):  # type: ignore[override]
            raise RuntimeError("list iter boom")

    class HostileTuple(tuple):
        def __iter__(self):  # type: ignore[override]
            raise RuntimeError("tuple iter boom")

    class HostileDict(dict):
        def __iter__(self):  # type: ignore[override]
            raise RuntimeError("dict iter boom")

    class HostileEq(str):
        def __eq__(self, other):  # type: ignore[override]
            raise RuntimeError("eq boom")

        __hash__ = str.__hash__  # type: ignore[assignment]

    assert ProbeCatalog(HostileList([Probe("a", 0, 0, 0)])).names() == ["a"]
    assert ProbeCatalog(HostileTuple([Probe("b", 0, 0, 0)])).names() == ["b"]
    rebuilt = Probe.from_dict(HostileDict(name="c", x=0, y=0, z=0))
    assert rebuilt.spec() == "c:0.0,0.0,0.0:p"
    catalog = ProbeCatalog([Probe("a", 0, 0, 0)])
    assert catalog.has(HostileEq("a")) is True
    assert catalog.remove(HostileEq("a")) is True
    # A catalogue mutated behind add() must not serialize duplicates or
    # non-probes to the solver argv.
    catalog = ProbeCatalog([Probe("a", 0, 0, 0)])
    catalog.probes.append(Probe("a", 1, 1, 1))
    with pytest.raises(ValueError):
        catalog.specs()
    catalog.probes = ["x"]  # type: ignore[list-item]
    with pytest.raises(ValueError):
        catalog.specs()


def test_nearest_probe_fails_closed_on_hostile_sequences() -> None:
    from collections.abc import Sequence

    class HostileFloat(float):
        def __float__(self):  # type: ignore[override]
            raise RuntimeError("float boom")

    class HostileSequence(Sequence):
        def __len__(self):
            raise RuntimeError("len boom")

        def __getitem__(self, index):
            raise RuntimeError("get boom")

    assert nearest_probe([(HostileFloat(0.0),)], [1.0], (0.0,)) == 1.0
    with pytest.raises(ValueError):
        nearest_probe(HostileSequence(), [1.0], (0.0,))  # type: ignore[arg-type]
    with pytest.raises(ValueError):
        Probe.from_dict(HostileSequence())  # type: ignore[arg-type]
