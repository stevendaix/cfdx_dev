import math
import textwrap

import pytest
from cfdx.probe_validation import (
    PROBE_CSV_MAGIC,
    PROBE_CSV_VERSION,
    ProbeSample,
    ProbeSeries,
    _format_probe_csv_value,
    _format_probe_metadata_line,
    read_probe_csv,
    write_probe_csv,
)


def test_probe_series_validates_quantitatively():
    series = ProbeSeries(
        "pressure",
        (0.5, 0.5, 0.5),
        (ProbeSample(1, 0.1, 1.0), ProbeSample(2, 0.2, 1.1)),
    )
    assert series.validate_against((1.0, 1.1), rtol=1e-12) == 0.0


def test_probe_series_rejects_out_of_tolerance():
    series = ProbeSeries("pressure", (0.5,), (ProbeSample(1, 0.1, 1.2),))
    with pytest.raises(ValueError, match="exceeds tolerance"):
        series.validate_against((1.0,), rtol=1e-8)


def test_probe_series_rejects_non_monotonic_samples():
    series = ProbeSeries(
        "pressure", (0.5,), (ProbeSample(2, 0.2, 1.0), ProbeSample(1, 0.1, 1.0))
    )
    with pytest.raises(ValueError, match="monotonic"):
        series.validate_against((1.0, 1.0))


def test_write_probe_csv_emits_native_schema(tmp_path):
    path = write_probe_csv(
        tmp_path / "probes.csv",
        [
            ProbeSeries("pressure", (), (ProbeSample(1, 0.1, 1.0),)),
        ],
    )
    text = path.read_text()
    assert text.startswith(f"# {PROBE_CSV_MAGIC} v{PROBE_CSV_VERSION}\n")
    assert text.splitlines()[1] == "# columns: probe,iteration,time,value"
    assert text.splitlines()[2] == "pressure,1,0.1,1.0"


# Canonical probe-CSV float encoding: shortest round-trip representation with
# Python repr notation (decimal for 10^-4 <= |v| < 10^16, scientific otherwise,
# trailing ".0" for integer magnitudes). The C++ writer is implemented to emit
# these exact tokens, so this table is the shared cross-language contract between
# cfdx.io.probe_csv and cfdx.probe_validation.
CANONICAL_FLOATS = [
    (0.0, "0.0"),
    (1.0, "1.0"),
    (-0.0, "-0.0"),
    (0.1, "0.1"),
    (1.0 / 3.0, "0.3333333333333333"),
    (1e-9, "1e-09"),
    (1e-4, "0.0001"),
    (1e-5, "1e-05"),
    (1e6, "1000000.0"),
    (1e15, "1000000000000000.0"),
    (1e16, "1e+16"),
    (1e17, "1e+17"),
    (1e-308, "1e-308"),
    (123.45678901234568, "123.45678901234568"),
    (math.pi, "3.141592653589793"),
]


def test_canonical_float_format_matches_cpp():
    for value, expected in CANONICAL_FLOATS:
        assert _format_probe_csv_value(value) == expected, value


def test_write_probe_csv_value_encoding_is_canonical(tmp_path):
    series = [
        ProbeSeries(
            "probe",
            (),
            (
                ProbeSample(i, 0.0, value)
                for i, (value, _) in enumerate(CANONICAL_FLOATS, start=1)
            ),
        ),
    ]
    path = write_probe_csv(tmp_path / "probes.csv", series)
    rows = [line for line in path.read_text().splitlines() if not line.startswith("#")]
    for (value, expected), row in zip(CANONICAL_FLOATS, rows):
        # The value column must equal the canonical token shared with the C++
        # writer, and parse back to the identical double.
        assert row.split(",")[3] == expected, (value, row)
        assert float(row.split(",")[3]) == value


def test_write_probe_csv_byte_stable(tmp_path):
    # #828 history contract: strictly increasing iterations and non-decreasing
    # time, so the canonical float tokens are ordered as an increasing time
    # sequence instead of the previously arbitrary decreasing one.
    samples = (
        ProbeSample(1, 1e-9, 0.0),
        ProbeSample(2, 1.0 / 3.0, 1.0 / 3.0),
        ProbeSample(3, 1.0, 123.45678901234568),
    )
    series = [ProbeSeries("u_mag", (), samples)]
    path = write_probe_csv(tmp_path / "probes.csv", series)
    data_rows = []
    for sample in samples:
        time_token = _format_probe_csv_value(sample.time)
        value_token = _format_probe_csv_value(sample.value)
        data_rows.append(f"u_mag,{sample.iteration},{time_token},{value_token}\n")
    header = (
        f"# {PROBE_CSV_MAGIC} v{PROBE_CSV_VERSION}\n"
        "# columns: probe,iteration,time,value\n"
    )
    expected = header + "".join(data_rows)
    assert path.read_text() == expected


def test_write_probe_csv_overwrites_existing_file(tmp_path):
    path = tmp_path / "overwrite.csv"
    write_probe_csv(
        path,
        [
            ProbeSeries("a", (), (ProbeSample(1, 0.0, 1.0),)),
        ],
    )
    assert path.read_text().splitlines()[-1] == "a,1,0.0,1.0"
    # Overwrite with different content; no .tmp may be left behind.
    write_probe_csv(
        path,
        [
            ProbeSeries("b", (), (ProbeSample(1, 0.0, 2.0),)),
        ],
    )
    assert path.read_text().splitlines()[-1] == "b,1,0.0,2.0"
    assert not (tmp_path / "overwrite.csv.tmp").exists()


def test_write_probe_csv_orders_by_name_then_iteration(tmp_path):
    path = write_probe_csv(
        tmp_path / "probes.csv",
        [
            ProbeSeries("zeta", (), (ProbeSample(2, 0.2, 3.0),)),
            ProbeSeries(
                "alpha",
                (),
                (
                    ProbeSample(2, 0.2, 2.0),
                    ProbeSample(1, 0.1, 1.0),
                ),
            ),
        ],
    )
    rows = [line for line in path.read_text().splitlines() if not line.startswith("#")]
    assert rows == [
        "alpha,1,0.1,1.0",
        "alpha,2,0.2,2.0",
        "zeta,2,0.2,3.0",
    ]


def test_read_probe_csv_round_trips(tmp_path):
    series = [
        ProbeSeries(
            "pressure",
            (),
            (
                ProbeSample(1, 0.1, 1.0),
                ProbeSample(2, 0.2, 1.1),
            ),
        ),
        ProbeSeries("u_x", (), (ProbeSample(1, 0.1, 0.5),)),
    ]
    path = write_probe_csv(tmp_path / "probes.csv", series)
    loaded = read_probe_csv(path)
    assert tuple(s.name for s in loaded) == ("pressure", "u_x")
    for original, read_back in zip(series, loaded):
        assert original.name == read_back.name
        assert read_back.point == ()
        assert read_back.samples == original.samples


def test_read_probe_csv_parses_native_c_format(tmp_path):
    # Hand-written bytes in the exact format cfdx::io::write_probe_csv produces:
    # shortest round-trip floats with a decimal point, max_iterations ordering.
    csv = tmp_path / "from_cpp.csv"
    csv.write_text(
        textwrap.dedent("""\
        # cfdx-probe-csv v1
        # columns: probe,iteration,time,value
        pressure,1,0.5,0.3333333333333333
        pressure,2,0.5,0.3333333333333333
        u_mag,1,0.5,0.0
    """)
    )
    loaded = read_probe_csv(csv)
    assert len(loaded) == 2
    pressure, u_mag = loaded
    assert pressure.name == "pressure"
    assert len(pressure.samples) == 2
    assert pressure.samples[0].value == pytest.approx(1.0 / 3.0)
    assert u_mag.samples[0].value == 0.0


@pytest.mark.parametrize(
    "bad",
    [
        "pressure",
        "pressure,1,0,0.1,x",
    ],
)
def test_read_probe_csv_rejects_bad_row(tmp_path, bad):
    csv = tmp_path / "bad.csv"
    csv.write_text(
        f"# {PROBE_CSV_MAGIC} v{PROBE_CSV_VERSION}\n# columns: probe,iteration,time,value\n{bad}\n"
    )
    with pytest.raises(ValueError, match="four columns"):
        read_probe_csv(csv)


def test_read_probe_csv_rejects_missing_magic(tmp_path):
    csv = tmp_path / "not_probe.csv"
    csv.write_text("pressure,1,0.0,1.0\n")
    with pytest.raises(ValueError, match="not a CFDX probe CSV"):
        read_probe_csv(csv)


def test_read_probe_csv_rejects_unsupported_version(tmp_path):
    csv = tmp_path / "v9.csv"
    csv.write_text(
        f"# {PROBE_CSV_MAGIC} v9\n# columns: probe,iteration,time,value\nx,1,0,0.0\n"
    )
    with pytest.raises(ValueError, match="unsupported probe CSV version"):
        read_probe_csv(csv)


def test_read_probe_csv_rejects_non_numeric_value(tmp_path):
    csv = tmp_path / "nan_value.csv"
    csv.write_text(
        f"# {PROBE_CSV_MAGIC} v{PROBE_CSV_VERSION}\n# columns: probe,iteration,time,value\npressure,1,0.0,notanumber\n"
    )
    with pytest.raises(ValueError, match="non-numeric"):
        read_probe_csv(csv)


def test_read_probe_csv_rejects_no_samples(tmp_path):
    csv = tmp_path / "empty.csv"
    csv.write_text(
        f"# {PROBE_CSV_MAGIC} v{PROBE_CSV_VERSION}\n# columns: probe,iteration,time,value\n"
    )
    with pytest.raises(ValueError, match="no samples"):
        read_probe_csv(csv)


def test_read_probe_csv_rejects_non_monotonic_samples(tmp_path):
    """A probe history whose physical time rewinds between iterations is invalid.

    Iteration ordering is structural (the reader sorts by iteration), but the
    physical time must still move forward with each successive iteration: a
    solver that rewinds the clock between two iterations is emitting an
    inconsistent history that the reader must reject.
    """
    csv = tmp_path / "non_mono.csv"
    csv.write_text(
        "# cfdx-probe-csv v1\n"
        "# columns: probe,iteration,time,value\n"
        "pressure,1,0.2,1.0\n"
        "pressure,2,0.1,1.0\n"
    )
    with pytest.raises(ValueError, match="monotonic"):
        read_probe_csv(csv)


@pytest.mark.parametrize("bad_name", ["", "has,comma", "has\nnewline"])
def test_write_probe_csv_rejects_bad_name(tmp_path, bad_name):
    with pytest.raises(
        ValueError,
        match="probe name must not be empty" if not bad_name else "comma or newline",
    ):
        write_probe_csv(
            tmp_path / "bad.csv",
            [
                ProbeSeries(bad_name, (), (ProbeSample(1, 0.0, 1.0),)),
            ],
        )


def test_write_probe_csv_rejects_empty_series(tmp_path):
    with pytest.raises(ValueError, match="at least one probe series"):
        write_probe_csv(tmp_path / "empty.csv", [])


def test_write_probe_csv_rejects_nonfinite_value(tmp_path):
    with pytest.raises(ValueError, match="non-finite"):
        write_probe_csv(
            tmp_path / "bad.csv",
            [
                ProbeSeries("p", (), (ProbeSample(1, 0.0, math.inf),)),
            ],
        )


def test_read_probe_csv_rejects_bad_columns_header(tmp_path):
    csv = tmp_path / "bad_columns.csv"
    csv.write_text(
        f"# {PROBE_CSV_MAGIC} v{PROBE_CSV_VERSION}\n# columns: foo,bar,baz,qux\nx,1,0,0.0\n"
    )
    with pytest.raises(ValueError, match="column header mismatch"):
        read_probe_csv(csv)


def test_read_probe_csv_rejects_missing_columns_header(tmp_path):
    csv = tmp_path / "no_columns.csv"
    csv.write_text(f"# {PROBE_CSV_MAGIC} v{PROBE_CSV_VERSION}\nx,1,0.0,0.0\n")
    with pytest.raises(ValueError, match="missing the # columns: header"):
        read_probe_csv(csv)


def test_probe_metadata_line_matches_native_writer_format() -> None:
    # The C++ writer emits `# probe <name> at <x>,<y>,<z> field=<cli> unit=<u>`
    # with canonical float coordinates; the Python helper reproduces it verbatim.
    assert _format_probe_metadata_line("pressure", (0.5, 0.5, 0.5), "p", "Pa") == (
        "# probe pressure at 0.5,0.5,0.5 field=p unit=Pa"
    )
    tiny = 1e-9
    assert _format_probe_metadata_line("u", (tiny, 1e16, 0.0), "u_mag", "m/s") == (
        "# probe u at 1e-09,1e+16,0.0 field=u_mag unit=m/s"
    )


def test_write_probe_csv_emits_probe_metadata(tmp_path) -> None:
    path = write_probe_csv(
        tmp_path / "probes.csv",
        [
            ProbeSeries(
                "pressure",
                (0.5, 0.5, 0.5),
                (ProbeSample(1, 0.1, 1.0),),
                field="p",
                unit="Pa",
            ),
            ProbeSeries(
                "u_mag",
                (1.0, 0.0, 0.0),
                (ProbeSample(1, 0.1, 0.5),),
                field="u_mag",
                unit="m/s",
            ),
        ],
    )
    lines = path.read_text().splitlines()
    # Metadata lines sit between the columns header and the first data row,
    # ordered by probe name to match the native writer.
    assert lines[0] == f"# {PROBE_CSV_MAGIC} v{PROBE_CSV_VERSION}"
    assert lines[1] == "# columns: probe,iteration,time,value"
    assert lines[2] == "# probe pressure at 0.5,0.5,0.5 field=p unit=Pa"
    assert lines[3] == "# probe u_mag at 1.0,0.0,0.0 field=u_mag unit=m/s"
    assert lines[4] == "pressure,1,0.1,1.0"
    assert lines[5] == "u_mag,1,0.1,0.5"


def test_read_probe_csv_round_trips_metadata(tmp_path) -> None:
    original = [
        ProbeSeries(
            "pressure",
            (0.5, 0.5, 0.5),
            (
                ProbeSample(1, 0.1, 1.0),
                ProbeSample(2, 0.2, 1.1),
            ),
            field="p",
            unit="Pa",
        ),
        ProbeSeries(
            "u_mag",
            (1.0, 0.0, 0.0),
            (ProbeSample(1, 0.1, 0.5),),
            field="u_mag",
            unit="m/s",
        ),
    ]
    path = write_probe_csv(tmp_path / "probes.csv", original)
    loaded = read_probe_csv(path)
    assert [(s.name, s.point, s.field, s.unit) for s in loaded] == [
        ("pressure", (0.5, 0.5, 0.5), "p", "Pa"),
        ("u_mag", (1.0, 0.0, 0.0), "u_mag", "m/s"),
    ]
    for original_series, loaded_series in zip(original, loaded):
        assert loaded_series.samples == original_series.samples


def test_read_probe_csv_ignores_metadata_when_unavailable(tmp_path) -> None:
    csv = tmp_path / "legacy.csv"
    csv.write_text(
        textwrap.dedent("""\
        # cfdx-probe-csv v1
        # columns: probe,iteration,time,value
        pressure,1,0.5,0.3333333333333333
    """)
    )
    loaded = read_probe_csv(csv)
    assert loaded[0].point == ()
    assert loaded[0].field is None
    assert loaded[0].unit is None


def test_probe_sample_and_series_reject_malformed_values() -> None:
    # Bool/float/string iterations and non-finite times used to be accepted
    # (NaN comparisons are false) and then written as unreadable CSV rows.
    for bad_sample in (
        lambda: ProbeSample(True, 0.0, 1.0),
        lambda: ProbeSample(1.5, 0.0, 1.0),
        lambda: ProbeSample("1", 0.0, 1.0),
        lambda: ProbeSample(-1, 0.0, 1.0),
        lambda: ProbeSample(1, math.nan, 1.0),
        lambda: ProbeSample(1, 0.0, math.inf),
        lambda: ProbeSample(1, 0.0, 10**400),
        lambda: ProbeSample(1, True, 1.0),
    ):
        with pytest.raises((TypeError, ValueError)):
            bad_sample()
    for bad_series in (
        lambda: ProbeSeries(123, (), (ProbeSample(1, 0.0, 1.0),)),
        lambda: ProbeSeries(
            "p", "abc", (ProbeSample(1, 0.0, 1.0),), field="p", unit="Pa"
        ),
        lambda: ProbeSeries(
            "p", (True, 0, 0), (ProbeSample(1, 0.0, 1.0),), field="p", unit="Pa"
        ),
        lambda: ProbeSeries("p", (), None),
        lambda: ProbeSeries("p", (), (object(),)),
        lambda: ProbeSeries(
            "p", (0, 0, 0), (ProbeSample(1, 0.0, 1.0),), field=123, unit="Pa"
        ),
    ):
        with pytest.raises((TypeError, ValueError)):
            bad_series()
    # Mutable caller containers are copied into immutable tuples.
    point = [0, 0, 0]
    samples = [ProbeSample(1, 0, 1)]
    series = ProbeSeries("p", point, samples, field="p", unit="Pa")
    point[0] = 99
    samples.append(ProbeSample(2, 1, 2))
    assert series.point == (0.0, 0.0, 0.0)
    assert len(series.samples) == 1


def test_probe_validation_rejects_bad_reference_and_tolerances() -> None:
    series = ProbeSeries("p", (), (ProbeSample(1, 0.0, 100.0),))
    # NaN/infinite tolerances silently passed every comparison.
    for kwargs in (
        {"atol": math.nan},
        {"rtol": math.nan},
        {"atol": math.inf},
        {"atol": -1.0},
        {"atol": "x"},
        {"atol": 10**400},
    ):
        with pytest.raises((TypeError, ValueError)):
            series.validate_against((1.0,), **kwargs)
    for reference in ("1", (True,), (10**400,), None, (math.nan,)):
        with pytest.raises((TypeError, ValueError)):
            series.max_relative_error(reference)


def test_write_probe_csv_generator_keeps_metadata(tmp_path) -> None:
    # The series iterable was consumed twice, so a generator lost its
    # metadata line on the second pass.
    path = write_probe_csv(
        tmp_path / "gen.csv",
        (
            series
            for series in [
                ProbeSeries(
                    "p", (0, 0, 0), (ProbeSample(1, 0.0, 1.0),), field="p", unit="Pa"
                )
            ]
        ),
    )
    loaded = read_probe_csv(path)
    assert loaded[0].point == (0.0, 0.0, 0.0)
    assert loaded[0].field == "p"


def test_write_probe_csv_rejects_unrepresentable_series(tmp_path) -> None:
    with pytest.raises(ValueError, match="must not start with '#'"):
        write_probe_csv(
            tmp_path / "hash.csv", [ProbeSeries("#p", (), (ProbeSample(1, 0.0, 1.0),))]
        )
    with pytest.raises(ValueError, match="no samples"):
        write_probe_csv(tmp_path / "empty.csv", [ProbeSeries("p", (), ())])
    with pytest.raises(ValueError, match="no samples"):
        write_probe_csv(
            tmp_path / "mixed.csv",
            [
                ProbeSeries("empty", (), ()),
                ProbeSeries("full", (), (ProbeSample(1, 0.0, 1.0),)),
            ],
        )
    # A newline in field/unit is now rejected at construction (clean
    # text), before the writer's surrounding-whitespace guard.
    with pytest.raises(ValueError, match="clean text"):
        ProbeSeries(
            "p",
            (0, 0, 0),
            (ProbeSample(1, 0.0, 1.0),),
            field="p\nx,1,0,9",
            unit="Pa",
        )
    with pytest.raises(ValueError, match="field/unit"):
        write_probe_csv(
            tmp_path / "padded.csv",
            [
                ProbeSeries(
                    "p",
                    (0, 0, 0),
                    (ProbeSample(1, 0.0, 1.0),),
                    field=" p",
                    unit="Pa",
                )
            ],
        )
    with pytest.raises(TypeError, match="sequence of probe series"):
        write_probe_csv(tmp_path / "none.csv", None)


def test_write_probe_json_rejects_bad_max_samples(tmp_path) -> None:
    from cfdx.probe_validation import write_probe_json

    series = [
        ProbeSeries("p", (0, 0, 0), (ProbeSample(1, 0.0, 1.0),), field="p", unit="Pa")
    ]
    for bad in (True, 0.5, math.nan, "2", 0, -1):
        with pytest.raises(ValueError, match="max_samples_per_probe"):
            write_probe_json(tmp_path / "bad.json", series, max_samples_per_probe=bad)


@pytest.mark.parametrize(
    "text,match",
    [
        (
            "# probe p at nan,inf,0 field=p unit=Pa\np,1,0,1\n",
            "malformed probe metadata",
        ),
        ("# probe p at 0,0,0 field= unit=\np,1,0,1\n", "malformed probe metadata"),
        ("# probe p at 0,0 field=p unit=Pa\np,1,0,1\n", "malformed probe metadata"),
        (
            (
                "# probe p at 0,0,0 field=p unit=Pa\n"
                "# probe p at 9,9,9 field=q unit=bar\np,1,0,1\n"
            ),
            "duplicate probe metadata",
        ),
        ("# probe ghost at 0,0,0 field=p unit=Pa\np,1,0,1\n", "unknown probe"),
        ("# cfdx-probe-csv v9\np,1,0,1\n", "duplicate probe CSV header"),
        ("p,1_0,0,1\n", "non-integer iteration"),
        ("p,+1,0,1\n", "non-integer iteration"),
        ("p,1,1_0,1\n", "non-numeric"),
        ("p,1,0,nan\n", "non-numeric"),
    ],
)
def test_read_probe_csv_rejects_malformed_metadata_and_tokens(
    tmp_path, text, match
) -> None:
    csv = tmp_path / "bad.csv"
    csv.write_text(
        f"# {PROBE_CSV_MAGIC} v{PROBE_CSV_VERSION}\n"
        "# columns: probe,iteration,time,value\n" + text
    )
    with pytest.raises(ValueError, match=match):
        read_probe_csv(csv)


def test_read_probe_csv_rejects_data_before_headers(tmp_path) -> None:
    csv = tmp_path / "early.csv"
    csv.write_text(
        "p,1,0,1\n"
        f"# {PROBE_CSV_MAGIC} v{PROBE_CSV_VERSION}\n"
        "# columns: probe,iteration,time,value\n"
    )
    with pytest.raises(ValueError, match="not a CFDX probe CSV"):
        read_probe_csv(csv)


def test_probe_paths_reject_malformed_at_the_boundary(tmp_path, monkeypatch):
    from cfdx.probe_validation import write_probe_json

    monkeypatch.chdir(tmp_path)
    series = [
        ProbeSeries("p", (0, 0, 0), (ProbeSample(1, 0.0, 1.0),), field="p", unit="Pa")
    ]

    class _PathLike:
        def __init__(self, value):
            self.value = value

        def __fspath__(self):
            return self.value

    class _HostileStr(str):
        def strip(self, *args):
            raise RuntimeError("hostile strip")

    # Direct access used a bare Path(): "" became "." (IsADirectoryError),
    # "   " silently created a blank-named file, control/format names were
    # written/read back, and int/bytes/exotic PathLike results, surrogates
    # and over-long paths leaked raw TypeError/UnicodeEncodeError/OSError
    # where the application facade already raises ValueError.
    for bad in (
        "",
        "   ",
        123,
        None,
        b"/tmp/probes.csv",
        _PathLike(b"/tmp/probes.csv"),
        _PathLike(123),
        _PathLike(""),
        "a\x00b",
        "a\nb",
        "a\u202eb",
        "a\ud800b",
        "a" * 5000,
        _HostileStr(str(tmp_path / "probes.csv")),
    ):
        with pytest.raises(ValueError, match="probe export path"):
            write_probe_csv(bad, series)
        with pytest.raises(ValueError, match="probe export path"):
            write_probe_json(bad, series)
        with pytest.raises(ValueError, match="probe results path"):
            read_probe_csv(bad)
    assert list(tmp_path.iterdir()) == []
    # An existing file whose name is not clean text is rejected too.
    newline_file = tmp_path / "a\nb.csv"
    newline_file.write_text(
        f"# {PROBE_CSV_MAGIC} v{PROBE_CSV_VERSION}\n"
        "# columns: probe,iteration,time,value\np,1,0,1\n",
        encoding="utf-8",
    )
    with pytest.raises(ValueError, match="probe results path"):
        read_probe_csv(newline_file)
    # Well-formed but missing/wrong-kind keeps the OSError contract, and
    # clean str/Path destinations still round-trip.
    with pytest.raises(FileNotFoundError):
        read_probe_csv(tmp_path / "missing.csv")
    with pytest.raises(IsADirectoryError):
        write_probe_csv(tmp_path, series)
    destination = write_probe_csv(str(tmp_path / "ok.csv"), series)
    assert read_probe_csv(destination)[0].name == "p"


def test_probe_labels_must_be_clean_text(tmp_path):
    # A vertical tab / NEL / line separator in a name or field was written
    # to CSV but split into two lines by the reader; a lone surrogate
    # raised a raw UnicodeEncodeError (CSV) or produced a lone-surrogate
    # JSON escape; other control/format characters built series the probe
    # definition, live stream and plot layers all reject.
    for bad_name in (
        "p\x0bq",
        "p\x85q",
        "p\u2028q",
        "p\tq",
        "p\x00q",
        "p\u202eq",
        "p\ud800q",
    ):
        with pytest.raises(ValueError, match="clean text"):
            ProbeSeries(bad_name, (), (ProbeSample(1, 0.0, 1.0),))
    for kwargs in (
        {"field": "p\x0bq", "unit": "Pa"},
        {"field": "p", "unit": "P\u2028a"},
        {"field": "p", "unit": "Pa\ud800"},
    ):
        with pytest.raises(ValueError, match="clean text"):
            ProbeSeries("p", (0, 0, 0), (ProbeSample(1, 0.0, 1.0),), **kwargs)

    class _HostileStr(str):
        def __len__(self):
            raise RuntimeError("hostile len")

    with pytest.raises(TypeError, match="probe name must be a string"):
        ProbeSeries(_HostileStr("p"), (), (ProbeSample(1, 0.0, 1.0),))
    # The reader rejects the same labels coming from a file.
    csv = tmp_path / "tab_name.csv"
    csv.write_text(
        f"# {PROBE_CSV_MAGIC} v{PROBE_CSV_VERSION}\n"
        "# columns: probe,iteration,time,value\np\tq,1,0,1\n",
        encoding="utf-8",
    )
    with pytest.raises(ValueError, match="clean text"):
        read_probe_csv(csv)


def test_probe_containers_reject_mapping_and_bytearray(tmp_path):
    # A Mapping iterates its keys: {0: x, 1: y, 2: z} silently became the
    # coordinates (0, 1, 2), and a samples/series mapping silently kept
    # only its keys. bytearray iterated byte values as coordinates.
    sample = ProbeSample(1, 0.0, 1.0)
    with pytest.raises(TypeError, match="sequence of coordinates"):
        ProbeSeries("p", {0: 9.0, 1: 9.0, 2: 9.0}, (sample,))
    with pytest.raises(TypeError, match="sequence of coordinates"):
        ProbeSeries("p", bytearray(b"\x01\x02\x03"), (sample,))
    with pytest.raises(TypeError, match="sequence of ProbeSample"):
        ProbeSeries("p", (), {sample: "x"})
    series = ProbeSeries("p", (), (sample,))
    with pytest.raises(TypeError, match="sequence of probe series"):
        write_probe_csv(tmp_path / "mapping.csv", {series: "x"})
    with pytest.raises(TypeError, match="sequence of finite numbers"):
        series.max_relative_error(bytearray(b"\x01"))


def test_probe_values_reject_hostile_and_oversized(tmp_path):
    from cfdx.probe_validation import write_probe_json

    class _HostileFloat(float):
        def __float__(self):
            raise RuntimeError("hostile float")

    class _HostileRepr:
        def __repr__(self):
            raise RuntimeError("hostile repr")

    class _HostileInt(int):
        def __int__(self):
            raise RuntimeError("hostile int")

        def __le__(self, other):
            raise RuntimeError("hostile le")

    # Hostile __float__/__repr__ leaked raw RuntimeError out of validation.
    with pytest.raises(ValueError, match="finite number"):
        ProbeSample(1, _HostileFloat(0.5), 1.0)
    with pytest.raises(TypeError, match="finite number"):
        ProbeSample(1, _HostileRepr(), 1.0)
    with pytest.raises(TypeError, match="non-negative integer"):
        ProbeSample(_HostileRepr(), 0.0, 1.0)
    # An int subclass is normalized to its exact value, bypassing hostile
    # __int__/comparison overrides.
    assert ProbeSample(_HostileInt(3), 0.0, 1.0).iteration == 3
    series = [
        ProbeSeries("p", (0, 0, 0), (ProbeSample(1, 0.0, 1.0),), field="p", unit="Pa")
    ]
    write_probe_json(
        tmp_path / "hostile.json", series, max_samples_per_probe=_HostileInt(5)
    )
    # The native iteration counter is a size_t: 2**64 cannot round-trip
    # through the native schema (live stream and plot already bound it).
    assert ProbeSample(2**64 - 1, 0.0, 1.0).iteration == 2**64 - 1
    with pytest.raises(ValueError, match="size_t"):
        ProbeSample(2**64, 0.0, 1.0)
    csv = tmp_path / "oversized_iteration.csv"
    csv.write_text(
        f"# {PROBE_CSV_MAGIC} v{PROBE_CSV_VERSION}\n"
        f"# columns: probe,iteration,time,value\np,{2**64},0,1\n",
        encoding="utf-8",
    )
    with pytest.raises(ValueError, match="size_t"):
        read_probe_csv(csv)
