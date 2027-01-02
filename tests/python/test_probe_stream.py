import pytest
from cfdx.probe_stream import ProbeStreamSample, parse_probe_stream_line


def test_parse_probe_stream_sample_decodes_utf8_name_and_numeric_fields() -> None:
    parsed = parse_probe_stream_line(
        "CFDX_PROBE_SAMPLE_V1\t70726f62652dceb1\tp\tPa\t7\t0.0\t101325.25"
    )

    assert parsed == ProbeStreamSample("probe-α", "p", "Pa", 7, 0.0, 101325.25)


def test_parse_probe_stream_line_ignores_regular_solver_output() -> None:
    assert parse_probe_stream_line("Iteration 7 Time = 0.0") is None
    assert parse_probe_stream_line("CFDX_PROBE_SAMPLE_V10\tanything") is None


@pytest.mark.parametrize(
    "line, message",
    [
        ("CFDX_PROBE_SAMPLE_V1", "7 columns"),
        ("CFDX_PROBE_SAMPLE_V1\tzz\tp\tPa\t1\t0\t2", "name encoding"),
        ("CFDX_PROBE_SAMPLE_V1\tff\tp\tPa\t1\t0\t2", "UTF-8"),
        ("CFDX_PROBE_SAMPLE_V1\t70\t\tPa\t1\t0\t2", "field and unit"),
        ("CFDX_PROBE_SAMPLE_V1\t70\tp\tPa\t-1\t0\t2", "negative"),
        ("CFDX_PROBE_SAMPLE_V1\t70\tp\tPa\t1\tnan\t2", "finite"),
    ],
)
def test_parse_probe_stream_line_rejects_malformed_records(
    line: str, message: str
) -> None:
    with pytest.raises(ValueError, match=message):
        parse_probe_stream_line(line)


def _line(name="70", field="p", unit="Pa", iteration="1", time="0.0", value="2.0"):
    return (
        f"CFDX_PROBE_SAMPLE_V1\t{name}\t{field}\t{unit}\t{iteration}\t{time}\t{value}"
    )


def test_parse_probe_stream_line_tolerates_one_line_terminator() -> None:
    assert parse_probe_stream_line(_line() + "\r\n") == ProbeStreamSample(
        "p", "p", "Pa", 1, 0.0, 2.0
    )


@pytest.mark.parametrize("line", [None, b"CFDX_PROBE_SAMPLE_V1\t70", 7])
def test_parse_probe_stream_line_rejects_non_string_input(line) -> None:
    with pytest.raises(TypeError, match="must be a string"):
        parse_probe_stream_line(line)


@pytest.mark.parametrize(
    "line",
    [
        _line(name="610062"),  # NUL inside the decoded name
        _line(name="610a62"),  # newline inside the decoded name
        _line(name="610962"),  # tab inside the decoded name
        _line(name="61" * 5000),  # unbounded name
        _line(field="p q"),
        _line(field="p\x01"),
        _line(unit="Pa\x7f"),
        _line(iteration="+1"),
        _line(iteration=" 1 "),
        _line(iteration="1_0"),
        _line(iteration="١٢"),
        _line(iteration=str(2**64)),
        _line(iteration="9" * 5000),
        _line(time="-1.0"),
        _line(time="1_0.0"),
        _line(value=" +2.0 "),
        _line(value="1e999"),
    ],
)
def test_parse_probe_stream_line_rejects_non_canonical_records(line: str) -> None:
    with pytest.raises(ValueError):
        parse_probe_stream_line(line)


@pytest.mark.parametrize(
    "args",
    [
        ("", "p", "Pa", 1, 0.0, 1.0),
        ("a\ud800b", "p", "Pa", 1, 0.0, 1.0),
        ("p", "", "Pa", 1, 0.0, 1.0),
        ("p", "p", "Pa", -1, 0.0, 1.0),
        ("p", "p", "Pa", 2**64, 0.0, 1.0),
        ("p", "p", "Pa", 1, -1.0, 1.0),
        ("p", "p", "Pa", 1, float("nan"), 1.0),
        ("p", "p", "Pa", 1, 0.0, float("inf")),
        ("p", "p", "Pa", 1, 0.0, 10**400),
    ],
)
def test_probe_stream_sample_rejects_invalid_values(args) -> None:
    with pytest.raises(ValueError):
        ProbeStreamSample(*args)


@pytest.mark.parametrize(
    "args",
    [
        (None, "p", "Pa", 1, 0.0, 1.0),
        ("p", "p", "Pa", True, 0.0, 1.0),
        ("p", "p", "Pa", 1.5, 0.0, 1.0),
        ("p", "p", "Pa", 1, "0.0", 1.0),
        ("p", "p", "Pa", 1, 0.0, True),
    ],
)
def test_probe_stream_sample_rejects_invalid_types(args) -> None:
    with pytest.raises(TypeError):
        ProbeStreamSample(*args)


def test_probe_stream_sample_name_limit_is_utf8_bytes_not_chars() -> None:
    # The wire encoding caps the name at 4096 UTF-8 bytes; direct
    # construction must apply the same bound, not 4096 characters.
    assert ProbeStreamSample("α" * 2048, "p", "Pa", 1, 0.0, 1.0).name
    with pytest.raises(ValueError, match="too long"):
        ProbeStreamSample("α" * 2049, "p", "Pa", 1, 0.0, 1.0)


def test_probe_stream_sample_hostile_index_raises_type_error() -> None:
    class BoomIndex:
        def __index__(self):
            raise RuntimeError("boom")

    with pytest.raises(TypeError, match="must be an integer"):
        ProbeStreamSample("p", "p", "Pa", BoomIndex(), 0.0, 1.0)


class _HostileStr(str):
    def __hash__(self):
        raise RuntimeError("hash boom")

    def __eq__(self, other):
        raise RuntimeError("eq boom")


def test_probe_stream_sample_normalizes_hostile_text_subclasses() -> None:
    sample = ProbeStreamSample(
        _HostileStr("probe"), _HostileStr("p"), _HostileStr("Pa"), 1, 0.0, 1.0
    )

    assert type(sample.name) is str
    assert type(sample.field) is str
    assert type(sample.unit) is str
    assert hash(sample) == hash(ProbeStreamSample("probe", "p", "Pa", 1, 0.0, 1.0))


def test_probe_stream_sample_lying_text_subclass_cannot_bypass_checks() -> None:
    class LyingStr(str):
        def __len__(self):
            return 1

        def __iter__(self):
            return iter("p")

        def encode(self, *args, **kwargs):
            return b"p"

    with pytest.raises(ValueError):
        ProbeStreamSample(LyingStr("a\x01b" + "x" * 5000), "p", "Pa", 1, 0.0, 1.0)


def test_parse_probe_stream_line_normalizes_hostile_line_subclass() -> None:
    class SplitLie(str):
        def split(self, *args, **kwargs):
            return ["CFDX_PROBE_SAMPLE_V1", "70", _HostileStr("p"), "Pa", "1", "0", "2"]

    # The stored text is unrelated solver output: it must be ignored, not
    # parsed through the overridden split().
    assert parse_probe_stream_line(SplitLie("hello world")) is None
    parsed = parse_probe_stream_line(
        SplitLie("CFDX_PROBE_SAMPLE_V1\t70\tp\tPa\t1\t0.0\t2.0")
    )
    assert parsed == ProbeStreamSample("p", "p", "Pa", 1, 0.0, 2.0)
    assert type(parsed.field) is str


@pytest.mark.parametrize(
    "line",
    [
        _line(name="61e280ae62"),  # U+202E bidi override inside the name
        _line(name="61e280a862"),  # U+2028 line separator inside the name
        _line(name="efbbbf70"),  # U+FEFF BOM prefixing the name
        _line(field="p\u200bq"),  # zero-width space inside the field token
        _line(unit="Pa\u202e"),  # bidi override inside the unit token
    ],
)
def test_parse_probe_stream_line_rejects_format_characters(line: str) -> None:
    with pytest.raises(ValueError):
        parse_probe_stream_line(line)


def test_probe_stream_sample_hostile_number_subclasses_fail_closed() -> None:
    class EvilFloat(float):
        def __float__(self):
            raise RuntimeError("float boom")

    class EvilInt(int):
        def __float__(self):
            raise RuntimeError("int float boom")

    # Judged on the stored value, like probe.py/validation.py: no raw
    # RuntimeError leaks out of the constructor.
    assert ProbeStreamSample("p", "p", "Pa", 1, EvilFloat(0.5), 1.0).time == 0.5
    assert ProbeStreamSample("p", "p", "Pa", 1, 0.0, EvilInt(2)).value == 2.0
