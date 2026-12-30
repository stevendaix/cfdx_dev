from pathlib import Path

import pytest
from cfdx.post import read_monitor_csv, reduce_values


def test_read_monitor_csv(tmp_path: Path) -> None:
    path = tmp_path / "forces.csv"
    path.write_text("time,drag,lift\n0,1,2\n1,3,4\n", encoding="utf-8")
    points = read_monitor_csv(path)
    assert points[1].time == 1
    assert points[1].values["drag"] == 3


def test_read_monitor_csv_requires_time(tmp_path: Path) -> None:
    path = tmp_path / "bad.csv"
    path.write_text("iteration,value\n1,2\n", encoding="utf-8")
    with pytest.raises(ValueError, match="time"):
        read_monitor_csv(path)


def test_reduce_values() -> None:
    assert reduce_values([1, 2, 5]) == {
        "count": 3.0,
        "min": 1.0,
        "max": 5.0,
        "mean": 8 / 3,
    }


def _write_csv(tmp_path: Path, text: str) -> Path:
    path = tmp_path / "monitor.csv"
    path.write_text(text, encoding="utf-8")
    return path


@pytest.mark.parametrize(
    "text",
    [
        "time,time,drag\n0,99,1\n",  # duplicate column silently last-wins
        "time,drag,drag\n0,1,2\n",
        "time,,drag\n0,5,1\n",  # empty column name
        "time,drag\n0,1,999\n",  # extra field
        "time,drag\n0\n",  # missing field
        "time,drag\n,1\n",  # empty time
        "time,drag\nnan,1\n",
        "time,drag\n0,inf\n",
        "time,drag\n0,1e999\n",  # overflows to inf
        "time,drag\n0,1_0\n",  # Python literal underscore
        "time,drag\n-1,1\n",  # negative time
        "time,drag\n2,1\n1,2\n",  # decreasing time
    ],
)
def test_read_monitor_csv_rejects_malformed_rows(tmp_path: Path, text: str) -> None:
    with pytest.raises(ValueError):
        read_monitor_csv(_write_csv(tmp_path, text))


def test_read_monitor_csv_accepts_bom_and_empty_samples(tmp_path: Path) -> None:
    points = read_monitor_csv(_write_csv(tmp_path, "\ufefftime,drag\n0,\n1,2\n"))
    assert [point.time for point in points] == [0.0, 1.0]
    assert points[0].values == {}
    assert points[1].values["drag"] == 2.0


def test_reduce_values_mean_does_not_overflow() -> None:
    assert reduce_values([1e308, 1e308])["mean"] == 1e308
    assert reduce_values([-1e308, -1e308])["mean"] == -1e308
    assert reduce_values([0.0, 0.0])["mean"] == 0.0


@pytest.mark.parametrize(
    "values",
    [[float("nan")], [float("inf")], [True], ["2"], [10**400]],
)
def test_reduce_values_rejects_non_finite_or_non_numeric(values: list) -> None:
    with pytest.raises((TypeError, ValueError)):
        reduce_values(values)


def test_reduce_values_rejects_string_input() -> None:
    with pytest.raises(TypeError):
        reduce_values("123")  # type: ignore[arg-type]


def test_post_boundaries_fail_closed(tmp_path: Path, monkeypatch) -> None:
    import os

    import cfdx.post as post_module
    from cfdx.post import MonitorPoint

    class HostileStr(str):
        def strip(self, *args, **kwargs):  # type: ignore[no-untyped-def]
            raise RuntimeError("boom")

    class HostileFloat(float):
        def __float__(self) -> float:
            raise RuntimeError("boom")

    class HostileDict(dict):
        def items(self):  # type: ignore[no-untyped-def]
            raise RuntimeError("boom")

    class HostilePath(os.PathLike):
        def __fspath__(self) -> str:
            raise RuntimeError("boom")

    # Hostile subclasses are judged on their stored value, never raw.
    assert MonitorPoint(HostileFloat(1), {"drag": HostileFloat(2)}).values == {
        "drag": 2.0
    }
    with pytest.raises((TypeError, ValueError)):
        MonitorPoint(0, {HostileStr("drag"): 1})
    with pytest.raises((TypeError, ValueError)):
        MonitorPoint(0, HostileDict(drag=1))
    with pytest.raises(TypeError):
        read_monitor_csv(HostilePath())  # type: ignore[arg-type]
    # Unclean or unbounded names/columns are rejected, not stored/echoed.
    for bad_name in ("drag\u202e", "dra\ng", "x" * 1025):
        with pytest.raises(ValueError):
            MonitorPoint(0, {bad_name: 1})
        with pytest.raises(ValueError):
            read_monitor_csv(_write_csv(tmp_path, f"time,{bad_name}\n0,1\n"))
    with pytest.raises(ValueError):
        MonitorPoint(0, {f"v{i}": 1 for i in range(4097)})
    # -0.0 time normalizes like the other monitor artifacts.
    import math

    assert math.copysign(1.0, MonitorPoint(-0.0, {}).time) == 1.0
    # Directory, empty and FIFO paths fail cleanly without blocking.
    with pytest.raises(ValueError):
        read_monitor_csv(tmp_path)
    with pytest.raises(ValueError):
        read_monitor_csv("")  # type: ignore[arg-type]
    fifo = tmp_path / "monitor.fifo"
    os.mkfifo(fifo)
    with pytest.raises(ValueError):
        read_monitor_csv(fifo)
    # Oversized numeric tokens are rejected without echoing the token.
    with pytest.raises(ValueError) as excinfo:
        read_monitor_csv(_write_csv(tmp_path, "time,drag\n0," + "1" * 5000 + "\n"))
    assert "1111" not in str(excinfo.value)
    # Row and reduction counts are bounded.
    monkeypatch.setattr(post_module, "_MAX_POINTS", 2)
    with pytest.raises(ValueError):
        read_monitor_csv(_write_csv(tmp_path, "time,drag\n0,1\n1,2\n2,3\n"))
    monkeypatch.setattr(post_module, "_MAX_REDUCED_VALUES", 2)
    with pytest.raises(ValueError):
        reduce_values(iter([1.0, 2.0, 3.0]))

    def hostile_values():  # type: ignore[no-untyped-def]
        yield 1.0
        raise RuntimeError("boom")

    with pytest.raises((TypeError, ValueError)):
        reduce_values(hostile_values())


def test_read_monitor_csv_without_posix_nonblock(tmp_path, monkeypatch):
    import os

    path = _write_csv(tmp_path, "time,drag\n0,3\n")
    with monkeypatch.context() as patch:
        patch.delattr(os, "O_NONBLOCK", raising=False)
        points = read_monitor_csv(path)
        assert points[0].values["drag"] == 3
        with pytest.raises(ValueError, match="directory"):
            read_monitor_csv(tmp_path)
