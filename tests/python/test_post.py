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
