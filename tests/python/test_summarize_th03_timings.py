"""Timing evidence must distinguish completed attempts and qualified solutions."""

import pytest

from scripts.summarize_th03_timings import summarize


def test_timing_summary_retains_rejected_attempt_scopes():
    log = (
        "TIMING_DETAIL kind=scalar_assembly elapsed_us=100\n"
        "TIMING_DETAIL kind=preconditioner_setup elapsed_us=200\n"
        "TIMING_DETAIL kind=scalar_linear elapsed_us=500\n"
        "TIMING iter=1 total_us=1000 mom_us=500 pres_us=100 sst_us=200 audit_us=50 attempts=2\n"
        "TIMING_DETAIL kind=scalar_assembly elapsed_us=300"
    )
    report = summarize(log, 2.0, False)
    assert report["committed_outer_iterations_observed"] == 1
    assert report["attempts_in_committed_iterations"] == 2
    assert report["detail"]["scalar_assembly"] == {"calls": 2, "seconds": 0.0004}
    assert report["detail"]["preconditioner_setup"]["seconds"] == 0.0002
    assert report["time_to_qualified_solution_seconds"] is None
    assert report["committed_outer_timing_us"]["sst"] == 200
    assert report["detail"]["pressure_assembly"] is None
    assert summarize(log, 2.0, True)["time_to_qualified_solution_seconds"] == 2.0
    certified = summarize(log, 2.0, False, nonlinear_certified=True)
    assert certified["time_to_nonlinear_convergence_seconds"] == 2.0
    assert certified["time_to_qualified_solution_seconds"] is None


def test_no_timing_is_not_a_zero_cost_measurement():
    report = summarize("", 2.0, False)
    assert report["committed_outer_iterations_observed"] is None
    assert report["committed_outer_timing_us"] is None
    assert all(value is None for value in report["detail"].values())


def test_malformed_and_duplicate_records_rejected():
    with pytest.raises(ValueError):
        summarize("TIMING_DETAIL kind=scalar_linear elapsed_us=-1", 1.0, False)
    line = "TIMING iter=1 total_us=1000 mom_us=500 pres_us=100 sst_us=200 audit_us=50 attempts=2"
    with pytest.raises(ValueError):
        summarize(line + "\n" + line, 1.0, False)


def test_batched_scopes_preserve_counts_and_nested_totals():
    detail = (
        "TIMING_DETAIL kind=scalar_assembly elapsed_us=100\n"
        "TIMING_DETAIL kind=scalar_assembly elapsed_us=0\n"
        "TIMING_DETAIL kind=scalar_assembly elapsed_us=200\n"
        "TIMING_DETAIL kind=pressure_linear elapsed_us=400\n"
    )
    mixed = (
        "TIMING_BATCH kind=scalar_assembly calls=3 elapsed_us=300\n"
        "TIMING_DETAIL kind=pressure_linear elapsed_us=400\n"
    )
    assert summarize(detail, 2.0, False) == summarize(mixed, 2.0, False)


@pytest.mark.parametrize(
    "line",
    [
        "TIMING_BATCH kind=scalar_assembly calls=0 elapsed_us=10",
        "TIMING_BATCH kind=scalar_assembly calls=2 elapsed_us=-10",
        "TIMING_BATCH kind=unknown calls=1 elapsed_us=0",
    ],
)
def test_malformed_timing_batches_are_rejected(line):
    with pytest.raises(ValueError, match="Malformed timing batch"):
        summarize(line, 1.0, False)
