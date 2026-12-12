"""Timing evidence must distinguish completed attempts and qualified solutions."""

import pytest

from scripts.summarize_th03_timings import summarize


def test_timing_summary_retains_rejected_attempt_scopes():
    log = "\n".join(
        [
            "TIMING_DETAIL kind=scalar_assembly elapsed_us=100",
            "TIMING_DETAIL kind=preconditioner_setup elapsed_us=200",
            "TIMING_DETAIL kind=scalar_linear elapsed_us=500",
            "TIMING iter=1 total_us=1000 mom_us=500 pres_us=100 sst_us=200 audit_us=50 attempts=2",
            "TIMING_DETAIL kind=scalar_assembly elapsed_us=300",
        ]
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
