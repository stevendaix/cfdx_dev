"""Fail-closed validation for the V25 first-attempt diagnostic.

Producer contract (sst_solver.h / sst_globalization_v25.h): one
SST_JFNK_V22 record at iteration 10 (spatial probe cadence) carrying
0/1 flags, canonical numbers, an ``inf`` best-trial sentinel when no
trial was valid and a trailing ``qualified=0``; transport/gates records
at iteration 10 (the diagnostic max-iteration budget) with
``qualified_bfs=0`` and tolerance 1e-8; only a canonical anchored
rejection record ends the first attempt. A V25 step is accepted only
under the strict gate merit < old*(1-1e-9*alpha), alpha in (0, 1];
unaccepted searches keep alpha=0. Wall correction replaces at most
4 blocks. The final selection never increases merit, and ``none``
keeps it unchanged.
"""

import os
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
from diagnose_bfs_sst_v25 import first_attempt, main


def log(jfnk=None, transport=None, gates=None, prefix="", suffix=None):
    jfnk = jfnk or (
        "SST_JFNK_V22 iteration=10 spatial_probe=1 "
        "spatial_linear_true_relative=0.166 v25_active=1 v25_direction=1 "
        "v25_accepted=1 v25_alpha=0.001 v25_best_trial_merit=0.9259 "
        "v25_wall_corrected=1 old_merit=0.926 new_merit=0.889 "
        "selected=jfnk qualified=0"
    )
    transport = transport or (
        "SST_TRANSPORT_DIAGNOSTIC iteration=10 k_local_relative=0.889 "
        "omega_local_relative=0.2"
    )
    gates = gates or (
        "SST_ACCEPTANCE_GATES iteration=10 tolerance=1e-8 qualified_bfs=0"
    )
    if suffix is None:
        suffix = (
            "CFDX nonlinear iteration 1 rejected; retry=1 alpha_u=1 "
            "alpha_p=1 reason=rollback\n"
            "SST_JFNK_V22 iteration=10 v25_accepted=0 qualified=1"
        )
    return "\n".join(x for x in (prefix, jfnk, transport, gates, suffix) if x)


def test_nominal_and_retry_ignored():
    result = first_attempt(log())
    assert result["v25_physical_log_step_found"] is True
    assert result["v25_log_merit"] == pytest.approx(0.9259)
    assert result["selected_direction"] == "jfnk"
    assert result["sst_full_convergence_certified"] is False


def test_unaccepted_inf_sentinel_reported_as_none():
    text = log().replace(
        "v25_accepted=1 v25_alpha=0.001 v25_best_trial_merit=0.9259",
        "v25_accepted=0 v25_alpha=0 v25_best_trial_merit=inf",
    )
    result = first_attempt(text)
    assert result["v25_physical_log_step_found"] is False
    assert result["v25_log_merit"] is None


@pytest.mark.parametrize(
    "mutate",
    [
        # duplicate key hiding an earlier claim / bare junk / unanchored row
        lambda t: t.replace("qualified=0", "qualified=1 qualified=0"),
        lambda t: t.replace("selected=jfnk", "selected=jfnk junk"),
        lambda t: t.replace("SST_JFNK_V22 iteration=10", "x SST_JFNK_V22 iteration=10"),
        # qualified claim on an earlier row, missing qualified on the row
        lambda t: log(prefix="SST_JFNK_V22 iteration=1 qualified=1"),
        lambda t: t.replace(" qualified=0", ""),
        lambda t: t.replace("qualified_bfs=0", "qualified_bfs=0 qualified_bfs=1"),
        # flags reinterpreted / coerced numbers
        lambda t: t.replace("v25_accepted=1", "v25_accepted=2"),
        lambda t: t.replace("v25_direction=1", "v25_direction=01"),
        lambda t: t.replace("spatial_probe=1", "spatial_probe=1.0"),
        lambda t: t.replace("old_merit=0.926", "old_merit=0_926"),
        lambda t: t.replace("new_merit=0.889", "new_merit=+0.889"),
        lambda t: t.replace("v25_alpha=0.001", "v25_alpha=1e-999"),
        lambda t: t.replace("k_local_relative=0.889", "k_local_relative=-0.1"),
        lambda t: t.replace("tolerance=1e-8", "tolerance=1_0e-9"),
        # merit / alpha coherence
        lambda t: t.replace("old_merit=0.926", "old_merit=-0.926"),
        lambda t: t.replace("new_merit=0.889", "new_merit=0.926"),
        lambda t: t.replace("selected=jfnk", "selected=none"),
        lambda t: t.replace("selected=jfnk", "selected=forged"),
        lambda t: t.replace("v25_alpha=0.001", "v25_alpha=2"),
        lambda t: t.replace("v25_alpha=0.001", "v25_alpha=0"),
        # best trial inside the strict-gate margin is not acceptance
        lambda t: t.replace(
            "v25_best_trial_merit=0.9259", "v25_best_trial_merit=0.9259999999995"
        ),
        # unaccepted search carrying a finite alpha / selected v25
        lambda t: t.replace("v25_accepted=1", "v25_accepted=0"),
        lambda t: (
            t.replace("selected=jfnk", "selected=jfnk_spatial_log_v25")
            .replace("v25_accepted=1", "v25_accepted=0")
            .replace("v25_alpha=0.001", "v25_alpha=0")
        ),
        # direction absent but step accepted; wall count above producer cap
        lambda t: t.replace("v25_direction=1", "v25_direction=0"),
        lambda t: t.replace("v25_wall_corrected=1", "v25_wall_corrected=5"),
        lambda t: t.replace("v25_wall_corrected=1", "v25_wall_corrected=-1"),
        # accepted flag contradicts selection
        lambda t: t.replace("selected=jfnk", "selected=jfnk accepted=0"),
        # second iteration-10 record of any kind before the rejection
        lambda t: log(prefix=log().splitlines()[0]),
        lambda t: t.replace(
            "SST_ACCEPTANCE_GATES",
            "SST_TRANSPORT_DIAGNOSTIC iteration=10 k_local_relative=0.1 "
            "omega_local_relative=0.1\nSST_ACCEPTANCE_GATES",
        ),
        # rejection substring is not a boundary: retry rows stay visible
        lambda t: log(
            suffix="note CFDX nonlinear iteration 1 rejected\n" + log().splitlines()[0]
        ),
        # malformed rejection record
        lambda t: log(suffix="CFDX nonlinear iteration 1 rejected retry=1"),
    ],
)
def test_forged_or_corrupt_evidence_refused(mutate):
    with pytest.raises(ValueError):
        first_attempt(mutate(log()))


def test_selected_none_with_unchanged_merit_and_no_v25_step():
    text = (
        log()
        .replace(
            "v25_accepted=1 v25_alpha=0.001 v25_best_trial_merit=0.9259",
            "v25_accepted=0 v25_alpha=0 v25_best_trial_merit=0.93",
        )
        .replace("new_merit=0.889", "new_merit=0.926")
        .replace("selected=jfnk", "selected=none")
    )
    assert first_attempt(text)["selected_direction"] == "none"


def test_cli_refuses_destructive_output_and_bad_input(tmp_path, capsys):
    source = tmp_path / "log.txt"
    source.write_text(log(), encoding="utf-8")
    assert main([str(source), "--output", str(source)]) == 2
    assert source.read_text(encoding="utf-8") == log()
    out = tmp_path / "out.json"
    assert main([str(source), "--output", str(out)]) == 0
    assert '"selected_direction": "jfnk"' in out.read_text(encoding="utf-8")
    link = tmp_path / "link.json"
    os.symlink(source, link)
    assert main([str(source), "--output", str(link)]) == 2
    bad = tmp_path / "bad.txt"
    bad.write_bytes(b"\xff\xfe")
    assert main([str(bad)]) == 2
    assert main([str(tmp_path / "missing.txt")]) == 2
    capsys.readouterr()
