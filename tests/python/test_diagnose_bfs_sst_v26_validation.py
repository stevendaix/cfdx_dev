"""Fail-closed validation for the V26 first-attempt diagnostic.

The producer (``sst_solver.h``) emits one ``SST_JFNK_V22`` record per
sampled inner iteration, always ending in ``qualified=0``, with canonical
scientific numbers, 0/1 flags and ``inf`` sentinels for the unaccepted
smooth proposal. Anything else is corrupt or forged evidence and must be
refused instead of reinterpreted: duplicate keys must not let a later
``qualified=0`` hide an earlier claim, a missing/other ``qualified`` is not
an unqualified record, and negative selected merits are not a descent.
"""

import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))
import diagnose_bfs_sst_v26 as v26
from diagnose_bfs_sst_v26 import first_attempt, kv, main


def trace(**overrides):
    fields = {
        "iteration": "10",
        "v26_active": "1",
        "v26_jvp_available": "1",
        "v26_jvp_evaluations": "7",
        "v26_jvp_h1": "0.001",
        "v26_jvp_h2": "0.0001",
        "v26_jvp_h3": "0.00001",
        "v26_jvp_max_disagreement": "0.08",
        "v26_l2_before": "0.6",
        "v26_l2_best_trial": "0.25",
        "v26_l2_accepted": "1",
        "v26_l2_selected": "0.3",
        "v26_linf_selected": "0.7",
        "v26_alpha": "0.5",
        "old_merit": "0.9",
        "new_merit": "0.6",
        "selected": "jfnk",
        "qualified": "0",
    }
    fields.update(overrides)
    body = " ".join(
        f"{key}={value}" for key, value in fields.items() if value is not None
    )
    return f"SST_JFNK_V22 {body}"


def test_nominal_report_unchanged():
    report = first_attempt(trace())
    assert report == {
        "jvp_perturbations": [0.001, 0.0001, 0.00001],
        "maximum_directional_difference": 0.08,
        "l2_before": 0.6,
        "l2_best_trial": 0.25,
        "l2_proposal_physically_admissible": True,
        "selected_solver": "jfnk",
        "physical_linf_before": 0.9,
        "physical_linf_after": 0.6,
        "sst_converged": False,
        "bfs_converged": False,
        "nasa_validated": False,
    }


def test_producer_scientific_and_reason_free_text_accepted():
    log = trace(
        v26_jvp_h1="1.0000000000e-03",
        v26_jvp_h2="1.0000000000e-04",
        v26_jvp_h3="1.0000000000e-05",
        v26_l2_before="6.0000000000e-01",
        accepted="1",
    ).replace(
        " qualified=0",
        " reason=V26 balanced L2 candidate passed physical Linf gate qualified=0",
    )
    assert first_attempt(log)["l2_proposal_physically_admissible"]


def test_unaccepted_smooth_producer_sentinels_accepted():
    log = trace(
        v26_l2_accepted="0",
        v26_l2_selected="inf",
        v26_linf_selected="inf",
        v26_alpha="0",
        v26_l2_best_trial="0.7",  # every trial worse than baseline: legit
    )
    report = first_attempt(log)
    assert not report["l2_proposal_physically_admissible"]
    assert report["l2_best_trial"] == 0.7
    # No valid trial at all: the producer inf sentinel reports as None.
    assert (
        first_attempt(
            trace(
                v26_l2_accepted="0",
                v26_l2_selected="inf",
                v26_linf_selected="inf",
                v26_alpha="0",
                v26_l2_best_trial="inf",
            )
        )["l2_best_trial"]
        is None
    )


@pytest.mark.parametrize(
    "selected",
    [
        "picard",
        "jfnk_block",
        "jfnk_spatial",
        "jfnk_spatial_log_v25",
        "jfnk_smooth_v26",
        "sst_subspace_trust_v27",
        "sst_adaptive_trust_v28",
        "sst_pseudo_transient_v29",
        "sst_coupled_ptc_v30",
    ],
)
def test_current_producer_selected_branches_accepted(selected):
    assert first_attempt(trace(selected=selected))["selected_solver"] == selected


def test_selected_none_with_equal_merits_accepted():
    report = first_attempt(trace(selected="none", new_merit="0.9", accepted="0"))
    assert report["selected_solver"] == "none"


def test_rows_after_canonical_rejection_ignored_and_retry_noise_not_boundary():
    log = (
        "diagnostic retry=10 note=retry=1\n"
        "quoted CFDX nonlinear iteration 1 rejected in prose\n"
        + trace()
        + "\nCFDX nonlinear iteration 1 rejected; retry=1 alpha_u=0.5 reason=boom\n"
        + trace(qualified="1")
    )
    assert first_attempt(log)["selected_solver"] == "jfnk"


@pytest.mark.parametrize(
    "log",
    [
        trace(qualified=None),
        trace(qualified="1"),
        trace(qualified="2"),
        trace(qualified="true"),
        trace(qualified="01"),
        trace().replace("qualified=0", "qualified=1 qualified=0"),
        trace().replace("v26_active=1", "v26_active=0 v26_active=1"),
        trace().replace("selected=jfnk", "selected=none selected=jfnk"),
        trace(iteration="10.5"),
        trace(iteration="0"),
        trace(iteration="-10"),
        trace(iteration="010"),
        "junk " + trace(),
        trace() + " @@garbage@@",
        trace() + "\n" + trace(new_merit="0.1"),  # duplicate candidate iteration
        trace(iteration="20") + "\n" + trace(iteration="10"),  # non-monotonic
        trace(v26_jvp_evaluations="7.0"),
        trace(v26_jvp_evaluations="07"),
        trace(v26_jvp_h1="0.00_1"),
        trace(v26_jvp_h1="+0.001"),
        trace(v26_jvp_h1=".001"),
        trace(v26_jvp_h1="١e-3"),
        trace(v26_jvp_h1="0.5", v26_jvp_h2="0.4", v26_jvp_h3="0.3"),
        trace(v26_jvp_max_disagreement="-0.1"),
        trace(v26_jvp_max_disagreement="1e999"),
        trace(v26_l2_selected="-5"),
        trace(v26_linf_selected="-5"),
        trace(v26_l2_accepted="2"),
        trace(v26_l2_accepted=None),
        trace(v26_l2_accepted="0"),  # finite selected/alpha without acceptance
        trace(v26_alpha="0"),
        trace(v26_alpha="1.5"),
        trace(v26_l2_best_trial="0.55"),  # best trial worse than selected pick
        trace(v26_l2_best_trial="-0.1"),
        trace(selected="none"),  # descent claimed while nothing selected
        trace(accepted="0"),
        trace(accepted="2"),
        trace(selected="none", new_merit="0.9", accepted="1"),
        trace(v26_active="2"),
        trace(v26_jvp_available="true"),
        # A qualified claim on an earlier non-candidate row still refuses.
        "SST_JFNK_V22 iteration=1 v26_active=0 qualified=1\n" + trace(),
        # Malformed anchored rejection record is corrupt evidence.
        "CFDX nonlinear iteration 1 rejected retry=1\n" + trace(),
        trace(old_merit="nan"),
        trace(new_merit="inf"),
        trace(v26_l2_before="0"),
    ],
)
def test_corrupt_or_forged_evidence_refused(log):
    with pytest.raises(ValueError):
        first_attempt(log)


@pytest.mark.parametrize("log", [None, 123, trace().encode(), ["x"]])
def test_non_text_log_refused_cleanly(log):
    with pytest.raises(ValueError):
        first_attempt(log)


def test_kv_rejects_duplicates_and_bare_junk_but_keeps_reason_text():
    with pytest.raises(ValueError):
        kv("SST_JFNK_V22 iteration=10 iteration=11")
    with pytest.raises(ValueError):
        kv("SST_JFNK_V22 iteration=10 junk")
    with pytest.raises(ValueError):
        kv("SST_JFNK_V22 iteration=")
    row = kv("SST_JFNK_V22 iteration=10 reason=some free text qualified=0")
    assert row["iteration"] == "10"
    assert row["qualified"] == "0"


def test_main_returns_int_and_prints_strict_json(tmp_path, capsys):
    log = tmp_path / "run.log"
    log.write_text(trace() + "\n", encoding="utf-8")
    assert main([str(log)]) == 0
    assert '"bfs_converged": false' in capsys.readouterr().out


@pytest.mark.parametrize("argv", [[], ["a", "b"], ["--output", "x"]])
def test_main_bad_argv_is_clean_exit_2(argv, capsys):
    assert main(argv) == 2
    assert "Traceback" not in capsys.readouterr().err


def test_main_missing_directory_and_corrupt_log_exit_2(tmp_path, capsys):
    assert main([str(tmp_path / "absent.log")]) == 2
    assert main([str(tmp_path)]) == 2
    corrupt = tmp_path / "corrupt.log"
    corrupt.write_bytes(b"\xff\xfe" + trace().encode())
    assert main([str(corrupt)]) == 2
    assert "Traceback" not in capsys.readouterr().err


def test_main_fifo_refused_without_blocking(tmp_path):
    fifo = tmp_path / "run.fifo"
    fifo.mkfifo() if hasattr(fifo, "mkfifo") else None
    if not fifo.exists():
        import os

        os.mkfifo(fifo)
    proc = subprocess.run(
        [sys.executable, str(ROOT / "scripts" / "diagnose_bfs_sst_v26.py"), str(fifo)],
        capture_output=True,
        text=True,
        timeout=10,
        check=False,
    )
    assert proc.returncode == 2
    assert "Traceback" not in proc.stderr


def test_log_size_cap_enforced(tmp_path, monkeypatch):
    log = tmp_path / "run.log"
    log.write_text(trace() + "\n", encoding="utf-8")
    monkeypatch.setattr(v26, "_MAX_LOG_BYTES", 16)
    assert main([str(log)]) == 2
