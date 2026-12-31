"""Fail-closed validation for the V34 BFS SST branch-preconditioner A/B proof.

Producer contract (``sst_solver.h`` / ``steady_incompressible_solver.h``):
``SST_JFNK_V22`` and ``SST_BRANCH_PRECOND_V34`` rows end with
``qualified=0``; ``SST_ACCEPTANCE_GATES`` rows end with
``qualified_bfs=0``; ``SST_TRANSPORT_DIAGNOSTIC`` rows carry no sentinel.
The V34 row reports ``evaluated``/``corrected``/``skipped_switch``/
``skipped_nonsmooth``/``skipped_singular``/``max_difference``/
``max_unilateral_gap``/``cells`` for at most two sampled cells, five
residual evaluations per non-switch-skipped cell. The first outer attempt
ends at the canonical ``CFDX nonlinear iteration 1 rejected; retry=N``
record. Corrupt or forged evidence is refused instead of reinterpreted.
"""

import json
import os
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
import diagnose_bfs_sst_v34 as diag
from diagnose_bfs_sst_v34 import compare, main, verify_cases

FLAG = "sst_branch_preconditioner_v34_experimental"


def log(v34=False, merit="8.890000000e-01"):
    common = (
        "SST_JFNK_V22 iteration=10 selected=jfnk accepted=1 "
        "reason=none qualified=0\n"
        f"SST_TRANSPORT_DIAGNOSTIC iteration=10 k_local_relative={merit} "
        "omega_local_relative=2.000000000e-01\n"
        "SST_ACCEPTANCE_GATES iteration=10 inner_converged=0 "
        "line_accepted=0 finite=1 outer_update_ok=0 "
        "returned_equations_ok=0 tolerance=1.000000000000e-08 "
        "qualified_bfs=0\n"
    )
    if v34:
        common += (
            "SST_BRANCH_PRECOND_V34 iteration=10 evaluated=10 corrected=0 "
            "skipped_switch=0 skipped_nonsmooth=0 skipped_singular=0 "
            "max_difference=2.7815900000e-03 "
            "max_unilateral_gap=1.0000000000e-03 cells=341,329 qualified=0\n"
        )
    return common + (
        "CFDX nonlinear iteration 1 rejected; retry=1 "
        "alpha_u=5.000000e-01 alpha_p=5.000000e-01 reason=stall\n"
    )


def test_nominal_report_unchanged():
    report = compare(log(), log(True))
    assert report == {
        "status": "NOT_CONVERGED_FIRST_OUTER_REJECTED",
        "iteration": 10,
        "same_physical_threshold": 1e-8,
        "baseline_merit": 0.889,
        "experimental_merit": 0.889,
        "merit_difference": 0.0,
        "selected_baseline": "jfnk",
        "selected_experimental": "jfnk",
        "cells": "341,329",
        "corrected_blocks": 0,
        "maximum_relative_difference": 0.00278159,
        "maximum_unilateral_gap": 0.001,
        "source": "first_outer_attempt_only",
    }


@pytest.mark.parametrize(
    "mutate",
    [
        # duplicate keys: last value must not hide the first claim
        lambda t: t.replace("qualified=0", "qualified=1 qualified=0", 1),
        lambda t: t.replace("cells=341,329", "cells=1 cells=341,329"),
        lambda t: t.replace("selected=jfnk", "selected=none selected=jfnk"),
        lambda t: t.replace("iteration=10 selected", "iteration=9 iteration=10 s"),
        # junk tokens / unanchored, glued or bare records
        lambda t: t.replace("cells=341,329 qualified=0", "cells=341,329 junk"),
        lambda t: t.replace(
            "SST_BRANCH_PRECOND_V34 iteration", "x SST_BRANCH_PRECOND_V34 iteration"
        ),
        lambda t: t.replace("SST_JFNK_V22 iteration", "SST_JFNK_V22X iteration"),
        lambda t: t.replace("CFDX nonlinear", "SST_BRANCH_PRECOND_V34\nCFDX nonlinear"),
        lambda t: t.replace("reason=none", "reason=none SST_ACCEPTANCE_GATES"),
        # qualification sentinels missing, asserted or smuggled elsewhere
        lambda t: t.replace(" cells=341,329 qualified=0", " cells=341,329"),
        lambda t: t.replace("cells=341,329 qualified=0", "cells=341,329 qualified=1"),
        lambda t: t.replace("reason=none qualified=0", "reason=none"),
        lambda t: t.replace("qualified_bfs=0", "qualified_bfs=0 qualified=1"),
        lambda t: t.replace(
            "omega_local_relative=2.000000000e-01",
            "omega_local_relative=2.000000000e-01 qualified=1",
        ),
        lambda t: t.replace(
            "omega_local_relative=2.000000000e-01",
            "omega_local_relative=2.000000000e-01 qualified_bfs=1",
        ),
        # a qualified row at another iteration is still forged evidence
        lambda t: "SST_JFNK_V22 iteration=1 selected=none qualified=1\n" + t,
        lambda t: (
            "SST_BRANCH_PRECOND_V34 iteration=1 evaluated=5 corrected=0 "
            "skipped_switch=0 skipped_nonsmooth=0 skipped_singular=0 "
            "max_difference=0 max_unilateral_gap=0 cells=341 qualified=1\n" + t
        ),
        # V34 row in the control log would contaminate the A/B proof
        # (applied to the experiment here as a second, earlier sample)
        lambda t: t.replace(
            "SST_BRANCH_PRECOND_V34 iteration=10",
            "SST_BRANCH_PRECOND_V34 iteration=10",
        ).replace("evaluated=10", "evaluated=10 evaluated=10"),
        # missing producer fields of the V34 row
        lambda t: t.replace(" skipped_switch=0", ""),
        lambda t: t.replace(" skipped_singular=0", ""),
        lambda t: t.replace(" skipped_nonsmooth=0", ""),
        lambda t: t.replace(" corrected=0", ""),
        lambda t: t.replace(" max_difference=2.7815900000e-03", ""),
        # coerced / non-canonical counts and numbers
        lambda t: t.replace("evaluated=10", "evaluated=+10"),
        lambda t: t.replace("evaluated=10", "evaluated=010"),
        lambda t: t.replace("evaluated=10", "evaluated=1_0"),
        lambda t: t.replace("evaluated=10", "evaluated=-10"),
        lambda t: t.replace("evaluated=10", "evaluated=0"),
        lambda t: t.replace("evaluated=10", "evaluated=15"),
        lambda t: t.replace("corrected=0", "corrected=3"),
        lambda t: t.replace("corrected=0", "corrected=01"),
        lambda t: t.replace("skipped_switch=0", "skipped_switch=3"),
        lambda t: t.replace("skipped_nonsmooth=0", "skipped_nonsmooth=2"),
        lambda t: t.replace("max_difference=2.7815900000e-03", "max_difference=-1"),
        lambda t: t.replace("max_difference=2.7815900000e-03", "max_difference=1e-999"),
        lambda t: t.replace(
            "max_unilateral_gap=1.0000000000e-03", "max_unilateral_gap=inf"
        ),
        lambda t: t.replace("k_local_relative=8.890000000e-01", "k_local_relative=-1"),
        lambda t: t.replace("k_local_relative=8.890000000e-01", "k_local_relative=0_0"),
        lambda t: t.replace("k_local_relative=8.890000000e-01", "k_local_relative=+1"),
        lambda t: t.replace(
            "k_local_relative=8.890000000e-01", "k_local_relative=1e-999"
        ),
        lambda t: t.replace("tolerance=1.000000000000e-08", "tolerance=1_0e-9"),
        lambda t: t.replace("tolerance=1.000000000000e-08", "tolerance=0"),
        # cells list must be canonical producer ids, at most two, distinct
        lambda t: t.replace("cells=341,329", "cells=0341,329"),
        lambda t: t.replace("cells=341,329", "cells=341,341"),
        lambda t: t.replace("cells=341,329", "cells=341,329,7"),
        lambda t: t.replace("cells=341,329", "cells=341,"),
        lambda t: t.replace("cells=341,329", "cells=4096,329"),
        lambda t: t.replace("cells=341,329", "cells=-1,329"),
        # selected branch / accepted flag reinterpreted
        lambda t: t.replace("selected=jfnk", "selected=forged"),
        lambda t: t.replace("accepted=1", "accepted=0"),
        lambda t: t.replace("accepted=1", "accepted=01"),
        lambda t: t.replace("selected=jfnk", "selected=none"),
        # gate flags reinterpreted or missing
        lambda t: t.replace("outer_update_ok=0", "outer_update_ok=00"),
        lambda t: t.replace(" outer_update_ok=0", ""),
        lambda t: t.replace("qualified_bfs=0", "qualified_bfs=00"),
        # rejection record: substring, wrong iteration or malformed retry
        lambda t: t.replace(
            "CFDX nonlinear iteration 1 rejected; retry=1",
            "note CFDX nonlinear iteration 1 rejected; retry=1",
        ),
        lambda t: t.replace(
            "CFDX nonlinear iteration 1 rejected; retry=1",
            "CFDX nonlinear iteration 2 rejected; retry=1",
        ),
        lambda t: t.replace("rejected; retry=1", "rejected; retry=01"),
        lambda t: t.replace("rejected; retry=1", "rejected"),
        lambda t: t.split("CFDX nonlinear")[0],
        # second iteration-10 sample / duplicated iteration rows
        lambda t: t.replace(
            "CFDX nonlinear",
            "SST_TRANSPORT_DIAGNOSTIC iteration=10 "
            "k_local_relative=1 omega_local_relative=1\nCFDX nonlinear",
        ),
        lambda t: (
            "SST_ACCEPTANCE_GATES iteration=10 qualified_bfs=0 "
            "outer_update_ok=0 tolerance=1e-8\n" + t
        ),
    ],
)
def test_forged_or_corrupt_experiment_refused(mutate):
    with pytest.raises(ValueError):
        compare(log(), mutate(log(True)))


@pytest.mark.parametrize(
    "mutate",
    [
        # control contamination / forged control evidence
        lambda t: t.replace(
            "CFDX nonlinear",
            "SST_BRANCH_PRECOND_V34 iteration=10 evaluated=10 corrected=0 "
            "skipped_switch=0 skipped_nonsmooth=0 skipped_singular=0 "
            "max_difference=0 max_unilateral_gap=0 cells=341,329 "
            "qualified=0\nCFDX nonlinear",
        ),
        lambda t: t.replace("selected=jfnk", "selected=jfnk qualified=1"),
        lambda t: t.replace("qualified_bfs=0", "qualified_bfs=1"),
        lambda t: t.replace("k_local_relative=8.890000000e-01", "k_local_relative=nan"),
    ],
)
def test_forged_or_corrupt_control_refused(mutate):
    with pytest.raises(ValueError):
        compare(mutate(log()), log(True))


@pytest.mark.parametrize("bad", [None, b"log", 42])
def test_non_text_log_refused(bad):
    with pytest.raises(ValueError):
        compare(bad, log(True))
    with pytest.raises(ValueError):
        compare(log(), bad)


def _write_case(path, flag, *, mutate=None):
    h5py = pytest.importorskip("h5py")
    config = {
        "numerics": {"raw_settings": {FLAG: flag, "tolerance": "1e-8"}},
        "mesh": {"cells": 712},
    }
    with h5py.File(path, "w") as handle:
        handle.create_dataset("geometry", data=[1.0, 2.0, 3.0, 4.0])
        handle.attrs["case_setup_json"] = json.dumps(config)
        handle.attrs["solver"] = "cfdx"
        if mutate is not None:
            mutate(handle, config)


def test_verify_cases_nominal(tmp_path):
    control, experiment = tmp_path / "a.h5", tmp_path / "b.h5"
    _write_case(control, "false")
    _write_case(experiment, "true")
    verify_cases(control, experiment)


@pytest.mark.parametrize(
    "mutate",
    [
        # same bytes, different shape or dtype: not identical geometry
        lambda h, c: (
            h.__delitem__("geometry"),
            h.create_dataset("geometry", data=[[1.0, 2.0], [3.0, 4.0]]),
        ),
        lambda h, c: (
            h.__delitem__("geometry"),
            h.create_dataset("geometry", data=[1, 2, 3, 4], dtype="float32"),
        ),
        # dataset attributes differ
        lambda h, c: h["geometry"].attrs.__setitem__("units", "m"),
        # nested group content differs / extra nested dataset
        lambda h, c: h.create_group("nested").create_dataset("x", data=[1.0]),
        # metadata differs or is missing
        lambda h, c: h.attrs.__setitem__("solver", "other"),
        lambda h, c: h.attrs.__delitem__("solver"),
        lambda h, c: h.attrs.__delitem__("case_setup_json"),
        lambda h, c: h.attrs.__setitem__("case_setup_json", "{not json"),
        lambda h, c: h.attrs.__setitem__("case_setup_json", "[1, 2]"),
        lambda h, c: h.attrs.__setitem__(
            "case_setup_json",
            '{"numerics": {"raw_settings": {"'
            + FLAG
            + '": "true", "'
            + FLAG
            + '": "false"}}}',
        ),
        lambda h, c: h.attrs.__setitem__(
            "case_setup_json",
            json.dumps({"numerics": {"raw_settings": {FLAG: True}}}),
        ),
        lambda h, c: h.attrs.__setitem__(
            "case_setup_json",
            json.dumps({"numerics": {"raw_settings": {FLAG: "true", "x": "1"}}}),
        ),
        lambda h, c: h.attrs.__setitem__(
            "case_setup_json",
            json.dumps(
                {"mesh": {"cells": 713}, "numerics": {"raw_settings": {FLAG: "true"}}}
            ),
        ),
    ],
)
def test_verify_cases_forged_refused(tmp_path, mutate):
    control, experiment = tmp_path / "a.h5", tmp_path / "b.h5"
    _write_case(control, "false")
    _write_case(experiment, "true", mutate=mutate)
    with pytest.raises(ValueError):
        verify_cases(control, experiment)


def test_cli_refuses_destructive_output_and_bad_input(tmp_path, capsys):
    pytest.importorskip("h5py")
    control_log, experiment_log = tmp_path / "c.txt", tmp_path / "e.txt"
    control_h5, experiment_h5 = tmp_path / "a.h5", tmp_path / "b.h5"
    control_log.write_text(log(), encoding="utf-8")
    experiment_log.write_text(log(True), encoding="utf-8")
    _write_case(control_h5, "false")
    _write_case(experiment_h5, "true")
    base = [
        "--control-log",
        str(control_log),
        "--experiment-log",
        str(experiment_log),
        "--control-hdf5",
        str(control_h5),
        "--experiment-hdf5",
        str(experiment_h5),
    ]
    for protected in (control_log, experiment_log, control_h5, experiment_h5):
        before = protected.read_bytes()
        assert main(base + ["--output", str(protected)]) == 2
        assert protected.read_bytes() == before
    assert main(base + ["--output", diag.__file__]) == 2
    link = tmp_path / "link.json"
    os.symlink(control_log, link)
    assert main(base + ["--output", str(link)]) == 2
    assert control_log.read_text(encoding="utf-8") == log()
    out = tmp_path / "nested" / "out.json"
    assert main(base + ["--output", str(out)]) == 0
    assert json.loads(out.read_text(encoding="utf-8"))["cells"] == "341,329"
    assert main(base) == 0  # stdout-only nominal path
    fifo = tmp_path / "fifo"
    os.mkfifo(fifo)
    bad = list(base)
    bad[1] = str(fifo)
    assert main(bad) == 2
    bad_h5 = list(base)
    bad_h5[5] = str(fifo)
    assert main(bad_h5) == 2
    forged = tmp_path / "forged.txt"
    forged.write_text(
        log(True).replace("qualified=0", "qualified=1", 1), encoding="utf-8"
    )
    forged_out = tmp_path / "forged.json"
    bad = list(base)
    bad[3] = str(forged)
    assert main(bad + ["--output", str(forged_out)]) == 2
    assert not forged_out.exists()
    assert main(["--control-log", str(control_log)]) == 2
    capsys.readouterr()
