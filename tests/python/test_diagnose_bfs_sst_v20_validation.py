"""Fail-closed validation for the V20 BFS SST row-budget diagnostic.

Producer contract (``sst_solver.h`` / ``steady_incompressible_solver.h``):
``SST_ASSEMBLY_V20`` rows carry canonical signed budgets, a 0/1
``constrained`` flag and a trailing ``qualified=0``;
``GLOBAL_NONLINEAR_COMMITTED_V13`` rows carry non-negative merits
(including ``nut_closure``), a 0/1 ``converged`` flag and a trailing
``qualified=0``. This matches the pre-validation the hardened V21
diagnostic already applies before delegating to V20.
"""

import os
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
import diagnose_bfs_sst_v20 as diag
from diagnose_bfs_sst_v20 import analyze, main


def log():
    lines = [
        (
            "SST_ASSEMBLY_V20 iteration=100 field=omega cell=363 "
            "convection=-5.500659747829e-01 diffusion=-7.986664537065e+01 "
            "production=-2.082781357151e+02 destruction=3.131145644257e+02 "
            "cross=-7.704471761874e-05 balance=2.441964039343e+01 "
            "closure_error=2.486899575160e-14 "
            "source_identity=0.000000000000e+00 constrained=0 qualified=0"
        ),
        (
            "GLOBAL_NONLINEAR_COMMITTED_V13 iteration=1 "
            "U=5.251832153953e-01 p_continuity=1.771416233814e-03 "
            "k=1.805716607269e-13 omega=1.994937388111e-13 "
            "nut_closure=0.000000000000e+00 merit=5.251832153953e-01 "
            "converged=0 qualified=0"
        ),
    ]
    return "\n".join(lines)


def test_nominal_report_unchanged():
    report = analyze(log())
    assert report["schema"] == "CFDX-BFS-SST-V20"
    assert report["row_budgets"][0]["iteration"] == 100
    assert report["row_budgets"][0]["field"] == "omega"
    assert report["row_budgets"][0]["cell"] == 363
    assert report["row_budgets"][0]["balance"] == 24.41964039343
    assert report["committed_states"][0]["merit"] == 0.5251832153953
    assert report["committed_states"][0]["converged"] == 0
    assert report["three_state_contraction_proved"] is False
    assert report["driver_seegmiller_qualified"] is False


def test_empty_log_unqualified():
    report = analyze("")
    assert report["row_budgets"] == []
    assert report["committed_states"] == []
    assert report["driver_seegmiller_qualified"] is False


@pytest.mark.parametrize(
    "mutate",
    [
        # duplicate keys: last value must not hide the first claim
        lambda t: t.replace("qualified=0", "qualified=1 qualified=0", 1),
        lambda t: t.replace("balance=2.441964039343e+01", "balance=0 balance=2"),
        lambda t: t.replace("converged=0", "converged=1 converged=0"),
        lambda t: t.replace("cell=363", "cell=1 cell=363"),
        # junk tokens / unanchored, glued or bare records
        lambda t: t.replace("constrained=0 qualified=0", "constrained=0 junk"),
        lambda t: t.replace(
            "SST_ASSEMBLY_V20 iteration=100", "x SST_ASSEMBLY_V20 iteration=100"
        ),
        lambda t: t.replace(
            "GLOBAL_NONLINEAR_COMMITTED_V13 iteration=1",
            "x GLOBAL_NONLINEAR_COMMITTED_V13 iteration=1",
        ),
        lambda t: t.replace("SST_ASSEMBLY_V20 iteration", "SST_ASSEMBLY_V20X iter"),
        lambda t: t + "\nSST_ASSEMBLY_V20",
        lambda t: t + "\nGLOBAL_NONLINEAR_COMMITTED_V13",
        # coerced / non-canonical numbers, underflow hiding a real budget
        lambda t: t.replace("balance=2.441964039343e+01", "balance=1e-999"),
        lambda t: t.replace("convection=-5.500659747829e-01", "convection=+1"),
        lambda t: t.replace("diffusion=-7.986664537065e+01", "diffusion=079.8"),
        lambda t: t.replace("cross=-7.704471761874e-05", "cross=0_0"),
        lambda t: t.replace("closure_error=2.486899575160e-14", "closure_error=.0"),
        lambda t: t.replace("balance=2.441964039343e+01", "balance=2_4.4"),
        lambda t: t.replace("merit=5.251832153953e-01", "merit=1e-999"),
        # iterations / cells coerced or out of bounds
        lambda t: t.replace("iteration=100 field", "iteration=0100 field"),
        lambda t: t.replace("iteration=100 field", "iteration=1_00 field"),
        lambda t: t.replace("iteration=100 field", "iteration=99999999 field"),
        lambda t: t.replace("cell=363", "cell=0363"),
        lambda t: t.replace("cell=363", "cell=99999999999999999999"),
        lambda t: t.replace(
            "GLOBAL_NONLINEAR_COMMITTED_V13 iteration=1",
            "GLOBAL_NONLINEAR_COMMITTED_V13 iteration=01",
        ),
        # flags reinterpreted or missing
        lambda t: t.replace("constrained=0", "constrained=2"),
        lambda t: t.replace("constrained=0", "constrained=01"),
        lambda t: t.replace(" constrained=0", ""),
        lambda t: t.replace("converged=0", "converged=01"),
        # qualification sentinels missing or asserted
        lambda t: t.replace("constrained=0 qualified=0", "constrained=0"),
        lambda t: t.replace("qualified=0", "qualified=1", 1),
        lambda t: t.replace("converged=0 qualified=0", "converged=0"),
        lambda t: t.replace("converged=0 qualified=0", "converged=0 qualified=1"),
        lambda t: t.replace("qualified=0", "qualified=0 qualified_bfs=1", 1),
        # missing producer field / negative committed merits
        lambda t: t.replace(" nut_closure=0.000000000000e+00", ""),
        lambda t: t.replace("U=5.251832153953e-01", "U=-0.5"),
        lambda t: t.replace("merit=5.251832153953e-01", "merit=-0.5"),
        lambda t: t.replace(
            "nut_closure=0.000000000000e+00", "nut_closure=-1.000000000000e+00"
        ),
        lambda t: t.replace("k=1.805716607269e-13", "k=-1.805716607269e-13"),
    ],
)
def test_forged_or_corrupt_evidence_refused(mutate):
    with pytest.raises(ValueError):
        analyze(mutate(log()))


@pytest.mark.parametrize("bad", [None, b"SST_ASSEMBLY_V20 iteration=1", 42])
def test_non_text_log_refused(bad):
    with pytest.raises(ValueError):
        analyze(bad)


def test_cli_refuses_destructive_output_and_bad_input(tmp_path, capsys):
    source = tmp_path / "v20.txt"
    source.write_text(log(), encoding="utf-8")
    assert main(["--log", str(source), "--output", str(source)]) == 2
    assert source.read_text(encoding="utf-8") == log()
    assert main(["--log", str(source), "--output", diag.__file__]) == 2
    out = tmp_path / "nested" / "out.json"
    assert main(["--log", str(source), "--output", str(out)]) == 0
    assert '"schema": "CFDX-BFS-SST-V20"' in out.read_text(encoding="utf-8")
    link = tmp_path / "link.json"
    os.symlink(source, link)
    assert main(["--log", str(source), "--output", str(link)]) == 2
    assert source.read_text(encoding="utf-8") == log()
    bad = tmp_path / "bad.txt"
    bad.write_bytes(b"\xff\xfe")
    assert main(["--log", str(bad), "--output", str(tmp_path / "o.json")]) == 2
    assert (
        main(
            [
                "--log",
                str(tmp_path / "missing.txt"),
                "--output",
                str(tmp_path / "o.json"),
            ]
        )
        == 2
    )
    fifo = tmp_path / "fifo"
    os.mkfifo(fifo)
    assert main(["--log", str(fifo), "--output", str(tmp_path / "o.json")]) == 2
    forged = tmp_path / "forged.txt"
    forged.write_text(log().replace("qualified=0", "qualified=1", 1), encoding="utf-8")
    forged_out = tmp_path / "forged.json"
    assert main(["--log", str(forged), "--output", str(forged_out)]) == 2
    assert not forged_out.exists()
    capsys.readouterr()
