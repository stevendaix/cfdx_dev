"""Fail-closed validation for the V50 native six-field forensic audit.

Producer shapes (steady_incompressible_solver.h): per trial the solver
prints NATIVE_SIX_VECTOR_V50 then NATIVE_RC_ORACLE_V49 with the same
(iteration, retry) key; the V50 record is either closed=1 with the full
six-field set or closed=0 with a free-text ``reason=`` (the V49 record
may still be closed=1 when the V50 parity check threw).  Then, per
iteration, the optional NATIVE_SIX_FINAL_GATE_V50, the
NATIVE_SIX_COMMITTED_V50 matching the last closed trial (the pending
sample is never reset by a later failed retry), and
GLOBAL_NONLINEAR_COMMITTED_V13.  Merit is exactly
max(U, continuity, k, omega) (state_only_six_residual_v50.h) and the
committed flux_gap_l1 is the V49 carrier_flux_gap_l1 of the same trial.
"""

from __future__ import annotations

import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
from analyze_bfs_native_six_v50 import verify

SCRIPT = (
    Path(__file__).resolve().parents[2] / "scripts" / "analyze_bfs_native_six_v50.py"
)

TRIAL = (
    "NATIVE_SIX_VECTOR_V50 iteration=1 retry=0 closed=1 cells=2 entries=12 "
    "U=1.250000000000e+00 continuity=8.000000000000e-03 "
    "k=6.000000000000e-02 omega=5.000000000000e-02 "
    "merit=1.250000000000e+00 worst_u=0 worst_v=1 worst_k=0 worst_omega=1 "
    "fingerprint=1234 parity=1 same_native_flux=1 experimental=1 "
    "committed=0 qualified=0\n"
)
ORACLE = (
    "NATIVE_RC_ORACLE_V49 iteration=1 retry=0 closed=1 "
    "fixed_point_iterations=24 fixed_point_defect=1.800000000000e-12 "
    "repeated_same_state=0 native_flux_scale_linf=7.500000000000e-03 "
    "U=1.250000000000e+00 continuity=8.000000000000e-03 "
    "k=6.000000000000e-02 omega=5.000000000000e-02 "
    "carrier_flux_gap_l1=3.000000000000e-02 "
    "carrier_flux_gap_linf=1.000000000000e-03 worst_face=1 "
    "full_six_field_oracle_qualified=0 physical_converged=0 "
    "committed=0 qualified=0\n"
)
GATE = (
    "NATIVE_SIX_FINAL_GATE_V50 iteration=1 native_available=1 eligible=0 "
    "gap=3.000000000000e-02 tolerance=1.000000000000e-08 "
    "experimental=1 qualified=0\n"
)
COMMITTED = (
    "NATIVE_SIX_COMMITTED_V50 iteration=1 cells=2 entries=12 "
    "fingerprint=1234 merit=1.250000000000e+00 U=1.250000000000e+00 "
    "continuity=8.000000000000e-03 k=6.000000000000e-02 "
    "omega=5.000000000000e-02 flux_gap_l1=3.000000000000e-02 "
    "committed=1 physical_converged=0 qualified=0\n"
)
PRODUCTION = (
    "GLOBAL_NONLINEAR_COMMITTED_V13 iteration=1 U=1.900000000000e+00 "
    "p_continuity=1.000000000000e-02 k=1.000000000000e-12 "
    "omega=1.000000000000e-12 nut_closure=0.000000000000e+00 "
    "merit=1.900000000000e+00 converged=0 qualified=0\n"
)
LOG = TRIAL + ORACLE + GATE + COMMITTED + PRODUCTION


def at_iteration(record: str, iteration: int) -> str:
    return record.replace("iteration=1", f"iteration={iteration}", 1)


def run_cli(args, timeout=10):
    return subprocess.run(
        [sys.executable, str(SCRIPT), *args],
        check=False,
        capture_output=True,
        text=True,
        timeout=timeout,
    )


class ValidEvidence(unittest.TestCase):
    def test_valid_schema(self):
        self.assertEqual(
            verify(LOG),
            {
                "status": "DIAGNOSTIC_ONLY_PHYSICAL_UNQUALIFIED",
                "qualified": False,
                "closed_trials": 1,
                "all_trials": 1,
                "committed_outer_states": 1,
                "cells": 2,
                "states": [
                    {
                        "iteration": 1,
                        "native_merit": 1.25,
                        "native_k": 0.06,
                        "native_omega": 0.05,
                        "production_merit": 1.9,
                        "production_k": 1e-12,
                        "production_omega": 1e-12,
                        "fingerprint": 1234,
                    }
                ],
            },
        )

    def test_valid_without_gate_and_converged_production(self):
        log = (
            TRIAL
            + ORACLE
            + COMMITTED
            + PRODUCTION.replace("converged=0", "converged=1")
        )
        self.assertEqual(verify(log)["committed_outer_states"], 1)

    def test_valid_open_retry_then_closed_retry(self):
        open_trial = (
            "NATIVE_SIX_VECTOR_V50 iteration=1 retry=0 closed=0 "
            "reason=native_flux_not_closed experimental=1 committed=0 "
            "qualified=0\n"
        )
        open_oracle = (
            "NATIVE_RC_ORACLE_V49 iteration=1 retry=0 closed=0 "
            "fixed_point_iterations=96 "
            "fixed_point_defect=4.000000000000e-01 repeated_same_state=1 "
            "full_six_field_oracle_qualified=0 physical_converged=0 "
            "committed=0 qualified=0\n"
        )
        log = (
            open_trial
            + open_oracle
            + TRIAL.replace("retry=0", "retry=1")
            + ORACLE.replace("retry=0", "retry=1")
            + GATE
            + COMMITTED
            + PRODUCTION
        )
        result = verify(log)
        self.assertEqual((result["closed_trials"], result["all_trials"]), (1, 2))

    def test_valid_v50_reason_with_closed_oracle(self):
        # The parity throw is caught inside the V50 block: the V50 record
        # is closed=0 with a free-text reason while V49 still closes.
        failed_trial = (
            "NATIVE_SIX_VECTOR_V50 iteration=1 retry=0 closed=0 "
            "reason=V50 same-flux signed-row and scalar oracle mismatch "
            "experimental=1 committed=0 qualified=0\n"
        )
        log = (
            failed_trial
            + ORACLE
            + TRIAL.replace("retry=0", "retry=1")
            + ORACLE.replace("retry=0", "retry=1")
            + COMMITTED
            + PRODUCTION
        )
        self.assertEqual(verify(log)["all_trials"], 2)

    def test_valid_commit_matches_earlier_closed_trial(self):
        # pending_native_six_v50 is never reset: a later failed retry does
        # not replace the committed sample.
        open_trial = (
            "NATIVE_SIX_VECTOR_V50 iteration=1 retry=1 closed=0 "
            "reason=native_oracle_failure experimental=1 committed=0 "
            "qualified=0\n"
        )
        open_oracle = (
            "NATIVE_RC_ORACLE_V49 iteration=1 retry=1 closed=0 "
            "fixed_point_iterations=96 "
            "fixed_point_defect=4.000000000000e-01 repeated_same_state=0 "
            "full_six_field_oracle_qualified=0 physical_converged=0 "
            "committed=0 qualified=0\n"
        )
        log = TRIAL + ORACLE + open_trial + open_oracle + COMMITTED + PRODUCTION
        self.assertEqual(verify(log)["closed_trials"], 1)

    def test_valid_eligible_gate_and_two_iterations(self):
        small = {
            "U=1.250000000000e+00": "U=5.000000000000e-09",
            "continuity=8.000000000000e-03": "continuity=4.000000000000e-09",
            "k=6.000000000000e-02": "k=3.000000000000e-09",
            "omega=5.000000000000e-02": "omega=2.000000000000e-09",
            "merit=1.250000000000e+00": "merit=5.000000000000e-09",
            "carrier_flux_gap_l1=3.000000000000e-02": (
                "carrier_flux_gap_l1=6.000000000000e-09"
            ),
            "flux_gap_l1=3.000000000000e-02": "flux_gap_l1=6.000000000000e-09",
            "gap=3.000000000000e-02": "gap=6.000000000000e-09",
            "eligible=0": "eligible=1",
        }
        log = LOG
        for old, new in small.items():
            log = log.replace(old, new)
        second = "".join(
            at_iteration(record, 2)
            for record in (TRIAL, ORACLE, GATE, COMMITTED, PRODUCTION)
        )
        result = verify(log + second)
        self.assertEqual(result["committed_outer_states"], 2)


class ForgedRecords(unittest.TestCase):
    def assert_rejected(self, log, **kwargs):
        with self.assertRaises(ValueError):
            verify(log, **kwargs)

    def test_shape_mutations(self):
        mutations = {
            "extra field": LOG.replace(
                "committed=0 qualified=0\nNATIVE_RC",
                "committed=0 qualified=0 extra=1\nNATIVE_RC",
                1,
            ),
            "duplicate field last wins": LOG.replace(
                "committed=0 qualified=0\nNATIVE_RC",
                "committed=0 qualified=1 qualified=0\nNATIVE_RC",
                1,
            ),
            "reordered fields": LOG.replace(
                "cells=2 entries=12", "entries=12 cells=2", 1
            ),
            "missing worst_u": LOG.replace(" worst_u=0", "", 1),
            "missing nut_closure": LOG.replace(" nut_closure=0.000000000000e+00", ""),
            "extra production field": LOG.replace(
                "converged=0 qualified=0", "converged=0 qualified=0 extra=1"
            ),
            "tab separated": LOG.replace(
                "iteration=1 retry=0", "iteration=1\tretry=0", 1
            ),
            "double space": LOG.replace("closed=1 cells", "closed=1  cells", 1),
            "trailing space": LOG.replace("qualified=0\n", "qualified=0 \n", 1),
        }
        for name, log in mutations.items():
            with self.subTest(name=name):
                self.assert_rejected(log)

    def test_token_mutations(self):
        mutations = {
            "leading zero iteration": LOG.replace("iteration=1", "iteration=01", 1),
            "plus fingerprint": LOG.replace("fingerprint=1234", "fingerprint=+1234", 1),
            "underscore cells": LOG.replace("cells=2", "cells=0_2", 1),
            "plus float": LOG.replace(
                "U=1.250000000000e+00", "U=+1.250000000000e+00", 1
            ),
            "leading zero float": LOG.replace("U=1.250000000000e+00", "U=01.25", 1),
            "bare fraction": LOG.replace("k=6.000000000000e-02", "k=.06", 1),
            "underscore float": LOG.replace(
                "continuity=8.000000000000e-03", "continuity=0.00_8", 1
            ),
            "nan": LOG.replace("k=6.000000000000e-02", "k=nan", 1),
            "inf": LOG.replace("k=6.000000000000e-02", "k=inf", 1),
            "overflow": LOG.replace("k=6.000000000000e-02", "k=1e999", 1),
            "underflow": LOG.replace(
                "k=6.000000000000e-02", "k=1.000000000000e-999", 1
            ),
            "negative zero": LOG.replace(
                "k=6.000000000000e-02", "k=-0.000000000000e+00"
            ),
            "huge fingerprint": LOG.replace(
                "fingerprint=1234", f"fingerprint={2**64}", 1
            ),
        }
        for name, log in mutations.items():
            with self.subTest(name=name):
                self.assert_rejected(log)

    def test_value_mutations(self):
        mutations = {
            "worst_u at cells": LOG.replace("worst_u=0", "worst_u=2"),
            "worst_k negative": LOG.replace("worst_k=0", "worst_k=-1"),
            "continuity above bound": LOG.replace(
                "continuity=8.000000000000e-03", "continuity=2.500000000000e+00"
            ).replace("merit=1.250000000000e+00", "merit=2.500000000000e+00"),
            "fixed point iterations over budget": LOG.replace(
                "fixed_point_iterations=24", "fixed_point_iterations=97"
            ),
            "fixed point iterations zero": LOG.replace(
                "fixed_point_iterations=24", "fixed_point_iterations=0"
            ),
            "closed defect above tolerance": LOG.replace(
                "fixed_point_defect=1.800000000000e-12",
                "fixed_point_defect=1.000000000000e-06",
            ),
            "defect above bound": LOG.replace(
                "fixed_point_defect=1.800000000000e-12",
                "fixed_point_defect=3.000000000000e+00",
            ),
            "repeated flag forged": LOG.replace(
                "repeated_same_state=0", "repeated_same_state=2"
            ),
            "zero flux scale": LOG.replace(
                "native_flux_scale_linf=7.500000000000e-03",
                "native_flux_scale_linf=0.000000000000e+00",
            ),
            "gap linf zero": LOG.replace(
                "carrier_flux_gap_linf=1.000000000000e-03",
                "carrier_flux_gap_linf=0.000000000000e+00",
            ),
            "worst face negative": LOG.replace("worst_face=1", "worst_face=-1"),
            "carrier gap mismatch": LOG.replace(
                "carrier_flux_gap_l1=3.000000000000e-02",
                "carrier_flux_gap_l1=4.000000000000e-02",
            ),
            "negative committed flux gap": (
                TRIAL
                + ORACLE
                + COMMITTED.replace(
                    "flux_gap_l1=3.000000000000e-02",
                    "flux_gap_l1=-3.000000000000e-02",
                )
                + PRODUCTION
            ),
            "production merit hides component": LOG.replace(
                "merit=1.900000000000e+00", "merit=5.000000000000e-01"
            ),
            "gate unavailable": LOG.replace(
                "native_available=1", "native_available=0"
            ).replace("gap=3.000000000000e-02", "gap=inf"),
            "gate tolerance zero": LOG.replace(
                "tolerance=1.000000000000e-08", "tolerance=0.000000000000e+00"
            ),
        }
        for name, log in mutations.items():
            with self.subTest(name=name):
                self.assert_rejected(log)

    def test_cells_change_between_iterations(self):
        second_trial = at_iteration(TRIAL, 2).replace(
            "cells=2 entries=12", "cells=3 entries=18"
        )
        second = (
            second_trial
            + at_iteration(ORACLE, 2)
            + at_iteration(GATE, 2)
            + at_iteration(COMMITTED, 2).replace(
                "cells=2 entries=12", "cells=3 entries=18"
            )
            + at_iteration(PRODUCTION, 2)
        )
        self.assert_rejected(LOG + second)

    def test_gate_tolerance_changes(self):
        second = "".join(
            at_iteration(record, 2)
            for record in (TRIAL, ORACLE, GATE, COMMITTED, PRODUCTION)
        ).replace("tolerance=1.000000000000e-08", "tolerance=2.000000000000e-08")
        self.assert_rejected(LOG + second)

    def test_open_shape_mutations(self):
        forged_open = TRIAL.replace("closed=1", "closed=0").replace(
            "retry=0", "retry=0", 1
        )
        open_oracle = (
            "NATIVE_RC_ORACLE_V49 iteration=1 retry=0 closed=0 "
            "fixed_point_iterations=96 "
            "fixed_point_defect=4.000000000000e-01 repeated_same_state=0 "
            "full_six_field_oracle_qualified=0 physical_converged=0 "
            "committed=0 qualified=0\n"
        )
        log = (
            forged_open
            + open_oracle
            + TRIAL.replace("retry=0", "retry=1")
            + ORACLE.replace("retry=0", "retry=1")
            + COMMITTED
            + PRODUCTION
        )
        with self.subTest(name="open trial with closed field set"):
            self.assert_rejected(log)
        with self.subTest(name="open oracle before budget spent"):
            self.assert_rejected(
                log.replace(
                    "fixed_point_iterations=96", "fixed_point_iterations=95"
                ).replace(forged_open, TRIAL.replace("closed=1", "closed=0"))
            )
        with self.subTest(name="empty reason"):
            bad = (
                "NATIVE_SIX_VECTOR_V50 iteration=1 retry=0 closed=0 reason= "
                "experimental=1 committed=0 qualified=0\n"
            )
            self.assert_rejected(bad + ORACLE + COMMITTED + PRODUCTION)

    def test_sequence_mutations(self):
        mutations = {
            "oracle before trial": ORACLE + TRIAL + GATE + COMMITTED + PRODUCTION,
            "committed before trials": COMMITTED + TRIAL + ORACLE + PRODUCTION,
            "production before committed": TRIAL + ORACLE + PRODUCTION + COMMITTED,
            "gate after production": TRIAL + ORACLE + COMMITTED + PRODUCTION + GATE,
            "gate before trials": GATE + TRIAL + ORACLE + COMMITTED + PRODUCTION,
            "duplicate gate": LOG.replace(GATE, GATE + GATE),
            "trial after own commit": LOG
            + TRIAL.replace("retry=0", "retry=1")
            + ORACLE.replace("retry=0", "retry=1"),
            "retry decreases": (
                TRIAL.replace("retry=0", "retry=1")
                + ORACLE.replace("retry=0", "retry=1")
                + TRIAL
                + ORACLE
                + COMMITTED
                + PRODUCTION
            ),
        }
        for name, log in mutations.items():
            with self.subTest(name=name):
                self.assert_rejected(log)

    def test_unanchored_and_dirty_logs(self):
        mutations = {
            "marker in junk line": "prefix " + TRIAL + LOG,
            "leading space duplicate": LOG + " " + TRIAL,
            "crlf": LOG.replace("\n", "\r\n"),
            "nul in junk": LOG + "junk\x00line\n",
        }
        for name, log in mutations.items():
            with self.subTest(name=name):
                self.assert_rejected(log)

    def test_invalid_budgets_and_text(self):
        for kwargs in (
            {"min_closed": -1},
            {"min_commits": -1},
            {"min_closed": True},
            {"min_closed": 1.0},
            {"min_closed": "1"},
            {"min_closed": 10**20},
        ):
            with self.subTest(kwargs=kwargs):
                self.assert_rejected(LOG, **kwargs)
        for text in (None, b"log", 42):
            with self.subTest(text=type(text).__name__):
                self.assert_rejected(text)


class CommandLine(unittest.TestCase):
    def write_log(self, directory: Path, content: bytes = LOG.encode()) -> Path:
        path = directory / "run.log"
        path.write_bytes(content)
        return path

    def test_valid_cli(self):
        with tempfile.TemporaryDirectory() as tmp:
            directory = Path(tmp)
            log = self.write_log(directory)
            output = directory / "nested" / "result.json"
            proc = run_cli(["--log", str(log), "--output", str(output)])
            self.assertEqual(proc.returncode, 0, proc.stderr)
            self.assertEqual(json.loads(output.read_text()), json.loads(proc.stdout))
            self.assertFalse(json.loads(proc.stdout)["qualified"])

    def test_cli_rejections(self):
        with tempfile.TemporaryDirectory() as tmp:
            directory = Path(tmp)
            log = self.write_log(directory)
            output = directory / "result.json"
            cases = {
                "abbreviation": ["--l", str(log), "--output", str(output)],
                "duplicate option": [
                    "--log",
                    str(log),
                    "--log",
                    str(log),
                    "--output",
                    str(output),
                ],
                "negative budget": [
                    "--log",
                    str(log),
                    "--output",
                    str(output),
                    "--min-closed=-1",
                ],
                "plus budget": [
                    "--log",
                    str(log),
                    "--output",
                    str(output),
                    "--min-closed=+1",
                ],
                "leading zero budget": [
                    "--log",
                    str(log),
                    "--output",
                    str(output),
                    "--min-closed=01",
                ],
                "underscore budget": [
                    "--log",
                    str(log),
                    "--output",
                    str(output),
                    "--min-closed=1_0",
                ],
                "output is input": ["--log", str(log), "--output", str(log)],
            }
            for name, args in cases.items():
                with self.subTest(name=name):
                    proc = run_cli(args)
                    self.assertEqual(proc.returncode, 2, proc.stdout + proc.stderr)
                    self.assertNotIn("Traceback", proc.stderr)
                    self.assertEqual(proc.stdout, "")
            self.assertEqual(log.read_bytes(), LOG.encode())

    def test_existing_output_and_symlinks(self):
        with tempfile.TemporaryDirectory() as tmp:
            directory = Path(tmp)
            log = self.write_log(directory)
            existing = directory / "existing.json"
            existing.write_text("keep\n")
            proc = run_cli(["--log", str(log), "--output", str(existing)])
            self.assertEqual(proc.returncode, 2)
            self.assertEqual(existing.read_text(), "keep\n")

            link = directory / "link.json"
            link.symlink_to(existing)
            proc = run_cli(["--log", str(log), "--output", str(link)])
            self.assertEqual(proc.returncode, 2)
            self.assertEqual(existing.read_text(), "keep\n")

            log_link = directory / "log-link"
            log_link.symlink_to(log)
            proc = run_cli(
                ["--log", str(log_link), "--output", str(directory / "o.json")]
            )
            self.assertEqual(proc.returncode, 2)

    def test_fifo_log_does_not_hang(self):
        with tempfile.TemporaryDirectory() as tmp:
            directory = Path(tmp)
            fifo = directory / "run.fifo"
            os.mkfifo(fifo)
            try:
                proc = run_cli(
                    ["--log", str(fifo), "--output", str(directory / "o.json")],
                    timeout=8,
                )
            except subprocess.TimeoutExpired:
                self.fail("FIFO log blocked the audit")
            self.assertEqual(proc.returncode, 2)

    def test_invalid_utf8_and_empty_log(self):
        with tempfile.TemporaryDirectory() as tmp:
            directory = Path(tmp)
            for name, content in (("utf8", b"\xff\xfe\n"), ("empty", b"")):
                with self.subTest(name=name):
                    log = self.write_log(directory, content)
                    proc = run_cli(
                        [
                            "--log",
                            str(log),
                            "--output",
                            str(directory / f"{name}.json"),
                        ]
                    )
                    self.assertEqual(proc.returncode, 2)
                    self.assertNotIn("Traceback", proc.stderr)

    def test_help(self):
        proc = run_cli(["--help"])
        self.assertEqual(proc.returncode, 0)
        self.assertIn("--log", proc.stdout)


if __name__ == "__main__":
    unittest.main()
