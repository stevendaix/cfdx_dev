"""Fail-closed validation for scripts/run_bfs_sst_v82_first_transaction.py."""

import hashlib
import importlib.util
import json
import math
import os
import sys
import tempfile
import time
import unittest
from pathlib import Path
from unittest import mock

ROOT = Path(__file__).resolve().parents[2]
SCRIPT = ROOT / "scripts" / "run_bfs_sst_v82_first_transaction.py"

BEGIN = "BFS_PHASE_V10 iteration=1 phase=SST_TRANSPORT_BEGIN budget=10 target=1e-08"
END = (
    "BFS_PHASE_V10 iteration=1 phase=SST_TRANSPORT_END committed=1 converged=1 "
    "iterations=3 k_residual=1e-09 omega_residual=2e-09 "
    "k_floor_events=0 omega_floor_events=1"
)


def load_module():
    spec = importlib.util.spec_from_file_location(
        "run_bfs_sst_v82_first_transaction", SCRIPT
    )
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


class FirstTransactionValidationTest(unittest.TestCase):
    def setUp(self):
        self.module = load_module()
        self.tmp = tempfile.TemporaryDirectory()
        self.root = Path(self.tmp.name)
        self.case = self.root / "case.h5"
        self.case.write_bytes(b"case-bytes")
        self.counter = 0

    def tearDown(self):
        self.tmp.cleanup()

    def make_solver(self, body):
        self.counter += 1
        solver = self.root / f"solver{self.counter}"
        solver.write_text(f"#!{sys.executable}\nimport os, sys, time\n{body}\n")
        solver.chmod(0o755)
        return solver

    def stderr_solver(self, lines, extra=""):
        printed = "\n".join(
            f"sys.stderr.write({line!r} + chr(10)); sys.stderr.flush()"
            for line in lines
        )
        return self.make_solver(printed + ("\n" + extra if extra else ""))

    def out(self):
        self.counter += 1
        return self.root / f"out{self.counter}"

    def manifest(self, output):
        return json.loads((output / "diagnostic_manifest_v82.json").read_text())

    def test_exact_begin_end_credited_and_child_stopped(self):
        solver = self.make_solver(
            "print('injected=' + os.environ.get('CFDX_INJECTED', 'absent'), flush=True)\n"
            "print('diagnostics=' + os.environ.get('CFDX_SST_DIAGNOSTICS', 'absent'), flush=True)\n"
            f"sys.stderr.write({BEGIN!r} + chr(10)); sys.stderr.flush()\n"
            f"sys.stderr.write({END!r} + chr(10)); sys.stderr.flush()\n"
            "time.sleep(30)"
        )
        output = self.out()
        start = time.monotonic()
        with mock.patch.dict(os.environ, {"CFDX_INJECTED": "1"}):
            status = self.module.run(solver, self.case, output, seconds=20)
        self.assertLess(time.monotonic() - start, 10)
        self.assertTrue(status["first_sst_end_observed"])
        self.assertFalse(status["outer_convergence_qualified"])
        self.assertEqual(status["sst_committed"], True)
        self.assertEqual(status["sst_iterations"], 3)
        self.assertEqual(
            status["case_sha256"], hashlib.sha256(b"case-bytes").hexdigest()
        )
        self.assertEqual(self.manifest(output), status)
        stdout = (output / "native_first_sst.stdout").read_text()
        self.assertIn("injected=absent", stdout)
        self.assertIn("diagnostics=1", stdout)

    def test_forged_or_incoherent_end_never_credited(self):
        variants = {
            "suffix marker": [BEGIN, "X" + END],
            "substring phase": [BEGIN, "junk phase=SST_TRANSPORT_END committed=1"],
            "second iteration": [BEGIN, END.replace("iteration=1", "iteration=2")],
            "no begin": [END],
            "duplicate begin": [BEGIN, BEGIN, END],
            "begin wrong iteration": [
                BEGIN.replace("iteration=1", "iteration=2"),
                END,
            ],
            "truncated end": [BEGIN, END.split(" iterations=")[0]],
            "committed not flag": [BEGIN, END.replace("committed=1", "committed=2")],
            "negative residual": [
                BEGIN,
                END.replace("k_residual=1e-09", "k_residual=-1e-09"),
            ],
            "nonfinite residual": [
                BEGIN,
                END.replace("k_residual=1e-09", "k_residual=inf"),
            ],
            "iterations over budget": [
                BEGIN,
                END.replace("iterations=3", "iterations=11"),
            ],
            "zero iterations": [BEGIN, END.replace("iterations=3", "iterations=0")],
            "extra field": [BEGIN, END + " qualified=0"],
            "qualification claim": [BEGIN, "qualified=1", END],
        }
        for name, lines in variants.items():
            with self.subTest(name=name):
                solver = self.stderr_solver(lines)
                output = self.out()
                with self.assertRaises(self.module.FirstTransactionError):
                    self.module.run(solver, self.case, output, seconds=10)
                self.assertFalse(self.manifest(output)["first_sst_end_observed"])

    def test_invalid_timeout_refused_before_output(self):
        solver = self.stderr_solver([BEGIN, END])
        for seconds in (True, 0, -1, 3601, 1.5, "10", math.nan, math.inf, None):
            with self.subTest(seconds=seconds):
                output = self.out()
                with self.assertRaises(self.module.FirstTransactionError):
                    self.module.run(solver, self.case, output, seconds=seconds)
                self.assertFalse(output.exists())

    def test_symlink_and_nonexecutable_inputs_refused(self):
        solver = self.stderr_solver([BEGIN, END])
        solver_link = self.root / "solver-link"
        solver_link.symlink_to(solver)
        case_link = self.root / "case-link.h5"
        case_link.symlink_to(self.case)
        plain = self.root / "not-executable"
        plain.write_text("x")
        for bad_solver, bad_case in (
            (solver_link, self.case),
            (solver, case_link),
            (plain, self.case),
            (self.root / "missing", self.case),
            (solver, self.root / "missing.h5"),
        ):
            output = self.out()
            with self.assertRaises(self.module.FirstTransactionError):
                self.module.run(bad_solver, bad_case, output, seconds=10)
            self.assertFalse(output.exists())

    def test_output_must_be_fresh_and_never_truncates(self):
        solver = self.stderr_solver([BEGIN, END])
        occupied = self.out()
        occupied.mkdir()
        sentinel = occupied / "native_first_sst.stderr"
        sentinel.write_text("previous evidence")
        with self.assertRaises(self.module.FirstTransactionError):
            self.module.run(solver, self.case, occupied, seconds=10)
        self.assertEqual(sentinel.read_text(), "previous evidence")

        empty = self.out()
        empty.mkdir()
        link = self.root / "out-link"
        link.symlink_to(empty, target_is_directory=True)
        with self.assertRaises(self.module.FirstTransactionError):
            self.module.run(solver, self.case, link, seconds=10)
        self.assertEqual(list(empty.iterdir()), [])

        as_file = self.root / "out-file"
        as_file.write_text("x")
        with self.assertRaises(self.module.FirstTransactionError):
            self.module.run(solver, self.case, as_file, seconds=10)
        self.assertEqual(as_file.read_text(), "x")

    def test_timeout_and_early_exit_reported_in_manifest(self):
        sleeper = self.make_solver("time.sleep(30)")
        output = self.out()
        start = time.monotonic()
        with self.assertRaises(self.module.FirstTransactionError):
            self.module.run(sleeper, self.case, output, seconds=1)
        self.assertLess(time.monotonic() - start, 10)
        status = self.manifest(output)
        self.assertFalse(status["first_sst_end_observed"])
        self.assertTrue(status["timed_out"])

        quitter = self.stderr_solver([BEGIN], "sys.exit(3)")
        output = self.out()
        with self.assertRaises(self.module.FirstTransactionError):
            self.module.run(quitter, self.case, output, seconds=10)
        status = self.manifest(output)
        self.assertFalse(status["first_sst_end_observed"])
        self.assertFalse(status["timed_out"])
        self.assertEqual(status["process_exit_after_diagnostic_stop"], 3)

    def test_oversized_stderr_line_not_credited(self):
        solver = self.make_solver(
            "sys.stderr.write('x' * (2 * 1024 * 1024) + chr(10))\n"
            f"sys.stderr.write({BEGIN!r} + chr(10))\n"
            f"sys.stderr.write({END!r} + chr(10))\n"
        )
        output = self.out()
        with self.assertRaises(self.module.FirstTransactionError):
            self.module.run(solver, self.case, output, seconds=10)
        self.assertFalse(self.manifest(output)["first_sst_end_observed"])

    def test_case_changed_during_run_not_credited(self):
        solver = self.make_solver(
            f"sys.stderr.write({BEGIN!r} + chr(10)); sys.stderr.flush()\n"
            "open(sys.argv[sys.argv.index('--mesh') + 1], 'ab').write(b'x')\n"
            f"sys.stderr.write({END!r} + chr(10)); sys.stderr.flush()"
        )
        output = self.out()
        with self.assertRaises(self.module.FirstTransactionError):
            self.module.run(solver, self.case, output, seconds=10)
        self.assertFalse(self.manifest(output)["first_sst_end_observed"])

    def test_main_clean_codes_and_no_abbreviations(self):
        solver = self.stderr_solver([BEGIN, END])
        output = self.out()
        code = self.module.main(
            [
                "--solver",
                str(solver),
                "--case",
                str(self.case),
                "--out",
                str(output),
                "--timeout",
                "10",
            ]
        )
        self.assertEqual(code, 0)
        with self.assertRaises(SystemExit) as caught:
            self.module.main(["--sol", str(solver)])
        self.assertEqual(caught.exception.code, 2)
        missing = self.out()
        code = self.module.main(
            [
                "--solver",
                str(self.root / "missing"),
                "--case",
                str(self.case),
                "--out",
                str(missing),
            ]
        )
        self.assertEqual(code, 2)
        self.assertFalse(missing.exists())


if __name__ == "__main__":
    unittest.main()
