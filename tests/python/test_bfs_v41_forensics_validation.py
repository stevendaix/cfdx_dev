import importlib.util
import os
import pathlib
import signal
import tempfile
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[2]
spec = importlib.util.spec_from_file_location(
    "bfs_v41_forensics", ROOT / "scripts" / "bfs_v41_forensics.py"
)
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)

CERT = (
    "SST_CERTIFIED_INNER iteration=383 k_nonlinear_raw=1e-13 "
    "omega_nonlinear_raw=2e-10 k_local_relative=1e-09 "
    "omega_local_relative=2e-09 k_linear_status=converged "
    "omega_linear_status=converged physical_qualification=NOT_QUALIFIED"
)
COMMIT = (
    "GLOBAL_NONLINEAR_COMMITTED_V13 iteration=1 U=0.4 p_continuity=0.3 "
    "k=0.2 omega=0.1 nut_closure=0.05 merit=0.527 converged=0 qualified=0"
)
RESCUE = (
    "SST_TWO_CYCLE_RESCUE_V41 iteration=62 cell=414 confirmations=3 "
    "one_step_relative=1.000000000e-02 two_step_relative=1.000000000e-06 "
    "next_picard_damping=5.000000000e-01 tolerance_unchanged=1.000000000e-08 "
    "physical_qualified=0"
)
STALL = (
    "SST_FP64_PRECISION_STALL_V14 iteration=249 identical_steps=4 "
    "k_returned_row_scaled=2e-08 omega_returned_row_scaled=1.00929563449e-8 "
    "k_local_relative=1e-09 omega_local_relative=2e-09 k_worst_cell=10 "
    "omega_worst_cell=11 k_compensated=1e-10 omega_compensated=2e-10 "
    "target=1e-08 accepted=0 qualified=0"
)
ILUT_SETUP = (
    "COUPLED_MONOLITHIC_ILUT_V16 attempted=1 adopted=0 "
    "reason=setup_failed original_schur=pcd"
)
ILUT_ADOPTED = (
    "COUPLED_MONOLITHIC_ILUT_V16 attempted=1 adopted=1 original_schur=pcd "
    "primary_status=1 primary_iterations=10 recovery_status=0 "
    "recovery_iterations=5 recovery_true_relative=1e-09 "
    "momentum_relative_block=1e-09 continuity_relative_block=2e-09 "
    "regularized_preconditioner_pivots=0 target_unchanged=1e-08 "
    "physical_qualified=0"
)
PHASE_END = (
    "BFS_PHASE_V10 iteration=3 phase=SST_TRANSPORT_END committed=1 "
    "converged=1 iterations=20 k_residual=1e-10 omega_residual=2e-10 "
    "k_floor_events=0 omega_floor_events=0"
)
NOMINAL = (
    f"{CERT}\n{COMMIT}\n{RESCUE}\n{STALL}\n{ILUT_SETUP}\n{PHASE_END}\nother log line\n"
)


class V41ForensicsValidationTest(unittest.TestCase):
    def parse(self, text):
        with tempfile.TemporaryDirectory() as temp:
            p = pathlib.Path(temp) / "run.log"
            p.write_text(text, encoding="utf-8")
            return module.parse_production_log(p)

    def assert_rejected(self, text):
        with self.assertRaises(ValueError):
            self.parse(text)

    def test_nominal_producer_records(self):
        d = self.parse(NOMINAL)
        self.assertEqual(d["first_sst_inner_certificate"]["iteration"], 383)
        self.assertEqual(d["first_sst_inner_certificate"]["source_line"], 1)
        self.assertEqual(d["first_two_cycle_rescue"]["cell"], 414)
        self.assertEqual(d["committed_outer_states"], 1)
        self.assertEqual(d["last_committed"]["merit"], 0.527)
        self.assertEqual(d["last_committed"]["qualified"], 0)
        self.assertFalse(d["global_physically_qualified"])
        self.assertEqual(d["precision_stall_count"], 1)
        self.assertAlmostEqual(
            d["first_precision_stall"]["omega_returned_row_scaled"],
            1.00929563449e-8,
        )
        self.assertEqual(d["ilut_recovery"][0]["reason"], "setup_failed")
        self.assertEqual(d["phase_end"][0]["phase"], "SST_TRANSPORT_END")
        self.assertEqual(d["phase_end"][0]["committed"], 1)

    def test_ilut_adopted_variant(self):
        d = self.parse(ILUT_ADOPTED + "\n")
        self.assertEqual(d["ilut_recovery"][0]["adopted"], 1)

    def test_forged_qualification_rejected(self):
        # The producer always prints qualified=0; any other form is forged.
        for bad in (
            COMMIT.replace("qualified=0", "qualified=1"),
            COMMIT.replace("qualified=0", "qualified=true").replace(
                "converged=0", "converged=true"
            ),
            COMMIT.replace("qualified=0", "qualified=01"),
            COMMIT + " qualified=1",
            COMMIT.replace(
                "converged=0 qualified=0", "qualified=0 converged=1"
            ).replace("merit=0.527", "merit=0.527 qualified=1"),
        ):
            self.assert_rejected(bad + "\n")

    def test_malformed_records_rejected(self):
        cases = [
            " " + COMMIT,  # indented marker must not be silently dropped
            COMMIT.replace("merit=0.527", "merit=nan"),
            COMMIT.replace("merit=0.527", "merit=inf"),
            COMMIT.replace("merit=0.527", "merit=-0.5"),
            COMMIT.replace("merit=0.527", "merit=1e-999"),
            COMMIT.replace("merit=0.527", "merit=0.527_0"),
            COMMIT.replace("merit=0.527", "merit=+0.527"),
            COMMIT.replace("merit=0.527", "merit=0.1"),  # hides U=0.4
            COMMIT.replace("iteration=1", "iteration=01"),
            COMMIT.replace("iteration=1", "iteration=0"),
            COMMIT + " junk",
            COMMIT + " extra=1",
            COMMIT.replace(" U=0.4", ""),
            CERT.replace("NOT_QUALIFIED", "QUALIFIED"),
            CERT.replace("k_linear_status=converged", "k_linear_status=ok"),
            CERT.replace("k_nonlinear_raw=1e-13", "k_nonlinear_raw=-1e-13"),
            RESCUE.replace("physical_qualified=0", "physical_qualified=1"),
            RESCUE.replace(
                "next_picard_damping=5.000000000e-01", "next_picard_damping=0.25"
            ),
            RESCUE.replace("cell=414", "cell=-1"),
            STALL.replace("accepted=0", "accepted=1"),
            STALL.replace("qualified=0", "qualified=1"),
            STALL.replace("target=1e-08", "target=0"),
            ILUT_SETUP.replace("adopted=0", "adopted=1"),
            ILUT_SETUP.replace("original_schur=pcd", "original_schur=bogus"),
            ILUT_ADOPTED.replace("recovery_status=0", "recovery_status=1"),
            ILUT_ADOPTED.replace(
                "recovery_true_relative=1e-09", "recovery_true_relative=1e-06"
            ),
            ILUT_ADOPTED.replace("physical_qualified=0", "physical_qualified=1"),
            PHASE_END.replace("committed=1", "committed=true"),
            PHASE_END.replace("k_floor_events=0", "k_floor_events=-1"),
            PHASE_END + " phase=SST_TRANSPORT_END",
        ]
        for bad in cases:
            with self.subTest(bad=bad):
                self.assert_rejected(bad + "\n")

    def test_other_phase_lines_ignored(self):
        d = self.parse(
            "BFS_PHASE_V10 iteration=3 phase=COUPLED_LINEAR_BEGIN\n" + COMMIT + "\n"
        )
        self.assertEqual(d["phase_end"], [])

    def test_symlink_and_fifo_logs_rejected(self):
        with tempfile.TemporaryDirectory() as temp:
            root = pathlib.Path(temp)
            real = root / "real.log"
            real.write_text(COMMIT + "\n")
            link = root / "link.log"
            link.symlink_to(real)
            with self.assertRaises(ValueError):
                module.parse_production_log(link)
            fifo = root / "fifo.log"
            os.mkfifo(fifo)

            def handler(signum, frame):
                raise TimeoutError

            old = signal.signal(signal.SIGALRM, handler)
            signal.alarm(5)
            try:
                with self.assertRaises(ValueError):
                    module.parse_production_log(fifo)
            finally:
                signal.alarm(0)
                signal.signal(signal.SIGALRM, old)

    def test_audit_rejects_aliases_and_bad_labels(self):
        with tempfile.TemporaryDirectory() as temp:
            root = pathlib.Path(temp)
            p = root / "run.log"
            p.write_text(COMMIT + "\n")
            alias = root / "sub" / ".." / "run.log"
            for bad in (
                {"a": p, "b": alias},
                {"": p},
                {1: p},
                {"a": str(p)},
                {},
                "not-a-dict",
            ):
                with self.subTest(bad=repr(bad)), self.assertRaises(ValueError):
                    module.audit(bad)
            ok = module.audit({"a": p})
            self.assertEqual(ok["schema"], "CFDX_BFS_V41_FORENSICS_1")
            self.assertFalse(ok["runs"]["a"]["global_physically_qualified"])

    def test_cli_fail_closed(self):
        with tempfile.TemporaryDirectory() as temp:
            root = pathlib.Path(temp)
            log = root / "run.log"
            log.write_text(NOMINAL)
            out = root / "out.json"
            self.assertEqual(
                module.main(["--log", "a", str(log), "--output", str(out)]), 0
            )
            self.assertTrue(out.is_file())
            # Output must never overwrite the evidence log.
            self.assertEqual(
                module.main(["--log", "a", str(log), "--output", str(log)]), 2
            )
            self.assertEqual(log.read_text(), NOMINAL)
            link = root / "link.json"
            link.symlink_to(out)
            self.assertEqual(
                module.main(["--log", "a", str(log), "--output", str(link)]), 2
            )
            # Abbreviations and duplicate options are refused, rc 2.
            self.assertEqual(
                module.main(["--log", "a", str(log), "--out", str(out)]), 2
            )
            self.assertEqual(
                module.main(
                    ["--log", "a", str(log), "--output", str(out), "--output", str(out)]
                ),
                2,
            )
            # Duplicate label / same log twice: rc 2, no traceback.
            self.assertEqual(
                module.main(
                    [
                        "--log",
                        "a",
                        str(log),
                        "--log",
                        "a",
                        str(log),
                        "--output",
                        str(out),
                    ]
                ),
                2,
            )
            self.assertEqual(
                module.main(
                    [
                        "--log",
                        "a",
                        str(log),
                        "--log",
                        "b",
                        str(log),
                        "--output",
                        str(out),
                    ]
                ),
                2,
            )
            self.assertEqual(module.main("not-a-list"), 2)


if __name__ == "__main__":
    unittest.main()
