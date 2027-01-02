"""Fail-closed validation regressions for BFS outer-period V42 forensics."""

import importlib.util
import os
import pathlib
import signal
import tempfile
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[2]
spec = importlib.util.spec_from_file_location(
    "bfs_outer_period_v42", ROOT / "scripts" / "bfs_outer_period_v42.py"
)
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)


def record(iteration, merit, converged=0):
    return (
        f"GLOBAL_NONLINEAR_COMMITTED_V13 iteration={iteration} U={merit} "
        f"p_continuity=0.0001 k=1e-12 omega=1e-12 nut_closure=0 "
        f"merit={merit} converged={converged} qualified=0"
    )


VALID = "\n".join(record(i, m) for i, m in enumerate([0.002, 0.004] * 8, 1)) + "\n"


class TestValidation(unittest.TestCase):
    def audit_text(self, text, **kwargs):
        with tempfile.TemporaryDirectory() as d:
            path = pathlib.Path(d) / "a.log"
            path.write_text(text, encoding="utf-8")
            return module.audit(path, **kwargs)

    def assert_rejected(self, text, **kwargs):
        with self.assertRaises(ValueError):
            self.audit_text(text, **kwargs)

    def test_nominal_period_unchanged(self):
        result = self.audit_text(VALID)
        self.assertEqual(result["period"], 2)
        self.assertEqual(result["status"], "REPEATING_UNCONVERGED_GLOBAL_MERIT")
        self.assertEqual(result["committed_states"], 16)
        self.assertFalse(result["global_physical_convergence_proven"])

    def test_huge_merits_do_not_overflow(self):
        text = (
            "\n".join(record(i, m) for i, m in enumerate(["1e308", "5e307"] * 8, 1))
            + "\n"
        )
        self.assertEqual(self.audit_text(text)["period"], 2)

    def test_forged_and_lax_records_rejected(self):
        cases = [
            VALID.replace("qualified=0", "qualified=1", 1),
            VALID.replace(" nut_closure=0", "", 1),
            VALID.replace(" qualified=0", "", 1),
            VALID.replace("converged=0", "converged=1 converged=0", 1),
            VALID.replace("merit=0.002", "merit=9 merit=0.002", 1),
            VALID.replace("qualified=0", "qualified=0 extra=1", 1),
            VALID.replace("qualified=0", "qualified=0 junk", 1),
            VALID.replace("U=0.002 p_continuity", "p_continuity=0.0001 U=0.002 x", 1),
            VALID.replace("V13 iteration", "V13  iteration", 1),
            VALID.replace("iteration=1", "iteration=01", 1),
            VALID.replace("iteration=1", "iteration=+1", 1),
            VALID.replace("iteration=2", "iteration=1_0", 1),
            VALID.replace("merit=0.002", "merit=1_0", 1),
            VALID.replace("merit=0.002", "merit=-0", 1),
            VALID.replace("merit=0.002", "merit=1e-999", 1),
            VALID.replace("merit=0.002", "merit=0.001", 1),  # hides U=0.002
            VALID.replace("iteration=1", "iteration=2", 1),  # truncated head
            " " + VALID,
            "GLOBAL_NONLINEAR_COMMITTED_V13\n" + VALID,
            VALID.replace("\n", "\r\n"),
            VALID + "\x00\n",
        ]
        for text in cases:
            with self.subTest(text=text[:80]):
                self.assert_rejected(text)

    def test_controls_rejected(self):
        for kwargs in (
            {"min_cycles": 3.5},
            {"min_cycles": True},
            {"min_cycles": 10**9},
            {"max_period": 8.5},
            {"max_period": 10**9},
            {"stability": "x"},
            {"stability": float("nan")},
            {"min_amplitude": 0},
        ):
            with self.subTest(kwargs=kwargs):
                self.assert_rejected(VALID, **kwargs)

    def test_symlink_and_fifo_rejected(self):
        with tempfile.TemporaryDirectory() as d:
            root = pathlib.Path(d)
            real = root / "real.log"
            real.write_text(VALID, encoding="utf-8")
            link = root / "link.log"
            link.symlink_to(real)
            with self.assertRaises(ValueError):
                module.audit(link)
            fifo = root / "fifo.log"
            os.mkfifo(fifo)

            def handler(signum, frame):
                raise TimeoutError

            signal.signal(signal.SIGALRM, handler)
            signal.setitimer(signal.ITIMER_REAL, 5)
            try:
                with self.assertRaises(ValueError):
                    module.audit(fifo)
            finally:
                signal.setitimer(signal.ITIMER_REAL, 0)

    def test_cli_strict_and_output_safe(self):
        with tempfile.TemporaryDirectory() as d:
            root = pathlib.Path(d)
            log = root / "a.log"
            log.write_text(VALID, encoding="utf-8")
            out = root / "out.json"
            self.assertEqual(module.main(["--log", str(log), "--output", str(out)]), 0)
            self.assertTrue(out.is_file())
            # Abbreviation, duplicate option and bad period token refused.
            self.assertEqual(module.main(["--lo", str(log), "--output", str(out)]), 2)
            self.assertEqual(
                module.main(
                    [
                        "--log",
                        str(log),
                        "--log",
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
                        str(log),
                        "--output",
                        str(out),
                        "--require-period",
                        "04",
                    ]
                ),
                2,
            )
            # Output must not overwrite the log, directly or via symlink.
            self.assertEqual(module.main(["--log", str(log), "--output", str(log)]), 2)
            self.assertEqual(log.read_text(encoding="utf-8"), VALID)
            link = root / "link.json"
            link.symlink_to(log)
            self.assertEqual(module.main(["--log", str(log), "--output", str(link)]), 2)
            self.assertEqual(log.read_text(encoding="utf-8"), VALID)


if __name__ == "__main__":
    unittest.main()
