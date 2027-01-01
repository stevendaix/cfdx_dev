"""Producer-exact fail-closed validation for the V51 F(X) diagnostic audit."""

import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))
from analyze_bfs_fphys_v51 import audit

SCRIPT = ROOT / "scripts" / "analyze_bfs_fphys_v51.py"


def v13(i):
    return (
        f"GLOBAL_NONLINEAR_COMMITTED_V13 iteration={i} U=0.4 p_continuity=0.3 "
        "k=0.02 omega=0.03 nut_closure=0.1 merit=0.4 converged=0 qualified=0"
    )


def candidate(i):
    return (
        f"FPHYS_CANDIDATE_V51 iteration={i} retry=0 cells=2 entries=12 "
        "closed=1 replay_identical=1 flux_defect=1e-12 merit=0.2 "
        "continuity=0.1 k=0.02 omega=0.03 raw_u=1 raw_k=2 raw_omega=3 "
        "fingerprint=12345 qualified=0 committed=0"
    )


def parity(i):
    return (
        f"FPHYS_PARITY_V51 iteration={i} max_normalized_gap=1e-14 "
        "worst_block=0 worst_cell=1 legacy_fingerprint=12344 "
        "candidate_fingerprint=12345 qualified=0"
    )


def cross(i, col):
    return (
        f"FPHYS_CROSS_V51 iteration={i} column={col} Ux=1 Uy=1 Uz=0 "
        "continuity=1 k=1 omega=1 qualified=0"
    )


def build():
    baseline = "\n".join(v13(i) for i in (1, 2, 3)) + "\n"
    lines = []
    for i in (1, 2, 3):
        lines += [parity(i), candidate(i)]
        lines += [cross(i, col) for col in range(6)]
        lines.append(v13(i))
    return "\n".join(lines) + "\n", baseline


class Validation(unittest.TestCase):
    def setUp(self):
        self.observed, self.baseline = build()

    def reject(self, observed=None, baseline=None, min_commits=3, require_cross=True):
        with self.assertRaises(ValueError):
            audit(
                self.observed if observed is None else observed,
                self.baseline if baseline is None else baseline,
                min_commits,
                require_cross,
            )

    def test_valid(self):
        report = audit(self.observed, self.baseline, 3, True)
        self.assertFalse(report["qualified"])
        self.assertEqual(report["committed"], 3)
        self.assertEqual(report["attempted_candidates"], 3)
        self.assertEqual(report["parity_samples"], 3)
        self.assertEqual(report["cross_columns"], 18)

    def test_record_shape_mutations(self):
        cand = candidate(1)
        mutations = [
            cand + " qualified=1",  # duplicate, last-wins forgery
            cand.replace("qualified=0", "qualified=1 qualified=0"),
            cand + " extra=1",
            cand + " junk",
            cand.replace("cells=2 entries=12", "entries=12 cells=2"),
            cand.replace(" fingerprint=12345", ""),
            cand.replace("cells=2", "cells=2.9"),
            cand.replace("cells=2", "cells=02"),
            cand.replace("cells=2", "cells=+2"),
            cand.replace("merit=0.2", "merit=1e-999"),
            cand.replace("merit=0.2", "merit=-0"),
            cand.replace("merit=0.2", "merit=0_2"),
            cand.replace("qualified=0", "qualified=01"),
            cand.replace("flux_defect=1e-12", "flux_defect=1.1e-10"),
            cand.replace("merit=0.2", "merit=0.01"),  # hides k=0.02
            cand.replace("continuity=0.1", "continuity=0.5"),  # merit < cont/cells
            " " + cand,
            "prefix " + cand,
        ]
        for mutated in mutations:
            with self.subTest(mutated=mutated):
                self.reject(self.observed.replace(cand, mutated, 1))

    def test_parity_mutations(self):
        par = parity(1)
        mutations = [
            par.replace("max_normalized_gap=1e-14", "max_normalized_gap=-5"),
            par.replace("candidate_fingerprint=12345", "candidate_fingerprint=999"),
            par.replace("worst_block=0", "worst_block=6"),
            par.replace("worst_cell=1", "worst_cell=2"),
            par.replace("max_normalized_gap=1e-14", "max_normalized_gap=0"),
            par.replace(" qualified=0", ""),
        ]
        for mutated in mutations:
            with self.subTest(mutated=mutated):
                self.reject(self.observed.replace(par, mutated, 1))

    def test_cross_mutations(self):
        first, second = cross(1, 0), cross(1, 1)
        cases = [
            self.observed.replace(second, first, 1),  # duplicate column
            self.observed.replace(second + "\n", "", 1),  # incomplete group
            self.observed.replace(first + "\n" + second, second + "\n" + first, 1),
            self.observed.replace("column=0", "column=0.9", 1),
            self.observed.replace(cross(1, 5) + "\n", "", 1),
        ]
        for mutated in cases:
            with self.subTest(mutated=mutated[:80]):
                self.reject(mutated)

    def test_sequence_mutations(self):
        lines = self.observed.splitlines()
        # Candidate for iteration 2 moved after its production commit.
        cand2 = candidate(2)
        moved = [line for line in lines if line != cand2]
        moved.insert(moved.index(v13(2)) + 1, cand2)
        self.reject("\n".join(moved) + "\n")
        # No candidate at all for iteration 2.
        dropped = [
            line
            for line in lines
            if line not in {parity(2), cand2}
            and not line.startswith("FPHYS_CROSS_V51 iteration=2 ")
        ]
        self.reject("\n".join(dropped) + "\n")
        # Cell count changes between candidates.
        self.reject(
            self.observed.replace(
                candidate(2),
                candidate(2).replace("cells=2 entries=12", "cells=3 entries=18"),
                1,
            )
        )
        # CRLF / NUL contamination.
        self.reject(self.observed.replace("\n", "\r\n"))
        self.reject(self.observed + "\x00\n")

    def test_baseline_mutations(self):
        self.reject(baseline=self.baseline + parity(1) + "\n")
        self.reject(baseline=self.baseline + cross(1, 0) + "\n")
        forged = self.baseline.replace("qualified=0", "qualified=1 qualified=0", 1)
        self.reject(baseline=forged)
        self.reject(
            self.observed.replace(v13(1), v13(1).replace("merit=0.4", "merit=0.1"), 1),
            baseline=self.baseline.replace(
                v13(1), v13(1).replace("merit=0.4", "merit=0.1"), 1
            ),
        )

    def test_argument_mutations(self):
        self.reject(min_commits=-1)
        self.reject(min_commits=True)
        self.reject(min_commits=2.5)
        self.reject(require_cross=1)
        with self.assertRaises(ValueError):
            audit(None, self.baseline, 3, True)


class Cli(unittest.TestCase):
    def setUp(self):
        self.observed, self.baseline = build()
        self.tmp = tempfile.TemporaryDirectory()
        self.dir = Path(self.tmp.name)
        (self.dir / "observed.log").write_text(self.observed)
        (self.dir / "baseline.log").write_text(self.baseline)

    def tearDown(self):
        self.tmp.cleanup()

    def run_cli(self, *args):
        return subprocess.run(
            [sys.executable, str(SCRIPT), *args],
            check=False,
            capture_output=True,
            text=True,
            timeout=10,
        )

    def base_args(self, output="out.json"):
        return [
            "--observed",
            str(self.dir / "observed.log"),
            "--baseline",
            str(self.dir / "baseline.log"),
            "--output",
            str(self.dir / output),
            "--require-cross",
        ]

    def test_cli_valid_and_no_overwrite(self):
        result = self.run_cli(*self.base_args())
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertTrue((self.dir / "out.json").exists())
        again = self.run_cli(*self.base_args())
        self.assertEqual(again.returncode, 2)
        self.assertNotIn("Traceback", again.stderr)

    def test_cli_output_alias_input(self):
        result = self.run_cli(*self.base_args(output="observed.log"))
        self.assertEqual(result.returncode, 2)
        self.assertEqual((self.dir / "observed.log").read_text(), self.observed)

    def test_cli_symlink_and_fifo_inputs(self):
        link = self.dir / "link.log"
        link.symlink_to(self.dir / "observed.log")
        args = self.base_args()
        args[1] = str(link)
        self.assertEqual(self.run_cli(*args).returncode, 2)
        if hasattr(os, "mkfifo"):
            fifo = self.dir / "fifo.log"
            os.mkfifo(fifo)
            args = self.base_args()
            args[1] = str(fifo)
            result = self.run_cli(*args)  # subprocess timeout bounds a hang
            self.assertEqual(result.returncode, 2)

    def test_cli_strict_options(self):
        abbrev = self.base_args()
        abbrev[0] = "--obs"
        self.assertEqual(self.run_cli(*abbrev).returncode, 2)
        duplicate = self.base_args() + ["--require-cross"]
        self.assertEqual(self.run_cli(*duplicate).returncode, 2)
        bad_budget = self.base_args() + ["--min-commits", "-1"]
        result = self.run_cli(*bad_budget)
        self.assertEqual(result.returncode, 2)
        self.assertNotIn("Traceback", result.stderr)
        missing = self.base_args()
        missing[1] = str(self.dir / "missing.log")
        result = self.run_cli(*missing)
        self.assertEqual(result.returncode, 2)
        self.assertNotIn("Traceback", result.stderr)


if __name__ == "__main__":
    unittest.main()
