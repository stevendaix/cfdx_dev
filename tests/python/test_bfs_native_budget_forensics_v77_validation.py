"""Red-before validation regressions for the V77 native budget forensics.

Every mutation keeps the nominal producer fixture otherwise intact;
each one was accepted (or leaked a raw error / overwrote a file) by
the lax ``parse_kv_log`` implementation.
"""

import json
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from bfs_native_budget_forensics_v77 import (
    check_native_log,
    main,
    plot_native_accepted_history,
    plot_signed_budgets,
)

from tests.python.test_bfs_native_budget_forensics_v77 import _f, fixture


def _mutate(content, target, substitute, count=1):
    assert target in content, target
    return content.replace(target, substitute, count)


class CheckNativeLogValidationTests(unittest.TestCase):
    def run_content(self, content):
        with tempfile.TemporaryDirectory() as p:
            fname = Path(p) / "stderr.log"
            fname.write_text(content)
            return check_native_log(fname)

    def assert_rejected(self, content):
        with self.assertRaises(ValueError):
            self.run_content(content)

    def test_garbage_and_unknown_fields_rejected(self):
        base = fixture()
        cases = [
            _mutate(
                base,
                "reason=no_full_physical_descent",
                "reason=no_full_physical_descent garbage",
            ),
            _mutate(
                base,
                "private_trial=1 committed=0 qualified=0\nBFS_SST_ARGMAX",
                "private_trial=1 committed=0 qualified=0 extra=1\nBFS_SST_ARGMAX",
            ),
            _mutate(base, "evaluated=1 selected=1", "selected=1 evaluated=1"),
            _mutate(base, "iteration=23 attempted=1", "iteration=023 attempted=1"),
            _mutate(base, "evaluations=12", "evaluations=1_2"),
            _mutate(base, "local_before=" + _f(1.0), "local_before=nan"),
            base + "BFS_SST_BLOCK_V76 iteration=23 selected=0\n",
            base + "BFS_FIXED_DIRECTION_V74 iteration=24 retry=8 cycle=1 selected=1\n",
            _mutate(base, "BFS_SST_ARGMAX_V75", "BFS_SST_ARGMAX_V75X"),
        ]
        for content in cases:
            with self.subTest(content=content[:80]):
                self.assert_rejected(content)

    def test_v74_coherence_rejected(self):
        base = fixture()
        cases = [
            # Selected cycle that was never evaluated / guards failed.
            _mutate(
                base, "cycle=1 evaluated=1 selected=1", "cycle=1 evaluated=0 selected=1"
            ),
            _mutate(
                base,
                "guards=1 mass_descent=1 relevant_groups_nonincreasing=1",
                "guards=0 mass_descent=1 relevant_groups_nonincreasing=1",
            ),
            # Merit is the max scaled block; 10 -> 8 cannot claim 9.
            _mutate(base, f"merit_after={_f(8.0)}", f"merit_after={_f(9.0)}"),
            # Cycle 2 must chain from cycle 1 after-state.
            _mutate(
                base,
                f"mass_before={_f(0.005)} mass_after={_f(0.004)}",
                f"mass_before={_f(0.006)} mass_after={_f(0.004)}",
            ),
            # Rejected cycle with a fabricated reason / selected reason.
            _mutate(
                base, "reason=one_or_more_physical_groups_increasing", "reason=none"
            ),
            _mutate(
                base,
                "relevant_groups_nonincreasing=0",
                "relevant_groups_nonincreasing=1",
            ),
            # Fabricated commit on a private trial row.
            _mutate(
                base,
                "mass_closed=0 six_closed=0 private_trial=1 committed=0",
                "mass_closed=0 six_closed=0 private_trial=1 committed=1",
            ),
        ]
        for content in cases:
            with self.subTest(content=content[:80]):
                self.assert_rejected(content)

    def test_summary_coherence_rejected(self):
        base = fixture()
        cases = [
            _mutate(
                base,
                "cycles=2 private_accepted=1 status=forensic_only",
                "cycles=3 private_accepted=1 status=forensic_only",
            ),
            _mutate(
                base,
                "status=failed_closed_no_monotone_common_state_direction",
                "status=converged",
            ),
            _mutate(
                base,
                f"mass_after={_f(0.005)} mass_closed=0",
                f"mass_after={_f(0.004)} mass_closed=0",
            ),
            # Missing V75 budget summary entirely.
            "\n".join(
                line
                for line in base.splitlines()
                if not line.startswith("BFS_SST_BUDGET_SUMMARY_V75")
            )
            + "\n",
        ]
        for content in cases:
            with self.subTest(content=content[:80]):
                self.assert_rejected(content)

    def test_argmax_coherence_rejected(self):
        base = fixture()
        cases = [
            # Both cycle-2 maxima claimed for k only (omega missing).
            _mutate(base, "cycle=2 equation=omega", "cycle=2 equation=k"),
            _mutate(base, "source_cells_probed=0,12", "source_cells_probed=0"),
            _mutate(base, f"after_abs={_f(0.45)}", f"after_abs={_f(-0.45)}"),
            # Cycle 2 before-state must be cycle 1 after-state.
            _mutate(
                base,
                f"before_abs={_f(0.4)} after_abs={_f(0.45)}",
                f"before_abs={_f(0.41)} after_abs={_f(0.45)}",
            ),
            # Missing cycle-1 argmax group.
            "\n".join(
                line
                for line in base.splitlines()
                if "BFS_SST_ARGMAX_V75 iteration=23 cycle=1" not in line
            )
            + "\n",
        ]
        for content in cases:
            with self.subTest(content=content[:80]):
                self.assert_rejected(content)

    def test_block_coherence_rejected(self):
        base = fixture()
        cases = [
            _mutate(base, "attempted=1 selected=0", "attempted=0 selected=0"),
            _mutate(base, "cell0=0 cell1=12", "cell0=0 cell1=13"),
            _mutate(base, f"alpha={_f(0.0)}", f"alpha={_f(0.5)}"),
            _mutate(
                base, f"branch_discrepancy={_f(0.1)}", f"branch_discrepancy={_f(0.9)}"
            ),
            _mutate(base, "evaluations=12", "evaluations=3"),
            _mutate(
                base,
                "native_momentum=0 native_sst=0 private_trial=1",
                "native_momentum=1 native_sst=0 private_trial=1",
            ),
        ]
        for content in cases:
            with self.subTest(content=content[:80]):
                self.assert_rejected(content)

    def test_budget_cross_coherence_rejected(self):
        base = fixture()
        cases = [
            # trace_selected contradicts the V74 selection ledger.
            _mutate(base, "trace_selected=1", "trace_selected=0"),
            # normalized state contradicts the V74 k block.
            _mutate(
                base, f"normalized_before={_f(2.0)}", f"normalized_before={_f(2.5)}"
            ),
            # Extra budget cycle spliced in.
            base
            + _mutate(
                next(
                    line
                    for line in base.splitlines()
                    if line.startswith("BFS_SST_BUDGET_V75")
                ),
                "cycle=1",
                "cycle=3",
            )
            + "\n",
            # Reordered producer groups: V74 rows before budget rows.
            "\n".join(
                [
                    line
                    for line in base.splitlines()
                    if line.startswith("BFS_FIXED_DIRECTION_V74")
                ]
                + [
                    line
                    for line in base.splitlines()
                    if not line.startswith("BFS_FIXED_DIRECTION_V74")
                ]
            )
            + "\n",
        ]
        for content in cases:
            with self.subTest(content=content[:80]):
                self.assert_rejected(content)

    def test_symlink_and_non_utf8_log_rejected(self):
        with tempfile.TemporaryDirectory() as p:
            real = Path(p) / "real.log"
            real.write_text(fixture())
            link = Path(p) / "link.log"
            link.symlink_to(real)
            with self.assertRaises(ValueError):
                check_native_log(link)
            bad = Path(p) / "bad.log"
            bad.write_bytes(fixture().encode() + b"\xff\xfe\n")
            with self.assertRaises(ValueError):
                check_native_log(bad)


class HistoryAndMainValidationTests(unittest.TestCase):
    def test_history_exact_contract(self):
        good = fixture(history=True)
        with tempfile.TemporaryDirectory() as p:
            log = Path(p) / "stderr.log"
            out = Path(p) / "out"
            out.mkdir()
            log.write_text(good)
            _name, evidence = plot_native_accepted_history(out, log)
            self.assertEqual([i for i, _ in evidence], list(range(1, 23)))
            for mutated in (
                _mutate(good, "ratio=" + _f(0.9), "ratio=nan"),
                _mutate(good, "baseline=1", "baseline=2"),
                _mutate(
                    good,
                    "physical_converged=0 qualified=0",
                    "physical_converged=0 qualified=0 committed=1",
                ),
                _mutate(good, "iteration=1 merit=", "iteration=01 merit="),
            ):
                log.write_text(mutated)
                with self.assertRaises(ValueError):
                    plot_native_accepted_history(out, log)

    def test_main_end_to_end_and_no_overwrite_of_input(self):
        with tempfile.TemporaryDirectory() as p:
            log = Path(p) / "stderr.log"
            log.write_text(fixture(history=True))
            out = Path(p) / "out"
            self.assertEqual(
                main(["--native-log", str(log), "--output-dir", str(out)]), 0
            )
            payload = json.loads((out / "signed_budget_evidence_v77.json").read_text())
            self.assertEqual(len(payload["records"]), 8)
            self.assertEqual(len(payload["figures"]), 4)
            # Abbreviated / duplicated options are not silently accepted.
            with self.assertRaises((ValueError, SystemExit)):
                main(["--native", str(log), "--output-dir", str(out)])
            with self.assertRaises((ValueError, SystemExit)):
                main(
                    [
                        "--native-log",
                        str(log),
                        "--native-log",
                        str(log),
                        "--output-dir",
                        str(out),
                    ]
                )
            # Output must never overwrite the input log via a symlink.
            victim = Path(p) / "victim.json"
            victim.write_text("keep")
            link_out = Path(p) / "link_out"
            link_out.mkdir()
            (link_out / "signed_budget_evidence_v77.json").symlink_to(victim)
            self.assertEqual(
                main(["--native-log", str(log), "--output-dir", str(link_out)]),
                2,
            )
            self.assertEqual(victim.read_text(), "keep")

    def test_plot_rejects_forged_audit(self):
        with tempfile.TemporaryDirectory() as p:
            log = Path(p) / "stderr.log"
            log.write_text(fixture())
            audit = check_native_log(log)
            audit["records"] = audit["records"][:4]
            with self.assertRaises(ValueError):
                plot_signed_budgets(Path(p) / "out", audit)
            audit = check_native_log(log)
            audit["records"][0]["raw_residual_delta"] = float("inf")
            with self.assertRaises(ValueError):
                plot_signed_budgets(Path(p) / "out2", audit)


if __name__ == "__main__":
    unittest.main()
