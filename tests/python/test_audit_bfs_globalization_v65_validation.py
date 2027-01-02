"""Fail-closed validation regressions for the V65 same-operator audit.

Producer contract (``steady_incompressible_solver.h`` +
``comparable_physical_merit_v65.h``): per iteration, trials in retry
order (``scientific<<setprecision(12)`` doubles, ``baseline`` only at
iteration 1, ``accepted = baseline or (joint_ok and monotone_ok)``,
``joint_ok`` iff ``largest_growth <= 1.20``, ``monotone_ok`` iff
``ratio <= 0.995``, ``ratio = trial_merit / max(old_merit, 1e-300)``,
``worst_block`` in 0..5, rc/div gaps <= 1e-10), then exactly one V65
commit and one V13 committed row (with ``nut_closure``); a rejected
trial throws and is retried, so only the final iteration may end on
rejections and no trial follows the terminal ``Converged`` line.
Anything else must fail closed instead of being reinterpreted.
"""

import json
import os
import signal
import tempfile
import unittest
from pathlib import Path

from scripts.audit_bfs_globalization_v65 import audit, main, physical_setup_equal


def sci(value):
    return f"{value:.12e}"


def trial(iteration=1, retry=0, **over):
    row = {
        "beta": sci(1.0),
        "baseline": "1" if iteration == 1 else "0",
        "old_merit": sci(3.0),
        "trial_merit": sci(2.0),
        "ratio": sci(2.0 / 3.0),
        "largest_growth": sci(1.0),
        "worst_block": "0",
        "joint_ok": "1",
        "monotone_ok": "1",
        "accepted": "1",
        "old_rc_gap": sci(1e-14),
        "trial_rc_gap": sci(1e-14),
        "old_div_gap": sci(1e-15),
        "trial_div_gap": sci(1e-15),
        "old_authoritative_phi_gap": sci(1e-3),
        "trial_authoritative_phi_gap": sci(2e-3),
        "same_state_operator": "1",
        "qualified": "0",
        "committed": "0",
    }
    row.update(over)
    fields = " ".join(f"{key}={value}" for key, value in row.items())
    return (
        f"GLOBAL_SAME_OPERATOR_TRIAL_V65 iteration={iteration} retry={retry} {fields}\n"
    )


def commit(iteration=1, **over):
    row = {
        "merit": sci(2.0),
        "ratio": sci(2.0 / 3.0),
        "baseline": "1" if iteration == 1 else "0",
        "physical_converged": "0",
        "qualified": "0",
    }
    row.update(over)
    fields = " ".join(f"{key}={value}" for key, value in row.items())
    return f"GLOBAL_SAME_OPERATOR_COMMITTED_V65 iteration={iteration} {fields}\n"


def physical(iteration=1, **over):
    row = {
        "U": "2",
        "p_continuity": "0.01",
        "k": "0.001",
        "omega": "0.01",
        "nut_closure": "0",
        "merit": "2",
        "converged": "0",
        "qualified": "0",
    }
    row.update(over)
    fields = " ".join(f"{key}={value}" for key, value in row.items())
    return f"GLOBAL_NONLINEAR_COMMITTED_V13 iteration={iteration} {fields}\n"


def nominal():
    return trial() + commit() + physical()


class ParsingTests(unittest.TestCase):
    def assert_rejected(self, text, **kwargs):
        with self.assertRaises((ValueError, TypeError)):
            audit(text, **kwargs)

    def test_nominal_and_halted(self):
        report = audit(nominal())
        self.assertEqual(report["iterations_committed"], 1)
        halted = nominal() + trial(
            2,
            old_merit=sci(2.0),
            trial_merit=sci(1.991),
            ratio=sci(0.9955),
            monotone_ok="0",
            accepted="0",
        )
        report = audit(halted)
        self.assertTrue(report["halted_trial"]["all_rejected"])
        self.assertEqual(report["halted_trial"]["iteration"], 2)

    def test_malformed_records(self):
        base = nominal()
        cases = {
            "duplicate field last-wins": base.replace(
                "beta=", "beta=9.000000000000e+00 beta=", 1
            ),
            "unknown token": base.replace(" committed=0", " extra=1 committed=0", 1),
            "junk token": base.replace(" committed=0", " junk committed=0", 1),
            "field order": base.replace(
                "joint_ok=1 monotone_ok=1", "monotone_ok=1 joint_ok=1", 1
            ),
            "double space": base.replace(" retry=0", "  retry=0", 1),
            "trailing space": base.replace("committed=0\n", "committed=0 \n", 1),
            "quoted marker": "see " + base,
            "indented marker": " " + base,
            "truncated trial": base.replace(" committed=0", "", 1),
            "truncated commit": base.replace(" qualified=0\n", "\n", 1),
            "missing nut_closure": base.replace(" nut_closure=0", "", 1),
            "duplicate physical field": base.replace("U=2", "U=9 U=2", 1),
            "unknown physical field": base.replace(
                " converged=0", " extra=1 converged=0", 1
            ),
        }
        for name, text in cases.items():
            with self.subTest(name=name):
                self.assert_rejected(text)

    def test_noncanonical_numbers(self):
        base = nominal()
        cases = {
            "iteration leading zero": base.replace("iteration=1", "iteration=01", 1),
            "iteration signed": base.replace("iteration=1", "iteration=+1", 1),
            "iteration underscore": base.replace("iteration=1", "iteration=1_0", 1),
            "iteration unicode": base.replace("iteration=1", "iteration=١", 1),
            "retry float": base.replace("retry=0", "retry=0.0", 1),
            "beta plain": base.replace(f"beta={sci(1.0)}", "beta=1", 1),
            "beta negative zero": base.replace(
                f"beta={sci(1.0)}", "beta=-0.000000000000e+00", 1
            ),
            "beta 11 decimals": base.replace(
                f"beta={sci(1.0)}", "beta=1.00000000000e+00", 1
            ),
            "beta short exponent": base.replace(
                f"beta={sci(1.0)}", "beta=1.000000000000e+0", 1
            ),
            "beta unnormalized": base.replace(
                f"beta={sci(1.0)}", "beta=10.000000000000e-01", 1
            ),
            "ratio underflow": base.replace(
                f"ratio={sci(2.0 / 3.0)}", "ratio=1.000000000000e-999", 1
            ),
            "gap inf": base.replace(f"old_rc_gap={sci(1e-14)}", "old_rc_gap=inf", 1),
            "commit merit plain": base.replace(f"merit={sci(2.0)}", "merit=2", 1),
            "physical merit underscore": base.replace("merit=2", "merit=2_0", 1),
            "physical U signed": base.replace("U=2", "U=+2", 1),
            "physical U underflow": base.replace("U=2", "U=1.000000000000e-999", 1),
            "worst_block too large": base.replace("worst_block=0", "worst_block=6", 1),
            "worst_block negative": base.replace("worst_block=0", "worst_block=-1", 1),
            "flag 00": base.replace("joint_ok=1", "joint_ok=00", 1),
            "flag true": base.replace("accepted=1", "accepted=true", 1),
        }
        for name, text in cases.items():
            with self.subTest(name=name):
                self.assert_rejected(text)

    def test_qualification_claims(self):
        base = nominal()
        cases = {
            "trial qualified": base.replace(
                "same_state_operator=1 qualified=0",
                "same_state_operator=1 qualified=1",
                1,
            ),
            "commit qualified": commit(qualified="1") + physical(),
            "physical qualified": trial() + commit() + physical(qualified="1"),
            "claim true": base + "qualified=true\n",
            "claim json": base + '"physical_qualification": true\n',
            "claim physically": base + "physically_qualified=1\n",
            "claim solver yes": base + "solver_qualified_last=yes\n",
            "claim spaced": base + "qualified = 01\n",
            "same_state forged": base.replace(
                "same_state_operator=1", "same_state_operator=0", 1
            ),
            "trial committed": base.replace("committed=0", "committed=1", 1),
        }
        for name, text in cases.items():
            with self.subTest(name=name):
                self.assert_rejected(
                    trial() + text if name == "commit qualified" else text
                )


class RelationTests(unittest.TestCase):
    def assert_rejected(self, text, **kwargs):
        with self.assertRaises((ValueError, TypeError)):
            audit(text, **kwargs)

    def test_incoherent_relations(self):
        rejected2 = {
            "old_merit": sci(2.0),
            "trial_merit": sci(1.991),
            "ratio": sci(0.9955),
            "monotone_ok": "0",
            "accepted": "0",
        }
        cases = {
            "baseline missing at 1": trial(baseline="0") + commit() + physical(),
            "commit baseline mismatch": trial() + commit(baseline="0") + physical(),
            "ratio not trial over old": trial(ratio=sci(0.5))
            + commit(ratio=sci(0.5))
            + physical(),
            "joint ok despite growth": trial(largest_growth=sci(1.3))
            + commit()
            + physical(),
            "joint not ok despite growth": trial(joint_ok="0") + commit() + physical(),
            "monotone ok despite ratio": nominal()
            + trial(
                2,
                old_merit=sci(2.0),
                trial_merit=sci(1.998),
                ratio=sci(0.999),
                accepted="0",
            ),
            "monotone not ok despite ratio": nominal()
            + trial(
                2,
                old_merit=sci(2.0),
                trial_merit=sci(1.98),
                ratio=sci(0.99),
                monotone_ok="0",
                accepted="0",
            ),
            "accepted despite joint": nominal()
            + trial(2, **{**rejected2, "accepted": "1", "joint_ok": "0"})
            + commit(2, merit=sci(1.991), ratio=sci(0.9955))
            + physical(2),
            "baseline rejected": trial(accepted="0") + commit() + physical(),
            "physical merit hides component": trial() + commit() + physical(U="3"),
            "negative authoritative gap": trial(
                old_authoritative_phi_gap="-1.000000000000e-03"
            )
            + commit()
            + physical(),
            "commit merit mismatch": trial() + commit(merit=sci(2.1)) + physical(),
            "commit ratio mismatch": trial() + commit(ratio=sci(0.6)) + physical(),
            "physical converged mismatch": trial()
            + commit(physical_converged="1")
            + physical(),
        }
        for name, text in cases.items():
            with self.subTest(name=name):
                self.assert_rejected(text)

    def test_sequence(self):
        halted2 = trial(
            2,
            old_merit=sci(2.0),
            trial_merit=sci(1.991),
            ratio=sci(0.9955),
            monotone_ok="0",
            accepted="0",
        )
        accepted2 = trial(2, old_merit=sci(2.0), trial_merit=sci(1.98), ratio=sci(0.99))
        cases = {
            "commit before trial": commit() + trial() + physical(),
            "physical before commit": trial() + physical() + commit(),
            "next trial before commit": trial() + accepted2 + commit() + physical(),
            "retry skip": nominal()
            + trial(
                2,
                retry=1,
                old_merit=sci(2.0),
                trial_merit=sci(1.991),
                ratio=sci(0.9955),
                monotone_ok="0",
                accepted="0",
            ),
            "retry repeat": nominal() + halted2 + halted2,
            "trial after accepted": trial() + trial(retry=1) + commit() + physical(),
            "two accepted": nominal()
            + accepted2
            + trial(
                2, retry=1, old_merit=sci(2.0), trial_merit=sci(1.98), ratio=sci(0.99)
            )
            + commit(2, merit=sci(1.98), ratio=sci(0.99))
            + physical(2),
            "halted skips iteration": nominal()
            + trial(
                3,
                old_merit=sci(2.0),
                trial_merit=sci(1.991),
                ratio=sci(0.9955),
                monotone_ok="0",
                accepted="0",
            ),
            "trial after terminal": nominal() + "Converged NO Iterations 1\n" + halted2,
            "duplicate terminal": nominal()
            + "Converged NO Iterations 1\nConverged NO Iterations 1\n",
            "quoted terminal": nominal() + "note: Converged YES Iterations 1\n",
            "terminal count mismatch": nominal() + "Converged NO Iterations 40\n",
            "duplicate commit": nominal() + commit(),
            "duplicate physical": nominal() + physical(),
        }
        for name, text in cases.items():
            with self.subTest(name=name):
                self.assert_rejected(text)

    def test_terminal_convergence(self):
        report = audit(nominal() + "Converged YES Iterations 1\n")
        self.assertFalse(report["certified_convergence"])
        converged = (
            trial()
            + commit(physical_converged="1")
            + physical(converged="1")
            + "Converged YES Iterations 1\n"
        )
        self.assertTrue(audit(converged)["certified_convergence"])

    def test_baseline_and_historical_logs(self):
        good = physical(1) + physical(2, U="1", merit="1")
        report = audit(nominal(), baseline_log=good, historical_v47_log=good)
        self.assertEqual(report["historical_coupled"]["committed_steps"], 2)
        cases = {
            "out of order": physical(2) + physical(1),
            "fragmented": physical(1) + physical(3),
            "v65 marker in baseline": good + trial(),
            "claim in baseline": good + "qualified=1\n",
            "missing nut_closure": good.replace(" nut_closure=0", "", 1),
        }
        for name, text in cases.items():
            with self.subTest(name=name):
                self.assert_rejected(nominal(), baseline_log=text)

    def test_input_types(self):
        self.assert_rejected(nominal().encode())
        self.assert_rejected(nominal() + "\x00")
        self.assert_rejected(None)


def write_case(path, setup=None, mesh="mesh"):
    import h5py

    if setup is None:
        setup = {"numerics": {"raw_settings": {"density": "1"}}}
    with h5py.File(path, "w") as handle:
        handle.attrs["mesh_hash"] = mesh
        handle.attrs["topology_hash"] = "topology"
        handle.attrs["geometry_hash"] = "geometry"
        handle.attrs["case_setup_json"] = (
            setup if isinstance(setup, str) else json.dumps(setup)
        )


class MainTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.root = Path(self.tmp.name)
        for name in ("v65", "baseline", "v47"):
            (self.root / f"{name}.log").write_text(
                nominal() if name == "v65" else physical(), encoding="utf-8"
            )
        write_case(self.root / "baseline.h5")
        write_case(
            self.root / "v65.h5",
            {
                "numerics": {
                    "raw_settings": {
                        "density": "1",
                        "v13_joint_globalization": "true",
                        "coupled_composite_backtracking_retries_v47": "10",
                    }
                }
            },
        )

    def tearDown(self):
        self.tmp.cleanup()

    def argv(self, output="out.json", extra=("--allow-partial",)):
        return [
            "--v65-log",
            str(self.root / "v65.log"),
            "--baseline-log",
            str(self.root / "baseline.log"),
            "--historical-v47-log",
            str(self.root / "v47.log"),
            "--baseline-case",
            str(self.root / "baseline.h5"),
            "--v65-case",
            str(self.root / "v65.h5"),
            "--output",
            str(self.root / output),
            *extra,
        ]

    def test_main_nominal_and_incomplete(self):
        self.assertEqual(main(self.argv()), 0)
        report = json.loads((self.root / "out.json").read_text(encoding="utf-8"))
        self.assertEqual(report["iterations_committed"], 1)
        self.assertIn("sha256", report)
        # Without --allow-partial the diagnostic report is still written,
        # but the run is rejected with a clean nonzero code.
        self.assertNotEqual(main(self.argv("partial.json", extra=())), 0)
        self.assertTrue((self.root / "partial.json").exists())

    def test_main_missing_log_clean_code(self):
        argv = self.argv()
        argv[1] = str(self.root / "absent.log")
        self.assertEqual(main(argv), 3)
        self.assertFalse((self.root / "out.json").exists())

    def test_main_refuses_symlink_and_alias(self):
        os.symlink(self.root / "v65.log", self.root / "link.log")
        argv = self.argv()
        argv[1] = str(self.root / "link.log")
        self.assertEqual(main(argv), 3)
        os.symlink(self.root / "target.json", self.root / "out.json")
        self.assertEqual(main(self.argv()), 3)
        self.assertFalse((self.root / "target.json").exists())
        self.assertEqual(main(self.argv(output="v65.log")), 3)
        self.assertEqual((self.root / "v65.log").read_text(encoding="utf-8"), nominal())

    def test_main_fifo_log_rejected_without_blocking(self):
        fifo = self.root / "fifo.log"
        os.mkfifo(fifo)
        argv = self.argv()
        argv[1] = str(fifo)

        def handler(signum, frame):
            raise TimeoutError("blocked on FIFO")

        previous = signal.signal(signal.SIGALRM, handler)
        signal.setitimer(signal.ITIMER_REAL, 5)
        try:
            self.assertEqual(main(argv), 3)
        finally:
            signal.setitimer(signal.ITIMER_REAL, 0)
            signal.signal(signal.SIGALRM, previous)

    def test_physical_setup_equal(self):
        physical_setup_equal(self.root / "baseline.h5", self.root / "v65.h5")
        cases = {}
        write_case(self.root / "mesh.h5", mesh="other")
        cases["mesh mismatch"] = self.root / "mesh.h5"
        write_case(
            self.root / "physics.h5",
            {"numerics": {"raw_settings": {"density": "2"}}},
        )
        cases["physics changed"] = self.root / "physics.h5"
        write_case(self.root / "broken.h5", "{not json")
        cases["broken json"] = self.root / "broken.h5"
        write_case(
            self.root / "dup.h5",
            '{"numerics": {"raw_settings": {"density": "1", "density": "1"}}}',
        )
        cases["duplicate keys"] = self.root / "dup.h5"
        write_case(
            self.root / "nan.h5",
            '{"numerics": {"raw_settings": {"density": NaN}}}',
        )
        cases["nan constant"] = self.root / "nan.h5"
        write_case(self.root / "shape.h5", {"numerics": {"raw_settings": []}})
        cases["raw_settings not object"] = self.root / "shape.h5"
        for name, path in cases.items():
            with self.subTest(name=name), self.assertRaises((ValueError, TypeError)):
                physical_setup_equal(self.root / "baseline.h5", path)


if __name__ == "__main__":
    unittest.main()
