"""Fail-closed validation for scripts/run_bfs_sst_sensitivity_v81.py."""

import hashlib
import importlib.util
import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SCRIPT = ROOT / "scripts" / "run_bfs_sst_sensitivity_v81.py"


def load_module():
    spec = importlib.util.spec_from_file_location("run_bfs_sst_sensitivity_v81", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def make_case(path, setup=None, raw_setup=None):
    import h5py

    if raw_setup is None:
        if setup is None:
            setup = {
                "numerics": {"raw_settings": {"sst_transport_max_iterations": "800"}}
            }
        raw_setup = json.dumps(setup)
    with h5py.File(path, "w") as h5:
        h5.create_dataset("mesh", data=[1, 2, 3])
        h5.attrs["case_setup_json"] = raw_setup
    return path


def make_solver(path, body):
    path.write_text(f"#!{sys.executable}\n{body}")
    path.chmod(0o755)
    return path


BEGIN = "BFS_PHASE_V10 iteration=1 phase=SST_TRANSPORT_BEGIN budget=40 target=1e-08"
END = (
    "BFS_PHASE_V10 iteration=1 phase=SST_TRANSPORT_END committed=0 "
    "converged=0 iterations=40 k_residual=0.001 omega_residual=0.002 "
    "k_floor_events=3 omega_floor_events=4"
)


def solver_printing(*lines, exit_code=0):
    body = "import sys\n"
    for line in lines:
        body += f"print({line!r}, file=sys.stderr, flush=True)\n"
    body += f"raise SystemExit({exit_code})\n"
    return body


class SensitivityValidationTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        self.module = load_module()
        self.case = make_case(self.root / "case.h5")
        self.solver = make_solver(self.root / "solver", solver_printing(BEGIN, END))
        self.out = self.root / "run"

    def run_main(self, *extra, case=None, solver=None, out=None):
        argv = [
            "--case",
            str(case or self.case),
            "--solver",
            str(solver or self.solver),
            "--output-dir",
            str(out or self.out),
            *extra,
        ]
        return self.module.main(argv)

    def verdict(self, out=None):
        return json.loads(((out or self.out) / "verdict.json").read_text())

    def test_valid_rejected_candidate_is_recorded_not_accepted(self):
        before = hashlib.sha256(self.case.read_bytes()).hexdigest()
        self.assertEqual(self.run_main("--molecular"), 0)
        verdict = self.verdict()
        self.assertTrue(verdict["full_SST_TRANSPORT_END_seen"])
        self.assertFalse(verdict["sst_committed"])
        self.assertFalse(verdict["sst_converged"])
        self.assertEqual(verdict["sst_iterations"], 40)
        self.assertFalse(verdict["outer_accepted"])
        self.assertFalse(verdict["timed_out"])
        self.assertEqual(hashlib.sha256(self.case.read_bytes()).hexdigest(), before)
        import h5py

        with h5py.File(self.out / "sensitivity.cfdx.h5") as h5:
            raw = json.loads(h5.attrs["case_setup_json"])["numerics"]["raw_settings"]
        self.assertEqual(raw["sst_transport_max_iterations"], "40")
        self.assertEqual(raw["sst_molecular_wall_diffusion"], "true")
        self.assertEqual(raw["sst_omega_newton_sink"], "false")
        self.assertEqual(raw["sst_sequential_omega_first"], "false")

    def test_scientific_sst_target_matches_native_double(self):
        for index, value in enumerate(
            ("1.0000000000000000e-08", "0.00000001", "1.00000000000000002e-08")
        ):
            with self.subTest(value=value):
                solver = make_solver(
                    self.root / f"valid_{index}",
                    solver_printing(BEGIN.replace("1e-08", value), END),
                )
                out = self.root / f"valid_run_{index}"
                self.assertEqual(self.run_main(solver=solver, out=out), 0)
                self.assertTrue(self.verdict(out)["full_SST_TRANSPORT_END_seen"])

    def test_wrong_sst_targets_are_refused(self):
        for index, value in enumerate(
            ("0", "1e-07", "1.000000000000001e-08", "nan", "inf", "1e999", "1e-999")
        ):
            with self.subTest(value=value):
                solver = make_solver(
                    self.root / f"invalid_{index}",
                    solver_printing(BEGIN.replace("1e-08", value), END),
                )
                out = self.root / f"invalid_run_{index}"
                self.assertEqual(self.run_main(solver=solver, out=out), 2)
                self.assertFalse(self.verdict(out)["full_SST_TRANSPORT_END_seen"])

    def test_budget_below_solver_minimum_refused_before_output(self):
        self.assertNotEqual(self.run_main("--iterations", "9"), 0)
        self.assertFalse(self.out.exists())

    def test_nonpositive_seconds_refused_before_output(self):
        self.assertNotEqual(self.run_main("--seconds", "0"), 0)
        self.assertFalse(self.out.exists())

    def test_missing_solver_refused_before_output(self):
        self.assertNotEqual(self.run_main(solver=self.root / "absent"), 0)
        self.assertFalse(self.out.exists())

    def test_existing_output_sentinel_never_overwritten(self):
        self.out.mkdir()
        sentinel = self.out / "verdict.json"
        sentinel.write_text("keep")
        self.assertNotEqual(self.run_main(), 0)
        self.assertEqual(sentinel.read_text(), "keep")

    def test_output_symlink_refused(self):
        target = self.root / "elsewhere"
        target.mkdir()
        self.out.symlink_to(target, target_is_directory=True)
        self.assertNotEqual(self.run_main(), 0)
        self.assertEqual(list(target.iterdir()), [])

    def test_source_symlink_refused(self):
        link = self.root / "link.h5"
        link.symlink_to(self.case)
        self.assertNotEqual(self.run_main(case=link), 0)
        self.assertFalse(self.out.exists())

    def test_source_fifo_refused_without_hanging(self):
        fifo = self.root / "fifo.h5"
        os.mkfifo(fifo)
        proc = subprocess.run(
            [
                sys.executable,
                str(SCRIPT),
                "--case",
                str(fifo),
                "--solver",
                str(self.solver),
                "--output-dir",
                str(self.out),
            ],
            check=False,
            timeout=20,
            capture_output=True,
            text=True,
        )
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse(self.out.exists())

    def test_forged_or_incoherent_end_lines_refused(self):
        cases = {
            "prefix": (BEGIN, END.replace("BFS_PHASE_V10", "BFS_PHASE_V10X")),
            "no_begin": (END,),
            "budget_mismatch": (BEGIN.replace("budget=40", "budget=41"), END),
            "substring_phase": (
                BEGIN,
                "BFS_PHASE_V10 iteration=1 note=phase=SST_TRANSPORT_END",
            ),
            "iterations_over_budget": (
                BEGIN,
                END.replace("iterations=40", "iterations=41"),
            ),
        }
        for name, lines in cases.items():
            with self.subTest(name=name):
                solver = make_solver(
                    self.root / f"solver_{name}", solver_printing(*lines)
                )
                out = self.root / f"run_{name}"
                self.assertEqual(self.run_main(solver=solver, out=out), 2)
                self.assertFalse(self.verdict(out)["full_SST_TRANSPORT_END_seen"])

    def test_child_exit_without_end_is_not_a_timeout(self):
        solver = make_solver(
            self.root / "solver_fail", solver_printing(BEGIN, exit_code=3)
        )
        self.assertEqual(self.run_main(solver=solver), 2)
        verdict = self.verdict()
        self.assertFalse(verdict["timed_out"])
        self.assertTrue(verdict["child_exited_without_end"])
        self.assertEqual(verdict["native_returncode_after_stopping"], 3)

    def test_inherited_cfdx_env_is_scrubbed(self):
        body = (
            "import json, os, sys\n"
            "out = sys.argv[sys.argv.index('--output-dir') + 1]\n"
            "os.makedirs(out, exist_ok=True)\n"
            "open(os.path.join(out, 'env.json'), 'w').write(json.dumps(dict(os.environ)))\n"
            f"print({BEGIN!r}, file=sys.stderr, flush=True)\n"
            f"print({END!r}, file=sys.stderr, flush=True)\n"
        )
        solver = make_solver(self.root / "solver_env", body)
        old = os.environ.get("CFDX_SST_ROW_BUDGET")
        os.environ["CFDX_SST_ROW_BUDGET"] = "999"
        try:
            self.assertEqual(self.run_main(solver=solver), 0)
        finally:
            if old is None:
                del os.environ["CFDX_SST_ROW_BUDGET"]
            else:
                os.environ["CFDX_SST_ROW_BUDGET"] = old
        env = json.loads((self.out / "outputs" / "env.json").read_text())
        self.assertNotIn("CFDX_SST_ROW_BUDGET", env)
        self.assertEqual(env["CFDX_BFS_STAGE_TRACE"], "1")

    def test_unbounded_stderr_line_is_capped(self):
        body = (
            "import sys\n"
            "sys.stderr.write('x' * (5 * 1024 * 1024))\n"
            "sys.stderr.flush()\n"
        )
        solver = make_solver(self.root / "solver_flood", body)
        self.assertEqual(
            self.run_main(
                solver=solver,
            ),
            2,
        )
        self.assertLessEqual(
            (self.out / "native.stderr").stat().st_size, 2 * 1024 * 1024
        )

    def test_change_case_refuses_existing_destination(self):
        dest = self.root / "dest.h5"
        dest.write_text("keep")
        with self.assertRaises(self.module.SensitivityError):
            self.module.change_case(self.case, dest, 40, False, False, False)
        self.assertEqual(dest.read_text(), "keep")

    def test_change_case_refuses_source_as_destination(self):
        before = self.case.read_bytes()
        with self.assertRaises(self.module.SensitivityError):
            self.module.change_case(self.case, self.case, 40, False, False, False)
        self.assertEqual(self.case.read_bytes(), before)

    def test_malformed_case_setup_creates_no_destination(self):
        bad_setups = [
            '{"numerics":{"raw_settings":{}},"numerics":{"raw_settings":{}}}',
            '{"numerics":{"raw_settings":{"x":NaN}}}',
            '{"numerics":{"raw_settings":{"x":1}}}',
            '{"other":{}}',
            "not json",
        ]
        for index, raw in enumerate(bad_setups):
            with self.subTest(index=index):
                case = make_case(self.root / f"bad{index}.h5", raw_setup=raw)
                dest = self.root / f"bad{index}_out.h5"
                with self.assertRaises(self.module.SensitivityError):
                    self.module.change_case(case, dest, 40, False, False, False)
                self.assertFalse(dest.exists())

    def test_external_link_case_refused(self):
        import h5py

        other = make_case(self.root / "other.h5")
        case = make_case(self.root / "ext.h5")
        with h5py.File(case, "a") as h5:
            h5["external"] = h5py.ExternalLink(str(other), "mesh")
        dest = self.root / "ext_out.h5"
        with self.assertRaises(self.module.SensitivityError):
            self.module.change_case(case, dest, 40, False, False, False)
        self.assertFalse(dest.exists())


if __name__ == "__main__":
    unittest.main()
