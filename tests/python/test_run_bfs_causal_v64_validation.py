"""Fail-closed validation regressions for scripts/run_bfs_causal_v64.py.

A fake producer-exact solver prints the nine audited traces documented for
the V64 replay (four BFS_PHASE_V10 phases, FPHYS V51, POST_SST_MOMENTUM,
INCOMPRESSIBLE_ITER, GLOBAL_NONLINEAR_V8, GLOBAL_NONLINEAR_COMMITTED_V13)
and, only under CFDX_FPHYS_CAUSAL_V64=1, the causal records.  Every
mutation below must be refused with a clean code 2 and no result.json.
"""

import hashlib
import importlib.util
import json
import os
import subprocess
import sys
import tempfile
import time
import unittest
from pathlib import Path
from unittest import mock

ROOT = Path(__file__).resolve().parents[2]
SCRIPT = ROOT / "scripts" / "run_bfs_causal_v64.py"

TRACES = [
    "BFS_PHASE_V10 iteration=1 phase=COUPLED_LINEAR_BEGIN",
    (
        "BFS_PHASE_V10 iteration=1 phase=COUPLED_LINEAR_END status=0 "
        "iterations=40 true_relative=5.201230000000e-13 actual_krylov=fgmres "
        "actual_preconditioner=block_local resolved_schur=coupled"
    ),
    (
        "BFS_PHASE_V10 iteration=1 phase=SST_TRANSPORT_BEGIN budget=200 "
        "target=1.000000000000e-10"
    ),
    (
        "BFS_PHASE_V10 iteration=1 phase=SST_TRANSPORT_END committed=1 "
        "converged=1 iterations=196 k_residual=1.713360000000e-11 "
        "omega_residual=1.535520000000e-11 k_floor_events=0 "
        "omega_floor_events=0"
    ),
    (
        "FPHYS_CANDIDATE_V51 iteration=1 retry=0 cells=152 entries=912 "
        "closed=1 replay_identical=1 flux_defect=1.000000000000e-12 "
        "merit=1.898668000000e+00 continuity=1.266899000000e-02 "
        "k=1.000000000000e-01 omega=2.000000000000e-01 "
        "raw_u=3.000000000000e-01 raw_k=4.000000000000e-01 "
        "raw_omega=5.000000000000e-01 fingerprint=123456789 "
        "qualified=0 committed=0"
    ),
    (
        "POST_SST_MOMENTUM iteration=1 old_nut_operator=1.346709000000e+00 "
        "refreshed_nut_operator=1.898668000000e+00 "
        "relative_nut_change=1.000000000000e-01 qualified=0"
    ),
    (
        "GLOBAL_NONLINEAR_V8 iteration=1 schur=coupled method=1 "
        "U=1.898668000000e+00 p_continuity=1.266899000000e-02 "
        "k=1.000000000000e-01 omega=2.000000000000e-01 "
        "nut_closure=1.000000000000e-03 merit=1.898668000000e+00 "
        "accepted=0 qualified=0"
    ),
    (
        "INCOMPRESSIBLE_ITER iter=1 "
        "momentum_residual_rhs_relative=1.898668000000e+00 "
        "momentum_residual_reference_relative=1.000000000000e+00 "
        "momentum_residual_raw=2.000000000000e+00 "
        "momentum_rhs_scale=1.000000000000e+00 "
        "momentum_residual_reference=2.000000000000e+00 "
        "momentum_active_component_residual_max=1.898668000000e+00 "
        "momentum_rhs_scale_components=(1.000000000000e+00,"
        "1.000000000000e+00,1.000000000000e+00) "
        "momentum_rhs_relative_components=(1.898668000000e+00,"
        "1.000000000000e+00,1.000000000000e+00) "
        "continuity_normalized=1.266899000000e-02 "
        "velocity_change_inf=1.000000000000e-01 "
        "pressure_change_inf=1.000000000000e-01 "
        "alpha_u=1.000000000000e+00 alpha_p=1.000000000000e+00 "
        "pressure_linear_iterations=0 "
        "pressure_relative_residual=0.000000000000e+00 "
        "momentum_linear_iterations=0 "
        "flux_velocity_mismatch_linf=1.000000000000e-12 "
        "worst_momentum_cell=3 worst_momentum_patch=0 "
        "high_order_fraction=1.000000000000e+00 full_order_eligible=1"
    ),
    (
        "GLOBAL_NONLINEAR_COMMITTED_V13 iteration=1 U=1.898668000000e+00 "
        "p_continuity=1.266899000000e-02 k=1.000000000000e-01 "
        "omega=2.000000000000e-01 nut_closure=1.000000000000e-03 "
        "merit=1.898668000000e+00 converged=0 qualified=0"
    ),
]

CAUSAL = [
    (
        "BFS_CAUSAL_V64 iteration=1 retry=0 cells=152 flow_changed=1 "
        "sst_changed=1 relative_flow_delta=1.000000000000e-02 "
        "relative_sst_delta=2.000000000000e-02 "
        "recomposition_error=1.000000000000e-12 rc00=1.000000000000e-15 "
        "rc10=1.000000000000e-15 rc01=1.000000000000e-15 "
        "rc11=1.000000000000e-15 phi_flow=1.000000000000e-01 "
        "phi_sst=1.000000000000e-02 phi_interaction=2.000000000000e-02 "
        "phi_interaction_face=5 nut_flow=1.000000000000e-03 "
        "nut_sst=3.000000000000e-03 nut_interaction=2.000000000000e-03 "
        "nut_interaction_cell=1 qualified=0 committed=0 "
        "four_corners_reassembled=1"
    ),
] + [
    f"BFS_CAUSAL_BLOCK_V64 iteration=1 block={i} "
    "raw00=1.000000000000e+00 raw10=8.000000000000e-01 "
    "raw01=1.100000000000e+00 raw11=9.000000000000e-01 "
    "flow_only_delta=2.000000000000e-01 "
    "sst_only_delta=1.000000000000e-01 "
    "interaction=5.000000000000e-02 "
    "interaction_relative=4.545454545455e-02 "
    f"worst_after_cell={i} worst_interaction_cell={i} "
    "qualified=0 committed=0"
    for i in range(6)
]


def load_module():
    sys.path.insert(0, str(ROOT / "scripts"))
    try:
        spec = importlib.util.spec_from_file_location("run_bfs_causal_v64", SCRIPT)
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        return module
    finally:
        sys.path.pop(0)


class RunBfsCausalV64ValidationTest(unittest.TestCase):
    def setUp(self):
        self.module = load_module()
        self.tmp = tempfile.TemporaryDirectory()
        self.root = Path(self.tmp.name)
        self.case = self.root / "case.cfdx.h5"
        self.case.write_bytes(b"case-bytes")
        self.counter = 0

    def tearDown(self):
        self.tmp.cleanup()

    def make_solver(
        self,
        traces=None,
        causal=None,
        causal_mode="diagnostic",
        extra="",
        exit_code=1,
    ):
        self.counter += 1
        solver = self.root / f"solver{self.counter}"
        body = f"""#!{sys.executable}
import os, sys, time
TRACES = {list(TRACES if traces is None else traces)!r}
CAUSAL = {list(CAUSAL if causal is None else causal)!r}
diagnostic = os.environ.get("CFDX_FPHYS_CAUSAL_V64") == "1"
os.makedirs(sys.argv[sys.argv.index("--output-dir") + 1], exist_ok=True)
for key in sorted(os.environ):
    if key.startswith("CFDX_"):
        sys.stderr.write("ENV " + key + "=" + os.environ[key] + chr(10))
for line in TRACES:
    sys.stderr.write(line + chr(10))
mode = {causal_mode!r}
if mode == "always" or (mode == "diagnostic" and diagnostic):
    for line in CAUSAL:
        sys.stderr.write(line + chr(10))
sys.stderr.flush()
{extra}
sys.exit({exit_code!r})
"""
        solver.write_text(body)
        solver.chmod(0o755)
        return solver

    def argv(self, solver, out=None, case=None, extra=()):
        return [
            "--solver",
            str(solver),
            "--case",
            str(self.case if case is None else case),
            "--out",
            str(self.root / f"out{self.counter}" if out is None else out),
            *extra,
        ]

    def run_main(self, solver, **kwargs):
        out = kwargs.get("out") or self.root / f"out{self.counter}"
        code = self.module.main(self.argv(solver, **kwargs))
        return code, Path(out)

    def assert_rejected(self, solver, **kwargs):
        code, out = self.run_main(solver, **kwargs)
        self.assertEqual(code, 2)
        self.assertFalse((out / "result.json").exists())

    def test_valid_replay_and_env_scrub(self):
        solver = self.make_solver()
        leaked = {
            "CFDX_SST_DIAGNOSTICS": "1",
            "CFDX_CAPTURE_COUPLED_PREFIX": "/tmp/evil",
            "CFDX_V80_NATIVE_FACE_DEFECT": "1",
            "CFDX_FPHYS_CAUSAL_V64": "1",
            "CFDX_FPHYS_CAUSAL_V64_EVERY": "1",
        }
        with mock.patch.dict(os.environ, leaked):
            code, out = self.run_main(solver)
        self.assertEqual(code, 0)
        manifest = json.loads((out / "result.json").read_text())
        self.assertEqual(manifest["schema"], "CFDX-BFS-CAUSAL-REPLAY/V64")
        self.assertEqual(
            manifest["same_physical_case_sha256"],
            hashlib.sha256(b"case-bytes").hexdigest(),
        )
        self.assertEqual(
            manifest["base_binary_sha256"],
            hashlib.sha256(solver.read_bytes()).hexdigest(),
        )
        self.assertTrue(manifest["baseline_physical_trace_identical"])
        self.assertFalse(manifest["physical_convergence_proven"])
        self.assertEqual(manifest["diagnostic"]["iterations"][0]["iteration"], 1)
        baseline = (out / "baseline" / "solver.log").read_text()
        causal = (out / "causal" / "solver.log").read_text()
        for log in (baseline, causal):
            self.assertNotIn("CFDX_SST_DIAGNOSTICS", log)
            self.assertNotIn("CFDX_CAPTURE_COUPLED_PREFIX", log)
            self.assertNotIn("CFDX_V80_NATIVE_FACE_DEFECT", log)
            self.assertNotIn("CFDX_FPHYS_CAUSAL_V64_EVERY", log)
            self.assertIn("ENV CFDX_FPHYS_CANDIDATE_V51=1", log)
            self.assertIn("ENV CFDX_BFS_STAGE_TRACE=1", log)
        self.assertNotIn("CFDX_FPHYS_CAUSAL_V64=", baseline)
        self.assertNotIn("BFS_CAUSAL_V64", baseline)
        self.assertIn("ENV CFDX_FPHYS_CAUSAL_V64=1", causal)

    def test_trace_mutations_rejected(self):
        mutations = {}
        for index, line in enumerate(TRACES):
            mutations[f"drop{index}"] = TRACES[:index] + TRACES[index + 1 :]
        mutations["duplicate_committed"] = TRACES + [TRACES[-1]]
        mutations["duplicate_fphys"] = TRACES + [TRACES[4]]
        mutations["duplicate_phase"] = TRACES + [TRACES[0]]
        mutations["committed_iteration2"] = [
            line.replace("iteration=1", "iteration=2") if i == 8 else line
            for i, line in enumerate(TRACES)
        ]
        mutations["fphys_closed0"] = [
            line.replace("closed=1", "closed=0") for line in TRACES
        ]
        mutations["fphys_cells151"] = [
            line.replace("cells=152", "cells=151") for line in TRACES
        ]
        mutations["fphys_retry1"] = [
            line.replace("retry=0", "retry=1") for line in TRACES
        ]
        mutations["sst_not_committed"] = [
            line.replace("committed=1", "committed=0") for line in TRACES
        ]
        mutations["sst_substring_forgery"] = [
            "GLOBAL_NONLINEAR_V8 phase=SST_TRANSPORT_END iteration=1"
            if i == 3
            else line
            for i, line in enumerate(TRACES)
        ]
        mutations["v8_accepted_mismatch"] = [
            line.replace("accepted=0", "accepted=1") for line in TRACES
        ]
        mutations["committed_merit_mismatch"] = [
            line.replace("merit=1.898668000000e+00", "merit=9.000000000000e+00")
            if i == 8
            else line
            for i, line in enumerate(TRACES)
        ]
        mutations["qualified_claim"] = TRACES + ["SOMETHING qualified=1"]
        mutations["unanchored_committed"] = TRACES + ["x " + TRACES[-1]]
        mutations["nan_merit"] = [
            line.replace("merit=1.898668000000e+00", "merit=nan") for line in TRACES
        ]
        mutations["extra_token"] = [
            line + " extra=1" if i == 8 else line for i, line in enumerate(TRACES)
        ]
        for name, traces in mutations.items():
            with self.subTest(name=name):
                self.assert_rejected(self.make_solver(traces=traces))

    def test_causal_isolation_and_iteration(self):
        self.assert_rejected(self.make_solver(causal_mode="always"))
        self.assert_rejected(self.make_solver(causal_mode="never"))
        shifted = [line.replace("iteration=1", "iteration=2") for line in CAUSAL]
        self.assert_rejected(self.make_solver(causal=shifted))

    def test_exit_code_semantics(self):
        self.assert_rejected(self.make_solver(exit_code=2))
        self.assert_rejected(self.make_solver(exit_code=0))
        self.assert_rejected(
            self.make_solver(
                extra="import signal; os.kill(os.getpid(), signal.SIGKILL)"
            )
        )
        differing = "sys.exit(0 if diagnostic else 1)"
        solver = self.make_solver(extra=differing)
        self.assert_rejected(solver)

    def test_input_mutation_between_runs_rejected(self):
        mutate_case = (
            "if not diagnostic:\n"
            "    mesh = sys.argv[sys.argv.index('--mesh') + 1]\n"
            "    open(mesh, 'ab').write(b'mutated')\n"
        )
        self.assert_rejected(self.make_solver(extra=mutate_case))
        self.case.write_bytes(b"case-bytes")
        mutate_solver = (
            "if not diagnostic:\n    open(__file__, 'a').write('# mutated' + chr(10))\n"
        )
        self.assert_rejected(self.make_solver(extra=mutate_solver))

    def test_result_symlink_attack_refused_case_intact(self):
        attack = (
            "if diagnostic:\n"
            "    outdir = sys.argv[sys.argv.index('--output-dir') + 1]\n"
            "    mesh = sys.argv[sys.argv.index('--mesh') + 1]\n"
            "    os.symlink(mesh, os.path.join(outdir, '..', '..',"
            " 'result.json'))\n"
        )
        code, out = self.run_main(self.make_solver(extra=attack))
        self.assertEqual(code, 2)
        self.assertTrue((out / "result.json").is_symlink())
        self.assertEqual(self.case.read_bytes(), b"case-bytes")

    def test_timeout_kills_process_group(self):
        marker = self.root / "grandchild-marker"
        spawn = (
            "import subprocess\n"
            f"subprocess.Popen([sys.executable, '-c', "
            f'\'import time; time.sleep(2); open({str(marker)!r}, "w")'
            '.write("x")\'])\n'
            "time.sleep(30)\n"
        )
        solver = self.make_solver(extra=spawn)
        start = time.monotonic()
        self.assert_rejected(solver, extra=("--wall-timeout", "1"))
        self.assertLess(time.monotonic() - start, 10)
        time.sleep(2.5)
        self.assertFalse(marker.exists())

    def test_log_size_cap(self):
        solver = self.make_solver(extra="sys.stderr.write('x' * 200000 + chr(10))")
        with mock.patch.object(self.module, "_MAX_LOG_BYTES", 65536):
            self.assert_rejected(solver)

    def test_solver_and_case_must_be_regular_files(self):
        solver = self.make_solver()
        link = self.root / "solver-link"
        link.symlink_to(solver)
        self.assert_rejected(link)
        case_link = self.root / "case-link.h5"
        case_link.symlink_to(self.case)
        self.assert_rejected(solver, case=case_link)
        self.assert_rejected(self.root)
        self.assert_rejected(solver, case=self.root)
        not_exec = self.root / "not-exec"
        not_exec.write_text("x")
        self.assert_rejected(not_exec)
        empty_case = self.root / "empty.h5"
        empty_case.write_bytes(b"")
        self.assert_rejected(solver, case=empty_case)
        if hasattr(os, "mkfifo"):
            fifo = self.root / "case-fifo"
            os.mkfifo(fifo)
            self.assert_rejected(solver, case=fifo)
            solver_fifo = self.root / "solver-fifo"
            os.mkfifo(solver_fifo)
            self.assert_rejected(solver_fifo)
        hardlink = self.root / "case-hardlink.h5"
        os.link(self.case, hardlink)
        self.assert_rejected(hardlink, case=self.case)

    def test_output_must_be_fresh_and_not_symlinked(self):
        solver = self.make_solver()
        existing = self.root / "existing-out"
        existing.mkdir()
        self.assert_rejected(solver, out=existing)
        dangling = self.root / "dangling-out"
        dangling.symlink_to(self.root / "nowhere")
        self.assert_rejected(solver, out=dangling)
        real_parent = self.root / "real-parent"
        real_parent.mkdir()
        link_parent = self.root / "link-parent"
        link_parent.symlink_to(real_parent, target_is_directory=True)
        self.assert_rejected(solver, out=link_parent / "out")
        self.assertFalse((real_parent / "out").exists())

    def test_cli_strictness(self):
        solver = self.make_solver()
        base = self.argv(solver)
        bad = [
            [
                "--sol",
                str(solver),
                "--case",
                str(self.case),
                "--out",
                str(self.root / "o1"),
            ],
            base + ["--solver", str(solver)],
            base + ["--iterations", "2"],
            base + ["--iterations", "0"],
            base + ["--iterations", "+1"],
            base + ["--iterations", "01"],
            base + ["--iterations", "1.0"],
            base + ["--wall-timeout", "nan"],
            base + ["--wall-timeout", "inf"],
            base + ["--wall-timeout", "-1"],
            base + ["--wall-timeout", "0"],
            base + ["--wall-timeout", "1e999"],
            base + ["--wall-timeout", "999999"],
            base + ["--unknown", "1"],
            base + ["positional"],
            ["--solver", str(solver)],
        ]
        for argv in bad:
            with self.subTest(argv=argv[-2:]):
                self.assertEqual(self.module.main(argv), 2)
        self.assertEqual(self.module.main(["--help"]), 0)
        self.assertEqual(self.module.main("not-a-list"), 2)
        self.assertEqual(self.module.main([1, 2]), 2)

    def test_module_invocation_and_missing_solver_no_traceback(self):
        help_run = subprocess.run(
            [sys.executable, "-m", "scripts.run_bfs_causal_v64", "--help"],
            cwd=ROOT,
            capture_output=True,
            text=True,
            timeout=30,
            check=False,
        )
        self.assertEqual(help_run.returncode, 0, help_run.stderr)
        missing = subprocess.run(
            [
                sys.executable,
                str(SCRIPT),
                "--solver",
                str(self.root / "missing"),
                "--case",
                str(self.case),
                "--out",
                str(self.root / "missing-out"),
            ],
            cwd=ROOT,
            capture_output=True,
            text=True,
            timeout=30,
            check=False,
        )
        self.assertEqual(missing.returncode, 2)
        self.assertNotIn("Traceback", missing.stderr)


if __name__ == "__main__":
    unittest.main()
