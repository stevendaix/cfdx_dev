"""Fail-closed validation regressions for scripts/run_bfs_globalization_v65.py.

A fake producer-shaped solver prints GLOBAL_NONLINEAR_COMMITTED_V13 rows for
the coupled / V47-old runs and, only under CFDX_FPHYS_V65_SAME_OPERATOR=1,
the V65 trial/commit/physical triplets the strict auditor accepts.  The base
case is a real (tiny) HDF5 file with BFS152 attributes.  Every mutation
below must be refused cleanly (code 2, no credited audit.json) instead of
being silently reinterpreted as a three-way comparison.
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

try:
    import h5py
    import numpy as np
except ImportError:  # pragma: no cover - exercised only without h5py
    h5py = None

ROOT = Path(__file__).resolve().parents[2]
SCRIPT = ROOT / "scripts" / "run_bfs_globalization_v65.py"

SOLVER_BODY = """
import os, signal, subprocess, sys, time
MODE = {mode!r}
VICTIM = {victim!r}
MARKER = {marker!r}
args = sys.argv[1:]
case = args[args.index("--mesh") + 1]
out_dir = args[args.index("--output-dir") + 1]
v65 = os.environ.get("CFDX_FPHYS_V65_SAME_OPERATOR") == "1"
kind = "v65" if v65 else ("v47" if "v47" in os.path.basename(case) else "coupled")
for key in sorted(os.environ):
    if key.startswith("CFDX_"):
        print("ENV " + key + "=" + os.environ[key], flush=True)

def sci(value):
    return format(value, ".12e")

def physical(iteration, merit, converged=0):
    print(
        "GLOBAL_NONLINEAR_COMMITTED_V13 iteration=%d U=%r p_continuity=0.01 "
        "k=0.001 omega=0.01 nut_closure=0 merit=%r converged=%d qualified=0"
        % (iteration, merit, merit, converged),
        flush=True,
    )

def merit_at(iteration):
    return 2.0 * 0.9 ** (iteration - 1)

def v65_iteration(iteration, accepted=True):
    merit = merit_at(iteration)
    old = 3.0 if iteration == 1 else merit_at(iteration - 1)
    ratio = merit / old
    baseline = 1 if iteration == 1 else 0
    joint = 1
    monotone = 1 if (baseline or ratio <= 0.995) else 0
    if not accepted:
        # A halted iteration: full step rejected by the monotone gate.
        merit = old * 0.999
        ratio = 0.999
        monotone = 0
    print(
        "GLOBAL_SAME_OPERATOR_TRIAL_V65 iteration=%d retry=0 beta=%s baseline=%d "
        "old_merit=%s trial_merit=%s ratio=%s largest_growth=%s worst_block=0 "
        "joint_ok=%d monotone_ok=%d accepted=%d old_rc_gap=%s trial_rc_gap=%s "
        "old_div_gap=%s trial_div_gap=%s old_authoritative_phi_gap=%s "
        "trial_authoritative_phi_gap=%s same_state_operator=1 qualified=0 "
        "committed=0"
        % (
            iteration, sci(1.0), baseline, sci(old), sci(merit), sci(ratio),
            sci(1.0), joint, monotone, 1 if accepted else 0,
            sci(1e-14), sci(1e-14), sci(1e-15), sci(1e-15),
            sci(1e-3), sci(2e-3),
        ),
        flush=True,
    )
    if accepted:
        print(
            "GLOBAL_SAME_OPERATOR_COMMITTED_V65 iteration=%d merit=%s ratio=%s "
            "baseline=%d physical_converged=0 qualified=0"
            % (iteration, sci(merit), sci(ratio), baseline),
            flush=True,
        )
        physical(iteration, merit)

rows = {{"coupled": 40, "v47": 7, "v65": 40}}
codes = {{"coupled": 1, "v47": 2, "v65": 1}}
terminal = {{"coupled": "NO", "v47": None, "v65": "NO"}}
if MODE == "partial":
    rows = {{"coupled": 2, "v47": 1, "v65": 1}}
    codes["v65"] = 2
    terminal["v65"] = None
elif MODE in ("v65_sleep_after_1", "spawn_child"):
    rows["v65"] = 1
    codes["v65"] = 2
    terminal["v65"] = None
elif MODE == "coupled_rows_1":
    rows["coupled"] = 1
elif MODE == "coupled_rows_41":
    rows["coupled"] = 41
elif MODE == "v47_rows_41":
    rows["v47"] = 41
    codes["v47"] = 1
    terminal["v47"] = "NO"
elif MODE == "v65_rows_41":
    rows["v65"] = 41
elif MODE == "exit_coupled_2":
    codes["coupled"] = 2
    terminal["coupled"] = None
elif MODE == "exit_v47_0":
    codes["v47"] = 0
elif MODE == "exit_v65_2_complete":
    codes["v65"] = 2
    terminal["v65"] = None
elif MODE == "exit_coupled_124":
    codes["coupled"] = 124
    terminal["coupled"] = None
elif MODE == "coupled_terminal_yes":
    terminal["coupled"] = "YES"
elif MODE == "v47_terminal_present":
    terminal["v47"] = "NO"
elif MODE == "v65_halted":
    rows["v65"] = 22
    codes["v65"] = 2
    terminal["v65"] = None

os.makedirs(out_dir, exist_ok=True)
if MODE == "flood_log" and kind == "coupled":
    chunk = "x" * 65536 + chr(10)
    for _ in range(64):
        sys.stdout.write(chunk)
    sys.stdout.flush()
if MODE == "plant_next_dest" and kind == "coupled":
    os.symlink(VICTIM, os.path.join(os.path.dirname(os.path.dirname(out_dir)), "v47_old"))
if MODE == "plant_audit_symlink" and kind == "v65":
    os.symlink(VICTIM, os.path.join(os.path.dirname(os.path.dirname(out_dir)), "audit.json"))
if MODE == "mutate_case" and kind == "v47":
    with open(case, "ab") as handle:
        handle.write(b"mutated")
if MODE == "mutate_solver" and kind == "coupled":
    with open(sys.argv[0], "a") as handle:
        handle.write(chr(10) + "# mutated" + chr(10))
if MODE == "mutate_base" and kind == "coupled":
    with open(VICTIM, "ab") as handle:
        handle.write(b"mutated")

count = rows[kind]
if kind == "v65":
    for iteration in range(1, count + 1):
        v65_iteration(iteration)
    if MODE in ("partial", "v65_halted"):
        v65_iteration(count + 1, accepted=False)
else:
    for iteration in range(1, count + 1):
        physical(iteration, merit_at(iteration))
if MODE == "spawn_child" and kind == "v65":
    subprocess.Popen([
        sys.executable, "-c",
        "import time,sys; time.sleep(1.2); open(sys.argv[1],'w').write('x')",
        MARKER,
    ])
    time.sleep(30)
if MODE == "sleep_v65" and kind == "v65":
    time.sleep(30)
if terminal[kind] is not None:
    print("Converged %s Iterations %d" % (terminal[kind], count), flush=True)
if MODE == "exit_v65_signal" and kind == "v65":
    os.kill(os.getpid(), signal.SIGTERM)
sys.exit(codes[kind])
"""


def load_module():
    # The historical script imports its sibling auditor by bare name, so
    # loading it the way `python3 scripts/...` does needs scripts/ on path.
    sys.path.append(str(ROOT / "scripts"))
    try:
        spec = importlib.util.spec_from_file_location(
            "run_bfs_globalization_v65", SCRIPT
        )
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        return module
    finally:
        sys.path.pop()


def valid_setup():
    return {
        "turbulence_model": "k-omega SST",
        "numerics": {
            "coupled_solver": "SIMPLE",
            "max_iterations": 40,
            "raw_settings": {"density": "1"},
            "selection": {
                "entries": [
                    {
                        "family": "pressure_velocity",
                        "configuration_key": "pressure_velocity.coupled",
                    },
                    {"family": "schur", "configuration_key": "schur.block_local"},
                ],
                "required_families": ["pressure_velocity", "schur"],
            },
        },
    }


@unittest.skipUnless(h5py is not None, "h5py required for the HDF5 case fixture")
class RunBfsGlobalizationV65ValidationTest(unittest.TestCase):
    def setUp(self):
        self.module = load_module()
        self.tmp = tempfile.TemporaryDirectory()
        self.root = Path(self.tmp.name)
        self.counter = 0
        self.case = self.root / "base.cfdx.h5"
        self.write_case(self.case)

    def tearDown(self):
        self.tmp.cleanup()

    def write_case(self, path, setup=None, raw_setup=None, attrs=None):
        if attrs is None:
            attrs = {
                "n_cells": "152",
                "n_faces": "634",
                "mesh_hash": "mesh",
                "topology_hash": "topology",
                "geometry_hash": "geometry",
            }
        with h5py.File(path, "w") as handle:
            for name, value in attrs.items():
                if value is not None:
                    handle.attrs[name] = value
            if raw_setup is not None:
                handle.attrs["case_setup_json"] = raw_setup
            elif setup is not False:
                handle.attrs["case_setup_json"] = json.dumps(
                    valid_setup() if setup is None else setup
                )
        return path

    def make_solver(self, mode="valid", victim=None, marker=None):
        self.counter += 1
        solver = self.root / f"solver{self.counter}"
        body = SOLVER_BODY.format(
            mode=mode,
            victim=str(victim or self.root / "victim"),
            marker=str(marker or self.root / "marker"),
        )
        solver.write_text(f"#!{sys.executable}\n" + body)
        solver.chmod(0o755)
        return solver

    def argv(self, solver=None, out=None, case=None, extra=(), execute=True):
        self.counter += 1
        out = self.root / f"out{self.counter}" if out is None else out
        tokens = [
            "--base-case",
            str(self.case if case is None else case),
            "--out",
            str(out),
        ]
        if execute:
            tokens += ["--solver", str(solver), "--execute"]
        tokens += list(extra)
        return tokens, Path(out)

    def run_main(self, solver=None, **kwargs):
        tokens, out = self.argv(solver, **kwargs)
        try:
            code = self.module.main(tokens)
        except Exception as exc:  # noqa: BLE001 - a traceback is a failure
            code = f"raised {type(exc).__name__}: {exc}"
        return code, out

    def assert_rejected(self, solver=None, audit_written=False, **kwargs):
        code, out = self.run_main(solver, **kwargs)
        self.assertEqual(code, 2)
        # A planted symlink may remain, but no audit.json may be credited.
        credited = (out / "audit.json").exists() and not (
            out / "audit.json"
        ).is_symlink()
        self.assertEqual(credited, audit_written)
        return out

    # -- valid paths -----------------------------------------------------
    @staticmethod
    def native_attr(handle, name, payload):
        """Use exactly case_write_attr_str's H5S_SCALAR / H5T_C_S1 + NUL."""
        if name in handle.attrs:
            del handle.attrs[name]
        dtype = h5py.h5t.C_S1.copy()
        dtype.set_size(len(payload) + 1)
        space = h5py.h5s.create(h5py.h5s.SCALAR)
        attr = h5py.h5a.create(handle.id, name.encode("ascii"), dtype, space)
        attr.write(np.asarray(payload, dtype=f"S{len(payload) + 1}"), mtype=dtype)

    def native_case(self):
        with h5py.File(self.case, "r+") as handle:
            for name in list(handle.attrs):
                payload = handle.attrs[name].encode("utf-8")
                self.native_attr(handle, name, payload)
            handle.create_dataset("independent_sentinel", data=np.arange(12))
        with h5py.File(self.case, "r") as handle:
            for name in handle.attrs:
                self.assertIs(type(handle.attrs[name]), np.bytes_)
                self.assertEqual(handle.attrs.get_id(name).shape, ())
        return hashlib.sha256(self.case.read_bytes()).hexdigest()

    def test_native_scalar_case_preparation_preserves_other_data(self):
        original = self.native_case()
        for steps in (1, 40, 200):
            for flag in (False, True):
                with self.subTest(steps=steps, flag=flag):
                    dest = self.root / f"native-{steps}-{flag}.h5"
                    self.module.prepare_case(self.case, dest, steps, flag)
                    self.assertEqual(
                        hashlib.sha256(self.case.read_bytes()).hexdigest(), original
                    )
                    with h5py.File(dest) as handle, h5py.File(self.case) as source:
                        for name in source.attrs:
                            if name != "case_setup_json":
                                self.assertEqual(handle.attrs[name], source.attrs[name])
                                self.assertEqual(
                                    handle.attrs.get_id(name).dtype,
                                    source.attrs.get_id(name).dtype,
                                )
                        np.testing.assert_array_equal(
                            handle["independent_sentinel"][:],
                            source["independent_sentinel"][:],
                        )
                        setup = json.loads(handle.attrs["case_setup_json"])
                        expected = valid_setup()
                        expected["numerics"]["max_iterations"] = steps
                        if flag:
                            expected["numerics"]["raw_settings"].update(
                                self.module.FLAGS
                            )
                        self.assertEqual(setup, expected)

    def test_native_scalar_case_campaign(self):
        original = self.native_case()
        code, out = self.run_main(self.make_solver())
        self.assertEqual(code, 0)
        self.assertEqual(hashlib.sha256(self.case.read_bytes()).hexdigest(), original)
        result = json.loads((out / "audit.json").read_text())
        self.assertEqual(result["iterations_committed"], 40)
        self.assertFalse(result["physical_qualification"])

    def test_malformed_native_counts_and_nonscalar_counts_rejected(self):
        for name, expected in (("n_cells", b"152"), ("n_faces", b"634")):
            for bad in (
                b"0" + expected,
                b"+" + expected,
                expected + b" ",
                b" " + expected,
                b"\xff",
                expected + b".0",
                b"0",
                b"",
            ):
                with self.subTest(name=name, bad=bad):
                    self.write_case(self.case)
                    with h5py.File(self.case, "r+") as handle:
                        self.native_attr(handle, name, bad)
                    self.assert_rejected(execute=False)
            # A native NULLTERM HDF5 value ends at its first NUL, so a
            # suffix after that terminator is not exposed as part of the
            # string. Use h5py's NULLPAD bytes for a genuinely visible
            # interior NUL and verify that the parser refuses that value.
            self.write_case(self.case)
            with h5py.File(self.case, "r+") as handle:
                handle.attrs[name] = np.bytes_(expected + b"\x00x")
                self.assertEqual(handle.attrs[name], expected + b"\x00x")
            self.assert_rejected(execute=False)
            for bad in (
                np.array([int(expected)], dtype=np.int64),
                np.array([[int(expected)]], dtype=np.uint64),
                np.array([expected], dtype="S4"),
                np.bool_(True),
                np.float64(int(expected)),
            ):
                with self.subTest(name=name, bad=repr(bad)):
                    self.write_case(self.case)
                    with h5py.File(self.case, "r+") as handle:
                        handle.attrs[name] = bad
                    self.assert_rejected(execute=False)

    def test_valid_prepare_only(self):
        code, out = self.run_main(execute=False)
        self.assertEqual(code, 0)
        self.assertFalse((out / "audit.json").exists())
        baseline = out / "bfs152_baseline.cfdx.h5"
        v47 = out / "bfs152_v47.cfdx.h5"
        setups = []
        for path in (baseline, v47):
            with h5py.File(path) as handle:
                setups.append(json.loads(handle.attrs["case_setup_json"]))
        self.assertEqual(setups[0]["numerics"]["max_iterations"], 40)
        self.assertEqual(setups[1]["numerics"]["max_iterations"], 40)
        for flag in self.module.FLAGS:
            self.assertNotIn(flag, setups[0]["numerics"]["raw_settings"])
            self.assertEqual(
                setups[1]["numerics"]["raw_settings"][flag],
                self.module.FLAGS[flag],
            )

    def test_valid_execute_and_env_scrub(self):
        solver = self.make_solver()
        leaked = {
            "CFDX_SST_DIAGNOSTICS": "1",
            "CFDX_CAPTURE_COUPLED_PREFIX": "/tmp/evil",
            "CFDX_V80_NATIVE_FACE_DEFECT": "1",
            "CFDX_FPHYS_V65_SAME_OPERATOR": "1",
            "CFDX_FPHYS_CANDIDATE_V51": "1",
            "CFDX_NATIVE_SIX_VECTOR_V50": "1",
            "CFDX_PCD_FP_CAPTURE_PREFIX": "/tmp/evil",
        }
        with mock.patch.dict(os.environ, leaked):
            code, out = self.run_main(solver)
        self.assertEqual(code, 0)
        result = json.loads((out / "audit.json").read_text())
        self.assertEqual(result["iterations_committed"], 40)
        self.assertTrue(result["complete_40_iteration_run"])
        self.assertFalse(result["physical_qualification"])
        self.assertEqual(
            result["exit_codes"], {"coupled": 1, "v47_old": 2, "v47_v65": 1}
        )
        self.assertEqual(
            result["solver_sha256"],
            hashlib.sha256(solver.read_bytes()).hexdigest(),
        )
        self.assertEqual(
            set(result["cases"]),
            {"coupled", "v47"},
        )
        for name in ("coupled", "v47_old", "v47_v65"):
            log = (out / name / "solver.log").read_text()
            for key in (
                "CFDX_SST_DIAGNOSTICS",
                "CFDX_CAPTURE_COUPLED_PREFIX",
                "CFDX_V80_NATIVE_FACE_DEFECT",
                "CFDX_NATIVE_SIX_VECTOR_V50",
                "CFDX_PCD_FP_CAPTURE_PREFIX",
            ):
                self.assertNotIn(key, log)
            self.assertIn("ENV CFDX_BFS_STAGE_TRACE=1", log)
        coupled = (out / "coupled" / "solver.log").read_text()
        old = (out / "v47_old" / "solver.log").read_text()
        v65 = (out / "v47_v65" / "solver.log").read_text()
        for log in (coupled, old):
            self.assertNotIn("CFDX_FPHYS_V65_SAME_OPERATOR", log)
            self.assertNotIn("CFDX_FPHYS_CANDIDATE_V51", log)
            self.assertNotIn("GLOBAL_SAME_OPERATOR", log)
        self.assertIn("ENV CFDX_FPHYS_CANDIDATE_V51=1", v65)
        self.assertIn("ENV CFDX_FPHYS_V65_SAME_OPERATOR=1", v65)

    def test_valid_partial_diagnostic(self):
        solver = self.make_solver("partial")
        code, out = self.run_main(
            solver, extra=("--iterations", "2", "--allow-partial")
        )
        self.assertEqual(code, 0)
        result = json.loads((out / "audit.json").read_text())
        self.assertEqual(result["iterations_committed"], 1)
        self.assertFalse(result["complete_40_iteration_run"])

    def test_incomplete_without_allow_partial_writes_audit_but_fails(self):
        solver = self.make_solver("v65_halted")
        self.assert_rejected(solver, audit_written=True)

    def test_timeout_partial_and_process_group_kill(self):
        marker = self.root / "child-marker"
        solver = self.make_solver("spawn_child", marker=marker)
        code, out = self.run_main(
            solver, extra=("--allow-partial", "--wall-timeout", "0.3")
        )
        self.assertEqual(code, 0)
        result = json.loads((out / "audit.json").read_text())
        self.assertEqual(result["exit_codes"]["v47_v65"], 124)
        time.sleep(1.6)
        self.assertFalse(marker.exists())

    # -- exit-code / row-count coherence ---------------------------------
    def test_exit_and_row_mutations_rejected(self):
        for mode in (
            "exit_coupled_2",
            "exit_v47_0",
            "exit_v65_2_complete",
            "exit_coupled_124",
            "coupled_rows_1",
            "coupled_rows_41",
            "v47_rows_41",
            "v65_rows_41",
            "coupled_terminal_yes",
            "v47_terminal_present",
            "exit_v65_signal",
        ):
            with self.subTest(mode=mode):
                self.assert_rejected(self.make_solver(mode))

    def test_mutation_and_planting_rejected(self):
        victim = self.root / "victim.txt"
        victim.write_text("keep")
        solver = self.make_solver("plant_audit_symlink", victim=victim)
        self.assert_rejected(solver)
        self.assertEqual(victim.read_text(), "keep")

        victim_dir = self.root / "victim-dir"
        victim_dir.mkdir()
        solver = self.make_solver("plant_next_dest", victim=victim_dir)
        self.assert_rejected(solver)
        self.assertEqual(list(victim_dir.iterdir()), [])

        self.assert_rejected(self.make_solver("mutate_case"))
        self.assert_rejected(self.make_solver("mutate_solver"))
        solver = self.make_solver("mutate_base", victim=self.case)
        self.assert_rejected(solver)

    def test_log_cap(self):
        solver = self.make_solver("flood_log")
        with mock.patch.object(self.module, "_MAX_LOG_BYTES", 100_000, create=True):
            code, out = self.run_main(solver)
        self.assertEqual(code, 2)
        self.assertFalse((out / "audit.json").exists())
        log = out / "coupled" / "solver.log"
        if log.exists():
            self.assertLessEqual(log.stat().st_size, 100_000)

    # -- case preparation --------------------------------------------------
    def test_case_mutations_rejected_before_output(self):
        cases = {}

        def variant(name, **kwargs):
            path = self.root / f"{name}.h5"
            self.write_case(path, **kwargs)
            cases[name] = path

        variant(
            "cells_float",
            attrs={
                "n_cells": 152.9,
                "n_faces": "634",
                "mesh_hash": "m",
                "topology_hash": "t",
                "geometry_hash": "g",
            },
        )
        variant(
            "cells_padded",
            attrs={
                "n_cells": "0152",
                "n_faces": "634",
                "mesh_hash": "m",
                "topology_hash": "t",
                "geometry_hash": "g",
            },
        )
        variant(
            "cells_missing",
            attrs={
                "n_faces": "634",
                "mesh_hash": "m",
                "topology_hash": "t",
                "geometry_hash": "g",
            },
        )
        variant(
            "faces_wrong",
            attrs={
                "n_cells": "152",
                "n_faces": "635",
                "mesh_hash": "m",
                "topology_hash": "t",
                "geometry_hash": "g",
            },
        )
        variant(
            "hash_missing",
            attrs={
                "n_cells": "152",
                "n_faces": "634",
                "topology_hash": "t",
                "geometry_hash": "g",
            },
        )
        variant("setup_missing", setup=False)
        variant(
            "setup_duplicate",
            raw_setup='{"turbulence_model": "k-omega SST", "numerics": '
            '{"raw_settings": {}, "raw_settings": {}}}',
        )
        variant(
            "setup_nan",
            raw_setup='{"turbulence_model": "k-omega SST", "numerics": '
            '{"raw_settings": {"density": NaN}}}',
        )
        setup = valid_setup()
        setup["numerics"]["raw_settings"] = []
        variant("raw_not_object", setup=setup)
        setup = valid_setup()
        setup["numerics"]["raw_settings"]["density"] = 1
        variant("raw_value_not_string", setup=setup)
        setup = valid_setup()
        setup["numerics"]["raw_settings"]["coupled_flux_homotopy_v48_experimental"] = (
            "true"
        )
        variant("v48_enabled", setup=setup)
        setup = valid_setup()
        setup["numerics"]["selection"]["entries"][0]["configuration_key"] = (
            "pressure_velocity.simple"
        )
        variant("selection_simple", setup=setup)
        setup = valid_setup()
        del setup["numerics"]["selection"]
        variant("selection_missing", setup=setup)
        setup = valid_setup()
        setup["turbulence_model"] = "laminar"
        variant("turbulence_laminar", setup=setup)
        empty = self.root / "empty.h5"
        empty.write_bytes(b"")
        cases["empty"] = empty
        junk = self.root / "junk.h5"
        junk.write_bytes(b"not hdf5 at all")
        cases["junk"] = junk
        link = self.root / "link.h5"
        link.symlink_to(self.case)
        cases["symlink"] = link
        for name, path in cases.items():
            with self.subTest(case=name):
                code, out = self.run_main(case=path, execute=False)
                self.assertEqual(code, 2)
                self.assertFalse(out.exists())

    def test_case_size_cap(self):
        with mock.patch.object(self.module, "_MAX_CASE_BYTES", 1024, create=True):
            code, out = self.run_main(execute=False)
        self.assertEqual(code, 2)
        self.assertFalse(out.exists())

    def test_prepare_case_direct_guards(self):
        dest = self.root / "prepared.h5"
        for steps in (True, 40.5, "40", 0, 201):
            with self.subTest(steps=steps):
                with self.assertRaises(ValueError):
                    self.module.prepare_case(self.case, dest, steps, False)
                self.assertFalse(dest.exists())
        victim = self.root / "victim.h5"
        victim.write_text("keep")
        link = self.root / "dest-link.h5"
        link.symlink_to(victim)
        with self.assertRaises(ValueError):
            self.module.prepare_case(self.case, link, 40, False)
        self.assertEqual(victim.read_text(), "keep")
        with self.assertRaises(ValueError):
            self.module.prepare_case(self.case, self.case, 40, False)
        existing = self.root / "existing.h5"
        existing.write_text("keep")
        with self.assertRaises(ValueError):
            self.module.prepare_case(self.case, existing, 40, False)
        self.assertEqual(existing.read_text(), "keep")
        with self.assertRaises(ValueError):
            self.module.prepare_case(self.case, dest, 40, "yes")
        self.assertFalse(dest.exists())

    # -- CLI / paths -------------------------------------------------------
    def test_cli_mutations_rejected(self):
        solver = self.make_solver()
        extras = [
            ("--iterations", "+40"),
            ("--iterations", "040"),
            ("--iterations", "4_0"),
            ("--iterations", "0"),
            ("--iterations", "201"),
            ("--iterations", "39"),
            ("--wall-timeout", "nan"),
            ("--wall-timeout", "inf"),
            ("--wall-timeout", "-1"),
            ("--wall-timeout", "0"),
            ("--wall-timeout", "3601"),
            ("--wall-timeout", "1_0"),
            ("--wall-timeout", "900."),
            ("--iterations", "40", "--iterations", "40"),
            ("--exec",),
            ("--unknown",),
        ]
        for extra in extras:
            with self.subTest(extra=extra):
                code, out = self.run_main(solver, extra=extra)
                self.assertEqual(code, 2)
                self.assertFalse(out.exists())
        # --execute without --solver, and flags without --execute.
        code, out = self.run_main(execute=False, extra=("--execute",))
        self.assertEqual(code, 2)
        self.assertFalse(out.exists())
        code, out = self.run_main(execute=False, extra=("--solver", str(solver)))
        self.assertEqual(code, 2)
        self.assertFalse(out.exists())
        code, out = self.run_main(execute=False, extra=("--allow-partial",))
        self.assertEqual(code, 2)
        self.assertFalse(out.exists())

    def test_path_mutations_rejected(self):
        solver = self.make_solver()
        dangling = self.root / "dangling-out"
        dangling.symlink_to(self.root / "nowhere")
        code, _ = self.run_main(solver, out=dangling)
        self.assertEqual(code, 2)
        real_parent = self.root / "real-parent"
        real_parent.mkdir()
        link_parent = self.root / "link-parent"
        link_parent.symlink_to(real_parent, target_is_directory=True)
        code, out = self.run_main(solver, out=link_parent / "out")
        self.assertEqual(code, 2)
        self.assertFalse((real_parent / "out").exists())
        existing = self.root / "existing-out"
        existing.mkdir()
        code, _ = self.run_main(solver, out=existing)
        self.assertEqual(code, 2)
        for bad_solver in (
            self.root / "missing-solver",
            self.root,
            self.case,
        ):
            with self.subTest(solver=str(bad_solver)):
                code, out = self.run_main(bad_solver)
                self.assertEqual(code, 2)
                self.assertFalse(out.exists())
        not_exec = self.root / "not-exec"
        not_exec.write_text("x")
        code, out = self.run_main(not_exec)
        self.assertEqual(code, 2)
        self.assertFalse(out.exists())
        solver_link = self.root / "solver-link"
        solver_link.symlink_to(solver)
        code, out = self.run_main(solver_link)
        self.assertEqual(code, 2)
        self.assertFalse(out.exists())

    def test_fifo_inputs_rejected_without_hanging(self):
        solver = self.make_solver()
        fifo_case = self.root / "fifo.h5"
        os.mkfifo(fifo_case)
        fifo_solver = self.root / "fifo-solver"
        os.mkfifo(fifo_solver)
        for base, solv in ((fifo_case, solver), (self.case, fifo_solver)):
            out = self.root / f"fifo-out-{base.name}"
            try:
                proc = subprocess.run(
                    [
                        sys.executable,
                        str(SCRIPT),
                        "--base-case",
                        str(base),
                        "--out",
                        str(out),
                        "--solver",
                        str(solv),
                        "--execute",
                    ],
                    capture_output=True,
                    check=False,
                    text=True,
                    timeout=10,
                )
                code = proc.returncode
            except subprocess.TimeoutExpired:
                code = "timeout"
            self.assertEqual(code, 2)
            self.assertFalse((out / "audit.json").exists())

    def test_module_invocation_help(self):
        proc = subprocess.run(
            [sys.executable, "-m", "scripts.run_bfs_globalization_v65", "--help"],
            cwd=ROOT,
            check=False,
            capture_output=True,
            text=True,
            timeout=10,
        )
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertIn("--base-case", proc.stdout)


if __name__ == "__main__":
    unittest.main()
