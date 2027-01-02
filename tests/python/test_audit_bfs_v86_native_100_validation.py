"""Fail-closed validation for scripts/audit_bfs_v86_native_100.py.

Producer shapes (C++ solver + production_solver field callback):
trial -> commit -> field per iteration, iterations consecutive from 1,
committed == iteration.  Legacy records without the ux_min_cell/speed_max
pair remain readable, but never mixed with producer records.
"""

import contextlib
import io
import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from scripts import audit_bfs_v86_native_100 as mod
from scripts.audit_bfs_v86_native_100 import audit, digest, read_case, read_evidence

try:
    import h5py
except ImportError:  # pragma: no cover
    h5py = None


def trial(it=1, accepted=1, reason="provisional_baseline"):
    return (
        f"GLOBAL_PROGRESS_TRIAL_V85 iteration={it} accepted={accepted} "
        f"baseline={1 if reason == 'provisional_baseline' else 0} nonmonotone=0 "
        f"reason={reason} U=0.99 U_global=0.58 p_continuity=1e-14 k=0.28 "
        "omega=0.003 merit=0.99 k_debt=0 omega_debt=0 qualified=0"
    )


def commit(it=1):
    return (
        f"GLOBAL_PROGRESS_COMMITTED_V85 iteration={it} committed={it} "
        "k_debt=0 omega_debt=0 merit=0.99 U=0.99 U_global=0.58 k=0.28 "
        "omega=0.003 p_continuity=1e-14 converged=0 qualified=0"
    )


def field(it=1, producer=True):
    extra = " ux_min_cell=3 speed_max=50 speed_max_cell=4" if producer else ""
    return (
        f"BFS_FIELD_COMMITTED_V85 iteration={it} cells=20540 "
        f"reverse_ux_cells=10 ux_min=-1{extra} ux_max=50 "
        "pressure_min_pa=-10000 pressure_max_pa=-100 pressure_span_pa=9900 "
        "converged=0_or_pending"
    )


def log_text(n=1, producer=True):
    lines = []
    for it in range(1, n + 1):
        reason = "provisional_baseline" if it == 1 else "bounded_progress"
        lines += [trial(it, reason=reason), commit(it), field(it, producer)]
    return "\n".join(lines) + "\n"


def setup_dict(**over):
    setup = {
        "transient": False,
        "ref_velocity": 44.2,
        "numerics": {
            "max_iterations": 100,
            "raw_settings": {
                "v85_bounded_nonmonotone_outer_progress": "enabled",
                "sst_outer_provisional": "enabled",
            },
        },
        "materials": [{"density": 1.2}],
        "boundary_conditions": [
            {"type": "inlet", "velocity_vector": [44.2, 0.0, 0.0]},
            {"type": "outlet"},
        ],
    }
    setup.update(over)
    return setup


@unittest.skipIf(h5py is None, "h5py required")
class CaseMixin:
    def make_case(
        self,
        directory,
        setup=None,
        raw_setup=None,
        attrs=None,
        datasets=None,
        name="case.h5",
    ):
        path = Path(directory) / name
        with h5py.File(path, "w") as h:
            h.attrs["n_cells"] = 20540
            h.attrs["mesh_hash"] = "0123456789abcdef"
            h.attrs["source_case_path"] = ""
            h.attrs["case_setup_json"] = (
                raw_setup
                if raw_setup is not None
                else json.dumps(setup if setup is not None else setup_dict())
            )
            for key, value in (attrs or {}).items():
                if value is None:
                    if key in h.attrs:
                        del h.attrs[key]
                else:
                    h.attrs[key] = value
            data = {
                "points": [[0.0127, 0.0254, 0.0]],
                "cell_offsets": [0, 0, 0, 0] + [1] * (20541 - 4),
                "cell_faces": [0],
                "face_offsets": [0, 1],
                "face_vertices": [0],
            }
            data.update(datasets or {})
            for key, value in data.items():
                if value is not None:
                    h.create_dataset(key, data=value)
        return path

    def make_log(self, directory, text=None, name="stderr.log"):
        path = Path(directory) / name
        path.write_text(log_text() if text is None else text)
        return path


class TestEvidenceValidation(unittest.TestCase):
    def test_producer_and_legacy_shapes_accepted(self):
        for producer in (True, False):
            c, f, t = read_evidence(log_text(2, producer))
            self.assertEqual(list(c), [1, 2])
            self.assertEqual(len(t), 2)
            self.assertEqual(f[1]["reverse_ux_cells"], "10")

    def test_hostile_records_rejected(self):
        good = log_text()
        cases = {
            "duplicate key forgery": good.replace(
                "qualified=0\nBFS", "qualified=1 qualified=0\nBFS"
            ),
            "extra unknown key": good.replace(
                "qualified=0\nBFS", "qualified=0 forged=1\nBFS"
            ),
            "garbage token": good.replace("merit=0.99 U=", "merit=0.99 junk U="),
            "missing residual": good.replace(" k=0.28 omega", " omega", 1).replace(
                " k=0.28 omega", " omega"
            ),
            "missing debt": good.replace(
                "k_debt=0 omega_debt=0 merit", "omega_debt=0 merit"
            ),
            "negative debt": good.replace(
                "k_debt=0 omega_debt=0 merit", "k_debt=-1 omega_debt=0 merit"
            ),
            "noncanonical int": good.replace(
                "iteration=1 committed", "iteration=01 committed"
            ),
            "underscore int": good.replace("cells=20540", "cells=20_540"),
            "plus float": good.replace("U=0.99 U_global", "U=+0.99 U_global", 1),
            "dot float": good.replace("U=0.99 U_global", "U=.99 U_global", 1),
            "overflow float": good.replace("U=0.99 U_global", "U=1e999 U_global", 1),
            "iteration gap": "\n".join(
                (
                    trial(2, reason="bounded_progress"),
                    commit(2).replace("committed=2", "committed=1"),
                    field(2),
                )
            ),
            "committed mismatch": good.replace("committed=1", "committed=2"),
            "field before commit": f"{trial()}\n{field()}\n{commit()}",
            "trial after field": f"{trial()}\n{commit()}\n{field()}\n{trial()}",
            "accepted then rejected same iteration": "\n".join(
                (trial(), trial(1, 0, "continuity_guard"), commit(), field())
            ),
            "rejected reason accepted": good.replace(
                "reason=provisional_baseline", "reason=continuity_guard"
            ),
            "trial residual differs": good.replace("U=0.99", "U=0.5", 1),
            "trial qualified": good.replace(
                "qualified=0\nGLOBAL_PROGRESS_COMMITTED",
                "qualified=1\nGLOBAL_PROGRESS_COMMITTED",
            ),
            "field converged claim": good.replace(
                "converged=0_or_pending", "converged=1"
            ),
            "ux extrema inverted": good.replace("ux_min=-1", "ux_min=60"),
            "reverse contradicts ux_min": good.replace("ux_min=-1", "ux_min=1"),
            "speed below extremum": good.replace("speed_max=50", "speed_max=40"),
            "speed cell out of range": good.replace(
                "speed_max_cell=4", "speed_max_cell=20540"
            ),
            "ux_min_cell without speed": good.replace(" speed_max=50", ""),
            "embedded marker": "prefix " + good,
            "leading space marker": " " + good,
            "marker garbage line": good + "GLOBAL_PROGRESS_TRIAL_V85 junk\n",
            "huge line": good + "x" * 1_100_000 + "\n",
        }
        for name, text in cases.items():
            with self.subTest(name=name), self.assertRaises(ValueError):
                read_evidence(text)

    def test_mixed_field_shapes_rejected(self):
        text = "\n".join(
            (
                trial(),
                commit(),
                field(1, True),
                trial(2, reason="bounded_progress"),
                commit(2),
                field(2, False),
            )
        )
        with self.assertRaises(ValueError):
            read_evidence(text)

    def test_argument_types_and_bounds(self):
        for text, max_outer in (
            (b"x", 100),
            (None, 100),
            (log_text(), True),
            (log_text(), 0),
            (log_text(), 101),
            (log_text(), "100"),
        ):
            with (
                self.subTest(text=type(text), max_outer=max_outer),
                self.assertRaises(ValueError),
            ):
                read_evidence(text, max_outer)


class TestCaseValidation(CaseMixin, unittest.TestCase):
    def test_nominal_case(self):
        with tempfile.TemporaryDirectory() as d:
            info = read_case(self.make_case(d))
            self.assertEqual(info["mesh_hash"], "0123456789abcdef")
            self.assertAlmostEqual(info["q_reference_pa"], 0.5 * 1.2 * 44.2**2)
            self.assertFalse(info["physical_reference_qualified"])

    def test_hostile_cases_rejected(self):
        variants = []
        s = setup_dict()
        s["numerics"]["max_iterations"] = 100.0
        variants.append(("max_iterations float", {"setup": s}))
        s = setup_dict()
        s["numerics"]["raw_settings"]["x"] = 1
        variants.append(("raw non-string", {"setup": s}))
        s = setup_dict()
        s["materials"] = [{"density": "1.2"}]
        variants.append(("density string", {"setup": s}))
        s = setup_dict()
        s["materials"] = [{"density": True}]
        variants.append(("density bool", {"setup": s}))
        s = setup_dict()
        s["materials"] = [{"density": 1.2}, {"density": 2.0}]
        variants.append(("two materials", {"setup": s}))
        s = setup_dict()
        s["boundary_conditions"][0]["velocity_vector"] = ["44.2", 0, 0]
        variants.append(("inlet string", {"setup": s}))
        s = setup_dict()
        s["transient"] = True
        variants.append(("transient", {"setup": s}))
        s = setup_dict()
        del s["transient"]
        variants.append(("transient missing", {"setup": s}))
        s = setup_dict()
        s["qualified"] = True
        variants.append(("qualification claim", {"setup": s}))
        s = setup_dict()
        del s["ref_velocity"]
        variants.append(("ref velocity missing", {"setup": s}))
        s = setup_dict()
        s["materials"] = [{"density": 1e308}]
        variants.append(("q overflow", {"setup": s}))
        variants.append(
            (
                "duplicate json key",
                {"raw_setup": '{"transient": true, ' + json.dumps(setup_dict())[1:]},
            )
        )
        variants.append(
            (
                "infinity json",
                {"raw_setup": json.dumps(setup_dict()).replace("44.2", "Infinity", 1)},
            )
        )
        variants.append(("setup not object", {"raw_setup": "[1,2]"}))
        variants.append(("n_cells string", {"attrs": {"n_cells": "20540"}}))
        variants.append(("n_cells float", {"attrs": {"n_cells": 20540.0}}))
        variants.append(("mesh_hash malformed", {"attrs": {"mesh_hash": "xyz"}}))
        variants.append(
            (
                "native bytes provenance",
                {
                    "attrs": {
                        "source_case_path": __import__("numpy").bytes_(
                            b"OpenFOAM polyMesh, /tmp/case"
                        )
                    }
                },
            )
        )
        variants.append(
            (
                "native without patch hash",
                {"attrs": {"source_case_path": "OpenFOAM polyMesh, /tmp/case"}},
            )
        )
        variants.append(
            (
                "native patch hash wrong type",
                {
                    "attrs": {
                        "source_case_path": "OpenFOAM polyMesh, /tmp/case",
                        "boundary_patch_hash": 123,
                    }
                },
            )
        )
        variants.append(
            (
                "setup non-ascii bytes",
                {"attrs": {"case_setup_json": __import__("numpy").bytes_(b"\xff\xfe")}},
            )
        )
        with tempfile.TemporaryDirectory() as d:
            for name, kwargs in variants:
                with self.subTest(name=name):
                    path = self.make_case(d, name="bad.h5", **kwargs)
                    with self.assertRaises(ValueError):
                        read_case(path)
                    path.unlink()

    def test_fixed_size_cpp_string_attrs_accepted(self):
        import numpy as np

        with tempfile.TemporaryDirectory() as d:
            case = self.make_case(
                d,
                attrs={
                    "mesh_hash": np.bytes_(b"0123456789abcdef"),
                    "source_case_path": np.bytes_(b""),
                    "case_setup_json": np.bytes_(json.dumps(setup_dict()).encode()),
                },
            )
            self.assertEqual(read_case(case)["mesh_hash"], "0123456789abcdef")

    def test_case_symlink_and_directory_rejected(self):
        with tempfile.TemporaryDirectory() as d:
            case = self.make_case(d)
            link = Path(d) / "link.h5"
            link.symlink_to(case)
            for path in (link, Path(d)):
                with self.assertRaises(ValueError):
                    read_case(path)


class TestAuditOutputs(CaseMixin, unittest.TestCase):
    def test_nominal_audit_writes_fresh_outputs(self):
        with tempfile.TemporaryDirectory() as d:
            out = Path(d) / "out"
            result = audit(self.make_log(d), self.make_case(d), out)
            self.assertEqual(result["committed_states"], 1)
            self.assertEqual(result["last_physical_metrics"]["ux_min_x_over_H"], 1.0)
            self.assertEqual(result["last_physical_metrics"]["ux_min_y_over_H"], 2.0)
            for name in (
                "native_progress_v86.csv",
                "evidence_v86.json",
                "01_global_residues.png",
                "02_qualite_physique.png",
            ):
                self.assertTrue((out / name).is_file(), name)
            json.loads((out / "evidence_v86.json").read_text())

    def test_output_never_overwritten_or_followed(self):
        with tempfile.TemporaryDirectory() as d:
            log, case = self.make_log(d), self.make_case(d)
            out = Path(d) / "out"
            out.mkdir()
            victim = Path(d) / "victim.txt"
            victim.write_text("keep")
            (out / "evidence_v86.json").symlink_to(victim)
            with self.assertRaises(ValueError):
                audit(log, case, out)
            self.assertEqual(victim.read_text(), "keep")
            link_out = Path(d) / "link_out"
            link_out.symlink_to(out, target_is_directory=True)
            with self.assertRaises(ValueError):
                audit(log, case, link_out)

    def test_log_symlink_and_bad_centre_datasets(self):
        with tempfile.TemporaryDirectory() as d:
            case = self.make_case(d)
            log = self.make_log(d)
            link = Path(d) / "link.log"
            link.symlink_to(log)
            with self.assertRaises(ValueError):
                audit(link, case, Path(d) / "o1")
            for name, datasets in (
                ("nan points", {"points": [[float("nan"), 0.0, 0.0]]}),
                ("negative offsets", {"cell_offsets": [-1] + [0] * 20540}),
                ("vertex out of range", {"face_vertices": [7]}),
                ("points wrong shape", {"points": [[0.0, 0.0]]}),
                ("missing dataset", {"points": None}),
            ):
                with self.subTest(name=name):
                    bad = self.make_case(d, datasets=datasets, name="bad.h5")
                    out = Path(d) / ("out_" + name.replace(" ", "_"))
                    with self.assertRaises(ValueError):
                        audit(log, bad, out)
                    self.assertFalse((out / "evidence_v86.json").exists())
                    bad.unlink()

    def test_derived_overflow_rejected_without_outputs(self):
        with tempfile.TemporaryDirectory() as d:
            s = setup_dict()
            s["materials"] = [{"density": 5e-324}]
            out = Path(d) / "out"
            with self.assertRaises(ValueError):
                audit(self.make_log(d), self.make_case(d, setup=s), out)
            self.assertFalse((out / "evidence_v86.json").exists())

    def test_states_must_exist_and_be_canonical(self):
        with tempfile.TemporaryDirectory() as d:
            log, case = self.make_log(d), self.make_case(d)
            empty = Path(d) / "empty"
            empty.mkdir()
            for states in (Path(d) / "missing", empty, log):
                with self.assertRaises(ValueError):
                    audit(log, case, Path(d) / "o", states)
            states = Path(d) / "states"
            states.mkdir()
            (states / "result_01.vtu").write_text("junk")
            with self.assertRaises(ValueError):
                audit(log, case, Path(d) / "o2", states)


@unittest.skipIf(h5py is None, "h5py required")
class TestVtuAndDigest(CaseMixin, unittest.TestCase):
    def make_vtu(self, path, tuples=20540, components=1):
        vtk = __import__("vtk")
        import numpy as np
        from vtk.util.numpy_support import numpy_to_vtk

        grid = vtk.vtkUnstructuredGrid()
        points = vtk.vtkPoints()
        points.InsertNextPoint(0.0, 0.0, 0.0)
        grid.SetPoints(points)
        cells = vtk.vtkCellArray()
        for _ in range(20540):
            cells.InsertNextCell(1)
            cells.InsertCellPoint(0)
        grid.SetCells(vtk.VTK_VERTEX, cells)
        ux = np.full((tuples, components), 50.0)
        ux[:10] = -1.0
        p = np.full((tuples, components), -100.0)
        p[0] = -10000.0
        for name, values in (("u_x", ux), ("p", p)):
            array = numpy_to_vtk(values, deep=True)
            array.SetName(name)
            grid.GetCellData().AddArray(array)
        writer = vtk.vtkXMLUnstructuredGridWriter()
        writer.SetFileName(str(path))
        writer.SetInputData(grid)
        writer.Write()
        return path

    def test_vtu_verified_and_hostile_rejected(self):
        try:
            __import__("vtk")
        except ImportError:
            self.skipTest("vtk required")
        with tempfile.TemporaryDirectory() as d:
            log, case = self.make_log(d), self.make_case(d)
            states = Path(d) / "states"
            states.mkdir()
            self.make_vtu(states / "result_1.vtu")
            result = audit(log, case, Path(d) / "out", states)
            self.assertEqual(
                result["snapshots_independently_verified"][0]["verified_cells"],
                20540,
            )
            link_states = Path(d) / "link_states"
            link_states.mkdir()
            (link_states / "result_1.vtu").symlink_to(states / "result_1.vtu")
            with self.assertRaises(ValueError):
                audit(log, case, Path(d) / "o2", link_states)
            bad = Path(d) / "bad_states"
            bad.mkdir()
            self.make_vtu(bad / "result_1.vtu", tuples=10)
            with self.assertRaises(ValueError):
                audit(log, case, Path(d) / "o3", bad)
            bad2 = Path(d) / "bad2_states"
            bad2.mkdir()
            self.make_vtu(bad2 / "result_1.vtu", components=2)
            with self.assertRaises(ValueError):
                audit(log, case, Path(d) / "o4", bad2)

    def test_digest_regular_only(self):
        with tempfile.TemporaryDirectory() as d:
            path = Path(d) / "x.bin"
            path.write_bytes(b"abc")
            self.assertEqual(len(digest(path)), 64)
            link = Path(d) / "link.bin"
            link.symlink_to(path)
            for bad in (link, Path(d)):
                with self.assertRaises(ValueError):
                    digest(bad)


class TestCli(CaseMixin, unittest.TestCase):
    def test_main_clean_codes(self):
        main = getattr(mod, "main", None)
        self.assertTrue(callable(main), "module must expose main()")
        with tempfile.TemporaryDirectory() as d:
            case = self.make_case(d)
            log = self.make_log(d)
            err = io.StringIO()
            with contextlib.redirect_stderr(err):
                code = main(
                    [
                        "--native-log",
                        str(Path(d) / "missing"),
                        "--case",
                        str(case),
                        "--output",
                        str(Path(d) / "o"),
                    ]
                )
            self.assertEqual(code, 2)
            self.assertNotIn("Traceback", err.getvalue())
            with contextlib.redirect_stdout(io.StringIO()):
                code = main(
                    [
                        "--native-log",
                        str(log),
                        "--case",
                        str(case),
                        "--output",
                        str(Path(d) / "o2"),
                    ]
                )
            self.assertEqual(code, 2, "1/100 committed is incomplete")
            full = self.make_log(d, log_text(100), "full.log")
            with contextlib.redirect_stdout(io.StringIO()):
                code = main(
                    [
                        "--native-log",
                        str(full),
                        "--case",
                        str(case),
                        "--output",
                        str(Path(d) / "o3"),
                    ]
                )
            self.assertEqual(code, 0)

    def test_cli_no_abbreviation(self):
        main = getattr(mod, "main", None)
        self.assertTrue(callable(main), "module must expose main()")
        with (
            contextlib.redirect_stderr(io.StringIO()),
            self.assertRaises(SystemExit) as ctx,
        ):
            main(["--nat", "x", "--case", "y", "--output", "z"])
        self.assertEqual(ctx.exception.code, 2)

    def test_fifo_log_does_not_block(self):
        with tempfile.TemporaryDirectory() as d:
            case = self.make_case(d)
            fifo = Path(d) / "fifo.log"
            os.mkfifo(fifo)
            code = (
                "import sys; sys.path.insert(0, {!r});"
                "from scripts.audit_bfs_v86_native_100 import audit;"
                "from pathlib import Path;"
                "audit(Path({!r}), Path({!r}), Path({!r}))".format(
                    str(Path(__file__).resolve().parents[2]),
                    str(fifo),
                    str(case),
                    str(Path(d) / "out"),
                )
            )
            try:
                proc = subprocess.run(
                    [sys.executable, "-c", code],
                    check=False,
                    capture_output=True,
                    text=True,
                    timeout=10,
                )
            except subprocess.TimeoutExpired:
                self.fail("audit blocked on FIFO log")
            self.assertNotEqual(proc.returncode, 0)
            self.assertIn("ValueError", proc.stderr)


if __name__ == "__main__":
    unittest.main()
