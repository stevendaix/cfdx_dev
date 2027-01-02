"""Fail-closed validation for scripts/audit_bfs_pressure_regions_v90.py.

Fixtures use the exact producer forms:
- solver stderr line GLOBAL_PROGRESS_COMMITTED_V85 (steady_incompressible_solver.h)
- case HDF5 datasets/attrs (case_hdf5_io.cpp: points f8 (n,3), offsets/ids u8,
  case_setup_json string attr)
- VTU snapshots result_<iteration>.vtu (production_solver callback + VtuWriter:
  ascii Float64 cell fields, FieldData iteration; written only for
  iteration <= 10, iteration % 10 == 0, or the final iteration)
"""

import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from typing import ClassVar

import numpy as np

try:
    import h5py
except ImportError:  # pragma: no cover
    h5py = None

from scripts import audit_bfs_pressure_regions_v90 as mod

REPO = Path(__file__).resolve().parents[2]
N = 20540
H = 0.0127
_CUBE_FACES = (
    (0, 1, 2, 3),
    (4, 5, 6, 7),
    (0, 1, 5, 4),
    (2, 3, 7, 6),
    (0, 3, 7, 4),
    (1, 2, 6, 5),
)
_CORNERS = np.array(
    [
        [-1, -1, -1],
        [1, -1, -1],
        [1, 1, -1],
        [-1, 1, -1],
        [-1, -1, 1],
        [1, -1, 1],
        [1, 1, 1],
        [-1, 1, 1],
    ],
    dtype=np.float64,
)


def commit_line(iteration, **overrides):
    fields = {
        "iteration": str(iteration),
        "committed": str(iteration),
        "k_debt": "0",
        "omega_debt": "0",
        "merit": "0.99",
        "U": "0.5",
        "U_global": "0.4",
        "k": "0.2",
        "omega": "0.01",
        "p_continuity": "1e-05",
        "converged": "0",
        "qualified": "0",
    }
    fields.update(overrides)
    body = " ".join(f"{key}={value}" for key, value in fields.items())
    return f"GLOBAL_PROGRESS_COMMITTED_V85 {body}\n"


def nominal_setup():
    return {
        "boundary_conditions": [
            {
                "patch_name": "inlet",
                "type": "inlet",
                "velocity_vector": [44.2, 0.0, 0.0],
            },
            {"patch_name": "outlet", "type": "outlet", "velocity_vector": [0, 0, 0]},
        ],
        "materials": [{"name": "air", "density": 1.2}],
        "numerics": {"max_iterations": 12},
    }


def nominal_arrays():
    idx = np.arange(N)
    centres = np.column_stack(
        [
            (-5.0 + (idx % 100) * 0.55) * H,
            (0.5 + (idx // 100 % 20) * 0.47) * H,
            np.zeros(N),
        ]
    )
    points = (centres[:, None, :] + _CORNERS[None, :, :] * 0.001).reshape(-1, 3)
    base = (idx * 8)[:, None]
    face_vertices = (base[:, None, :] + np.array(_CUBE_FACES)[None]).reshape(-1)
    return {
        "points": points,
        "cell_offsets": np.arange(0, 6 * N + 1, 6, dtype=np.uint64),
        "cell_faces": np.arange(6 * N, dtype=np.uint64),
        "face_offsets": np.arange(0, 4 * 6 * N + 1, 4, dtype=np.uint64),
        "face_vertices": face_vertices.astype(np.uint64),
    }


_ARRAYS = None


def arrays():
    global _ARRAYS
    if _ARRAYS is None:
        _ARRAYS = nominal_arrays()
    return {key: value.copy() for key, value in _ARRAYS.items()}


def write_case(path, setup=None, setup_json=None, data=None):
    with h5py.File(path, "w") as handle:
        handle.attrs["case_setup_json"] = (
            setup_json
            if setup_json is not None
            else json.dumps(setup or nominal_setup())
        )
        for key, value in (data or arrays()).items():
            handle.create_dataset(key, data=value)
    return path


def write_vtu(
    path, iteration, fields=None, n_cells=N, internal_iteration=None, points=None
):
    idx = np.arange(n_cells, dtype=np.float64)
    values = {
        "p": idx * 0.001 - 10.0 + iteration,
        "u_x": np.where(idx < 100, -1.0, 2.0),
        "u_y": np.full(n_cells, 0.01),
        "u_z": np.zeros(n_cells),
        "k": np.full(n_cells, 0.1),
        "omega": np.full(n_cells, 10.0),
    }
    if fields:
        values.update(fields)
    arrays_xml = []
    for name, vals in values.items():
        body = "\n".join(repr(float(v)) for v in vals)
        arrays_xml.append(
            f'    <DataArray type="Float64" Name="{name}" format="ascii">\n'
            f"{body}\n    </DataArray>"
        )
    shown = iteration if internal_iteration is None else internal_iteration
    pts = np.zeros((8, 3)) if points is None else np.asarray(points, dtype=float)
    points_xml = "\n".join(" ".join(repr(float(c)) for c in row) for row in pts)
    path.write_text(
        '<?xml version="1.0"?>\n'
        '<VTKFile type="UnstructuredGrid" version="1.0" '
        'byte_order="LittleEndian" header_type="UInt64">\n'
        " <UnstructuredGrid>\n"
        "  <FieldData>\n"
        '   <DataArray type="Float64" Name="physical_time" '
        'NumberOfTuples="1" format="ascii">\n    0\n   </DataArray>\n'
        '   <DataArray type="UInt64" Name="iteration" '
        f'NumberOfTuples="1" format="ascii">\n    {shown}\n   </DataArray>\n'
        "  </FieldData>\n"
        f'  <Piece NumberOfPoints="{len(pts)}" NumberOfCells="{n_cells}">\n'
        '   <Points>\n    <DataArray type="Float64" NumberOfComponents="3" '
        'format="ascii">\n' + points_xml + "\n    </DataArray>\n   </Points>\n"
        "   <CellData>\n" + "\n".join(arrays_xml) + "\n   </CellData>\n"
        "  </Piece>\n </UnstructuredGrid>\n</VTKFile>\n"
    )
    return path


@unittest.skipUnless(h5py is not None, "h5py required")
class V90ValidationTests(unittest.TestCase):
    _fixture_cache: ClassVar[dict] = {}

    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.root = Path(self._tmp.name)
        self.case = self.root / "case.h5"
        if "case" not in self._fixture_cache:
            write_case(self.case)
            self._fixture_cache["case"] = self.case.read_bytes()
            states = self.root / "states"
            states.mkdir()
            for i in list(range(1, 11)) + [12]:
                path = write_vtu(
                    states / f"result_{i}.vtu", i, points=arrays()["points"]
                )
                self._fixture_cache[i] = path.read_bytes()
        else:
            self.case.write_bytes(self._fixture_cache["case"])
            states = self.root / "states"
            states.mkdir()
            for i in list(range(1, 11)) + [12]:
                (states / f"result_{i}.vtu").write_bytes(self._fixture_cache[i])
        self.log = self.root / "stderr.log"
        self.log.write_text("".join(commit_line(i) for i in range(1, 13)))
        self.states = states
        self.out = self.root / "out"

    def tearDown(self):
        self._tmp.cleanup()

    def audit(self):
        return mod.make_audit(self.case, self.log, self.states, self.out)

    def test_nominal_sparse_snapshots_and_outputs(self):
        before = {p: p.read_bytes() for p in (self.case, self.log)}
        rows = self.audit()
        # Producer writes VTUs for 1..10 and the final iteration 12 only;
        # committed iteration 11 has no snapshot and must not be demanded.
        self.assertEqual([r["iteration"] for r in rows], list(range(1, 11)) + [12])
        self.assertTrue(
            all(r["qualification"] == "PROVISIONAL_NOT_CONVERGED" for r in rows)
        )
        payload = json.loads((self.out / "audit_v90.json").read_text())
        self.assertIs(payload["certified"], False)
        self.assertEqual(payload["committed_iterations"], list(range(1, 13)))
        self.assertAlmostEqual(payload["q_in_pa"], 0.5 * 1.2 * 44.2**2)
        csv_lines = (self.out / "regions_v90.csv").read_text().splitlines()
        self.assertEqual(len(csv_lines), 12)
        self.assertTrue(
            (self.out / "pressure_region_drift_v90.png")
            .read_bytes()
            .startswith(b"\x89PNG")
        )
        for path, data in before.items():
            self.assertEqual(path.read_bytes(), data)
        # A rerun replaces regular outputs atomically.
        self.assertEqual(len(self.audit()), 11)

    def test_log_must_be_exact_producer_form(self):
        good = commit_line(1) + commit_line(2)
        variants = {
            "duplicate_converged_bypass": commit_line(1).replace(
                "converged=0", "converged=1 converged=0"
            ),
            "extra_field": commit_line(1).replace(
                " qualified=0", " extra=1 qualified=0"
            ),
            "missing_field": commit_line(1).replace(" k_debt=0", ""),
            "reordered": commit_line(1).replace(
                "iteration=1 committed=1", "committed=1 iteration=1"
            ),
            "iteration_ne_committed": commit_line(1, committed="2"),
            "gap": commit_line(1) + commit_line(3),
            "starts_at_two": commit_line(2),
            "converged": commit_line(1, converged="1"),
            "qualified": commit_line(1, qualified="1"),
            "merit_nan": commit_line(1, merit="nan"),
            "merit_underscore": commit_line(1, merit="1_0"),
            "committed_leading_zero": commit_line(1, committed="01"),
            "trailing_junk": commit_line(1).rstrip("\n") + " junk\n",
            "embedded_marker": "noise " + commit_line(1),
            "crlf": commit_line(1).replace("\n", "\r\n"),
            "no_final_newline": commit_line(1).rstrip("\n"),
            "empty": "",
            "trial_only": "GLOBAL_PROGRESS_TRIAL_V85 iteration=1 accepted=1\n",
        }
        for name, text in variants.items():
            with self.subTest(name=name):
                path = self.root / "bad.log"
                path.write_bytes(text.encode())
                with self.assertRaises(ValueError):
                    mod.accepted_iterations(path)
        path = self.root / "bad.log"
        path.write_bytes(b"\xff" + good.encode())
        with self.assertRaises(ValueError):
            mod.accepted_iterations(path)
        # Surrounding solver log lines are fine.
        path.write_text("solver banner\n" + good + "done\n")
        self.assertEqual(mod.accepted_iterations(path), [1, 2])

    def test_log_symlink_and_fifo_refused(self):
        link = self.root / "link.log"
        link.symlink_to(self.log)
        with self.assertRaises((ValueError, OSError)):
            mod.accepted_iterations(link)
        fifo = self.root / "fifo.log"
        os.mkfifo(fifo)
        proc = subprocess.run(
            [
                sys.executable,
                "-c",
                (
                    "from scripts.audit_bfs_pressure_regions_v90 import "
                    "accepted_iterations;"
                    f"accepted_iterations({str(fifo)!r})"
                ),
            ],
            cwd=REPO,
            check=False,
            capture_output=True,
            text=True,
            timeout=10,
        )
        self.assertNotEqual(proc.returncode, 0)

    def test_inlet_physical_data_strict(self):
        rho, speed, q = mod.inlet_physical_data(self.case)
        self.assertEqual((rho, speed), (1.2, 44.2))
        self.assertAlmostEqual(q, 0.5 * 1.2 * 44.2**2)

        def mutated(mutator):
            setup = nominal_setup()
            mutator(setup)
            return write_case(self.root / "bad.h5", setup=setup)

        cases = [
            lambda s: s["boundary_conditions"][0].update(
                velocity_vector=["44.2", 0, 0]
            ),
            lambda s: s["boundary_conditions"][0].update(velocity_vector=[True, 0, 0]),
            lambda s: s["boundary_conditions"][0].update(velocity_vector=[44.2, 0]),
            lambda s: s["boundary_conditions"][0].update(type="wall"),
            lambda s: s["boundary_conditions"].append(
                {"patch_name": "inlet", "type": "inlet", "velocity_vector": [1, 0, 0]}
            ),
            lambda s: s.update(boundary_conditions={"patch_name": "inlet"}),
            lambda s: s["materials"][0].update(density="1.2"),
            lambda s: s["materials"][0].update(density=True),
            lambda s: s["materials"][0].update(density=0),
            lambda s: s["materials"].append({"name": "x", "density": 1.0}),
            lambda s: s.update(materials="air"),
            lambda s: s["boundary_conditions"][0].update(
                velocity_vector=[1e308, 1e308, 0]
            ),
            lambda s: s["boundary_conditions"][0].update(velocity_vector=[0, 0, 0]),
        ]
        for i, mutator in enumerate(cases):
            with self.subTest(case=i), self.assertRaises(ValueError):
                mod.inlet_physical_data(mutated(mutator))
        raw = json.dumps(nominal_setup()).replace("44.2", "NaN")
        with self.assertRaises(ValueError):
            mod.inlet_physical_data(write_case(self.root / "bad.h5", setup_json=raw))
        dup = '{"materials": [], "materials": []}'
        with self.assertRaises(ValueError):
            mod.inlet_physical_data(write_case(self.root / "bad.h5", setup_json=dup))

    def test_centres_topology_strict(self):
        centres = mod.centres_from_native_hdf5(self.case)
        self.assertEqual(centres.shape, (N, 3))

        def corrupted(mutator):
            data = arrays()
            mutator(data)
            return write_case(self.root / "bad.h5", data=data)

        cases = [
            lambda d: d["points"].__setitem__((0, 0), np.nan),
            lambda d: d.update(points=d["points"][:, :2].copy()),
            lambda d: d.update(cell_offsets=d["cell_offsets"].astype(np.float64)),
            lambda d: d["cell_offsets"].__setitem__(1, 0),  # empty first cell
            lambda d: d["cell_faces"].__setitem__(0, 6 * N),  # face id out of range
            lambda d: d["face_vertices"].__setitem__(0, 8 * N),  # vertex out of range
            lambda d: d["face_offsets"].__setitem__(1, 3),  # non-quad face
            lambda d: d.update(cell_offsets=d["cell_offsets"][:-1].copy()),
        ]
        for i, mutator in enumerate(cases):
            with self.subTest(case=i), self.assertRaises(ValueError):
                mod.centres_from_native_hdf5(corrupted(mutator))

    def test_vtu_strict_and_linked(self):
        fields = mod.load_vtu(self.states / "result_1.vtu", N)
        self.assertEqual(set(fields), {"u_x", "u_y", "p", "k", "omega"})
        bad = self.root / "bad.vtu"
        write_vtu(bad, 1, internal_iteration=2)
        with self.assertRaises(ValueError):
            mod.load_vtu(bad, N, expected_iteration=1)
        write_vtu(bad, 1, fields={"p": np.full(N, np.nan)})
        with self.assertRaises(ValueError):
            mod.load_vtu(bad, N)
        write_vtu(bad, 1, fields={"k": np.full(N, -0.1)})
        with self.assertRaises(ValueError):
            mod.load_vtu(bad, N)
        write_vtu(bad, 1, n_cells=N - 1)
        with self.assertRaises(ValueError):
            mod.load_vtu(bad, N)
        link = self.root / "link.vtu"
        link.symlink_to(self.states / "result_1.vtu")
        with self.assertRaises((ValueError, OSError)):
            mod.load_vtu(link, N)

    def test_states_set_must_match_committed_snapshots(self):
        write_vtu(self.states / "result_11.vtu", 11)  # never written by producer
        with self.assertRaises(ValueError):
            self.audit()
        (self.states / "result_11.vtu").unlink()
        (self.states / "result_10.vtu").unlink()  # sparse snapshot missing
        with self.assertRaises((ValueError, OSError)):
            self.audit()
        self.assertFalse(self.out.exists())

    def test_outputs_never_follow_symlink_or_alias_inputs(self):
        self.out.mkdir()
        victim = self.log.read_bytes()
        (self.out / "regions_v90.csv").symlink_to(self.log)
        with self.assertRaises((ValueError, OSError)):
            self.audit()
        self.assertEqual(self.log.read_bytes(), victim)
        self.assertFalse((self.out / "audit_v90.json").exists())
        with self.assertRaises((ValueError, OSError)):
            mod.make_audit(self.case, self.log, self.states, self.states)

    def test_cli_strict_and_clean_errors(self):
        argv = [
            "--case",
            str(self.case),
            "--log",
            str(self.log),
            "--states",
            str(self.states),
            "--output",
            str(self.out),
        ]
        self.assertEqual(mod.main(argv), 0)
        for bad in (["--cas", str(self.case)], argv + ["--case", str(self.case)]):
            try:
                code = mod.main(bad)
            except SystemExit as exc:
                code = exc.code
            self.assertEqual(code, 2)
        missing = [
            "--case",
            str(self.root / "nope.h5"),
            "--log",
            str(self.log),
            "--states",
            str(self.states),
            "--output",
            str(self.root / "out2"),
        ]
        self.assertEqual(mod.main(missing), 2)

    def test_import_and_log_parse_without_h5py_or_vtk(self):
        proc = subprocess.run(
            [
                sys.executable,
                "-c",
                (
                    "import sys; sys.modules['h5py'] = None; "
                    "sys.modules['vtk'] = None;"
                    "from scripts.audit_bfs_pressure_regions_v90 import "
                    "accepted_iterations;"
                    f"print(accepted_iterations({str(self.log)!r}))"
                ),
            ],
            cwd=REPO,
            check=False,
            capture_output=True,
            text=True,
            timeout=30,
        )
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertIn("12", proc.stdout)


if __name__ == "__main__":
    unittest.main()
