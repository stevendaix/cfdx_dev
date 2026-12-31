"""Fail-closed validation for scripts/plot_bfs_v88_increment.py.

Fixtures use the exact producer forms:
- case HDF5 (case_hdf5_io.cpp): points float64 (n, 3), cell/face offsets and
  ids uint64, case_setup_json string attribute;
- VTU snapshots result_<iteration>.vtu (production_solver callback +
  VtuWriter): ascii Float64 cell fields (SST set), FieldData physical_time
  and iteration, Points, and a Cells section (connectivity/offsets/types/
  faces/faceoffsets, type 42).  With the V85 flag enabled in both the V87
  baseline and the V88 trial case, the callback only writes iterations
  1..10 and then every tenth iteration.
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

from scripts import plot_bfs_v88_increment as mod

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


def nominal_setup(inlet=(44.2, 0.0, 0.0), density=1.2):
    return {
        "transient": False,
        "boundary_conditions": [
            {"patch_name": "inlet", "type": "inlet", "velocity_vector": list(inlet)},
            {"patch_name": "outlet", "type": "outlet", "velocity_vector": [0, 0, 0]},
        ],
        "materials": [{"name": "air", "density": density}],
        "numerics": {"max_iterations": 100},
    }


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


def _cells_xml(data, swap_first_two=False):
    cell_offsets = data["cell_offsets"]
    cell_faces = data["cell_faces"]
    face_offsets = data["face_offsets"]
    face_vertices = data["face_vertices"]
    order = list(range(N))
    if swap_first_two:
        order[0], order[1] = order[1], order[0]
    connectivity, offsets, faces, faceoffsets = [], [], [], []
    total_conn = total_faces = 0
    for cell in order:
        seen = []
        encoded = []
        cell_face_ids = cell_faces[cell_offsets[cell] : cell_offsets[cell + 1]]
        encoded.append(str(len(cell_face_ids)))
        for face in cell_face_ids:
            verts = face_vertices[face_offsets[face] : face_offsets[face + 1]]
            encoded.append(str(len(verts)))
            encoded.extend(str(int(v)) for v in verts)
            for vertex in verts:
                if int(vertex) not in seen:
                    seen.append(int(vertex))
        connectivity.append(" ".join(str(v) for v in seen))
        total_conn += len(seen)
        offsets.append(str(total_conn))
        faces.append(" ".join(encoded))
        total_faces += len(encoded)
        faceoffsets.append(str(total_faces))

    def section(name, type_name, lines):
        body = "\n".join(lines)
        return (
            f'    <DataArray type="{type_name}" Name="{name}" format="ascii">\n'
            f"{body}\n    </DataArray>"
        )

    return "\n".join(
        [
            section("connectivity", "UInt64", connectivity),
            section("offsets", "UInt64", offsets),
            section("types", "UInt8", ["42"] * N),
            section("faces", "UInt64", faces),
            section("faceoffsets", "UInt64", faceoffsets),
        ]
    )


def write_vtu(
    path,
    iteration,
    fields=None,
    internal_iteration=None,
    points=None,
    drop=(),
    extra=None,
    duplicate=None,
    swap_first_two=False,
):
    idx = np.arange(N, dtype=np.float64)
    values = {
        "k": np.full(N, 0.1),
        "nu_t": np.full(N, 0.001),
        "omega": np.full(N, 10.0),
        "p": (idx % 10) * 0.001 - 10.0 + iteration,
        "sst_strain_rate": np.full(N, 1.0),
        "u_x": np.where(idx < 100, -1.0, 2.0) + 0.01 * iteration,
        "u_y": np.full(N, 0.01),
        "u_z": np.zeros(N),
        "wall_distance": np.full(N, 0.001),
    }
    if fields:
        values.update(fields)
    if extra:
        values.update(extra)
    arrays_xml = []
    for name, vals in values.items():
        if name in drop:
            continue
        body = "\n".join(repr(float(v)) for v in vals)
        arrays_xml.append(
            f'    <DataArray type="Float64" Name="{name}" format="ascii">\n'
            f"{body}\n    </DataArray>"
        )
        if name == duplicate:
            arrays_xml.append(arrays_xml[-1])
    shown = iteration if internal_iteration is None else internal_iteration
    pts = arrays()["points"] if points is None else np.asarray(points, dtype=float)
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
        f'  <Piece NumberOfPoints="{len(pts)}" NumberOfCells="{N}">\n'
        '   <Points>\n    <DataArray type="Float64" NumberOfComponents="3" '
        'format="ascii">\n' + points_xml + "\n    </DataArray>\n   </Points>\n"
        "   <Cells>\n"
        + _cells_xml(arrays(), swap_first_two=swap_first_two)
        + "\n   </Cells>\n"
        "   <CellData>\n" + "\n".join(arrays_xml) + "\n   </CellData>\n"
        "  </Piece>\n </UnstructuredGrid>\n</VTKFile>\n"
    )
    return path


@unittest.skipUnless(h5py is not None, "h5py required")
class PlotBFSV88IncrementTests(unittest.TestCase):
    _cache: ClassVar[dict] = {}

    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.root = Path(self._tmp.name)
        self.case = self.root / "case.h5"
        if "case" not in self._cache:
            write_case(self.case)
            self._cache["case"] = self.case.read_bytes()
            for i in list(range(1, 13)) + [20]:
                path = write_vtu(self.root / f"result_{i}.vtu", i)
                self._cache[i] = path.read_bytes()
                path.unlink()
        else:
            self.case.write_bytes(self._cache["case"])
        self.baseline = self._series("baseline", [1, 2, 3])
        self.out = self.root / "out"

    def tearDown(self):
        self._tmp.cleanup()

    def _series(self, name, iterations):
        directory = self.root / name
        directory.mkdir(exist_ok=True)
        for i in iterations:
            (directory / f"result_{i}.vtu").write_bytes(self._cache[i])
        return directory

    def summarize(self, series=None, out=None, case=None):
        return mod.summarize(
            case or self.case,
            series if series is not None else [("V87", self.baseline)],
            out or self.out,
        )

    def rejects(self, series=None, out=None, case=None):
        with self.assertRaises((ValueError, RuntimeError, OSError)):
            self.summarize(series=series, out=out, case=case)
        target = out or self.out
        if target.exists() and not target.is_symlink():
            self.assertEqual(list(target.iterdir()), [])

    def test_nominal_sparse_snapshots_and_metrics(self):
        baseline = self._series("full", list(range(1, 11)) + [20])
        trial = self._series("trial", [1, 2, 3])
        rows = self.summarize([("V87", baseline), ("V88", trial)])
        # Producer writes 1..10 then 20: increments exist for 1->2 .. 9->10
        # only; the sparse 20 snapshot must not break the run nor fabricate
        # a 10->20 (or 19->20) increment.
        self.assertEqual(
            [
                (r["version"], r["previous_accepted"], r["accepted_iteration"])
                for r in rows
            ],
            [("V87", i, i + 1) for i in range(1, 10)] + [("V88", 1, 2), ("V88", 2, 3)],
        )
        self.assertEqual(
            set(rows[0]),
            {
                "q",
                "max_delta_u_over_uin",
                "worst_delta_u_cell",
                "pressure_increment_span_over_qin",
                "max_k",
                "negative_ux_count",
                "pressure_span_over_qin",
                "version",
                "previous_accepted",
                "accepted_iteration",
            },
        )
        self.assertAlmostEqual(rows[0]["q"], 0.5 * 1.2 * 44.2**2)
        self.assertAlmostEqual(rows[0]["max_delta_u_over_uin"], 0.01 / 44.2)
        payload = json.loads((self.out / "local_step_metrics.json").read_text())
        self.assertEqual(payload, rows)
        pngs = sorted(p.name for p in self.out.glob("*.png"))
        self.assertEqual(len(pngs), len(rows))
        for name in pngs:
            self.assertTrue((self.out / name).read_bytes().startswith(b"\x89PNG"))

    def test_nominal_identical_states_zero_scale(self):
        same = self._series("same", [1])
        (same / "result_2.vtu").write_bytes(
            write_vtu(
                self.root / "tmp2.vtu",
                2,
                fields={
                    "p": (np.arange(N) % 10) * 0.001 - 9.0,
                    "u_x": np.where(np.arange(N) < 100, -1.0, 2.0) + 0.01,
                },
            ).read_bytes()
        )
        rows = self.summarize([("V87", same)])
        self.assertEqual(rows[0]["max_delta_u_over_uin"], 0.0)
        self.assertEqual(rows[0]["pressure_increment_span_over_qin"], 0.0)

    def test_case_inlet_and_density_define_scales(self):
        case = write_case(
            self.root / "case10.h5",
            setup=nominal_setup(inlet=(10.0, 0.0, 0.0), density=2.0),
        )
        rows = self.summarize(case=case)
        self.assertAlmostEqual(rows[0]["q"], 100.0)
        self.assertAlmostEqual(rows[0]["max_delta_u_over_uin"], 0.01 / 10.0)

    def test_rejects_nonproducer_snapshot_sets(self):
        for name, iterations in (
            ("missing", [1, 3, 4]),
            ("nonsparse", list(range(1, 12))),
            ("late_start", [2, 3]),
            ("zero", [0, 1, 2]),
            ("single", [1]),
            ("empty", []),
        ):
            with self.subTest(name=name):
                directory = self.root / name
                directory.mkdir()
                for i in iterations:
                    if i in self._cache:
                        (directory / f"result_{i}.vtu").write_bytes(self._cache[i])
                    else:
                        write_vtu(directory / f"result_{i}.vtu", i)
                self.rejects([("V87", directory)], out=self.root / f"out_{name}")

    def test_rejects_silently_dropped_series(self):
        empty = self.root / "empty_series"
        empty.mkdir()
        self.rejects([("V87", empty), ("V88", self.baseline)])
        single = self._series("single_series", [1])
        self.rejects(
            [("V87", self.baseline), ("V88", single)], out=self.root / "out_single"
        )

    def test_rejects_forged_vtu_content(self):
        variants = {
            "internal_iteration": {"internal_iteration": 7},
            "foreign_points": {"points": arrays()["points"] + 0.01},
            "negative_k": {"fields": {"k": np.full(N, -0.1)}},
            "zero_omega": {"fields": {"omega": np.zeros(N)}},
            "missing_sst_field": {"drop": ("nu_t",)},
            "extra_field": {"extra": {"forged": np.zeros(N)}},
            "duplicate_field": {"duplicate": "u_x"},
            "swapped_cells": {"swap_first_two": True},
        }
        for name, kwargs in variants.items():
            with self.subTest(name=name):
                directory = self._series(name, [1])
                write_vtu(directory / "result_2.vtu", 2, **kwargs)
                self.rejects([("V87", directory)], out=self.root / f"out_{name}")

    def test_rejects_noncanonical_and_symlink_vtu(self):
        dup = self._series("dup", [1, 2])
        (dup / "result_01.vtu").write_bytes(self._cache[1])
        self.rejects([("V87", dup)], out=self.root / "out_dup")
        malformed = self._series("malformed", [1, 2])
        (malformed / "result_abc.vtu").write_bytes(b"junk")
        self.rejects([("V87", malformed)], out=self.root / "out_malformed")
        linked = self._series("linked", [1])
        (linked / "result_2.vtu").symlink_to(self.baseline / "result_2.vtu")
        self.rejects([("V87", linked)], out=self.root / "out_linked")
        dir_link = self.root / "dir_link"
        dir_link.symlink_to(self.baseline, target_is_directory=True)
        self.rejects([("V87", dir_link)], out=self.root / "out_dir_link")

    def test_rejects_forged_case(self):
        variants = {}
        data = arrays()
        data["points"][0, 0] = np.nan
        variants["nan_point"] = {"data": data}
        data = arrays()
        data["cell_faces"] = data["cell_faces"].astype(np.int64)
        data["cell_faces"][0] = -1
        variants["signed_wrap_id"] = {"data": data}
        data = arrays()
        data["cell_offsets"][1] = data["cell_offsets"][2] + 1
        variants["nonmonotone_offsets"] = {"data": data}
        variants["duplicate_setup_keys"] = {
            "setup_json": '{"transient": false, "transient": true}'
        }
        variants["missing_setup"] = {"setup_json": "{}"}
        for name, kwargs in variants.items():
            with self.subTest(name=name):
                case = write_case(self.root / f"case_{name}.h5", **kwargs)
                self.rejects(case=case, out=self.root / f"out_case_{name}")
        link = self.root / "case_link.h5"
        link.symlink_to(self.case)
        self.rejects(case=link, out=self.root / "out_case_link")

    def test_fifo_inputs_do_not_block(self):
        for name, argv in (
            (
                "fifo_case",
                ["--h5", "FIFO", "--baseline", str(self.baseline)],
            ),
            (
                "fifo_vtu",
                ["--h5", str(self.case), "--baseline", "DIR"],
            ),
        ):
            with self.subTest(name=name):
                fifo = self.root / name
                os.mkfifo(fifo)
                args = []
                for token in argv:
                    if token == "FIFO":
                        args.append(str(fifo))
                    elif token == "DIR":
                        directory = self._series("fifo_dir", [1])
                        os.mkfifo(directory / "result_2.vtu")
                        args.append(str(directory))
                    else:
                        args.append(token)
                result = subprocess.run(
                    [
                        sys.executable,
                        str(REPO / "scripts" / "plot_bfs_v88_increment.py"),
                        *args,
                        "--output",
                        str(self.root / f"out_{name}"),
                    ],
                    capture_output=True,
                    text=True,
                    timeout=30,
                    check=False,
                )
                self.assertNotEqual(result.returncode, 0)
                self.assertNotIn("Traceback", result.stderr)

    def test_output_safety(self):
        victim = self.root / "victim.json"
        victim.write_text("keep")
        self.out.mkdir()
        (self.out / "local_step_metrics.json").symlink_to(victim)
        with self.assertRaises((ValueError, RuntimeError, OSError)):
            self.summarize()
        self.assertEqual(victim.read_text(), "keep")

        out_link = self.root / "out_link"
        target = self.root / "out_target"
        target.mkdir()
        out_link.symlink_to(target, target_is_directory=True)
        with self.assertRaises((ValueError, RuntimeError, OSError)):
            self.summarize(out=out_link)
        self.assertEqual(list(target.iterdir()), [])

        with self.assertRaises((ValueError, RuntimeError, OSError)):
            self.summarize([("../evil", self.baseline)], out=self.root / "out_evil")
        self.assertFalse((self.root / "evil_1_2.png").exists())
        self.assertFalse(list(self.root.glob("local_step_..*")))

        with self.assertRaises((ValueError, RuntimeError, OSError)):
            self.summarize(
                [("V87", self.baseline), ("V87", self.baseline)],
                out=self.root / "out_dup_label",
            )

    def test_no_partial_outputs_on_late_failure(self):
        bad = self._series("bad_trial", [1])
        write_vtu(bad / "result_2.vtu", 2, internal_iteration=9)
        self.rejects([("V87", self.baseline), ("V88", bad)])

    def test_step_validation(self):
        before = {key: np.zeros(3) for key in ("u_x", "u_y", "u_z", "p", "k", "omega")}
        before["omega"][:] = 1.0
        after = {key: value.copy() for key, value in before.items()}
        after["u_x"][:] = 1.0
        result = mod.step(before, after)
        self.assertAlmostEqual(result["max_delta_u_over_uin"], 1.0 / 44.2)
        for kwargs in (
            {"inlet": 0.0},
            {"inlet": -44.2},
            {"inlet": float("inf")},
            {"inlet": True},
            {"rho": 0.0},
            {"rho": -1.2},
        ):
            with (
                self.subTest(kwargs=kwargs),
                self.assertRaises((ValueError, RuntimeError)),
            ):
                mod.step(before, after, **kwargs)
        overflow = {key: value.copy() for key, value in after.items()}
        overflow["u_x"][:] = 1e308
        before_big = {key: value.copy() for key, value in before.items()}
        before_big["u_x"][:] = -1e308
        with self.assertRaises((ValueError, RuntimeError)):
            mod.step(before_big, overflow)
        negative_k = {key: value.copy() for key, value in after.items()}
        negative_k["k"][:] = -1.0
        with self.assertRaises((ValueError, RuntimeError)):
            mod.step(before, negative_k)
        short = {key: value[:2].copy() for key, value in after.items()}
        with self.assertRaises((ValueError, RuntimeError)):
            mod.step(before, short)

    def test_cli_strict_and_clean_errors(self):
        script = str(REPO / "scripts" / "plot_bfs_v88_increment.py")
        help_result = subprocess.run(
            [sys.executable, script, "--help"],
            capture_output=True,
            text=True,
            timeout=30,
            check=False,
        )
        self.assertEqual(help_result.returncode, 0)
        for name, args in (
            (
                "abbrev",
                [
                    "--h5",
                    str(self.case),
                    "--bas",
                    str(self.baseline),
                    "--output",
                    str(self.root / "out_abbrev"),
                ],
            ),
            (
                "duplicate",
                [
                    "--h5",
                    str(self.case),
                    "--baseline",
                    str(self.baseline),
                    "--baseline",
                    str(self.baseline),
                    "--output",
                    str(self.root / "out_duplicate"),
                ],
            ),
            (
                "missing",
                [
                    "--h5",
                    str(self.root / "absent.h5"),
                    "--baseline",
                    str(self.baseline),
                    "--output",
                    str(self.root / "out_missing"),
                ],
            ),
        ):
            with self.subTest(name=name):
                result = subprocess.run(
                    [sys.executable, script, *args],
                    capture_output=True,
                    text=True,
                    timeout=60,
                    check=False,
                )
                self.assertNotEqual(result.returncode, 0)
                self.assertNotIn("Traceback", result.stderr)


if __name__ == "__main__":
    unittest.main()
