"""V77 validation: corrupt/hostile inputs must fail closed, nominal passes.

The only in-repo producers are the production solver (``result_<iteration>.vtu``
with double points and SST cell fields), the producer HDF5 case format already
enforced strictly by V78 ``read_case``, and the fixed 52-row experimental
near-wall transcription already enforced strictly by V76. Anything else must
be refused with ``ValueError`` (library) or a clean CLI error, never coerced,
wrapped, silently dropped, or written through a symlink/alias.
"""

import contextlib
import io
import json
import os
import signal
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import h5py
import numpy as np
import vtk
from vtk.util.numpy_support import numpy_to_vtk

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))
from bfs_native_diagnostic_comparison_v77 import (
    audited_cell_centers,
    compare_metrics,
    get_mesh_and_case,
    interpolated_profiles,
    main,
    read_experimental_samples,
    read_native_vtu,
    require,
    wall_faces,
    wls_uv_proxy,
    write_csv,
)

H = 0.0127
EXP_CSV = ROOT / "data" / "nasa_tmr_profiles_exp_nearwall_v76.csv"
SCRIPT = ROOT / "scripts" / "bfs_native_diagnostic_comparison_v77.py"


def build_case(root, u_ref=44.2):
    """10-hex BFS-like producer case; returns (case, vtu_dir, mutate helpers)."""
    cells_xy = [(-2 + i, -1 + i, 1, 2) for i in range(2)]
    cells_xy += [(i, i + 1, r, r + 1) for r in range(2) for i in range(4)]
    pts, pt_id = [], {}

    def pid(x, y, z):
        if (x, y, z) not in pt_id:
            pt_id[(x, y, z)] = len(pts)
            pts.append([x * H, y * H, z * H])
        return pt_id[(x, y, z)]

    corners = [
        [
            pid(x0, y0, 0),
            pid(x1, y0, 0),
            pid(x1, y1, 0),
            pid(x0, y1, 0),
            pid(x0, y0, 1),
            pid(x1, y0, 1),
            pid(x1, y1, 1),
            pid(x0, y1, 1),
        ]
        for x0, x1, y0, y1 in cells_xy
    ]
    face_defs, face_index, patch_of, cell_faces = [], {}, {}, []

    def add_face(verts, patch):
        key = frozenset(verts)
        if key in face_index:
            assert patch is None
            return face_index[key]
        fid = len(face_defs)
        face_index[key] = fid
        face_defs.append(verts)
        if patch:
            patch_of[fid] = patch
        return fid

    for ci, (x0, x1, y0, y1) in enumerate(cells_xy):
        c = corners[ci]
        bottom = (
            "upstream_wall" if x1 <= 0 else ("downstream_wall" if y0 == 0 else None)
        )
        left = "inlet" if x0 == -2 else ("step_wall" if x0 == 0 and y0 == 0 else None)
        cell_faces.append(
            [
                add_face((c[0], c[1], c[5], c[4]), bottom),
                add_face((c[3], c[2], c[6], c[7]), "top" if y1 == 2 else None),
                add_face((c[0], c[3], c[7], c[4]), left),
                add_face((c[1], c[2], c[6], c[5]), "outlet" if x1 == 4 else None),
                add_face((c[0], c[1], c[2], c[3]), "front"),
                add_face((c[4], c[5], c[6], c[7]), "back"),
            ]
        )
    owners = [None] * len(face_defs)
    for ci, faces in enumerate(cell_faces):
        for fid in faces:
            if owners[fid] is None:
                owners[fid] = ci
    names = [
        "inlet",
        "upstream_wall",
        "downstream_wall",
        "step_wall",
        "outlet",
        "top",
        "front",
        "back",
    ]
    patch_ids, patch_offsets, meta = [], [0], []
    for name in names:
        ids = [f for f in range(len(face_defs)) if patch_of.get(f) == name]
        meta.append(
            f"{name}:{ids[0] if ids else 0}:{len(ids)}:{1 if name == 'inlet' else 2 if name == 'outlet' else 0}"
        )
        patch_ids += ids
        patch_offsets.append(len(patch_ids))
    fo, co = [0], [0]
    for v in face_defs:
        fo.append(fo[-1] + len(v))
    for f in cell_faces:
        co.append(co[-1] + len(f))
    datasets = {
        "points": np.array(pts, dtype=np.float64),
        "face_offsets": np.array(fo, dtype=np.uint64),
        "face_vertices": np.array([v for q in face_defs for v in q], dtype=np.uint64),
        "cell_faces": np.array([v for q in cell_faces for v in q], dtype=np.uint64),
        "cell_offsets": np.array(co, dtype=np.uint64),
        "owner": np.array(owners, dtype=np.uint64),
        "patch_face_offsets": np.array(patch_offsets, dtype=np.uint64),
        "patch_face_ids": np.array(patch_ids, dtype=np.uint64),
    }
    cfg = {
        "source": {"case_name": "bfs"},
        "materials": [{"density": 1.2, "dynamic_viscosity": 1.872e-5}],
        "boundary_conditions": [
            {
                "patch_name": "inlet",
                "velocity_magnitude": u_ref,
                "sst_scalar_conditions": [
                    {"field": "k", "value": 1.09e-3},
                    {"field": "omega", "value": 7.769},
                ],
            }
        ],
    }
    attrs = {
        "n_cells": str(len(cells_xy)),
        "n_faces": str(len(face_defs)),
        "source_format": "openfoam",
        "mesh_hash": "0123456789abcdef",
        "boundary_patches": ";".join(meta),
    }
    state = {
        "datasets": datasets,
        "attrs": attrs,
        "cfg": cfg,
        "pts": pts,
        "corners": corners,
        "names": names,
        "meta": meta,
    }

    def write(path):
        with h5py.File(path, "w") as f:
            for name, data in datasets.items():
                if data is not None:
                    f.create_dataset(name, data=data)
            for name, value in attrs.items():
                if value is not None:
                    f.attrs[name] = value
            if "case_setup_json" not in attrs:
                f.attrs["case_setup_json"] = json.dumps(cfg)
        return path

    def write_vtu(path, scale=1.0, field_mutate=None):
        grid = vtk.vtkUnstructuredGrid()
        points = vtk.vtkPoints()
        points.SetDataTypeToDouble()
        for p in pts:
            points.InsertNextPoint(*p)
        grid.SetPoints(points)
        for c in corners:
            hexa = vtk.vtkHexahedron()
            for j, vid in enumerate(c):
                hexa.GetPointIds().SetId(j, vid)
            grid.InsertNextCell(hexa.GetCellType(), hexa.GetPointIds())
        n = len(cells_xy)
        fields = {
            "u_x": np.linspace(1.0, 40.0, n) * scale,
            "u_y": np.linspace(-0.1, 0.1, n),
            "p": np.linspace(10.0, 0.0, n) * scale,
            "k": np.full(n, 1e-3),
            "omega": np.full(n, 100.0),
            "nu_t": np.full(n, 1e-4),
            "wall_distance": np.full(n, 0.001),
        }
        if field_mutate:
            field_mutate(fields)
        for name, arr in fields.items():
            va = numpy_to_vtk(np.asarray(arr))
            va.SetName(name)
            grid.GetCellData().AddArray(va)
        writer = vtk.vtkXMLUnstructuredGridWriter()
        writer.SetFileName(str(path))
        writer.SetInputData(grid)
        writer.Write()
        return path

    root = Path(root)
    root.mkdir(parents=True, exist_ok=True)
    case = write(root / "case.h5")
    vtu_dir = root / "vtu"
    vtu_dir.mkdir(exist_ok=True)
    write_vtu(vtu_dir / "result_5.vtu", scale=0.9)
    write_vtu(vtu_dir / "result_10.vtu")
    state.update(write=write, write_vtu=write_vtu)
    return case, vtu_dir, state


class FixtureMixin:
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.case, self.vtu_dir, self.state = build_case(self.root / "nom")
        self.out = self.root / "out"

    def argv(self, out=None, exp=None, case=None, vtu=None, allow=True):
        args = [
            "--case-h5",
            str(case or self.case),
            "--vtu-dir",
            str(vtu or self.vtu_dir),
            "--exp-nearwall-csv",
            str(exp or EXP_CSV),
            "--output-dir",
            str(out or self.out),
        ]
        if allow:
            args.append("--allow-nonconverged-diagnostic")
        return args

    def run_cli(self, args):
        return subprocess.run(
            [sys.executable, str(SCRIPT), *args],
            capture_output=True,
            text=True,
            timeout=120,
            check=False,
        )

    def assert_cli_refused(self, args, out=None):
        result = self.run_cli(args)
        self.assertEqual(result.returncode, 1, result.stdout + result.stderr)
        self.assertNotIn("Traceback", result.stderr)
        self.assertIn("error:", result.stderr)
        target = out or self.out
        if target.exists():
            self.assertEqual(list(target.iterdir()), [])
        return result


class TestNominal(FixtureMixin, unittest.TestCase):
    def test_nominal_end_to_end_truthful_labels(self):
        result = self.run_cli(self.argv())
        self.assertEqual(result.returncode, 0, result.stderr)
        metrics = json.loads((self.out / "metrics_native_cfdx_v77.json").read_text())
        self.assertEqual(metrics["iteration"], 10)
        self.assertEqual(metrics["mesh_cells"], 10)
        self.assertFalse(metrics["physical_validation_authorized"])
        # A 10-cell case must not be labelled as the 152-cell pilot.
        self.assertNotIn("BFS152", metrics["model_status"])
        self.assertNotIn("152 cells", metrics["absolute_comparison_warning"])
        self.assertIn("U=44.2", metrics["normalized_ref"])
        self.assertEqual(
            metrics["figures"],
            sorted(p.name for p in self.out.glob("*.png")),
        )
        wall = (self.out / "cfdx_wall_approximation.csv").read_text().splitlines()
        profiles = (
            (self.out / "cfdx_profiles_comparable_points.csv").read_text().splitlines()
        )
        self.assertEqual(len(wall), 1 + 6)
        self.assertEqual(len(profiles), 1 + 52)

    def test_normalized_ref_uses_actual_inlet_speed(self):
        case, vtu_dir, _ = build_case(self.root / "slow", u_ref=10.0)
        out = self.root / "out-slow"
        result = self.run_cli(self.argv(out=out, case=case, vtu=vtu_dir))
        self.assertEqual(result.returncode, 0, result.stderr)
        metrics = json.loads((out / "metrics_native_cfdx_v77.json").read_text())
        self.assertIn("U=10", metrics["normalized_ref"])
        self.assertNotIn("44.2", metrics["normalized_ref"])

    def test_preexisting_png_not_claimed_as_figure(self):
        self.out.mkdir()
        (self.out / "extra.png").write_bytes(b"not ours")
        result = self.run_cli(self.argv())
        self.assertEqual(result.returncode, 0, result.stderr)
        metrics = json.loads((self.out / "metrics_native_cfdx_v77.json").read_text())
        self.assertNotIn("extra.png", metrics["figures"])
        self.assertEqual(len(metrics["figures"]), 7)


class TestCaseHdf5(FixtureMixin, unittest.TestCase):
    def mutated(self, mutate):
        mutate(self.state)
        return self.state["write"](self.root / "mutated.h5")

    def assert_case_refused(self, mutate):
        with self.assertRaises(ValueError):
            get_mesh_and_case(str(self.mutated(mutate)))

    def test_symlink_case_refused(self):
        link = self.root / "link.h5"
        link.symlink_to(self.case)
        with self.assertRaises(ValueError):
            get_mesh_and_case(str(link))

    def test_missing_and_directory_case_are_value_errors(self):
        with self.assertRaises(ValueError):
            get_mesh_and_case(str(self.root / "absent.h5"))
        with self.assertRaises(ValueError):
            get_mesh_and_case(str(self.root))

    def test_string_and_bool_density_not_coerced(self):
        self.assert_case_refused(
            lambda s: s["cfg"]["materials"][0].update(density="1.2")
        )
        self.assert_case_refused(
            lambda s: s["cfg"]["materials"][0].update(density=True)
        )

    def test_infinite_density_refused(self):
        def mutate(s):
            s["attrs"]["case_setup_json"] = json.dumps(s["cfg"]).replace(
                "1.2", "Infinity", 1
            )

        self.assert_case_refused(mutate)

    def test_duplicate_json_key_refused(self):
        def mutate(s):
            raw = json.dumps(s["cfg"])
            s["attrs"]["case_setup_json"] = raw.replace(
                '"density": 1.2', '"density": 9.9, "density": 1.2', 1
            )

        self.assert_case_refused(mutate)

    def test_two_materials_and_two_inlets_refused(self):
        self.assert_case_refused(
            lambda s: s["cfg"]["materials"].append(dict(s["cfg"]["materials"][0]))
        )
        self.assert_case_refused(
            lambda s: s["cfg"]["boundary_conditions"].append(
                dict(s["cfg"]["boundary_conditions"][0])
            )
        )

    def test_duplicate_patch_name_refused(self):
        def mutate(s):
            s["attrs"]["boundary_patches"] = s["attrs"]["boundary_patches"].replace(
                "top:", "inlet:", 1
            )

        self.assert_case_refused(mutate)

    def test_mislabeled_upstream_wall_refused(self):
        def mutate(s):
            raw = s["attrs"]["boundary_patches"]
            raw = raw.replace("upstream_wall:", "swap_wall:", 1)
            raw = raw.replace("top:", "upstream_wall:", 1)
            s["attrs"]["boundary_patches"] = raw.replace("swap_wall:", "top:", 1)

        self.assert_case_refused(mutate)

    def test_empty_step_wall_refused(self):
        def mutate(s):
            offsets = s["datasets"]["patch_face_offsets"].copy()
            ids = s["datasets"]["patch_face_ids"].copy()
            # step_wall is segment 3 (one face): drop it, shift later segments.
            ids = np.delete(ids, offsets[3])
            offsets[4:] -= 1
            offsets[4] = offsets[3]
            s["datasets"]["patch_face_offsets"] = offsets
            s["datasets"]["patch_face_ids"] = ids
            meta = list(s["meta"])
            meta[3] = "step_wall:0:0:0"
            s["attrs"]["boundary_patches"] = ";".join(meta)

        self.assert_case_refused(mutate)

    def test_n_cells_attr_mismatch_and_float_refused(self):
        self.assert_case_refused(lambda s: s["attrs"].update(n_cells="999"))
        self.assert_case_refused(lambda s: s["attrs"].update(n_cells=10.5))

    def test_missing_dataset_and_attr_are_value_errors(self):
        self.assert_case_refused(lambda s: s["datasets"].update(owner=None))
        self.assert_case_refused(lambda s: s["attrs"].update(boundary_patches=None))

    def test_owner_out_of_range_and_negative_vertices_refused(self):
        def bad_owner(s):
            owner = s["datasets"]["owner"].copy()
            owner[0] = 999
            s["datasets"]["owner"] = owner

        self.assert_case_refused(bad_owner)

        def negative(s):
            verts = s["datasets"]["face_vertices"].astype(np.int64)
            verts[0] = -1
            s["datasets"]["face_vertices"] = verts

        self.assert_case_refused(negative)

    def test_integer_points_refused(self):
        self.assert_case_refused(
            lambda s: s["datasets"].update(
                points=np.round(s["datasets"]["points"] / H).astype(np.int64)
            )
        )


class TestVtu(FixtureMixin, unittest.TestCase):
    def test_duplicate_iteration_refused(self):
        (self.vtu_dir / "result_010.vtu").write_bytes(
            (self.vtu_dir / "result_10.vtu").read_bytes()
        )
        self.assert_cli_refused(self.argv())

    def test_malformed_result_file_not_ignored(self):
        (self.vtu_dir / "result_final.vtu").write_bytes(b"junk")
        self.assert_cli_refused(self.argv())

    def test_huge_iteration_digits_clean_error(self):
        (self.vtu_dir / ("result_" + "9" * 200 + ".vtu")).write_bytes(b"junk")
        self.assert_cli_refused(self.argv())

    def test_symlinked_vtu_file_and_dir_refused(self):
        real = self.root / "real10.vtu"
        (self.vtu_dir / "result_10.vtu").rename(real)
        (self.vtu_dir / "result_10.vtu").symlink_to(real)
        self.assert_cli_refused(self.argv())
        link_dir = self.root / "vtu-link"
        link_dir.symlink_to(self.vtu_dir, target_is_directory=True)
        self.assert_cli_refused(self.argv(vtu=link_dir))

    def test_corrupt_mid_vtu_leaves_no_partial_output(self):
        (self.vtu_dir / "result_5.vtu").write_bytes(b"not a vtu")
        self.assert_cli_refused(self.argv())

    def test_negative_wall_distance_refused(self):
        mesh = get_mesh_and_case(str(self.case))
        path = self.state["write_vtu"](
            self.root / "neg.vtu",
            field_mutate=lambda f: f.update(wall_distance=np.full(10, -0.001)),
        )
        with self.assertRaises(ValueError):
            read_native_vtu(path, mesh)

    def test_multicomponent_field_refused(self):
        mesh = get_mesh_and_case(str(self.case))
        path = self.state["write_vtu"](
            self.root / "multi.vtu",
            field_mutate=lambda f: f.update(u_x=np.zeros((10, 3))),
        )
        with self.assertRaises(ValueError):
            read_native_vtu(path, mesh)

    def test_symlinked_vtu_path_refused_by_reader(self):
        mesh = get_mesh_and_case(str(self.case))
        link = self.root / "link.vtu"
        link.symlink_to(self.vtu_dir / "result_10.vtu")
        with self.assertRaises(ValueError):
            read_native_vtu(link, mesh)


class TestExperimentalCsv(FixtureMixin, unittest.TestCase):
    def csv_file(self, text, name="exp.csv"):
        path = self.root / name
        path.write_text(text)
        return path

    def nominal_text(self):
        return EXP_CSV.read_text()

    def test_nominal_transcription_accepted(self):
        rows = read_experimental_samples(EXP_CSV)
        self.assertEqual(len(rows), 52)
        self.assertEqual(rows[0]["xH"], "1")

    def test_duplicate_extra_and_missing_columns_refused(self):
        text = self.nominal_text()
        for bad in (
            text.replace("xH,yH", "xH,xH,yH", 1),
            text.replace("uv_times1000", "uv_times1000,extra", 1),
            text.replace(",uv_times1000", "", 1),
            text.replace("1,0.10,-0.008,-0.72", "1,0.10,-0.008,-0.72,9", 1),
            text.replace("1,0.10,-0.008,-0.72", "1,0.10,-0.008", 1),
        ):
            with self.assertRaises(ValueError):
                read_experimental_samples(self.csv_file(bad))

    def test_nonfinite_and_coerced_tokens_refused(self):
        text = self.nominal_text()
        for token in ("nan", "inf", "-inf", "1_0", " 1", "1e999", ""):
            bad = text.replace("1,0.10,-0.008,-0.72", f"1,0.10,{token},-0.72", 1)
            with self.assertRaises(ValueError, msg=token):
                read_experimental_samples(self.csv_file(bad))

    def test_wrong_station_duplicate_and_truncated_refused(self):
        text = self.nominal_text()
        lines = text.splitlines()
        for bad in (
            text.replace("\n1,0.10", "\n2,0.10", 1),
            text.replace("1,0.15", "1,0.10", 1),
            "\n".join(lines[:-1]) + "\n",
            "",
            "xH,yH,uUref,uv_times1000\n",
        ):
            with self.assertRaises(ValueError):
                read_experimental_samples(self.csv_file(bad))

    def test_symlink_missing_and_oversized_csv_refused(self):
        link = self.root / "exp-link.csv"
        link.symlink_to(EXP_CSV)
        with self.assertRaises(ValueError):
            read_experimental_samples(link)
        with self.assertRaises(ValueError):
            read_experimental_samples(self.root / "absent.csv")
        big = self.csv_file(self.nominal_text() + "1,0.10,0,0\n" * 100_000)
        with self.assertRaises(ValueError):
            read_experimental_samples(big)

    def test_fifo_csv_refused_without_blocking(self):
        fifo = self.root / "exp.fifo"
        os.mkfifo(fifo)

        def handler(signum, frame):
            raise TimeoutError("blocked on FIFO")

        previous = signal.signal(signal.SIGALRM, handler)
        signal.setitimer(signal.ITIMER_REAL, 10)
        try:
            with self.assertRaises(ValueError):
                read_experimental_samples(fifo)
        finally:
            signal.setitimer(signal.ITIMER_REAL, 0)
            signal.signal(signal.SIGALRM, previous)


class TestNumericHelpers(FixtureMixin, unittest.TestCase):
    def test_require_exact_bool(self):
        require(True, "ok")
        require(np.bool_(True), "ok")
        for bad in ("yes", 1, [True], None):
            with self.assertRaises(ValueError):
                require(bad, "bad")

    def test_audited_centers_negative_cell_faces_refused(self):
        mesh = get_mesh_and_case(str(self.case))
        _, xyz, _ = read_native_vtu(self.vtu_dir / "result_10.vtu", mesh)
        self.assertEqual(xyz.shape, (10, 3))
        bad = dict(mesh)
        bad["cell_faces"] = mesh["cell_faces"].astype(np.int64)
        bad["cell_faces"][:6] = np.arange(-6, 0)
        reader = vtk.vtkXMLUnstructuredGridReader()
        reader.SetFileName(str(self.vtu_dir / "result_10.vtu"))
        reader.Update()
        with self.assertRaises(ValueError):
            audited_cell_centers(reader.GetOutput(), bad)

    def test_wall_faces_wrapped_owner_duplicate_and_bad_iteration(self):
        mesh = get_mesh_and_case(str(self.case))
        _, xyz, fields = read_native_vtu(self.vtu_dir / "result_10.vtu", mesh)
        rows = wall_faces(mesh, xyz, fields, 10)
        self.assertEqual(len(rows), 6)
        wrapped = dict(mesh)
        owners = mesh["owners"].astype(np.int64).copy()
        owners[mesh["patch"]["downstream_wall"][0]] = -1
        wrapped["owners"] = owners
        with self.assertRaises(ValueError):
            wall_faces(wrapped, xyz, fields, 10)
        dup = dict(mesh)
        patch = dict(mesh["patch"])
        patch["downstream_wall"] = np.concatenate(
            [patch["downstream_wall"], patch["downstream_wall"][:1]]
        )
        dup["patch"] = patch
        with self.assertRaises(ValueError):
            wall_faces(dup, xyz, fields, 10)
        for bad_iteration in (True, "10", -1, 1.5):
            with self.assertRaises(ValueError):
                wall_faces(mesh, xyz, fields, bad_iteration)
        bad_fields = dict(fields)
        bad_fields["p"] = fields["p"].copy()
        bad_fields["p"][0] = np.inf
        with self.assertRaises(ValueError):
            wall_faces(mesh, xyz, bad_fields, 10)

    def test_wls_rejects_bad_reference_and_neighbours(self):
        xyz = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [1, 1, 0], [2, 2, 0]], float)
        fields = {"u_x": np.zeros(5), "u_y": np.zeros(5), "nu_t": np.zeros(5)}
        for kwargs in ({"u_ref": 0}, {"u_ref": float("nan")}, {"u_ref": True}):
            with self.assertRaises(ValueError):
                wls_uv_proxy(xyz, fields, kwargs["u_ref"])
        for neighbours in (True, 0, -1, 1.5, 10**9):
            with self.assertRaises(ValueError):
                wls_uv_proxy(xyz, fields, 10.0, neighbours=neighbours)
        with self.assertRaises(ValueError):
            wls_uv_proxy(xyz[:, :2], fields, 10.0)
        bad = dict(fields, u_x=np.full(5, np.nan))
        with self.assertRaises(ValueError):
            wls_uv_proxy(xyz, bad, 10.0)

    def test_interpolated_profiles_rejects_forged_samples(self):
        xyz = np.array(
            [[0.02, 0.002, 0], [0.02, 0.012, 0], [0.04, 0.002, 0], [0.04, 0.012, 0]],
            float,
        )
        fields = {"u_x": np.array([1.0, 2.0, 1.0, 2.0])}
        good = {"xH": "3", "yH": "0.6", "uUref": "1", "uv_times1000": "-1"}
        uv = np.array([1.0, 2.0, 3.0, 4.0])
        self.assertEqual(
            len(interpolated_profiles(xyz, fields, 0.01, 10, [good], uv)), 1
        )
        for bad in (
            dict(good, uUref="nan"),
            dict(good, xH=True),
            dict(good, extra="1"),
            {k: v for k, v in good.items() if k != "yH"},
        ):
            with self.assertRaises(ValueError):
                interpolated_profiles(xyz, fields, 0.01, 10, [bad], uv)
        with self.assertRaises(ValueError):
            interpolated_profiles(xyz, fields, 0.01, 10, [good, dict(good)], uv)
        for h, u_ref in ((0, 10), (float("nan"), 10), (0.01, -10), (0.01, True)):
            with self.assertRaises(ValueError):
                interpolated_profiles(xyz, fields, h, u_ref, [good], uv)
        with self.assertRaises(ValueError):
            interpolated_profiles(xyz, fields, 0.01, 10, [good], np.full(4, np.inf))

    def test_compare_metrics_rejects_nonfinite_and_duplicates(self):
        wall = [
            {
                "patch": "downstream_wall",
                "x_over_h": float(x),
                "cp_owner_proxy_shifted": 0.0,
            }
            for x in (3, 5, 7, 9)
        ]
        self.assertEqual(compare_metrics(wall, [])["cp_faces_evaluated"], 4)
        bad_wall = [dict(r) for r in wall]
        bad_wall[0]["cp_owner_proxy_shifted"] = float("inf")
        with self.assertRaises(ValueError):
            compare_metrics(bad_wall, [])
        with self.assertRaises(ValueError):
            compare_metrics(wall + [dict(wall[0])], [])
        profile = [
            {
                "x_over_h": 4,
                "y_over_h": 0.5,
                "exp_u_u_ref": float("nan"),
                "cfdx_u_interp": 0.1,
                "exp_uv_times1000": 0.0,
                "cfdx_uv_wls_proxy": None,
            }
        ]
        with self.assertRaises(ValueError):
            compare_metrics(wall, profile)
        bool_station = [dict(profile[0], x_over_h=True, exp_u_u_ref=0.0)]
        with self.assertRaises(ValueError):
            compare_metrics(wall, bool_station)

    def test_write_csv_atomic_and_fail_closed(self):
        target = self.root / "rows.csv"
        write_csv(target, [{"a": 1, "b": "x"}])
        self.assertEqual(target.read_text().splitlines(), ["a,b", "1,x"])
        with self.assertRaises(ValueError):
            write_csv(self.root / "empty.csv", [])
        self.assertFalse((self.root / "empty.csv").exists())
        with self.assertRaises(ValueError):
            write_csv(target, [{"a": 1, "b": "x", "c": 2}], cols=["a", "b"])
        self.assertEqual(target.read_text().splitlines(), ["a,b", "1,x"])
        with self.assertRaises(ValueError):
            write_csv(target, [{"a": float("nan"), "b": "x"}])
        victim = self.root / "victim.csv"
        victim.write_text("keep\n")
        link = self.root / "link.csv"
        link.symlink_to(victim)
        with self.assertRaises(ValueError):
            write_csv(link, [{"a": 1}])
        self.assertEqual(victim.read_text(), "keep\n")


class TestCliAndOutputs(FixtureMixin, unittest.TestCase):
    def test_main_argv_and_return_codes(self):
        with contextlib.redirect_stdout(io.StringIO()):
            self.assertEqual(main(["--help"]), 0)
        with contextlib.redirect_stderr(io.StringIO()):
            self.assertEqual(main([]), 2)
            self.assertEqual(main([123]), 2)

    def test_missing_input_clean_error(self):
        self.assert_cli_refused(self.argv(case=self.root / "absent.h5"))

    def test_abbreviation_and_duplicate_option_refused(self):
        args = self.argv()
        args[0] = "--case"
        result = self.run_cli(args)
        self.assertEqual(result.returncode, 2, result.stderr)
        self.assertNotIn("Traceback", result.stderr)
        dup = self.argv() + ["--output-dir", str(self.root / "other")]
        result = self.run_cli(dup)
        self.assertEqual(result.returncode, 2, result.stderr)
        self.assertFalse(self.out.exists())

    def test_missing_allow_flag_no_output(self):
        self.assert_cli_refused(self.argv(allow=False))

    def test_output_dir_symlink_refused(self):
        real = self.root / "real-out"
        real.mkdir()
        link = self.root / "out-link"
        link.symlink_to(real, target_is_directory=True)
        result = self.run_cli(self.argv(out=link))
        self.assertEqual(result.returncode, 1, result.stderr)
        self.assertNotIn("Traceback", result.stderr)
        self.assertEqual(list(real.iterdir()), [])

    def test_output_symlink_target_victim_unchanged_no_partial(self):
        self.out.mkdir()
        victim = self.root / "victim.json"
        victim.write_text("keep\n")
        (self.out / "metrics_native_cfdx_v77.json").symlink_to(victim)
        result = self.run_cli(self.argv())
        self.assertEqual(result.returncode, 1, result.stderr)
        self.assertEqual(victim.read_text(), "keep\n")
        self.assertEqual(
            [p.name for p in self.out.iterdir()], ["metrics_native_cfdx_v77.json"]
        )

    def test_output_aliasing_experimental_input_refused(self):
        exp_dir = self.root / "expdir"
        exp_dir.mkdir()
        exp = exp_dir / "cfdx_wall_approximation.csv"
        exp.write_text(EXP_CSV.read_text())
        result = self.run_cli(self.argv(out=exp_dir, exp=exp))
        self.assertEqual(result.returncode, 1, result.stderr)
        self.assertEqual(exp.read_text(), EXP_CSV.read_text())
        self.assertEqual([p.name for p in exp_dir.iterdir()], [exp.name])

    def test_output_hardlink_to_input_refused(self):
        self.out.mkdir()
        exp = self.root / "exp-copy.csv"
        exp.write_text(EXP_CSV.read_text())
        os.link(exp, self.out / "metrics_native_cfdx_v77.json")
        result = self.run_cli(self.argv(exp=exp))
        self.assertEqual(exp.read_text(), EXP_CSV.read_text())
        self.assertEqual(result.returncode, 1, result.stderr)
        self.assertEqual(
            [p.name for p in self.out.iterdir()], ["metrics_native_cfdx_v77.json"]
        )


if __name__ == "__main__":
    unittest.main()
