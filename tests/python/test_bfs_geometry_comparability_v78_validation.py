"""V78 validation: corrupt/hostile inputs must fail closed, producer nominal passes."""

import contextlib
import copy
import io
import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import h5py
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
from bfs_geometry_comparability_v78 import (
    gate_reference_geometry,
    main,
    plot_geometry,
    plot_pressure_failures,
    pressure_failure_evidence,
    read_case,
    validate_one,
)

H = 0.0127


def nominal():
    pts = (
        np.array(
            [
                [-130, 1, 0],
                [0, 1, 0],
                [0, 1, 1],
                [-130, 1, 1],
                [-130, 9, 0],
                [0, 9, 0],
                [0, 9, 1],
                [-130, 9, 1],
                [0, 0, 0],
                [50, 0, 0],
                [50, 0, 1],
                [0, 0, 1],
                [50, 9, 0],
                [50, 9, 1],
            ],
            dtype=np.float64,
        )
        * H
    )
    faces = [
        [0, 1, 2, 3],  # 0 upstream_wall
        [8, 9, 10, 11],  # 1 downstream_wall
        [0, 4, 7, 3],  # 2 inlet
        [9, 12, 13, 10],  # 3 outlet
        [4, 5, 6, 7],  # 4 top
        [5, 12, 13, 6],  # 5 top
        [8, 1, 2, 11],  # 6 step
        [0, 1, 5, 4],
        [8, 9, 12, 5],
        [3, 2, 6, 7],
        [11, 10, 13, 6],
        [1, 5, 6, 2],
    ]
    fo = [0]
    for f in faces:
        fo.append(fo[-1] + len(f))
    cells = [[0, 2, 4, 7, 9, 11], [1, 3, 5, 6, 8, 10, 11]]
    co = [0]
    for c in cells:
        co.append(co[-1] + len(c))
    datasets = {
        "points": pts,
        "face_offsets": np.array(fo, dtype=np.uint64),
        "face_vertices": np.array([v for f in faces for v in f], dtype=np.uint64),
        "cell_faces": np.array([v for c in cells for v in c], dtype=np.uint64),
        "cell_offsets": np.array(co, dtype=np.uint64),
        "owner": np.array([0, 1, 0, 1, 0, 1, 1, 0, 1, 0, 1, 0], dtype=np.uint64),
        "patch_face_offsets": np.array([0, 1, 2, 3, 4, 6], dtype=np.uint64),
        "patch_face_ids": np.array([2, 0, 1, 3, 4, 5], dtype=np.uint64),
    }
    cfg = {
        "source": {"case_name": "bfs"},
        "materials": [{"density": 1.2, "dynamic_viscosity": 1.872e-5}],
        "boundary_conditions": [
            {
                "patch_name": "inlet",
                "velocity_magnitude": 44.2,
                "sst_scalar_conditions": [
                    {"field": "k", "value": 1.09e-3},
                    {"field": "omega", "value": 7.769},
                ],
            }
        ],
    }
    attrs = {
        "n_cells": "2",
        "n_faces": "12",
        "source_format": "openfoam",
        "mesh_hash": "0123456789abcdef",
        "boundary_patches": "inlet:2:1:1;upstream_wall:0:1:0;"
        "downstream_wall:1:1:0;outlet:3:1:2;top:4:2:0",
    }
    return datasets, attrs, cfg


def write_case(path, mutate=None):
    datasets, attrs, cfg = nominal()
    if mutate:
        mutate(datasets, attrs, cfg)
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


class CaseMixin:
    def case(self, mutate=None):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        return write_case(Path(tmp.name) / "case.h5", mutate)


class TestNominal(CaseMixin, unittest.TestCase):
    def test_producer_nominal_accepted_and_passes(self):
        case = read_case(self.case())
        self.assertEqual(case["n_cells"], 2)
        self.assertAlmostEqual(case["h_m"], H)
        out = validate_one(case)
        self.assertTrue(out["geometry_checks"]["pass_reference_domain"])
        self.assertFalse(out["physical_validation_authorized"])

    def test_no_sst_conditions_accepted_as_none(self):
        def mut(d, a, c):
            c["boundary_conditions"][0]["sst_scalar_conditions"] = []

        case = read_case(self.case(mut))
        self.assertIsNone(case["k_in"])
        self.assertIsNone(case["nut_over_nu_in"])


class TestGate(unittest.TestCase):
    def setUp(self):
        self.ds = {
            "h_m": H,
            "h_upstream": 8.0,
            "h_downstream": 9.0,
            "x_min_h": -130.0,
            "x_max_h": 50.0,
        }

    def test_hostile_types_and_values(self):
        bad = [
            dict(self.ds, h_m=True),
            dict(self.ds, h_m="0.0127"),
            dict(self.ds, h_m=None),
            dict(self.ds, h_m=0.0),
            dict(self.ds, h_m=-H),
            dict(self.ds, h_upstream=0.0),
            dict(self.ds, h_downstream=-9.0),
            dict(self.ds, x_min_h=50.0, x_max_h=50.0),
            dict(self.ds, x_min_h=float("inf")),
        ]
        for value in bad:
            with self.subTest(value=value), self.assertRaises(ValueError):
                gate_reference_geometry(value)
        for value in (None, [], "x", 1):
            with self.subTest(value=value), self.assertRaises(ValueError):
                gate_reference_geometry(value)


class TestReadCaseDatasets(CaseMixin, unittest.TestCase):
    def test_dtype_shape_and_missing(self):
        muts = {
            "points_2col": lambda d, a, c: d.update(points=d["points"][:, :2].copy()),
            "points_float32": lambda d, a, c: d.update(
                points=d["points"].astype(np.float32)
            ),
            "points_int": lambda d, a, c: d.update(points=d["points"].astype(np.int64)),
            "points_nan": lambda d, a, c: d["points"].__setitem__((0, 0), np.nan),
            "points_inf": lambda d, a, c: d["points"].__setitem__((0, 0), np.inf),
            "offsets_float": lambda d, a, c: d.update(
                face_offsets=d["face_offsets"].astype(np.float64)
            ),
            "offsets_2d": lambda d, a, c: d.update(
                face_offsets=d["face_offsets"].reshape(-1, 1)
            ),
            "owner_bool": lambda d, a, c: d.update(owner=d["owner"].astype(bool)),
            "missing_owner": lambda d, a, c: d.update(owner=None),
            "missing_points": lambda d, a, c: d.update(points=None),
        }
        for name, mut in muts.items():
            with self.subTest(name=name), self.assertRaises(ValueError):
                read_case(self.case(mut))

    def test_csr_consistency(self):
        def setarr(key, values):
            return lambda d, a, c: d.update({key: np.array(values, dtype=np.uint64)})

        muts = {
            "face_offsets_start": lambda d, a, c: d["face_offsets"].__setitem__(0, 1),
            "face_offsets_nonmono": lambda d, a, c: d["face_offsets"].__setitem__(2, 1),
            "face_offsets_end": lambda d, a, c: d["face_offsets"].__setitem__(-1, 47),
            "face_too_few_vertices": lambda d, a, c: (
                d["face_offsets"].__setitem__(1, 2),
                d.update(face_vertices=d["face_vertices"][2:].copy()),
                d["face_offsets"].__setitem__(
                    slice(1, None), d["face_offsets"][1:] - 2
                ),
            ),
            "face_duplicate_vertex": lambda d, a, c: d["face_vertices"].__setitem__(
                1, 0
            ),
            "vertex_oob": lambda d, a, c: d["face_vertices"].__setitem__(0, 99),
            "cell_offsets_end": lambda d, a, c: d["cell_offsets"].__setitem__(-1, 12),
            "cell_face_oob": lambda d, a, c: d["cell_faces"].__setitem__(0, 99),
            "cell_duplicate_face": lambda d, a, c: d["cell_faces"].__setitem__(1, 0),
            "cell_empty": setarr("cell_offsets", [0, 0, 13]),
            "owner_short": lambda d, a, c: d.update(owner=d["owner"][:-1].copy()),
            "owner_oob": lambda d, a, c: d["owner"].__setitem__(0, 99),
            "patch_offsets_len": setarr("patch_face_offsets", [0, 1, 2, 3, 4]),
            "patch_offsets_end": lambda d, a, c: d["patch_face_offsets"].__setitem__(
                -1, 5
            ),
            "patch_id_oob": lambda d, a, c: d["patch_face_ids"].__setitem__(0, 99),
            "patch_id_duplicate": lambda d, a, c: d["patch_face_ids"].__setitem__(1, 2),
        }
        for name, mut in muts.items():
            with self.subTest(name=name), self.assertRaises(ValueError):
                read_case(self.case(mut))

    def test_signed_negative_ids_do_not_wrap(self):
        # int64 is not the producer dtype; a negative id must not wrap to the
        # last face/cell/vertex and silently produce a plausible geometry.
        for key in ("patch_face_ids", "face_vertices", "owner", "cell_faces"):

            def mut(d, a, c, key=key):
                arr = d[key].astype(np.int64)
                arr[0] = -1
                d[key] = arr

            with self.subTest(key=key), self.assertRaises(ValueError):
                read_case(self.case(mut))

    def test_group_and_links_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            path = write_case(root / "case.h5")
            with h5py.File(path, "a") as f:
                del f["owner"]
                f.create_group("owner")
            with self.assertRaises(ValueError):
                read_case(path)
            path = write_case(root / "case2.h5")
            with h5py.File(path, "a") as f:
                del f["owner"]
                f["owner"] = h5py.SoftLink("/patch_face_ids")
            with self.assertRaises(ValueError):
                read_case(path)

    def test_patch_metadata(self):
        bad = [
            "inlet:2:1:1;upstream_wall:0:1:0;downstream_wall:1:1:0;outlet:3:1:2;top:4:2:0;",
            "inlet:9:1:1;upstream_wall:0:1:0;downstream_wall:1:1:0;outlet:3:1:2;top:4:2:0",
            "inlet:2:2:1;upstream_wall:0:1:0;downstream_wall:1:1:0;outlet:3:1:2;top:4:2:0",
            "inlet:2:1:9;upstream_wall:0:1:0;downstream_wall:1:1:0;outlet:3:1:2;top:4:2:0",
            "inlet:2:1:1;inlet:0:1:0;downstream_wall:1:1:0;outlet:3:1:2;top:4:2:0",
            "inlet:2:1:1;upstream wall:0:1:0;downstream_wall:1:1:0;outlet:3:1:2;top:4:2:0",
            ":2:1:1;upstream_wall:0:1:0;downstream_wall:1:1:0;outlet:3:1:2;top:4:2:0",
            "inlet:2:1;upstream_wall:0:1:0;downstream_wall:1:1:0;outlet:3:1:2;top:4:2:0",
            "",
        ]
        for value in bad:
            with self.subTest(value=value), self.assertRaises(ValueError):
                read_case(
                    self.case(lambda d, a, c, v=value: a.update(boundary_patches=v))
                )
        with self.assertRaises(ValueError):
            read_case(
                self.case(
                    lambda d, a, c: a.update(
                        boundary_patches=np.bytes_(a["boundary_patches"])
                    )
                )
            )

    def test_attrs_must_match_actual(self):
        muts = {
            "n_cells_mismatch": lambda d, a, c: a.update(n_cells="20540"),
            "n_faces_mismatch": lambda d, a, c: a.update(n_faces="999"),
            "n_cells_float": lambda d, a, c: a.update(n_cells=2.9),
            "n_cells_bool": lambda d, a, c: a.update(n_cells=True),
            "n_cells_space": lambda d, a, c: a.update(n_cells=" 2"),
            "n_cells_missing": lambda d, a, c: a.update(n_cells=None),
            "source_format_bytes": lambda d, a, c: a.update(
                source_format=np.bytes_("openfoam")
            ),
            "mesh_hash_bytes": lambda d, a, c: a.update(
                mesh_hash=np.bytes_("0123456789abcdef")
            ),
            "mesh_hash_bad": lambda d, a, c: a.update(mesh_hash="not-a-hash"),
        }
        for name, mut in muts.items():
            with self.subTest(name=name), self.assertRaises(ValueError):
                read_case(self.case(mut))

    def test_case_setup_strict(self):
        def cfg_mut(fn):
            return lambda d, a, c: fn(c)

        muts = {
            "materials_empty": cfg_mut(lambda c: c.update(materials=[])),
            "materials_two": cfg_mut(
                lambda c: c["materials"].append(dict(c["materials"][0]))
            ),
            "density_negative_mu_negative": cfg_mut(
                lambda c: c["materials"][0].update(
                    density=-1.2, dynamic_viscosity=-1.872e-5
                )
            ),
            "density_string": cfg_mut(
                lambda c: c["materials"][0].update(density="1.2")
            ),
            "density_bool": cfg_mut(lambda c: c["materials"][0].update(density=True)),
            "velocity_inf": cfg_mut(
                lambda c: c["boundary_conditions"][0].update(
                    velocity_magnitude=float("inf")
                )
            ),
            "inlet_missing": cfg_mut(
                lambda c: c["boundary_conditions"][0].update(patch_name="other")
            ),
            "inlet_duplicate": cfg_mut(
                lambda c: c["boundary_conditions"].append(
                    copy.deepcopy(c["boundary_conditions"][0])
                )
            ),
            "sst_duplicate_k": cfg_mut(
                lambda c: c["boundary_conditions"][0]["sst_scalar_conditions"].append(
                    {"field": "k", "value": 2.0}
                )
            ),
            "sst_missing_value": cfg_mut(
                lambda c: c["boundary_conditions"][0]["sst_scalar_conditions"][0].pop(
                    "value"
                )
            ),
            "k_negative": cfg_mut(
                lambda c: c["boundary_conditions"][0]["sst_scalar_conditions"][
                    0
                ].update(value=-1.0)
            ),
            "omega_zero": cfg_mut(
                lambda c: c["boundary_conditions"][0]["sst_scalar_conditions"][
                    1
                ].update(value=0.0)
            ),
            "k_inf": cfg_mut(
                lambda c: c["boundary_conditions"][0]["sst_scalar_conditions"][
                    0
                ].update(value=float("inf"))
            ),
            "source_missing": cfg_mut(lambda c: c.pop("source")),
            "case_name_int": cfg_mut(lambda c: c["source"].update(case_name=3)),
        }
        for name, mut in muts.items():
            with self.subTest(name=name), self.assertRaises(ValueError):
                read_case(self.case(mut))
        # Raw JSON: duplicate keys / Infinity must not be silently accepted.
        for raw in (
            '{"source":{},"source":{},"materials":[],"boundary_conditions":[]}',
            '{"source":{"case_name":Infinity},"materials":[],"boundary_conditions":[]}',
            "[]",
            "not json",
        ):
            with self.subTest(raw=raw), self.assertRaises(ValueError):
                read_case(self.case(lambda d, a, c, r=raw: a.update(case_setup_json=r)))

    def test_symlink_and_directory_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            real = write_case(root / "real.h5")
            link = root / "link.h5"
            link.symlink_to(real)
            with self.assertRaises(ValueError):
                read_case(link)
            with self.assertRaises(ValueError):
                read_case(root)
            with self.assertRaises(ValueError):
                read_case(root / "missing.h5")

    def test_fifo_and_huge_sparse_dataset_rejected_without_hang(self):
        # Subprocess with a timeout: before the fix these block / allocate.
        code = (
            "import sys; sys.path.insert(0, sys.argv[1]);"
            "from bfs_geometry_comparability_v78 import read_case;"
            "import resource;"
            "resource.setrlimit(resource.RLIMIT_AS, (1<<30, 1<<30));"
            "\ntry:\n read_case(sys.argv[2])\nexcept ValueError:\n print('VALUE')\n"
        )
        scripts = str(Path(__file__).resolve().parents[2] / "scripts")
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fifo = root / "case.h5"
            os.mkfifo(fifo)
            huge = root / "huge.h5"
            write_case(huge)
            with h5py.File(huge, "a") as f:
                del f["points"]
                f.create_dataset(
                    "points", shape=(200_000_000, 3), dtype="f8", chunks=(1024, 3)
                )
            for target in (fifo, huge):
                with self.subTest(target=target.name):
                    try:
                        proc = subprocess.run(
                            [sys.executable, "-c", code, scripts, str(target)],
                            check=False,
                            capture_output=True,
                            text=True,
                            timeout=15,
                        )
                    except subprocess.TimeoutExpired:
                        self.fail(f"{target.name}: read_case blocked")
                    self.assertIn("VALUE", proc.stdout, proc.stderr)


def pressure_files(root, log_text, execution_text):
    log = root / "native.log"
    exe = root / "execution.json"
    log.write_text(log_text)
    exe.write_text(execution_text)
    return log, exe


GOOD_LINE = (
    "CFDX nonlinear iteration 1 rejected; retry=1 alpha_u=0.7 alpha_p=0.3 "
    "reason=solve_steady_incompressible: pressure-correction solve did not "
    "converge (status=1, iterations=1000, residual=1.0000000000000000e-12, "
    "relative=5.0000000000000000e-10)"
)
GOOD_EXE = '{"converged": false, "process_exit_code": 2}'


class TestPressure(unittest.TestCase):
    def evidence(self, log_text=GOOD_LINE + "\n", exe=GOOD_EXE, **kw):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        log, execution = pressure_files(Path(tmp.name), log_text, exe)
        return pressure_failure_evidence(log, execution, **kw)

    def test_nominal(self):
        out = self.evidence()
        self.assertEqual(len(out["trials"]), 1)
        self.assertEqual(out["outer_iterations_accepted"], 0)

    def test_hostile_logs(self):
        bad_logs = {
            "iteration_5_claims_zero_accepted": GOOD_LINE.replace(
                "iteration 1", "iteration 5"
            ),
            "status_converged": GOOD_LINE.replace("status=1", "status=0"),
            "status_unknown": GOOD_LINE.replace("status=1", "status=9"),
            "negative_residual": GOOD_LINE.replace("residual=1.", "residual=-1."),
            "malformed_residual": GOOD_LINE.replace(
                "residual=1.0000000000000000e-12", "residual=1.2.3"
            ),
            "trailing_junk": GOOD_LINE + " extra",
            "duplicate_retry": GOOD_LINE + "\n" + GOOD_LINE,
            "second_malformed_pressure_line": GOOD_LINE
            + "\n"
            + GOOD_LINE.replace("retry=1", "retry=2").replace(
                "relative=5.0000000000000000e-10", "relative=nan"
            ),
            "missing_alpha": GOOD_LINE.replace(" alpha_u=0.7 alpha_p=0.3", ""),
            "relative_zero": GOOD_LINE.replace(
                "relative=5.0000000000000000e-10", "relative=0"
            ),
        }
        for name, log in bad_logs.items():
            with self.subTest(name=name), self.assertRaises(ValueError):
                self.evidence(log + "\n")

    def test_hostile_execution_and_target(self):
        for exe in (
            '{"converged": false, "process_exit_code": 2.0}',
            '{"converged": false, "process_exit_code": true}',
            '{"converged": false, "converged": false, "process_exit_code": 2}',
            '{"converged": false, "process_exit_code": 2, "x": Infinity}',
            "[]",
            "not json",
        ):
            with self.subTest(exe=exe), self.assertRaises(ValueError):
                self.evidence(exe=exe)
        for target in (0.0, -1e-11, float("nan"), float("inf"), True, "1e-11"):
            with self.subTest(target=target), self.assertRaises(ValueError):
                self.evidence(relative_target=target)

    def test_symlink_log_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            log, exe = pressure_files(root, GOOD_LINE + "\n", GOOD_EXE)
            link = root / "link.log"
            link.symlink_to(log)
            with self.assertRaises(ValueError):
                pressure_failure_evidence(link, exe)
            link2 = root / "link.json"
            link2.symlink_to(exe)
            with self.assertRaises(ValueError):
                pressure_failure_evidence(log, link2)


class TestPlotAndMain(CaseMixin, unittest.TestCase):
    def test_plot_rejects_empty_and_nonfinite(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp)
            with self.assertRaises(ValueError):
                plot_geometry([], out)
            case = validate_one(read_case(self.case()))
            bad = dict(case, k_in=float("nan"))
            with self.assertRaises(ValueError):
                plot_geometry([bad], out)
            with self.assertRaises(ValueError):
                plot_pressure_failures({"trials": [], "target_relative": 1e-11}, out)
            with self.assertRaises(ValueError):
                plot_pressure_failures(
                    {
                        "trials": [{"trial": 1, "residual_relative": float("inf")}],
                        "target_relative": 1e-11,
                    },
                    out,
                )

    def test_main_nominal_no_sst_and_strict_json(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            case = write_case(
                root / "case.h5",
                lambda d, a, c: c["boundary_conditions"][0].update(
                    sst_scalar_conditions=[]
                ),
            )
            out = root / "out"
            with contextlib.redirect_stdout(io.StringIO()):
                code = main([str(case), "--out-dir", str(out)])
            self.assertEqual(code, 0)
            text = (out / "comparabilite_geometrie_v78.json").read_text()
            json.loads(
                text,
                parse_constant=lambda x: (_ for _ in ()).throw(ValueError(x)),
            )
            self.assertTrue((out / "13_geometrie_BFS152_vs_20540.png").exists())

    def test_main_cli_strict_and_no_partial_output(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            case = write_case(root / "case.h5")
            out = root / "out"
            # Abbreviated option, duplicate option, duplicate case: exit 2.
            for argv in (
                [str(case), "--out", str(out)],
                [str(case), "--out-dir", str(out), "--out-dir", str(out)],
                [str(case), str(case), "--out-dir", str(out)],
                [str(case), "--out-dir", str(out), "--pressure-log", "x.log"],
            ):
                with self.subTest(argv=argv):
                    with contextlib.redirect_stderr(io.StringIO()):
                        code = main(argv)
                    self.assertNotEqual(code, 0)
                    self.assertFalse(out.exists())

    def test_main_output_symlink_refused_input_intact(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            case = write_case(root / "case.h5")
            before = case.read_bytes()
            out = root / "out"
            out.mkdir()
            (out / "comparabilite_geometrie_v78.json").symlink_to(case)
            with contextlib.redirect_stdout(io.StringIO()):
                code = main([str(case), "--out-dir", str(out)])
            self.assertNotEqual(code, 0)
            self.assertEqual(case.read_bytes(), before)
            # Symlinked out-dir itself is refused too.
            real = root / "real"
            real.mkdir()
            link = root / "linkout"
            link.symlink_to(real, target_is_directory=True)
            with contextlib.redirect_stdout(io.StringIO()):
                code = main([str(case), "--out-dir", str(link)])
            self.assertNotEqual(code, 0)
            self.assertEqual(list(real.iterdir()), [])


if __name__ == "__main__":
    unittest.main()
