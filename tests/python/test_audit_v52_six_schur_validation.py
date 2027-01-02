from __future__ import annotations

import copy
import hashlib
import json
import struct
import sys
import tempfile
import unittest
from pathlib import Path

import h5py

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
from audit_v52_six_schur import audit, main
from generate_th03_bfs_case import SCHUR_MODELS
from run_bfs_six_schur_v37 import physical_input_identity

ROOT = Path(__file__).resolve().parents[2]

CELLS = 100


def fixture_capture(rows):
    # Independent byte assembly for a diagonal CSR and two distinct vectors.
    def fnv(payload):
        value = 14695981039346656037
        for byte in payload:
            value = ((value ^ byte) * 1099511628211) % (1 << 64)
        return f"{value:016x}"

    words = struct.pack(f"<{rows + 4}Q", rows, rows, rows, *range(rows + 1))
    a = words + b"".join(struct.pack("<Qd", i, 1.0) for i in range(rows))
    b = struct.pack("<Q", rows) + struct.pack("<d", 0.0) * rows
    x0 = struct.pack("<Q", rows) + struct.pack("<d", -0.0) * rows
    values = {
        "A": f"%%MatrixMarket matrix coordinate real general\n{rows} {rows} {rows}\n"
        + "".join(f"{i} {i} 1\n" for i in range(1, rows + 1)),
        "b": f"%%MatrixMarket matrix array real general\n{rows} 1\n" + "0\n" * rows,
        "x0": f"%%MatrixMarket matrix array real general\n{rows} 1\n" + "-0\n" * rows,
    }
    return {
        "A": fnv(a),
        "b": fnv(b),
        "x0": fnv(x0),
        "rows": rows,
        "nnz": rows,
        "hash_algorithm": "FNV64_NOT_CRYPTOGRAPHIC",
    }, values


FINGERPRINT, CAPTURES = fixture_capture(4 * CELLS)
COMPARISON = {
    "all_six_present": True,
    "all_six_original_operators_fingerprinted": True,
    "all_six_same_A_b_x0_fingerprint": True,
    "identity_is_cryptographic_proof": False,
    "nonlinear_convergence_implied": False,
}


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def log_text(method: str, fp=None, **overrides: str) -> str:
    fields = {
        "status": "0",
        "iterations": "10",
        "true_relative": "1e-09",
        "actual_krylov": "fgmres",
        "actual_preconditioner": "coupled_block_schur",
        "resolved_schur": method,
    }
    fields.update(overrides)
    linear = "BFS_PHASE_V10 iteration=1 phase=COUPLED_LINEAR_END " + " ".join(
        f"{key}={value}" for key, value in fields.items()
    )
    fp = FINGERPRINT if fp is None else fp
    fingerprint = (
        "COUPLED_MATRIX_FINGERPRINT_V40 "
        f"A={fp['A']} b={fp['b']} x0={fp['x0']} "
        f"rows={fp['rows']} nnz={fp['nnz']} "
        "fnv64_not_sha256=1 physical_converged=0"
    )
    return fingerprint + "\n" + linear + "\n"


RESIDUAL = (
    "COUPLED_BLOCK_TRUE_RESIDUAL_V16 momentum_l2=0.006 momentum_rhs_l2=1 "
    "momentum_relative_block=0.006 momentum_worst_row=3 momentum_linf=0.006 "
    "continuity_l2=0.008 continuity_rhs_l2=1 continuity_relative_block=0.008 "
    "continuity_worst_row=301 continuity_linf=0.008 "
    "momentum_squared_defect_fraction=0.36 full_relative=0.00707107 "
    "krylov_status=1 iterations=10"
)


class CampaignFixture(unittest.TestCase):
    def setUp(self) -> None:
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        cases = {}
        results = []
        for method in SCHUR_MODELS:
            # This remains a synthetic audit fixture, now containing a real
            # HDF5 object so identity checks do not rely on invented hashes.
            case_path = self.root / f"bfs_{method}.cfdx.h5"
            entries = [
                {
                    "family": "pressure_velocity",
                    "configuration_key": "pressure_velocity.coupled",
                },
                {
                    "family": "preconditioner",
                    "configuration_key": "preconditioner.coupled_block_schur",
                },
                {"family": "linear_solver", "configuration_key": "linear.fgmres"},
                {"family": "schur", "configuration_key": f"schur.{method}"},
            ]
            with h5py.File(case_path, "w") as h5:
                h5.attrs["case_setup_json"] = json.dumps(
                    {"numerics": {"selection": {"entries": entries}}}
                )
                h5.attrs["n_cells"] = str(CELLS)
                h5.attrs["n_faces"] = "300"
                h5.attrs["topology_hash"] = "topo"
                h5.attrs["geometry_hash"] = "geom"
                h5.create_dataset("fixture", data=[0.0, 1.0])
            cases[method] = {
                "case": str(case_path),
                **physical_input_identity(case_path),
            }
            log = self.root / f"bfs_{method}.log"
            log.write_text(log_text(method), encoding="utf-8")
            capture = {}
            for key in ("A", "b", "x0"):
                path = self.root / f"{method}_{key}.mtx"
                path.write_text(CAPTURES[key], encoding="utf-8")
                capture[key] = {"path": str(path), "sha256": sha256(path)}
            results.append(
                {
                    "schur": method,
                    "requested_pc": "coupled_block_schur",
                    "exit_code": 0,
                    "execution": "EXIT_ZERO",
                    "command": ["solver"],
                    "log": str(log),
                    "log_sha256": sha256(log),
                    "run_dir": str(self.root / method),
                    "physical_validation": "NOT_QUALIFIED",
                    "wall_seconds": 1.0,
                    "operator_capture": capture,
                    "full_operator_captured": True,
                    "operator_fingerprint_v40": dict(FINGERPRINT),
                    "first_blocker": {"first_blocker": "NONE"},
                    "nonlinear_convergence_proven": False,
                }
            )
        self.campaign = {
            "format": "CFDX-BFS-SIX-SCHUR-COMMON-INPUT/V37",
            "source_kind": "GENERATED_UNIFORM_INLET_DEBUG_NOT_NASA",
            "iterations": 1,
            "preconditioner_policy": "coupled_block_schur",
            "operator_capture_requested": True,
            "operator_fingerprint_v40_requested": True,
            "identical_physical_inputs": True,
            "common_physical_sha256": cases["pcd"]["physical_sha256"],
            "cases": cases,
            "results": results,
            "all_six_nonlinear_converged": False,
            "all_six_original_operators_captured": True,
            "all_six_identical_original_operator": True,
            "operator_fingerprint_v40_comparison": dict(COMPARISON),
        }

    def mutated(self):
        return copy.deepcopy(self.campaign)

    def rewrite_log(self, campaign, index, text):
        result = campaign["results"][index]
        path = Path(result["log"])
        path.write_text(text, encoding="utf-8")
        result["log_sha256"] = sha256(path)


class TestNominal(CampaignFixture):
    def test_comparable_4n_only(self):
        report = audit(self.mutated())
        self.assertEqual(report["status"], "COMPARABLE_4N_ONLY")
        self.assertEqual(report["n_cells"], CELLS)
        self.assertTrue(report["all_six_same_original_4N_A_b_x0_SHA256"])
        self.assertFalse(report["physically_qualified"])
        self.assertEqual(
            [row["schur"] for row in report["methods"]], list(SCHUR_MODELS)
        )
        self.assertTrue(
            all(row["4n_linear_solver_converged"] for row in report["methods"])
        )


class TestCampaignContract(CampaignFixture):
    def test_forged_campaign_rejected(self):
        mutations = []

        def add(name, fn):
            mutations.append((name, fn))

        add("not-dict", lambda c: ["x"])
        add("format", lambda c: c.update(format="OTHER") or c)
        add("source-kind", lambda c: c.update(source_kind="NASA") or c)
        add("common-sha-none", lambda c: c.update(common_physical_sha256=None) or c)
        add(
            "physical-sha-none",
            lambda c: (
                [x.update(physical_sha256=None) for x in c["cases"].values()] and c
            ),
        )
        add(
            "physical-sha-uppercase",
            lambda c: (
                [x.update(physical_sha256="A" * 64) for x in c["cases"].values()] and c
            ),
        )
        add(
            "n-cells-bool",
            lambda c: [x.update(n_cells=True) for x in c["cases"].values()] and c,
        )
        add(
            "n-cells-over-capture-limit",
            lambda c: [x.update(n_cells=1501) for x in c["cases"].values()] and c,
        )
        add(
            "case-schur-mismatch",
            lambda c: c["cases"]["pcd"].update(schur="lsc") or c,
        )
        add(
            "case-pc-mismatch",
            lambda c: c["cases"]["pcd"].update(preconditioner="pcd") or c,
        )
        add(
            "n-faces-mismatch",
            lambda c: c["cases"]["pcd"].update(n_faces=301) or c,
        )
        add(
            "topology-mismatch",
            lambda c: c["cases"]["pcd"].update(topology_hash="other") or c,
        )
        add("results-not-list", lambda c: c.update(results={}) or c)
        add("result-not-dict", lambda c: c["results"].__setitem__(0, "pcd") or c)
        add(
            "requested-pc",
            lambda c: c["results"][0].update(requested_pc="pcd") or c,
        )
        add(
            "execution-forged",
            lambda c: c["results"][0].update(execution="DONE") or c,
        )
        add(
            "execution-exit-mismatch",
            lambda c: c["results"][0].update(execution="FAILED") or c,
        )
        add(
            "wall-nan",
            lambda c: c["results"][0].update(wall_seconds=float("nan")) or c,
        )
        add("wall-negative", lambda c: c["results"][0].update(wall_seconds=-1) or c)
        add("wall-string", lambda c: c["results"][0].update(wall_seconds="1") or c)
        add(
            "blocker-not-dict",
            lambda c: c["results"][0].update(first_blocker="NONE") or c,
        )
        add(
            "nonlinear-string",
            lambda c: c["results"][0].update(nonlinear_convergence_proven="false") or c,
        )
        add(
            "nonlinear-on-failed",
            lambda c: (
                c["results"][0].update(
                    execution="FAILED", exit_code=1, nonlinear_convergence_proven=True
                )
                or c
            ),
        )
        add(
            "nonlinear-summary-contradiction",
            lambda c: c.update(all_six_nonlinear_converged=True) or c,
        )
        add(
            "capture-summary-contradiction",
            lambda c: c.update(all_six_identical_original_operator=False) or c,
        )
        add(
            "captured-summary-contradiction",
            lambda c: c.update(all_six_original_operators_captured=False) or c,
        )
        add(
            "capture-not-requested-but-present",
            lambda c: c.update(operator_capture_requested=False) or c,
        )
        add(
            "full-capture-flag-false",
            lambda c: c["results"][0].update(full_operator_captured=False) or c,
        )
        add(
            "capture-entry-not-dict",
            lambda c: c["results"][0]["operator_capture"].update(A="x") or c,
        )
        add(
            "capture-path-not-string",
            lambda c: c["results"][0]["operator_capture"]["A"].update(path=3) or c,
        )
        add(
            "capture-sha-not-hex",
            lambda c: (
                c["results"][0]["operator_capture"]["A"].update(sha256="z" * 64) or c
            ),
        )
        add(
            "capture-alias-a-b",
            lambda c: (
                c["results"][0]["operator_capture"].update(
                    b=dict(c["results"][0]["operator_capture"]["A"])
                )
                or c
            ),
        )
        add(
            "log-alias",
            lambda c: (
                c["results"][1].update(
                    log=c["results"][0]["log"], log_sha256=c["results"][0]["log_sha256"]
                )
                or c
            ),
        )
        add("log-sha-not-hex", lambda c: c["results"][0].update(log_sha256="z") or c)
        add(
            "fingerprint-other-grid",
            lambda c: (
                [x["operator_fingerprint_v40"].update(rows=404) for x in c["results"]]
                and c
            ),
        )
        add(
            "fingerprint-summary-contradiction",
            lambda c: (
                c["operator_fingerprint_v40_comparison"].update(
                    all_six_same_A_b_x0_fingerprint=False
                )
                or c
            ),
        )
        for name, mutate in mutations:
            with self.subTest(name=name), self.assertRaises(ValueError):
                audit(mutate(self.mutated()))

    def test_require_captures_must_be_bool(self):
        with self.assertRaises(ValueError):
            audit(self.mutated(), require_captures="yes")


class TestLogContract(CampaignFixture):
    def test_forged_log_rejected(self):
        method = SCHUR_MODELS[0]
        texts = {
            "substituted-krylov": log_text(method, actual_krylov="gmres"),
            "substituted-pc": log_text(method, actual_preconditioner="pcd"),
            "status-out-of-range": log_text(method, status="99"),
            "iterations-unicode": log_text(method, iterations="١٠"),
            "relative-underscore": log_text(method, true_relative="1_0"),
            "relative-plus": log_text(method, true_relative="+1"),
            "relative-underflow": log_text(method, true_relative="1e-999"),
            "relative-leading-zero": log_text(method, true_relative="01"),
            "trailing-junk": log_text(method).replace(
                f"resolved_schur={method}", f"resolved_schur={method} extra=1"
            ),
            "missing-actual-fields": (
                log_text(method).split("\n")[0]
                + "\nBFS_PHASE_V10 iteration=1 phase=COUPLED_LINEAR_END status=0 "
                f"iterations=10 true_relative=1e-09 resolved_schur={method}\n"
            ),
            "malformed-residual-marker": log_text(method)
            + "COUPLED_BLOCK_TRUE_RESIDUAL_V16 full_relative=0\n",
            "residual-mentioned-in-text": log_text(method)
            + "note COUPLED_BLOCK_TRUE_RESIDUAL_V16 full_relative=0\n",
            "failed-without-residual": log_text(method, status="1"),
            "fingerprint-mismatch": log_text(method).replace(
                FINGERPRINT["A"], "1123456789abcdef"
            ),
            "second-linear": log_text(method) + log_text(method).split("\n")[1] + "\n",
        }
        for name, text in texts.items():
            with self.subTest(name=name):
                campaign = self.mutated()
                self.rewrite_log(campaign, 0, text)
                with self.assertRaises(ValueError):
                    audit(campaign)

    def test_residual_must_agree_with_linear(self):
        method = SCHUR_MODELS[0]
        campaign = self.mutated()
        text = log_text(method, status="1", true_relative="0.02") + RESIDUAL + "\n"
        self.rewrite_log(campaign, 0, text)
        with self.assertRaises(ValueError):
            audit(campaign)

    def test_coherent_failed_linear_accepted(self):
        method = SCHUR_MODELS[0]
        campaign = self.mutated()
        text = (
            log_text(method, status="1", true_relative="0.00707107") + RESIDUAL + "\n"
        )
        self.rewrite_log(campaign, 0, text)
        report = audit(campaign)
        row = report["methods"][0]
        self.assertFalse(row["4n_linear_solver_converged"])
        self.assertEqual(row["last_4n_true_relative"], 0.00707107)


class TestCli(CampaignFixture):
    def write_campaign(self, text=None):
        path = self.root / "campaign.json"
        path.write_text(
            text if text is not None else json.dumps(self.campaign),
            encoding="utf-8",
        )
        return path

    def test_main_nominal(self):
        campaign = self.write_campaign()
        output = self.root / "out.json"
        self.assertEqual(
            main(["--campaign", str(campaign), "--output", str(output)]), 0
        )
        self.assertEqual(
            json.loads(output.read_text(encoding="utf-8"))["status"],
            "COMPARABLE_4N_ONLY",
        )

    def test_main_rejects_duplicate_keys_and_nan(self):
        for text in ('{"a": 1, "a": 2}', '{"a": NaN}'):
            campaign = self.write_campaign(text)
            output = self.root / "out.json"
            self.assertEqual(
                main(["--campaign", str(campaign), "--output", str(output)]), 3
            )
            self.assertFalse(output.exists())

    def test_main_refuses_output_alias_and_symlink(self):
        campaign = self.write_campaign()
        before = campaign.read_text(encoding="utf-8")
        self.assertEqual(
            main(["--campaign", str(campaign), "--output", str(campaign)]), 3
        )
        self.assertEqual(campaign.read_text(encoding="utf-8"), before)
        target = self.root / "target.json"
        target.write_text("keep", encoding="utf-8")
        link = self.root / "link.json"
        link.symlink_to(target)
        self.assertEqual(main(["--campaign", str(campaign), "--output", str(link)]), 3)
        self.assertEqual(target.read_text(encoding="utf-8"), "keep")


if __name__ == "__main__":
    unittest.main()
