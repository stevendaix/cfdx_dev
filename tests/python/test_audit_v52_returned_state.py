"""Returned-state integration with actual generated cases and shaped evidence.

The files here simulate producer output only; no native solve is claimed.
"""

import hashlib
import json
import os
import subprocess
import sys
import unittest
from pathlib import Path
from unittest import mock

import test_audit_v52_real_case_identity_reconciliation as actual
from audit_v52_frozen_jfnk import _validate_audit_4n
from audit_v52_six_schur import audit, main
from qualify_bfs_schur_evidence import validate_bfs_evidence
from test_bfs_schur_evidence_validation import _evidence, _write


def state_digests(run):
    return {
        name: hashlib.sha256((run / name).read_bytes()).hexdigest()
        for name in ("execution.json", "convergence.json")
    }


class ReturnedState(actual.ActualCaseIdentity):
    def item(self, method="pcd"):
        return next(x for x in self.campaign["results"] if x["schur"] == method)

    def nominal(self, method="pcd"):
        item = self.item(method)
        item["nonlinear_convergence_proven"] = True
        # The producer's summary can be stale/forged. The verifier must read
        # its persisted returned-state files, not trust this metadata.
        run = Path(item["run_dir"])
        run.mkdir(exist_ok=True)
        s, h = _evidence()
        plan = h["linear_plan"]
        plan["requested_schur"] = plan["resolved_schur"] = method
        plan["coupled"]["preconditioner"] = "coupled_block_schur"
        h["history"][-1]["global_nonlinear_v8"]["schur"] = method
        _write(run, (s, h))
        physical = self.campaign["cases"][method]
        item["v8_evidence"] = validate_bfs_evidence(
            run,
            0,
            algorithm="coupled",
            schur=method,
            preconditioner="coupled_block_schur",
            case_sha256=physical["case_sha256"],
            case_path=Path(physical["case"]),
        )
        assert item["v8_evidence"]["nonlinear_v8_proven"]
        return item, run, s, h

    def row(self, method="pcd"):
        result = audit(self.mutated())
        assert not result["physically_qualified"]
        assert result["status"] == "COMPARABLE_4N_ONLY"
        return next(x for x in result["methods"] if x["schur"] == method)

    def test_reported_true_without_files_is_not_verified(self):
        item = self.item()
        item["nonlinear_convergence_proven"] = True
        row = self.row()
        self.assertTrue(row["nonlinear_convergence_reported"])
        self.assertFalse(row["nonlinear_converged"])

    def test_real_case_with_producer_shaped_state_passes(self):
        self.nominal()
        row = self.row()
        self.assertTrue(row["nonlinear_convergence_reported"])
        self.assertTrue(row["nonlinear_converged"])

    def test_wrong_resolved_schur_refused(self):
        item, run, s, h = self.nominal()
        h["linear_plan"]["resolved_schur"] = "lsc"
        _write(run, (s, h))
        item["v8_evidence"]["returned_state_sha256"] = state_digests(run)
        self.assertFalse(self.row()["nonlinear_converged"])

    def test_nonfinal_iteration_refused(self):
        item, run, s, h = self.nominal()
        h["iterations"] = 2
        _write(run, (s, h))
        item["v8_evidence"]["returned_state_sha256"] = state_digests(run)
        self.assertFalse(self.row()["nonlinear_converged"])

    def test_forged_v8_merit_refused(self):
        item, run, s, h = self.nominal()
        h["history"][-1]["global_nonlinear_v8"]["merit"] = 0.0
        _write(run, (s, h))
        item["v8_evidence"]["returned_state_sha256"] = state_digests(run)
        self.assertFalse(self.row()["nonlinear_converged"])

    def test_rebound_run_directory_refused(self):
        _, run, _, _ = self.nominal("lsc")
        self.item()["nonlinear_convergence_proven"] = True
        self.item()["run_dir"] = str(run)
        self.assertFalse(self.row()["nonlinear_converged"])

    def test_reported_false_is_not_promoted(self):
        item, _, _, _ = self.nominal()
        item["nonlinear_convergence_proven"] = False
        row = self.row()
        self.assertFalse(row["nonlinear_convergence_reported"])
        self.assertFalse(row["nonlinear_converged"])

    def test_summary_checks_report_not_verification(self):
        for item in self.campaign["results"]:
            item["nonlinear_convergence_proven"] = True
        self.campaign["all_six_nonlinear_converged"] = True
        result = audit(self.mutated())
        self.assertTrue(
            all(x["nonlinear_convergence_reported"] for x in result["methods"])
        )
        self.assertFalse(any(x["nonlinear_converged"] for x in result["methods"]))
        self.campaign["all_six_nonlinear_converged"] = False
        with self.assertRaises(ValueError):
            audit(self.mutated())

    def test_output_must_not_overwrite_returned_state(self):
        _, run, _, _ = self.nominal()
        source = self.root / "campaign.json"
        source.write_text(json.dumps(self.campaign))
        target = run / "convergence.json"
        before = target.read_bytes()
        self.assertEqual(main(["--campaign", str(source), "--output", str(target)]), 3)
        self.assertEqual(target.read_bytes(), before)

    def test_downstream_consumer_accepts_exact_new_report(self):
        self.nominal()
        result = audit(self.mutated())
        _validate_audit_4n(result)

    def test_downstream_rejects_unreported_verified_claim(self):
        result = audit(self.mutated())
        result["methods"][0]["nonlinear_converged"] = True
        with self.assertRaises(ValueError):
            _validate_audit_4n(result)

    def test_downstream_rejects_legacy_unverified_schema(self):
        result = audit(self.mutated())
        result["schema"] = "CFDX-V52-SIX-SCHUR-COMMON-4N-AUDIT/1"
        for row in result["methods"]:
            row.pop("nonlinear_convergence_reported")
        with self.assertRaises(ValueError):
            _validate_audit_4n(result)

    def test_returned_state_symlink_refused(self):
        _, run, _, _ = self.nominal()
        original = run / "execution.json"
        moved = run / "execution-copy.json"
        original.rename(moved)
        original.symlink_to(moved)
        self.assertFalse(self.row()["nonlinear_converged"])

    def test_returned_state_hardlink_reuse_not_credited_twice(self):
        _, first, _, _ = self.nominal("pcd")
        _, second, _, _ = self.nominal("lsc")
        path = second / "execution.json"
        path.unlink()
        os.link(first / "execution.json", path)
        report = audit(self.mutated())
        self.assertLessEqual(
            sum(x["nonlinear_converged"] for x in report["methods"]), 1
        )

    def test_all_six_valid_software_reports_not_physical_qualification(self):
        for item in self.campaign["results"]:
            self.nominal(item["schur"])
        self.campaign["all_six_nonlinear_converged"] = True
        report = audit(self.mutated())
        self.assertTrue(all(x["nonlinear_converged"] for x in report["methods"]))
        self.assertFalse(report["physically_qualified"])

    def test_returned_evidence_size_cap_applied_before_gate(self):
        _, run, _, _ = self.nominal()
        with (run / "execution.json").open("wb") as stream:
            stream.truncate(1024 * 1024 + 1)
        with mock.patch("audit_v52_six_schur.validate_bfs_evidence") as validator:
            self.assertFalse(self.row()["nonlinear_converged"])
            validator.assert_not_called()

    def test_returned_evidence_mutation_after_gate_demotes_claim(self):
        _, run, _, _ = self.nominal()

        def mutate_after_read(*args, **kwargs):
            result = validate_bfs_evidence(*args, **kwargs)
            self.assertTrue(result["nonlinear_v8_proven"])
            (run / "execution.json").write_text("{}")
            return result

        with mock.patch(
            "audit_v52_six_schur.validate_bfs_evidence", side_effect=mutate_after_read
        ):
            self.assertFalse(self.row()["nonlinear_converged"])

    @unittest.skipUnless(hasattr(os, "mkfifo"), "FIFO unavailable on platform")
    def test_fifo_rejected_without_blocking(self):
        fifo = self.root / "fifo"
        os.mkfifo(fifo)
        script = Path(__file__).resolve().parents[2] / "scripts"
        code = (
            "import sys; sys.path.insert(0,sys.argv[1]); "
            "from audit_v52_six_schur import _open_regular; "
            "from pathlib import Path\n"
            "try: _open_regular(Path(sys.argv[2]),'fifo')\n"
            "except ValueError: sys.exit(0)\n"
            "sys.exit(1)\n"
        )
        result = subprocess.run(
            [sys.executable, "-c", code, str(script), str(fifo)],
            timeout=10,
            check=False,
        )
        self.assertEqual(result.returncode, 0)

    def test_legacy_report_without_producer_digests_is_unverified(self):
        item, _, _, _ = self.nominal()
        item["v8_evidence"].pop("returned_state_sha256", None)
        self.assertFalse(self.row()["nonlinear_converged"])

    def test_still_valid_replaced_execution_bytes_not_credited(self):
        item, run, s, h = self.nominal()
        item["v8_evidence"]["returned_state_sha256"] = state_digests(run)
        s["elapsed_wall_seconds"] = 0.125
        _write(run, (s, h))
        # The replacement is perfectly valid by itself, but is not the file
        # originally observed by the producer.
        self.assertFalse(self.row()["nonlinear_converged"])

    def test_same_semantics_different_serialization_is_unverified(self):
        item, run, _, h = self.nominal()
        item["v8_evidence"]["returned_state_sha256"] = state_digests(run)
        (run / "convergence.json").write_text(json.dumps(h, indent=2))
        self.assertFalse(self.row()["nonlinear_converged"])

    def test_missing_or_malformed_digest_map_demotes_claim(self):
        item, run, _, _ = self.nominal()
        valid = state_digests(run)
        for malformed in (
            None,
            {},
            {"execution.json": valid["execution.json"]},
            {**valid, "extra.json": "0" * 64},
            {**valid, "convergence.json": "not a digest"},
        ):
            with self.subTest(malformed=malformed):
                item["v8_evidence"]["returned_state_sha256"] = malformed
                self.assertFalse(self.row()["nonlinear_converged"])

    def test_receipt_identity_is_bound_to_schur_case_and_pc(self):
        item, _, _, _ = self.nominal()
        original = dict(item["v8_evidence"])
        for key, wrong in (
            ("format", "other"),
            ("case_sha256", "0" * 64),
            ("requested_algorithm", "simple"),
            ("requested_schur", "lsc"),
            ("requested_preconditioner", "mgr"),
            ("execution_proven", False),
            ("nonlinear_v8_proven", False),
        ):
            with self.subTest(key=key):
                item["v8_evidence"] = {**original, key: wrong}
                self.assertFalse(self.row()["nonlinear_converged"])
        item["v8_evidence"] = original
        self.assertTrue(self.row()["nonlinear_converged"])

    def test_gate_must_validate_same_bytes_as_producer_receipt(self):
        self.nominal()

        def wrong_snapshot(*args, **kwargs):
            result = validate_bfs_evidence(*args, **kwargs)
            self.assertTrue(result["nonlinear_v8_proven"])
            result["returned_state_sha256"]["execution.json"] = "0" * 64
            return result

        with mock.patch(
            "audit_v52_six_schur.validate_bfs_evidence", side_effect=wrong_snapshot
        ):
            self.assertFalse(self.row()["nonlinear_converged"])
