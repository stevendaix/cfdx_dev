"""Fail-closed validation: forged V58 Krylov evidence must not be credited."""

import json
import os
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
import audit_v58_krylov_branches as audit
from audit_v58_krylov_branches import parse_lines

FIXTURE = (
    Path(__file__).resolve().parents[1] / "data" / "bfs152_v58_krylov_evidence.log"
)


def original():
    return FIXTURE.read_text().splitlines()


def mutate(marker, old, new, occurrence=1):
    lines = original()
    seen = 0
    for index, line in enumerate(lines):
        if line.startswith(marker) and old in line:
            seen += 1
            if seen == occurrence:
                lines[index] = line.replace(old, new, 1)
                return lines
    raise AssertionError(f"mutation target not found: {marker} {old}")


class TestV58KrylovValidation(unittest.TestCase):
    def assertRejected(self, lines):
        with self.assertRaises(ValueError):
            parse_lines(lines)

    def test_nominal_record_unchanged(self):
        record = parse_lines(original())
        self.assertEqual(record["status"], "BLOCKED_KRYLOV_NONADDITIVE")
        self.assertEqual(record["face_ids_root"], [5, 65])
        self.assertEqual(record["near_triple_tie_face_ids"], [10, 593])
        self.assertEqual(record["krylov_directions"], 6)
        self.assertAlmostEqual(record["linear_truth_final"], 0.9721417820905)

    def test_duplicate_field_last_wins(self):
        self.assertRejected(
            mutate("FPHYS_KRYLOV_BRANCH_V58 ", "committed=0", "committed=1 committed=0")
        )

    def test_junk_and_unknown_tokens(self):
        lines = original()
        lines[0] += " junk"
        self.assertRejected(lines)
        lines = original()
        lines[0] += " extra=1"
        self.assertRejected(lines)

    def test_field_order_and_missing_field(self):
        self.assertRejected(
            mutate(
                "FPHYS_KRYLOV_BRANCH_V58 ",
                "sample=0 component=0",
                "component=0 sample=0",
            )
        )
        self.assertRejected(mutate("FPHYS_KRYLOV_BRANCH_V58 ", " certifiable=0", ""))

    def test_marker_cited_in_other_text(self):
        self.assertRejected(original() + ["note FPHYS_KRYLOV_BRANCH_V58 junk"])
        self.assertRejected(original() + [" " + original()[0]])

    def test_noncanonical_numbers(self):
        for value in (
            "+4.277410800000e-03",
            "4.277410800000e-3",
            ".0042774108",
            "4_277410800000e-03",
        ):
            with self.subTest(value=value):
                self.assertRejected(
                    mutate(
                        "FPHYS_KRYLOV_FACE_V58 ",
                        "phi=4.277410800000e-03",
                        f"phi={value}",
                    )
                )
        self.assertRejected(
            mutate(
                "FPHYS_KRYLOV_BRANCH_V58 ",
                "sided=1.215535069556e-01",
                "sided=1.000000000000e-999",
            )
        )
        for sample in ("00", "+0", "0_0"):
            with self.subTest(sample=sample):
                self.assertRejected(
                    mutate(
                        "FPHYS_KRYLOV_BRANCH_V58 ",
                        "sample=0",
                        f"sample={sample}",
                    )
                )

    def test_iteration_and_sequence(self):
        self.assertRejected(
            mutate("FPHYS_KRYLOV_FACE_V58 ", "iteration=1", "iteration=2")
        )
        lines = original()
        branch = [i for i, x in enumerate(lines) if x.startswith("FPHYS_KRYLOV_BRANCH")]
        lines[branch[0]], lines[branch[1]] = lines[branch[1]], lines[branch[0]]
        self.assertRejected(lines)
        self.assertRejected(original() + [original()[0]])

    def test_branch_counts_and_certifiable(self):
        self.assertRejected(
            mutate("FPHYS_KRYLOV_BRANCH_V58 ", "certifiable=0", "certifiable=1")
        )
        self.assertRejected(
            mutate("FPHYS_KRYLOV_BRANCH_V58 ", "inert=276", "inert=300")
        )
        self.assertRejected(
            mutate("FPHYS_KRYLOV_BRANCH_V58 ", "ambiguous=278", "ambiguous=100")
        )
        self.assertRejected(
            mutate(
                "FPHYS_KRYLOV_BRANCH_V58 ",
                "sided=1.215535069556e-01",
                "sided=-1.215535069556e-01",
            )
        )

    def test_face_flags_sided_and_duplicates(self):
        self.assertRejected(mutate("FPHYS_KRYLOV_FACE_V58 ", "kink=1", "kink=0"))
        self.assertRejected(
            mutate(
                "FPHYS_KRYLOV_FACE_V58 ",
                "sided=7.583096105101e-01",
                "sided=1.000000000000e-01",
            )
        )
        self.assertRejected(
            mutate(
                "FPHYS_KRYLOV_FACE_V58 ",
                "halving=6.374001108856e-08",
                "halving=-6.374001108856e-08",
            )
        )
        lines = mutate("FPHYS_KRYLOV_FACE_V58 ", "face=137", "face=68")
        lines = [
            x.replace("face=137", "face=68")
            if x.startswith("FPHYS_LIMITER_STATE_V58 ") and "sample=1 " in x
            else x
            for x in lines
        ]
        self.assertRejected(lines)

    def test_limiter_state_coherence(self):
        self.assertRejected(
            mutate("FPHYS_LIMITER_STATE_V58 ", "up_cell=0", "up_cell=7")
        )
        self.assertRejected(
            mutate(
                "FPHYS_LIMITER_STATE_V58 ",
                "reconstructed=4.420000000000e+01",
                "reconstructed=9.990000000000e+01",
            )
        )
        self.assertRejected(mutate("FPHYS_LIMITER_STATE_V58 ", "scheme=1", "scheme=2"))
        self.assertRejected(
            mutate(
                "FPHYS_LIMITER_STATE_V58 ",
                "small_delta_fallback=0",
                "small_delta_fallback=1",
            )
        )
        self.assertRejected(
            mutate(
                "FPHYS_LIMITER_STATE_V58 ",
                "lower=4.420000000000e+01",
                "lower=1.000000000000e+01",
            )
        )

    def test_gap_evidence_coherence(self):
        self.assertRejected(
            mutate(
                "FPHYS_KRYLOV_FACE_GAP_V58 ",
                "central=-8.782157584486e-03",
                "central=0.000000000000e+00",
            )
        )
        self.assertRejected(
            mutate(
                "FPHYS_KRYLOV_FACE_GAP_V58 ",
                "absolute_gap=8.650234842295e-04",
                "absolute_gap=0.000000000000e+00",
            )
        )
        # Dropping one gap pair of a non-root sample.
        lines = original()
        drop = [
            i
            for i, x in enumerate(lines)
            if "sample=2 " in x
            and x.startswith(("FPHYS_KRYLOV_FACE_GAP_V58 ", "FPHYS_GAP_STATE_V58 "))
        ][:2]
        self.assertRejected([x for i, x in enumerate(lines) if i not in drop])
        # Duplicate gap face within one (non-root) sample.
        lines = original()
        gap2 = [
            i
            for i, x in enumerate(lines)
            if "sample=2 " in x
            and x.startswith(("FPHYS_KRYLOV_FACE_GAP_V58 ", "FPHYS_GAP_STATE_V58 "))
        ]
        lines[gap2[2]] = lines[gap2[2]].replace("face=5", "face=10")
        lines[gap2[3]] = lines[gap2[3]].replace("face=5", "face=10")
        self.assertRejected(lines)

    def test_root_gap_order(self):
        lines = original()
        lines[5:9] = lines[7:9] + lines[5:7]
        self.assertRejected(lines)

    def test_truth_coherence(self):
        self.assertRejected(
            mutate("FPHYS_KRYLOV_TRUTH_V57 ", "qualified=0", "qualified=1")
        )
        self.assertRejected(
            mutate(
                "FPHYS_KRYLOV_TRUTH_V57 ",
                "consistency_limit=1.000000000000e-06",
                "consistency_limit=1.000000000000e-03",
            )
        )
        lines = original()
        truth = [i for i, x in enumerate(lines) if x.startswith("FPHYS_KRYLOV_TRUTH")]
        lines[truth[0]], lines[truth[1]] = lines[truth[1]], lines[truth[0]]
        self.assertRejected(lines)
        # Negative nonadditivity on direction 1.
        lines = original()
        first = next(
            i for i, x in enumerate(lines) if x.startswith("FPHYS_KRYLOV_TRUTH")
        )
        token = next(
            t for t in lines[first].split(" ") if t.startswith("nonadditivity=")
        )
        lines[first] = lines[first].replace(
            token, "nonadditivity=-" + token.split("=", 1)[1]
        )
        self.assertRejected(lines)
        # Forged Arnoldi gap on direction 6.
        lines = original()
        last = [i for i, x in enumerate(lines) if x.startswith("FPHYS_KRYLOV_TRUTH")][
            -1
        ]
        lines[last] = lines[last].replace(
            "gap=1.780230045045e-06", "gap=9.000000000000e-06"
        )
        self.assertRejected(lines)

    def test_jfnk_summary_coherence(self):
        cases = (
            (
                "v57_max_nonadditivity=1.188842162160e-04",
                "v57_max_nonadditivity=1.000000000000e-09",
            ),
            (
                "v57_max_arnoldi_gap=1.780230045045e-06",
                "v57_max_arnoldi_gap=1.000000000000e-09",
            ),
            ("v57_true_krylov_checks=6", "v57_true_krylov_checks=5"),
            (
                "arnoldi_relative=9.721400018605e-01",
                "arnoldi_relative=1.000000000000e-02",
            ),
            ("frozen_prestep=1", "frozen_prestep=0"),
            ("central_jv=1", "central_jv=0"),
            ("v57_hybrid_consistent=0", "v57_hybrid_consistent=1"),
            ("v57_krylov_consistent=0", "v57_krylov_consistent=1"),
            (
                "reason=V57 active-set convection differs from freshly reassembled FV derivative",
                "reason=invented",
            ),
            (" qualified=0 reason=", " qualified=1 qualified=0 reason="),
        )
        for old, new in cases:
            with self.subTest(old=old):
                self.assertRejected(mutate("FPHYS_JFNK_V52 ", old, new))

    def test_input_types(self):
        for bad in (None, b"lines", [123], "FPHYS_KRYLOV_BRANCH_V58 x"):
            with (
                self.subTest(bad=type(bad).__name__),
                self.assertRaises((TypeError, ValueError)),
            ):
                parse_lines(bad)

    def test_main_nominal_and_output_protection(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            log = root / "evidence.log"
            log.write_text(FIXTURE.read_text())
            output = root / "report.json"
            self.assertEqual(audit.main(["--log", str(log), "--json", str(output)]), 0)
            self.assertEqual(
                json.loads(output.read_text())["status"], "BLOCKED_KRYLOV_NONADDITIVE"
            )
            before = log.read_text()
            self.assertNotEqual(audit.main(["--log", str(log), "--json", str(log)]), 0)
            self.assertEqual(log.read_text(), before)
            link = root / "link.log"
            os.symlink(log, link)
            self.assertNotEqual(audit.main(["--log", str(link)]), 0)
            out_link = root / "out.json"
            os.symlink(output, out_link)
            self.assertNotEqual(
                audit.main(["--log", str(log), "--json", str(out_link)]), 0
            )
            self.assertNotEqual(audit.main(["--log", str(root / "absent.log")]), 0)


if __name__ == "__main__":
    unittest.main()
