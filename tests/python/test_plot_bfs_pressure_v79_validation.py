import json
import tempfile
import unittest
from pathlib import Path

from scripts.plot_bfs_pressure_v79 import extract_native_oracle, main, run


def sci(value):
    return f"{value:.16e}"


def line(csr=1e-13, face=3e-10, tol=1e-11, it=1, corr=0, double=3e-10):
    return (
        f"PRESSURE_SPLIT_ORACLE_V79 iter={it} corrector={corr} "
        f"csr_relative={sci(csr)} double_only_relative={sci(double)} "
        f"physical_face_relative={sci(face)} "
        f"csr_closed={int(csr <= tol)} "
        f"physical_face_closed={int(face <= tol)} "
        f"requested_tolerance={sci(tol)} "
        "production_commit_authorized=0 read_only=1\n"
    )


BEFORE = line()
AFTER = line(csr=3e-10, face=8e-14)


class ExtractValidation(unittest.TestCase):
    def extract(self, text):
        with tempfile.TemporaryDirectory() as t:
            p = Path(t) / "a.log"
            if isinstance(text, bytes):
                p.write_bytes(text)
            else:
                p.write_text(text)
            return extract_native_oracle(p)

    def test_producer_form_with_surrounding_log_lines(self):
        rows = self.extract("solver banner\n\n" + BEFORE + "done\n")
        self.assertEqual(rows[0]["iter"], 1)
        self.assertEqual(rows[0]["corrector"], 0)
        self.assertTrue(rows[0]["csr_closed"])

    def test_rejects_nonproducer_or_incoherent_lines(self):
        cases = {
            "bool_yes": BEFORE.replace("csr_closed=1", "csr_closed=yes"),
            "bool_two": BEFORE.replace("csr_closed=1", "csr_closed=2"),
            "commit_yes": BEFORE.replace(
                "production_commit_authorized=0", "production_commit_authorized=yes"
            ),
            "commit_two": BEFORE.replace(
                "production_commit_authorized=0", "production_commit_authorized=2"
            ),
            "read_only_true": BEFORE.replace("read_only=1", "read_only=true"),
            "duplicate_override": BEFORE.replace(
                "production_commit_authorized=0",
                "production_commit_authorized=1 production_commit_authorized=0",
            ),
            "duplicate_residual": BEFORE.replace(
                "csr_relative=", "csr_relative=9.0000000000000000e-01 csr_relative="
            ),
            "extra_field": BEFORE.replace("read_only=1", "read_only=1 extra=1"),
            "prefix_junk": "note " + BEFORE,
            "suffix_junk": BEFORE.replace("read_only=1\n", "read_only=1 junk\n"),
            "reordered": BEFORE.replace(
                "csr_closed=1 physical_face_closed=0",
                "physical_face_closed=0 csr_closed=1",
            ),
            "missing_corrector": BEFORE.replace(" corrector=0", ""),
            "iter_zero": line(it=0),
            "iter_leading_zero": BEFORE.replace("iter=1", "iter=01"),
            "iter_plus": BEFORE.replace("iter=1", "iter=+1"),
            "corrector_negative": BEFORE.replace("corrector=0", "corrector=-1"),
            "float_shorthand": BEFORE.replace(sci(1e-13), "1e-13"),
            "float_plus": BEFORE.replace(sci(1e-13), "+" + sci(1e-13)),
            "float_underscore": BEFORE.replace(sci(1e-13), "1_0.0000000000000000e-14"),
            "float_inf": BEFORE.replace(sci(1e-13), "inf"),
            "float_nan": BEFORE.replace(sci(1e-13), "nan"),
            "float_underflow": BEFORE.replace(sci(1e-13), "1.0000000000000000e-999"),
            "float_overflow": BEFORE.replace(sci(1e-13), "9.9999999999999999e+308"),
            "negative_residual": BEFORE.replace(sci(1e-13), "-" + sci(1e-13)),
            "zero_residual": line(csr=0.0),
            "zero_face": line(face=0.0),
            "zero_tolerance": BEFORE.replace(sci(1e-11), sci(0.0)),
            "negative_tolerance": BEFORE.replace(sci(1e-11), "-" + sci(1e-11)),
            "crlf": BEFORE.replace("\n", "\r\n"),
            "no_final_newline": BEFORE.rstrip("\n"),
            "duplicate_iteration": BEFORE + BEFORE,
            "marker_only": "PRESSURE_SPLIT_ORACLE_V79 iter=1\n",
        }
        for name, text in cases.items():
            with self.subTest(name=name), self.assertRaises(ValueError):
                self.extract(text)

    def test_rejects_non_utf8_and_nul(self):
        for payload in (BEFORE.encode()[:-2] + b"\xff\n", BEFORE.encode() + b"\x00\n"):
            with self.assertRaises(ValueError):
                self.extract(payload)

    def test_rejects_bad_paths(self):
        with tempfile.TemporaryDirectory() as t:
            p = Path(t)
            target = p / "a.log"
            target.write_text(BEFORE)
            link = p / "link.log"
            link.symlink_to(target)
            for bad in (link, p, p / "missing.log", None, 3, b"a.log"):
                with self.subTest(bad=repr(bad)), self.assertRaises(ValueError):
                    extract_native_oracle(bad)


class RunValidation(unittest.TestCase):
    def run_pair(self, before=BEFORE, after=AFTER, out_name="out"):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        p = Path(tmp.name)
        (p / "a.log").write_text(before)
        (p / "b.log").write_text(after)
        return p, run(p / "a.log", p / "b.log", p / out_name)

    def test_valid_nondefault_tolerance(self):
        _p, data = self.run_pair(
            line(csr=1e-10, face=3e-8, tol=1e-9),
            line(csr=3e-8, face=8e-11, tol=1e-9),
        )
        self.assertEqual(data["first_csr_oracle"]["requested_tolerance"], 1e-9)
        json.dumps(data, allow_nan=False)

    def test_rejects_incoherent_pair_without_output(self):
        cases = {
            "iter_mismatch": (BEFORE, line(csr=3e-10, face=8e-14, it=2)),
            "corrector_mismatch": (BEFORE, line(csr=3e-10, face=8e-14, corr=1)),
            "not_first_corrector": (
                line(it=2),
                line(csr=3e-10, face=8e-14, it=2),
            ),
            "tolerance_mismatch": (BEFORE, line(csr=3e-10, face=8e-14, tol=1e-10)),
            "overflow_factor": (
                line(face=1e308),
                line(csr=3e-10, face=1e-320),
            ),
        }
        for name, (before, after) in cases.items():
            with self.subTest(name=name), tempfile.TemporaryDirectory() as t:
                p = Path(t)
                (p / "a.log").write_text(before)
                (p / "b.log").write_text(after)
                with self.assertRaises(ValueError):
                    run(p / "a.log", p / "b.log", p / "out")
                self.assertFalse((p / "out").exists())

    def test_rejects_unsafe_outputs(self):
        with tempfile.TemporaryDirectory() as t:
            p = Path(t)
            (p / "a.log").write_text(BEFORE)
            (p / "b.log").write_text(AFTER)
            victim = p / "victim"
            victim.write_text("keep\n")
            out = p / "out"
            out.mkdir()
            (out / "native_pressure_oracle_comparison_v79.json").symlink_to(victim)
            with self.assertRaises(ValueError):
                run(p / "a.log", p / "b.log", out)
            self.assertEqual(victim.read_text(), "keep\n")
            self.assertEqual(
                sorted(x.name for x in out.iterdir()),
                ["native_pressure_oracle_comparison_v79.json"],
            )

            real_out = p / "real"
            real_out.mkdir()
            link_out = p / "link_out"
            link_out.symlink_to(real_out, target_is_directory=True)
            with self.assertRaises(ValueError):
                run(p / "a.log", p / "b.log", link_out)
            self.assertEqual(list(real_out.iterdir()), [])

            file_out = p / "file_out"
            file_out.write_text("x\n")
            with self.assertRaises(ValueError):
                run(p / "a.log", p / "b.log", file_out)

            # An input log carrying an output name must not be overwritten.
            named = p / "named"
            named.mkdir()
            (named / "native_pressure_oracle_comparison_v79.json").write_text(BEFORE)
            (p / "b2.log").write_text(AFTER)
            with self.assertRaises(ValueError):
                run(
                    named / "native_pressure_oracle_comparison_v79.json",
                    p / "b2.log",
                    named,
                )
            self.assertEqual(
                (named / "native_pressure_oracle_comparison_v79.json").read_text(),
                BEFORE,
            )

    def test_cli_codes(self):
        with tempfile.TemporaryDirectory() as t:
            p = Path(t)
            (p / "a.log").write_text(BEFORE)
            (p / "b.log").write_text(AFTER)
            good = [
                "--csr-log",
                str(p / "a.log"),
                "--face-log",
                str(p / "b.log"),
                "--output-dir",
                str(p / "out"),
            ]
            self.assertEqual(main(good), 0)
            self.assertEqual(main(good + ["--csr-log", str(p / "a.log")]), 2)
            self.assertEqual(main(["--csr", str(p / "a.log")]), 2)
            bad = list(good)
            bad[1] = str(p / "missing.log")
            bad[5] = str(p / "out2")
            self.assertEqual(main(bad), 2)
            self.assertFalse((p / "out2").exists())


if __name__ == "__main__":
    unittest.main()
