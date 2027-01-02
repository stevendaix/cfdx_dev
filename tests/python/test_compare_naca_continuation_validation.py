import os
import signal
import subprocess
import tempfile
import unittest
from pathlib import Path

from scripts.compare_naca_continuation import FIELDS, analyze

HEADER = ",".join(FIELDS)
ROW = "N256,adaptive,false,10,0.1,0.1,0.01,0.3,0.02,0.2,0.3"


def write(directory, text, name="runs.csv"):
    path = Path(directory) / name
    if isinstance(text, bytes):
        path.write_bytes(text)
    else:
        path.write_text(text, encoding="utf-8")
    return path


class ValidationTest(unittest.TestCase):
    def assert_rejected(self, text):
        with tempfile.TemporaryDirectory() as directory, self.assertRaises(ValueError):
            analyze(write(directory, text))

    @unittest.skipUnless(os.name == "posix", "POSIX executable script contract")
    def test_executable_audit_cli_entrypoints(self):
        root = Path(__file__).resolve().parents[2]
        for name in (
            "audit_pressure_precision_v15.py",
            "audit_v17_pressure_wall.py",
            "compare_naca_continuation.py",
        ):
            with self.subTest(script=name):
                script = root / "scripts" / name
                self.assertTrue(
                    os.access(script, os.X_OK), "script lost executable mode"
                )
                self.assertEqual(
                    script.read_bytes().splitlines()[0], b"#!/usr/bin/env python3"
                )
                result = subprocess.run(
                    [str(script), "--help"],
                    check=False,
                    capture_output=True,
                    text=True,
                    timeout=30,
                )
                self.assertEqual(result.returncode, 0, result.stderr)
                self.assertIn("usage:", result.stdout.lower())

    def test_valid_and_crlf(self):
        with tempfile.TemporaryDirectory() as directory:
            report = analyze(write(directory, HEADER + "\r\n" + ROW + "\r\n"))
            self.assertEqual(report["results"][0]["mesh"], "N256")
            self.assertFalse(report["results"][0]["converged"])

    def test_header_must_be_exact(self):
        for header in (
            HEADER + ",extra",
            ",".join(reversed(FIELDS)),
            HEADER.replace("mesh", "mesh,mesh", 1),
            " " + HEADER,
            HEADER.replace(",", ", ", 1),
        ):
            with self.subTest(header=header):
                self.assert_rejected(header + "\n" + ROW + "\n")

    def test_row_shape_and_blank_lines(self):
        for text in (
            HEADER + "\n" + ROW + ",extra\n",
            HEADER + "\n" + ROW.rsplit(",", 1)[0] + "\n",
            HEADER + "\n\n" + ROW + "\n",
            HEADER + "\n" + ROW + "\n\n",
            HEADER + "\n",
            "",
            HEADER + "\n" + ROW.replace("adaptive", '"adaptive"') + "\n",
        ):
            with self.subTest(text=text[:40]):
                self.assert_rejected(text)

    def test_duplicate_mesh_strategy_rejected(self):
        self.assert_rejected(HEADER + "\n" + ROW + "\n" + ROW + "\n")

    def test_strategy_and_converged_strict(self):
        for row in (
            ROW.replace("adaptive", " adaptive"),
            ROW.replace("adaptive", "adaptive "),
            ROW.replace("adaptive", ""),
            ROW.replace("false", "TRUE"),
            ROW.replace("false", "True"),
            ROW.replace("false", "0"),
            ROW.replace("N256", "n256"),
        ):
            with self.subTest(row=row):
                self.assert_rejected(HEADER + "\n" + row + "\n")

    def test_numeric_tokens_strict(self):
        for token in (
            " 10",
            "+10",
            "010",
            "1_0",
            ".5",
            "5.",
            "nan",
            "inf",
            "1e999",
            "1e-999",
            "-0",
            "0x10",
            "",
            "1e",
            "--1",
        ):
            with self.subTest(token=token):
                row = ROW.replace(",10,", f",{token},", 1)
                self.assert_rejected(HEADER + "\n" + row + "\n")

    def test_negative_measurements_rejected(self):
        # wall_seconds is the first numeric column.
        self.assert_rejected(HEADER + "\n" + ROW.replace(",10,", ",-1,", 1) + "\n")
        # -0 in a nonnegative column must not slip through as 0.0.
        self.assert_rejected(HEADER + "\n" + ROW.replace(",0.01,", ",-0,", 1) + "\n")

    def test_non_utf8_and_nul_rejected(self):
        self.assert_rejected((HEADER + "\n" + ROW + "\n").encode() + b"\xff\n")
        self.assert_rejected(
            HEADER + "\n" + ROW.replace("adaptive", "ad\x00aptive") + "\n"
        )

    def test_symlink_and_fifo_rejected(self):
        with tempfile.TemporaryDirectory() as directory:
            target = write(directory, HEADER + "\n" + ROW + "\n")
            link = Path(directory) / "link.csv"
            link.symlink_to(target)
            with self.assertRaises(ValueError):
                analyze(link)
            fifo = Path(directory) / "fifo.csv"
            os.mkfifo(fifo)

            def handler(signum, frame):
                raise TimeoutError

            old = signal.signal(signal.SIGALRM, handler)
            signal.alarm(5)
            try:
                with self.assertRaises(ValueError):
                    analyze(fifo)
            finally:
                signal.alarm(0)
                signal.signal(signal.SIGALRM, old)

    def test_bad_path_types_rejected(self):
        for bad in (None, 123, b"runs.csv", ""):
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                analyze(bad)


class CliTest(unittest.TestCase):
    def run_main(self, argv):
        from scripts.compare_naca_continuation import main

        return main(argv)

    def test_cli_writes_atomically_and_refuses_overwrite_input(self):
        with tempfile.TemporaryDirectory() as directory:
            source = write(directory, HEADER + "\n" + ROW + "\n")
            out = Path(directory) / "out.json"
            self.assertEqual(self.run_main([str(source), "--out", str(out)]), 0)
            self.assertIn('"mesh": "N256"', out.read_text(encoding="utf-8"))
            before = source.read_text(encoding="utf-8")
            self.assertEqual(self.run_main([str(source), "--out", str(source)]), 2)
            self.assertEqual(source.read_text(encoding="utf-8"), before)
            hard = Path(directory) / "hard.json"
            os.link(source, hard)
            self.assertEqual(self.run_main([str(source), "--out", str(hard)]), 2)
            self.assertEqual(source.read_text(encoding="utf-8"), before)
            link = Path(directory) / "link.json"
            link.symlink_to(out)
            self.assertEqual(self.run_main([str(source), "--out", str(link)]), 2)

    def test_cli_rejects_abbreviation_and_duplicate_out(self):
        with tempfile.TemporaryDirectory() as directory:
            source = write(directory, HEADER + "\n" + ROW + "\n")
            out = Path(directory) / "out.json"
            with self.assertRaises(SystemExit) as ctx:
                self.run_main([str(source), "--ou", str(out)])
            self.assertEqual(ctx.exception.code, 2)
            with self.assertRaises(SystemExit) as ctx:
                self.run_main([str(source), "--out", str(out), "--out", str(out)])
            self.assertEqual(ctx.exception.code, 2)

    def test_cli_bad_input_is_code_2_not_traceback(self):
        with tempfile.TemporaryDirectory() as directory:
            source = write(directory, HEADER + "\n" + ROW + ",extra\n")
            out = Path(directory) / "out.json"
            self.assertEqual(self.run_main([str(source), "--out", str(out)]), 2)
            self.assertFalse(out.exists())


if __name__ == "__main__":
    unittest.main()
