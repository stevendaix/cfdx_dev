import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SCRIPT = ROOT / "scripts" / "check_cpp_test_execution.py"

HARNESS = '#include "common/test_harness.h"\nusing namespace cfdx::testing;\n'
LAMBDA_CASE = 'int main() { run_case("example", [] { fail(); }); return 0; }\n'
LAMBDA_RUN = LAMBDA_CASE.replace("return 0", "return run_all()")


class CheckCppTestExecutionTest(unittest.TestCase):
    def run_guard(self, root, *extra, timeout=10):
        return subprocess.run(
            [sys.executable, str(SCRIPT), "--root", str(root), *extra],
            capture_output=True,
            text=True,
            timeout=timeout,
            check=False,
        )

    def make_root(self, directory, files):
        root = Path(directory)
        for name, content in files.items():
            path = root / "tests" / name
            path.parent.mkdir(parents=True, exist_ok=True)
            if isinstance(content, bytes):
                path.write_bytes(content)
            else:
                path.write_text(content, encoding="utf-8")
        return root

    def check(self, files, *extra):
        with tempfile.TemporaryDirectory() as directory:
            return self.run_guard(self.make_root(directory, files), *extra)

    def assert_clean_error(self, result):
        self.assertEqual(result.returncode, 2, result.stdout + result.stderr)
        self.assertNotIn("Traceback", result.stderr)

    # Producer forms that must keep working.
    def test_valid_lambda_and_self_test(self):
        result = self.check({"a.cpp": HARNESS + LAMBDA_RUN}, "--self-test")
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("1 files, 1 registered cases, 0 missing", result.stdout)

    def test_valid_identifier_callable_and_qualified_run_all(self):
        source = HARNESS + (
            "void check_it() {}\n"
            'int main() { run_case("example", check_it); '
            "return cfdx::testing::run_all(); }\n"
        )
        result = self.check({"a.cpp": source})
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("1 registered cases", result.stdout)

    def test_valid_computed_name_and_capture(self):
        source = HARNESS + (
            "int main() { int skew = 1; "
            'run_case("phase_" + std::to_string(skew), [skew] { fail(); }); '
            "return run_all(); }\n"
        )
        result = self.check({"a.cpp": source})
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("1 registered cases", result.stdout)

    def test_local_helpers_are_not_registrations(self):
        source = HARNESS + (
            "struct Row { int value; };\n"
            "Row run_case(const char* name, int a, int b) { return {a + b}; }\n"
            "double scale(int n) { return n; }\n"
            'int main() { run_case("bench", 1, 2); scale(16); '
            'run_case("example", [] { fail(); }); return run_all(); }\n'
        )
        result = self.check({"a.cpp": source})
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("1 registered cases", result.stdout)

    def test_comments_strings_and_raw_strings_are_ignored(self):
        source = HARNESS + (
            '// run_case("ignored", [] {});\n'
            'const char* x = R"tag(run_case("ignored", [] {});)tag";\n' + LAMBDA_RUN
        )
        result = self.check({"a.cpp": source})
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("1 registered cases", result.stdout)

    def test_digit_separator_and_unicode_identifier(self):
        source = HARNESS + (
            "int main() { int café = 1'000; (void)café; "
            'run_case("example", [] { fail(); }); return run_all(); }\n'
        )
        result = self.check({"a.cpp": source})
        self.assertEqual(result.returncode, 0, result.stderr)

    def test_bom_and_crlf(self):
        source = (HARNESS + LAMBDA_RUN).replace("\n", "\r\n")
        result = self.check({"a.cpp": b"\xef\xbb\xbf" + source.encode()})
        self.assertEqual(result.returncode, 0, result.stderr)

    # Registrations the guard used to miss entirely (vacuous pass).
    def test_missing_run_all_lambda(self):
        result = self.check({"a.cpp": HARNESS + LAMBDA_CASE})
        self.assertEqual(result.returncode, 1, result.stdout)
        self.assertIn("FAIL: tests/a.cpp: 1 deferred case(s)", result.stdout)

    def test_missing_run_all_identifier_callable(self):
        source = HARNESS + (
            'void check_it() {}\nint main() { run_case("example", check_it); }\n'
        )
        result = self.check({"a.cpp": source})
        self.assertEqual(result.returncode, 1, result.stdout)
        self.assertIn("1 registered cases, 1 missing", result.stdout)

    def test_missing_run_all_computed_and_concatenated_names(self):
        for name in ('"phase_" + suffix', '"phase_" "one"'):
            with self.subTest(name=name):
                source = HARNESS + (
                    f"int main() {{ run_case({name}, [] {{ fail(); }}); }}\n"
                )
                result = self.check({"a.cpp": source})
                self.assertEqual(result.returncode, 1, result.stdout)

    def test_missing_run_all_angle_include(self):
        source = "#include <common/test_harness.h>\n" + LAMBDA_CASE
        result = self.check({"a.cpp": source})
        self.assertEqual(result.returncode, 1, result.stdout)

    # run_all mentions that do not execute anything.
    def test_member_run_all_does_not_execute(self):
        source = HARNESS + (
            'int main() { run_case("example", [] { fail(); }); '
            "return other.run_all(); }\n"
        )
        result = self.check({"a.cpp": source})
        self.assertEqual(result.returncode, 1, result.stdout)

    def test_macro_defined_run_all_does_not_execute(self):
        source = HARNESS + "#define RUN_EVERYTHING run_all()\n" + LAMBDA_CASE
        result = self.check({"a.cpp": source})
        self.assertEqual(result.returncode, 1, result.stdout)

    def test_disabled_run_all_does_not_execute(self):
        source = (
            HARNESS
            + LAMBDA_CASE
            + "#if 0\nint unused() { return run_all(); }\n#endif\n"
        )
        result = self.check({"a.cpp": source})
        self.assertEqual(result.returncode, 1, result.stdout)

    def test_declared_run_all_does_not_execute(self):
        source = HARNESS + "int run_all();\n" + LAMBDA_CASE
        result = self.check({"a.cpp": source})
        self.assertEqual(result.returncode, 1, result.stdout)

    def test_line_spliced_comment_hides_run_all(self):
        source = HARNESS + LAMBDA_CASE + "// not executed \\\nrun_all()\n"
        result = self.check({"a.cpp": source})
        self.assertEqual(result.returncode, 1, result.stdout)

    def test_run_all_in_string_does_not_execute(self):
        source = HARNESS + LAMBDA_CASE + 'const char* x = "run_all()";\n'
        result = self.check({"a.cpp": source})
        self.assertEqual(result.returncode, 1, result.stdout)

    # Malformed sources are clean errors, never a vacuous pass or traceback.
    def test_unterminated_constructs_are_errors(self):
        for tail in (
            'const char* x = "unterminated;\n',
            "/* unterminated\n",
            'const char* x = R"tag(unterminated;\n',
            "#if 0\nint unused() {}\n",
        ):
            with self.subTest(tail=tail):
                result = self.check({"a.cpp": HARNESS + LAMBDA_RUN + tail})
                self.assert_clean_error(result)

    def test_invalid_utf8_and_nul_are_errors(self):
        for content in (b"\xff\xfe invalid\n", HARNESS.encode() + b"\x00\n"):
            with self.subTest(content=content[:8]):
                result = self.check({"a.cpp": content})
                self.assert_clean_error(result)

    # A guard that scans nothing must not pass.
    def test_missing_or_empty_scan_is_error(self):
        with tempfile.TemporaryDirectory() as directory:
            self.assert_clean_error(self.run_guard(Path(directory) / "absent"))
            self.assert_clean_error(self.run_guard(Path(directory)))
            root = self.make_root(directory, {"readme.txt": "not cpp\n"})
            self.assert_clean_error(self.run_guard(root))
            root = self.make_root(directory, {"a.cpp": "int main() { return 0; }\n"})
            self.assert_clean_error(self.run_guard(root))

    def test_root_file_is_error(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "root.cpp"
            path.write_text(HARNESS + LAMBDA_RUN, encoding="utf-8")
            self.assert_clean_error(self.run_guard(path))

    # Filesystem aliases and special files are rejected, never followed/hung on.
    def test_symlinked_cpp_is_error(self):
        with tempfile.TemporaryDirectory() as directory:
            root = self.make_root(directory, {"real.txt": HARNESS + LAMBDA_RUN})
            os.symlink(root / "tests" / "real.txt", root / "tests" / "a.cpp")
            self.assert_clean_error(self.run_guard(root))

    def test_symlinked_tests_directory_is_error(self):
        with tempfile.TemporaryDirectory() as directory:
            base = Path(directory)
            (base / "elsewhere").mkdir()
            (base / "elsewhere" / "a.cpp").write_text(
                HARNESS + LAMBDA_RUN, encoding="utf-8"
            )
            (base / "root").mkdir()
            os.symlink(base / "elsewhere", base / "root" / "tests")
            self.assert_clean_error(self.run_guard(base / "root"))

    def test_directory_named_cpp_is_error(self):
        with tempfile.TemporaryDirectory() as directory:
            root = self.make_root(directory, {"a.cpp": HARNESS + LAMBDA_RUN})
            (root / "tests" / "b.cpp").mkdir()
            self.assert_clean_error(self.run_guard(root))

    def test_fifo_named_cpp_is_error_without_hanging(self):
        with tempfile.TemporaryDirectory() as directory:
            root = self.make_root(directory, {"a.cpp": HARNESS + LAMBDA_RUN})
            os.mkfifo(root / "tests" / "b.cpp")
            self.assert_clean_error(self.run_guard(root, timeout=5))

    def test_hardlinked_duplicate_cpp_is_error(self):
        with tempfile.TemporaryDirectory() as directory:
            root = self.make_root(directory, {"a.cpp": HARNESS + LAMBDA_RUN})
            os.link(root / "tests" / "a.cpp", root / "tests" / "b.cpp")
            self.assert_clean_error(self.run_guard(root))

    def test_oversized_cpp_is_error(self):
        with tempfile.TemporaryDirectory() as directory:
            root = self.make_root(directory, {"a.cpp": HARNESS + LAMBDA_RUN})
            (root / "tests" / "big.cpp").write_bytes(b"//" + b"x" * (4 * 1024 * 1024))
            self.assert_clean_error(self.run_guard(root))

    # Strict CLI: no abbreviations, no duplicates.
    def test_cli_rejects_abbreviation_and_duplicates(self):
        with tempfile.TemporaryDirectory() as directory:
            root = self.make_root(directory, {"a.cpp": HARNESS + LAMBDA_RUN})
            for argv in (
                ["--ro", str(root)],
                ["--root", str(root), "--root", str(root)],
                ["--root", str(root), "--self-test", "--self-test"],
                ["--root", str(root), "--unknown"],
            ):
                with self.subTest(argv=argv):
                    result = subprocess.run(
                        [sys.executable, str(SCRIPT), *argv],
                        capture_output=True,
                        text=True,
                        timeout=10,
                        check=False,
                    )
                    self.assert_clean_error(result)

    def test_help_and_no_shebang(self):
        result = subprocess.run(
            [sys.executable, str(SCRIPT), "--help"],
            capture_output=True,
            text=True,
            timeout=10,
            check=False,
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("--root", result.stdout)
        self.assertFalse(SCRIPT.read_bytes().startswith(b"#!"))


if __name__ == "__main__":
    unittest.main()
