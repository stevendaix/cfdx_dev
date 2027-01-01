"""Fail-closed tests for scripts/ci/setup_qualification_labels.sh.

The script talks to GitHub through ``gh``; every run here uses PATH mocks
for ``gh`` and for the ``qualification.py labels --tsv`` producer in a
temporary tree, so nothing ever reaches the real repository.
"""

from __future__ import annotations

import importlib.util
import json
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SCRIPT = ROOT / "scripts/ci/setup_qualification_labels.sh"
SPEC = importlib.util.spec_from_file_location(
    "qualification", ROOT / "scripts/ci/qualification.py"
)
assert SPEC and SPEC.loader
Q = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(Q)

VALID_TSV = (
    b"qualification:smoke\tSmoke description\nqualification:naca\tNACA description\n"
)
CORE_TOOLS = ("dirname", "grep", "mktemp", "readlink", "rm", "wc")

GH_MOCK = """import json, os, sys
with open(os.environ["MOCK_LOG"], "a", encoding="utf-8") as log:
    log.write(json.dumps({"kind": "gh", "argv": sys.argv[1:],
                          "cwd": os.getcwd(),
                          "gh_repo": os.environ.get("GH_REPO")}) + "\\n")
args = sys.argv[1:]
if args[:2] == ["auth", "status"]:
    sys.exit(int(os.environ.get("MOCK_AUTH_EXIT", "0")))
if args[:2] == ["label", "list"]:
    code = int(os.environ.get("MOCK_LIST_EXIT", "0"))
    if code:
        print("mock list failed", file=sys.stderr)
        sys.exit(code)
    path = os.environ.get("MOCK_EXISTING_FILE")
    if path:
        sys.stdout.buffer.write(open(path, "rb").read())
    sys.exit(0)
if args[:2] == ["label", "create"]:
    fail = os.environ.get("MOCK_CREATE_FAIL_SUBSTR", "")
    if fail and any(fail in arg for arg in args):
        print("mock create failed", file=sys.stderr)
        sys.exit(1)
    sys.exit(0)
print("unexpected gh call", file=sys.stderr)
sys.exit(9)
"""

PYTHON_MOCK = """import json, os, sys
args = sys.argv[1:]
if args and args[0].endswith("qualification.py"):
    with open(os.environ["MOCK_LOG"], "a", encoding="utf-8") as log:
        log.write(json.dumps({"kind": "producer", "argv": args}) + "\\n")
    path = os.environ.get("MOCK_TSV_FILE")
    if path:
        sys.stdout.buffer.write(open(path, "rb").read())
        sys.stdout.buffer.flush()
    sys.exit(int(os.environ.get("MOCK_PRODUCER_EXIT", "0")))
os.execv(sys.executable, [sys.executable, *args])
"""


class SetupLabelsTests(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp(prefix="cfdx-labels-test-"))
        self.addCleanup(shutil.rmtree, self.tmp, ignore_errors=True)
        self.root = self.tmp / "repo"
        ci = self.root / "scripts/ci"
        ci.mkdir(parents=True)
        self.script = ci / "setup_qualification_labels.sh"
        shutil.copyfile(SCRIPT, self.script)
        (ci / "qualification.py").write_text("# stub; producer is mocked\n")
        self.other = self.tmp / "other"
        self.other.mkdir()
        self.tmpdir = self.tmp / "tmpdir"
        self.tmpdir.mkdir()
        self.log = self.tmp / "mock.log"
        self.tsv_file = self.tmp / "labels.tsv"
        self.existing_file = self.tmp / "existing.txt"
        self.bin = self.tmp / "bin"
        self.bin.mkdir()
        self._mock(self.bin / "gh", GH_MOCK)
        self._mock(self.bin / "python3", PYTHON_MOCK)

    def _mock(self, path, body):
        path.write_text(f"#!{sys.executable}\n{body}", encoding="utf-8")
        path.chmod(0o755)

    def _restricted_bin(self, *, gh=True, python3=True):
        restricted = self.tmp / f"restricted-{gh}-{python3}"
        restricted.mkdir(exist_ok=True)
        for tool in CORE_TOOLS:
            target = shutil.which(tool)
            if target and not (restricted / tool).exists():
                (restricted / tool).symlink_to(target)
        if gh:
            shutil.copyfile(self.bin / "gh", restricted / "gh")
            (restricted / "gh").chmod(0o755)
        if python3:
            shutil.copyfile(self.bin / "python3", restricted / "python3")
            (restricted / "python3").chmod(0o755)
        return restricted

    def run_script(
        self,
        *,
        tsv=VALID_TSV,
        existing=b"",
        cwd=None,
        args=(),
        env_extra=None,
        path=None,
        script=None,
    ):
        self.tsv_file.write_bytes(tsv)
        self.existing_file.write_bytes(existing)
        self.log.write_text("", encoding="utf-8")
        env = {
            "PATH": path or f"{self.bin}:/usr/bin:/bin",
            "HOME": str(self.tmp),
            "TMPDIR": str(self.tmpdir),
            "LANG": "C.UTF-8",
            "MOCK_LOG": str(self.log),
            "MOCK_TSV_FILE": str(self.tsv_file),
            "MOCK_EXISTING_FILE": str(self.existing_file),
        }
        env.update(env_extra or {})
        result = subprocess.run(
            [shutil.which("bash") or "bash", str(script or self.script), *args],
            cwd=cwd or self.root,
            env=env,
            capture_output=True,
            text=True,
            timeout=10,
            check=False,
        )
        calls = [
            json.loads(line)
            for line in self.log.read_text(encoding="utf-8").splitlines()
            if line.strip()
        ]
        return result, calls

    @staticmethod
    def creates(calls):
        return [
            c["argv"]
            for c in calls
            if c["kind"] == "gh" and c["argv"][:2] == ["label", "create"]
        ]

    @staticmethod
    def gh_calls(calls):
        return [c for c in calls if c["kind"] == "gh"]

    def test_nominal_creates_missing_and_keeps_existing(self):
        result, calls = self.run_script(existing=b"help wanted\nqualification:smoke\n")
        self.assertEqual(result.returncode, 0, result.stderr)
        creates = self.creates(calls)
        self.assertEqual(len(creates), 1)
        self.assertIn("qualification:naca", creates[0])
        self.assertTrue(any("1D76DB" in arg for arg in creates[0]), creates[0])
        self.assertTrue(
            any("NACA description" in arg for arg in creates[0]), creates[0]
        )
        self.assertIn("Already exists: qualification:smoke", result.stdout)
        self.assertIn("Created: qualification:naca", result.stdout)

    def test_wrong_cwd_and_gh_repo_do_not_redirect(self):
        result, calls = self.run_script(
            cwd=self.other, env_extra={"GH_REPO": "someone/elsewhere"}
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(len(self.creates(calls)), 2)
        for call in self.gh_calls(calls):
            if call["argv"][:1] == ["label"]:
                self.assertEqual(Path(call["cwd"]), self.root)
                self.assertIsNone(call["gh_repo"])

    def test_symlink_invocation_resolves_root(self):
        link = self.other / "setup_labels_link.sh"
        link.symlink_to(self.script)
        result, calls = self.run_script(cwd=self.other, script=link)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(len(self.creates(calls)), 2)
        for call in self.gh_calls(calls):
            if call["argv"][:1] == ["label"]:
                self.assertEqual(Path(call["cwd"]), self.root)

    def test_extra_argument_rejected_without_gh_calls(self):
        result, calls = self.run_script(args=("--dry-run",))
        self.assertNotEqual(result.returncode, 0)
        self.assertEqual(self.gh_calls(calls), [])
        self.assertEqual(self.creates(calls), [])

    def test_producer_failure_is_not_swallowed(self):
        result, calls = self.run_script(
            tsv=b"qualification:smoke\tSmoke description\n",
            env_extra={"MOCK_PRODUCER_EXIT": "3"},
        )
        self.assertNotEqual(result.returncode, 0)
        self.assertEqual(self.creates(calls), [])

    def test_producer_empty_output_rejected(self):
        result, calls = self.run_script(tsv=b"")
        self.assertNotEqual(result.returncode, 0)
        self.assertEqual(self.creates(calls), [])

    def test_malformed_tsv_rejected_before_any_create(self):
        valid = b"qualification:smoke\tSmoke description\n"
        cases = {
            "blank line": valid + b"\nqualification:naca\tNACA\n",
            "no tab": valid + b"qualification:naca NACA\n",
            "empty description": valid + b"qualification:naca\t\n",
            "blank description": valid + b"qualification:naca\t   \n",
            "extra tab": valid + b"qualification:naca\tNACA\textra\n",
            "duplicate label": valid + valid,
            "foreign label": valid + b"bug\tBug\n",
            "uppercase id": valid + b"qualification:NACA\tNACA\n",
            "label with space": valid + b"qualification:na ca\tNACA\n",
            "label too long": valid + b"qualification:" + b"a" * 40 + b"\tLong\n",
            "description 101 chars": valid
            + b"qualification:naca\t"
            + b"x" * 101
            + b"\n",
            "description 101 accented chars": valid
            + b"qualification:naca\t"
            + ("é" * 101).encode()
            + b"\n",
            "control character": valid + b"qualification:naca\tNA\x01CA\n",
            "crlf": valid + b"qualification:naca\tNACA\r\n",
            "leading space": valid + b"qualification:naca\t NACA\n",
            "trailing space": valid + b"qualification:naca\tNACA \n",
            "invalid utf-8": valid + b"qualification:naca\tNA\xffCA\n",
            "nul byte": valid + b"qualification:naca\tNA\x00CA\n",
            "too many rows": b"".join(
                f"qualification:p{i}\tProfile {i}\n".encode() for i in range(1025)
            ),
        }
        for name, tsv in cases.items():
            with self.subTest(case=name):
                result, calls = self.run_script(tsv=tsv)
                self.assertNotEqual(result.returncode, 0, name)
                self.assertEqual(self.creates(calls), [], name)

    def test_last_line_without_newline_is_created(self):
        result, calls = self.run_script(
            tsv=b"qualification:smoke\tSmoke\nqualification:naca\tNACA"
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(len(self.creates(calls)), 2)

    def test_accented_description_of_100_chars_accepted(self):
        tsv = b"qualification:smoke\t" + ("é" * 100).encode() + b"\n"
        result, calls = self.run_script(tsv=tsv)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(len(self.creates(calls)), 1)

    def test_existing_case_variant_counts_as_existing(self):
        result, calls = self.run_script(existing=b"Qualification:Smoke\n")
        self.assertEqual(result.returncode, 0, result.stderr)
        creates = self.creates(calls)
        self.assertEqual(len(creates), 1)
        self.assertIn("qualification:naca", creates[0])

    def test_existing_list_at_limit_rejected_before_create(self):
        existing = b"".join(f"label-{i}\n".encode() for i in range(1000))
        result, calls = self.run_script(existing=existing)
        self.assertNotEqual(result.returncode, 0)
        self.assertEqual(self.creates(calls), [])

    def test_malformed_existing_list_rejected_before_create(self):
        cases = {
            "blank line": b"bug\n\n",
            "control character": b"bu\x01g\n",
            "invalid utf-8": b"bu\xffg\n",
            "nul byte": b"bu\x00g\n",
            "crlf": b"bug\r\n",
        }
        for name, existing in cases.items():
            with self.subTest(case=name):
                result, calls = self.run_script(existing=existing)
                self.assertNotEqual(result.returncode, 0, name)
                self.assertEqual(self.creates(calls), [], name)

    def test_gh_missing_is_exit_2(self):
        restricted = self._restricted_bin(gh=False)
        result, calls = self.run_script(path=str(restricted))
        self.assertEqual(result.returncode, 2)
        self.assertEqual(self.creates(calls), [])

    def test_python3_missing_is_exit_2_without_gh_calls(self):
        restricted = self._restricted_bin(python3=False)
        result, calls = self.run_script(path=str(restricted))
        self.assertEqual(result.returncode, 2)
        self.assertEqual(self.gh_calls(calls), [])

    def test_auth_failure_creates_nothing(self):
        result, calls = self.run_script(env_extra={"MOCK_AUTH_EXIT": "1"})
        self.assertNotEqual(result.returncode, 0)
        self.assertEqual(self.creates(calls), [])

    def test_list_failure_creates_nothing(self):
        result, calls = self.run_script(env_extra={"MOCK_LIST_EXIT": "1"})
        self.assertNotEqual(result.returncode, 0)
        self.assertEqual(self.creates(calls), [])

    def test_create_failure_names_label_and_stops(self):
        tsv = VALID_TSV + b"qualification:ghia\tGhia description\n"
        result, calls = self.run_script(
            tsv=tsv, env_extra={"MOCK_CREATE_FAIL_SUBSTR": "qualification:naca"}
        )
        self.assertNotEqual(result.returncode, 0)
        creates = self.creates(calls)
        self.assertEqual(len(creates), 2)
        self.assertIn("qualification:naca", result.stderr)


class CatalogLabelTests(unittest.TestCase):
    def test_real_catalog_labels_fit_github_and_are_documented(self):
        result = subprocess.run(
            [
                sys.executable,
                str(ROOT / "scripts/ci/qualification.py"),
                "labels",
                "--tsv",
            ],
            capture_output=True,
            text=True,
            timeout=10,
            check=False,
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        docs = (ROOT / "docs/ci/QUALIFICATION_ACTIVATION.md").read_text(
            encoding="utf-8"
        )
        rows = [line.split("\t") for line in result.stdout.splitlines()]
        self.assertTrue(rows)
        for label, description in rows:
            with self.subTest(label=label):
                self.assertLessEqual(len(label), 50)
                self.assertTrue(1 <= len(description) <= 100, description)
                self.assertIn(label, docs)

    def test_read_catalog_rejects_unusable_label_fields(self):
        catalog = json.loads(
            (ROOT / "scripts/ci/qualification_profiles.json").read_text(
                encoding="utf-8"
            )
        )
        mutations = {
            "empty description": {"description": ""},
            "blank description": {"description": "   "},
            "description too long": {"description": "x" * 101},
            "tab in description": {"description": "a\tb"},
            "newline in description": {"description": "a\nb"},
            "control in description": {"description": "a\x01b"},
            "leading space": {"description": " padded"},
            "trailing space": {"description": "padded "},
            "label too long": {
                "id": "a" * 40,
                "label": "qualification:" + "a" * 40,
            },
        }
        for name, mutation in mutations.items():
            with self.subTest(case=name):
                data = json.loads(json.dumps(catalog))
                data["profiles"][0].update(mutation)
                with tempfile.TemporaryDirectory() as tmp:
                    path = Path(tmp) / "catalog.json"
                    path.write_text(json.dumps(data), encoding="utf-8")
                    with self.assertRaises(Q.QualificationError):
                        Q.read_catalog(path)


if __name__ == "__main__":
    unittest.main()
