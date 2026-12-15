"""CTest listing parsing used by the local change-aware build guard."""

import importlib.util
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[2]
SPEC = importlib.util.spec_from_file_location(
    "cfdx_precommit", ROOT / "tools/precommit/cfdx_precommit.py"
)
assert SPEC is not None and SPEC.loader is not None
precommit = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(precommit)


class PrecommitCTestListingTests(unittest.TestCase):
    def test_selects_all_aligned_ctest_ids_and_ignores_diagnostics(self):
        listing = (
            "Test project /build\n"
            "  Test   #1: test_one\n"
            "  Test  #41: test_conservation_boundedness\n"
            "  Test #440: test_convergence_history\n"
            "  Test #441: named test with spaces\r\n"
            "Could not find executable /tmp/Test #15: false_executable\n"
            "    looked at Test #42: false_diagnostic\n"
            "  Test #abc: false_id\n"
            "  Test #500:    \n"
            "Total Tests: 4\n"
        )
        with tempfile.TemporaryDirectory() as directory:
            build = Path(directory)
            (build / "CTestTestfile.cmake").touch()
            with (
                patch.object(precommit, "BUILD", build),
                patch.object(precommit, "output", return_value=listing) as output,
            ):
                self.assertEqual(
                    precommit.existing_ctest_names(),
                    {
                        "test_one",
                        "test_conservation_boundedness",
                        "test_convergence_history",
                        "named test with spaces",
                    },
                )
            output.assert_called_once_with(["ctest", "--test-dir", str(build), "-N"])


if __name__ == "__main__":
    unittest.main()
