"""Run the local preflight contracts in the standard Python regression suite."""

import subprocess
import sys
from pathlib import Path


def test_local_ci_preflight_contracts():
    repo = Path(__file__).resolve().parents[2]
    result = subprocess.run(
        [
            sys.executable,
            "-B",
            "-m",
            "unittest",
            "test_local_ci.LocalCITests",
            "test_native_junit_integrity.NativeJUnitIntegrity",
            "test_cache_diagnostics.CacheParserTests",
        ],
        cwd=repo / "tools" / "local_ci",
        capture_output=True,
        text=True,
        check=False,
        timeout=30,
    )
    assert result.returncode == 0, result.stdout + result.stderr
