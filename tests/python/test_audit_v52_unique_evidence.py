"""One physical capture/log file cannot witness two distinct native artifacts."""

import os
from pathlib import Path

import pytest
import test_audit_v52_six_schur as original
from audit_v52_six_schur import audit


@pytest.mark.parametrize("kind", ["log", "A", "b", "x0"])
@pytest.mark.parametrize("alias", ["same-path", "symlink", "hardlink"])
def test_reused_evidence_file_is_refused(kind, alias):
    fixture = original.TestSixSchurAudit()
    fixture.setUp()
    try:
        first, second = fixture.campaign["results"][:2]
        if kind == "log":
            src = Path(first["log"])
            dest = Path(second["log"])
        else:
            src = Path(first["operator_capture"][kind]["path"])
            dest = Path(second["operator_capture"][kind]["path"])
        if alias == "same-path":
            dest = src
        else:
            dest.unlink()
            if alias == "symlink":
                try:
                    dest.symlink_to(src)
                except OSError:
                    pytest.skip("symlinks unavailable")
            else:
                try:
                    os.link(src, dest)
                except OSError:
                    pytest.skip("hardlinks unavailable")
        if kind == "log":
            second["log"] = str(dest)
            second["log_sha256"] = first["log_sha256"]
        else:
            second["operator_capture"][kind] = {
                "path": str(dest),
                "sha256": first["operator_capture"][kind]["sha256"],
            }
        with pytest.raises(
            ValueError, match="aliased evidence file|missing or unreadable"
        ):
            audit(fixture.campaign)
    finally:
        fixture.doCleanups()


def test_rhs_and_initial_vector_must_be_distinct_artifacts():
    fixture = original.TestSixSchurAudit()
    fixture.setUp()
    try:
        capture = fixture.campaign["results"][0]["operator_capture"]
        capture["x0"] = dict(capture["b"])
        with pytest.raises(
            ValueError, match="aliased evidence file|missing or unreadable"
        ):
            audit(fixture.campaign)
    finally:
        fixture.doCleanups()
