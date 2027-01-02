import importlib.util
from pathlib import Path

import pytest

SCRIPT = Path(__file__).resolve().parents[2] / "scripts/audit_bfs_sst_progress_rows.py"
spec = importlib.util.spec_from_file_location("sst_progress_rows", SCRIPT)
reader = importlib.util.module_from_spec(spec)
spec.loader.exec_module(reader)
BEGIN = "1.25 BFS_PHASE_V10 iteration=1 phase=SST_TRANSPORT_BEGIN target=1e-8"
END = "2 BFS_PHASE_V10 iteration=1 phase=SST_TRANSPORT_END committed=0"
ROW = (
    "1.5 SST_PROGRESS_ROW_V81 iteration=50 cell=17 field=omega committed=0 "
    "qualified=0 convection=2 diffusion=-1 production=-2 destruction=5 "
    "cross=-1 residual=3 owner_constraint=0 limited=1 local_relative=0.1"
)


def test_reports_censored_stage_without_qualification():
    data = reader.audit([BEGIN, ROW], allow_censored=True)
    assert data["rows_audited"] == 1
    assert data["last_sampled_iteration"] == 50
    assert not data["stage_complete"]
    assert not data["physical_qualified"]


def test_complete_stage_stops_before_other_retries():
    data = reader.audit([BEGIN, ROW, END, BEGIN, ROW])
    assert data["stage_complete"]
    assert data["rows_audited"] == 1


@pytest.mark.parametrize(
    "lines,error",
    [
        ([BEGIN, ROW], "censored"),
        ([BEGIN, ROW, ROW, END], "repeated"),
        ([BEGIN, ROW.replace("residual=3", "residual=-3"), END], "closure"),
        ([BEGIN, ROW.replace("residual=3", "residual=nan"), END], "non-finite"),
        ([BEGIN, ROW.replace("field=omega", "field=k"), END], "cross diffusion"),
        ([BEGIN, ROW.replace("qualified=0", "qualified=1"), END], "private"),
        ([BEGIN, ROW, BEGIN, END], "another begin"),
        ([ROW, END], "missing first SST stage"),
    ],
)
def test_refusals(lines, error):
    with pytest.raises(ValueError, match=error):
        reader.audit(lines)
