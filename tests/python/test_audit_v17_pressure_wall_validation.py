"""Fail-closed validation for the V17 pressure/wall evidence parser.

Producer forms: C++ ``std::scientific`` lines from
``steady_incompressible_solver.h`` (setprecision 13 for flux/pressure,
9 for pseudo/wall), including the extra ``worst_x``/``worst_y``,
``capped_cells`` and ``yplus_viscous_proxy_faces`` fields; the plain
decimal fixture form of the existing test stays accepted. Anything
else must be rejected, never credited, and hostile files must not
hang or be overwritten. The parser stays DIAGNOSTIC_ONLY.
"""

import os
from pathlib import Path

import pytest

from scripts.audit_v17_pressure_wall import audit_log, main

BASE = (
    "V17_FLUX_AUDIT iteration=1 cell_l1=0.2 cell_linf=0.2 "
    "cell_worst=2 worst_div=0.2 boundary_signed=0.2 boundary_abs=2.2 "
    "cell_signed=0.2 topology_error=0 rhie_chow_identity_linf=0 qualified=0\n"
    "V17_FLUX_PATCH iteration=1 name=inlet faces=1 signed=-1 absolute=1 qualified=0\n"
    "V17_FLUX_PATCH iteration=1 name=outlet faces=1 signed=1.2 absolute=1.2 qualified=0\n"
)

PRODUCER = (
    "V17_FLUX_AUDIT iteration=1 cell_l1=2.0000000000000e-01 "
    "cell_linf=2.0000000000000e-01 cell_worst=2 worst_x=1.0000000000000e+00 "
    "worst_y=-5.0000000000000e-01 worst_div=2.0000000000000e-01 "
    "boundary_signed=2.0000000000000e-01 boundary_abs=2.2000000000000e+00 "
    "cell_signed=2.0000000000000e-01 topology_error=0.0000000000000e+00 "
    "rhie_chow_identity_linf=0.0000000000000e+00 qualified=0\n"
    "V17_FLUX_PATCH iteration=1 name=inlet faces=1 signed=-1.0000000000000e+00 "
    "absolute=1.0000000000000e+00 qualified=0\n"
    "V17_FLUX_PATCH iteration=1 name=outlet faces=1 signed=1.2000000000000e+00 "
    "absolute=1.2000000000000e+00 qualified=0\n"
    "V17_FLUX_FACE iteration=1 cell=2 face=4 patch=internal "
    "outward=3.0000000000000e-01 owner_flux=3.0000000000000e-01 qualified=0\n"
    "V17_FLUX_FACE iteration=1 cell=2 face=5 patch=outlet "
    "outward=-1.0000000000000e-01 owner_flux=1.0000000000000e-01 qualified=0\n"
    "V17_PRESSURE_CORRECTION iteration=1 corrector=0 alpha_p=1.0000000000000e-01 "
    "before_l1=2.0000000000000e+00 after_l1=1.5000000000000e+00 "
    "before_linf=1.0000000000000e+00 after_linf=8.0000000000000e-01 "
    "reduction_ratio=7.5000000000000e-01 "
    "pressure_linear_relative=1.0000000000000e-12 qualified=0\n"
    "V17_PSEUDO_MOMENTUM iteration=1 cfl=3.000000000e-01 mass_min=1.000000000e-01 "
    "mass_max=2.000000000e+00 capped_cells=3 "
    "physical_momentum_rhs_relative=1.500000000e-01 continuity=1.000000000e-02 "
    "qualified=0\n"
    "SST_WALL_DISCRETE_AUDIT iteration=1 faces=12 d_min=1.000000000e-03 "
    "d_max=2.000000000e-03 lateral_normal_max=1.000000000e-01 "
    "omega_face_min=1.000000000e+02 omega_face_max=2.000000000e+02 "
    "nasa_firstcell_min=1.000000000e+02 nasa_firstcell_max=2.000000000e+02 "
    "owner_to_nasa60_min=5.000000000e-01 owner_to_nasa60_max=1.000000000e+00 "
    "yplus_viscous_proxy_faces=12 yplus_viscous_proxy_min=1.000000000e+00 "
    "yplus_viscous_proxy_max=2.300000000e+00 qualified=0\n"
)

WALL = (
    "SST_WALL_DISCRETE_AUDIT iteration=1 faces=12 d_min=0.001 d_max=0.002 "
    "lateral_normal_max=0.1 omega_face_min=100 omega_face_max=200 "
    "nasa_firstcell_min=100 nasa_firstcell_max=200 owner_to_nasa60_min=0.5 "
    "owner_to_nasa60_max=1 yplus_viscous_proxy_min=1 "
    "yplus_viscous_proxy_max=2.3 qualified=0\n"
)


def _log(tmp_path: Path, text: str) -> Path:
    p = tmp_path / "log.txt"
    p.write_text(text)
    return p


def test_producer_form_is_diagnostic_only(tmp_path):
    r = audit_log(_log(tmp_path, PRODUCER))
    assert r["status"] == "DIAGNOSTIC_ONLY_NOT_QUALIFIED"
    assert r["wall"]["max_yplus_velocity_proxy"] == pytest.approx(2.3)
    assert r["pseudo"][0]["capped_cells"] == 3


@pytest.mark.parametrize(
    "text",
    [
        BASE.replace("absolute=1 qualified=0", "absolute=1 qualified=1"),
        BASE.replace(
            "qualified=0\nV17_FLUX_PATCH", "qualified=1 qualified=0\nV17_FLUX_PATCH"
        ),
        BASE.replace("cell_l1=0.2", "cell_l1=+0.2"),
        BASE.replace("cell_l1=0.2", "cell_l1=.2"),
        BASE.replace("cell_l1=0.2", "cell_l1=00.2"),
        BASE.replace("cell_l1=0.2", "cell_l1=0_2"),
        BASE.replace("cell_l1=0.2", "cell_l1=2e-999"),
        BASE.replace("cell_l1=0.2", "cell_l1=0.2 junk"),
        BASE.replace("cell_l1=0.2", "cell_l1=0.2 extra=1"),
        BASE.replace("iteration=1 cell_l1", "iteration=1.9 cell_l1"),
        BASE.replace("iteration=1 cell_l1", "iteration=0 cell_l1"),
        BASE.replace("iteration=1 cell_l1", "iteration=-1 cell_l1"),
        BASE.replace("cell_worst=2", "cell_worst=-2"),
        BASE.replace("cell_worst=2", "cell_worst=2.5"),
        BASE.replace("faces=1 signed=-1", "faces=1.9 signed=-1"),
        BASE.replace("name=inlet", "name=inlet/evil"),
        BASE.replace("cell_l1=0.2", "cell_l1=-0.2"),
        BASE.replace("cell_linf=0.2", "cell_linf=0.3"),
        BASE.replace("worst_div=0.2", "worst_div=0.1"),
        BASE.replace("boundary_abs=2.2", "boundary_abs=0.1"),
        BASE.replace("rhie_chow_identity_linf=0", "rhie_chow_identity_linf=-1"),
        BASE + BASE.splitlines()[0] + "\n",  # duplicate flux iteration
    ],
)
def test_flux_audit_rejects_forged_or_noncanonical(tmp_path, text):
    with pytest.raises(ValueError):
        audit_log(_log(tmp_path, text))


def test_patch_sum_overflow_cannot_bypass_closure(tmp_path):
    text = (
        "V17_FLUX_AUDIT iteration=1 cell_l1=0 cell_linf=0 cell_worst=0 "
        "worst_div=0 boundary_signed=0 boundary_abs=1.7e308 cell_signed=0 "
        "topology_error=0 rhie_chow_identity_linf=0 qualified=0\n"
        "V17_FLUX_PATCH iteration=1 name=a faces=1 signed=1e308 absolute=1e308 qualified=0\n"
        "V17_FLUX_PATCH iteration=1 name=b faces=1 signed=-1e308 absolute=1e308 qualified=0\n"
    )
    with pytest.raises(ValueError):
        audit_log(_log(tmp_path, text))


@pytest.mark.parametrize(
    "extra",
    [
        # duplicate face id
        (
            "V17_FLUX_FACE iteration=1 cell=2 face=4 patch=internal outward=0.3 owner_flux=0.3 qualified=0\n"
            "V17_FLUX_FACE iteration=1 cell=2 face=4 patch=outlet outward=-0.1 owner_flux=0.1 qualified=0\n"
        ),
        # |outward| != |owner_flux|
        (
            "V17_FLUX_FACE iteration=1 cell=2 face=4 patch=internal outward=0.3 owner_flux=0.9 qualified=0\n"
            "V17_FLUX_FACE iteration=1 cell=2 face=5 patch=outlet outward=-0.1 owner_flux=0.1 qualified=0\n"
        ),
        # missing patch name
        (
            "V17_FLUX_FACE iteration=1 cell=2 face=4 outward=0.3 owner_flux=0.3 qualified=0\n"
            "V17_FLUX_FACE iteration=1 cell=2 face=5 patch=outlet outward=-0.1 owner_flux=0.1 qualified=0\n"
        ),
        # fractional face id
        (
            "V17_FLUX_FACE iteration=1 cell=2 face=4.5 patch=internal outward=0.3 owner_flux=0.3 qualified=0\n"
            "V17_FLUX_FACE iteration=1 cell=2 face=5 patch=outlet outward=-0.1 owner_flux=0.1 qualified=0\n"
        ),
    ],
)
def test_face_rejects_forged(tmp_path, extra):
    with pytest.raises(ValueError):
        audit_log(_log(tmp_path, BASE + extra))


PRESSURE = (
    "V17_PRESSURE_CORRECTION iteration=1 corrector=0 alpha_p=0.1 before_l1=2 "
    "after_l1=1.5 before_linf=1 after_linf=0.8 reduction_ratio=0.75 "
    "pressure_linear_relative=1e-12 qualified=0\n"
)
PSEUDO = (
    "V17_PSEUDO_MOMENTUM iteration=1 cfl=0.3 mass_min=0.1 mass_max=2 "
    "physical_momentum_rhs_relative=0.15 continuity=0.01 qualified=0\n"
)


@pytest.mark.parametrize(
    "extra",
    [
        PRESSURE + PRESSURE,  # duplicate (iteration, corrector)
        PRESSURE.replace("corrector=0", "corrector=-1"),
        PRESSURE.replace("corrector=0", "corrector=0.5"),
        PRESSURE.replace("after_linf=0.8", "after_linf=2"),  # linf > l1
        PSEUDO + PSEUDO,  # duplicate iteration
        PSEUDO.replace("continuity=0.01", "continuity=-0.01"),
        PSEUDO.replace(
            "physical_momentum_rhs_relative=0.15",
            "physical_momentum_rhs_relative=-0.15",
        ),
        PSEUDO.replace("qualified=0", "capped_cells=-1 qualified=0"),
        PSEUDO.replace("qualified=0", "capped_cells=1.5 qualified=0"),
        WALL + WALL,  # duplicate wall iteration
        WALL.replace("d_max=0.002", "d_max=0.0005"),
        WALL.replace("omega_face_max=200", "omega_face_max=50"),
        WALL.replace("faces=12", "faces=12.5"),
        WALL.replace("lateral_normal_max=0.1", "lateral_normal_max=-0.1"),
        WALL.replace("yplus_viscous_proxy_max=2.3", "yplus_viscous_proxy_max=0.5"),
        # proxy faces declared but sentinel values present
        WALL.replace("qualified=0", "yplus_viscous_proxy_faces=3 qualified=0").replace(
            "yplus_viscous_proxy_min=1", "yplus_viscous_proxy_min=-1"
        ),
        # zero proxy faces but positive proxy values
        WALL.replace("qualified=0", "yplus_viscous_proxy_faces=0 qualified=0"),
    ],
)
def test_auxiliary_audits_reject_forged(tmp_path, extra):
    with pytest.raises(ValueError):
        audit_log(_log(tmp_path, BASE + extra))


def test_wall_proxy_sentinel_is_not_a_yplus(tmp_path):
    wall = WALL.replace(
        "yplus_viscous_proxy_min=1 yplus_viscous_proxy_max=2.3",
        "yplus_viscous_proxy_faces=0 yplus_viscous_proxy_min=-1 "
        "yplus_viscous_proxy_max=-1",
    )
    r = audit_log(_log(tmp_path, BASE + wall))
    assert r["wall"]["max_yplus_velocity_proxy"] is None


def test_log_must_be_regular_non_symlink(tmp_path):
    target = _log(tmp_path, BASE)
    link = tmp_path / "link.txt"
    link.symlink_to(target)
    with pytest.raises(ValueError):
        audit_log(link)
    with pytest.raises(ValueError):
        audit_log(tmp_path)
    with pytest.raises(ValueError):
        audit_log(tmp_path / "missing.txt")
    with pytest.raises(ValueError):
        audit_log(123)  # type: ignore[arg-type]


@pytest.mark.skipif(not hasattr(os, "mkfifo"), reason="no FIFO")
def test_log_fifo_does_not_block(tmp_path):
    fifo = tmp_path / "fifo"
    os.mkfifo(fifo)
    with pytest.raises(ValueError):
        audit_log(fifo)


def test_cli_never_overwrites_log_or_follows_symlink(tmp_path, capsys):
    log = _log(tmp_path, BASE)
    assert main(["--log", str(log), "--output", str(log)]) == 2
    assert log.read_text() == BASE
    out = tmp_path / "out.json"
    link = tmp_path / "link.json"
    link.symlink_to(out)
    assert main(["--log", str(log), "--output", str(link)]) == 2
    assert not out.exists()
    assert main(["--lo", str(log), "--output", str(out)]) == 2
    assert main(["--log", str(log), "--log", str(log), "--output", str(out)]) == 2
    assert main(["--log", str(log), "--output", str(out)]) == 0
    assert '"DIAGNOSTIC_ONLY_NOT_QUALIFIED"' in out.read_text()
    capsys.readouterr()
