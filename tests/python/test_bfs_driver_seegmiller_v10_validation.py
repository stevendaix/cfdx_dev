"""Fail-closed validation of the BFS Driver-Seegmiller v10 extractor.

Fixtures use the exact producer forms of
``src/cfdx/physics/thermohydraulic_observables.h`` (exact headers,
sequential ids, quoted patch names, wall-shear method/field coherence).
"""

from __future__ import annotations

import os
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))
from qualify_bfs_driver_seegmiller_v10 import (
    cf_and_reattachment,
    extract_velocity_profiles,
    main,
    make_report,
)

FACE_HEADER = (
    "face_id,owner,neighbour,patch,x_m,y_m,z_m,area_x_m2,area_y_m2,area_z_m2,"
    "area_m2,mass_flux_kg_s,wall_normal_distance_m,wall_shear_x_Pa,"
    "wall_shear_y_Pa,wall_shear_z_Pa,wall_shear_method,wall_y_plus_estimate,"
    "owner_nu_t_over_nu"
)
CELL_HEADER = (
    "cell_id,x_m,y_m,z_m,volume_m3,u_x_m_s,u_y_m_s,u_z_m_s,p_solver_Pa,"
    "p_static_Pa,k_m2_s2,omega_1_s,nu_t_m2_s,temperature_K,wall_distance_m,"
    "cell_net_mass_flux_kg_s"
)
H = 0.0127


def face_row(
    face_id,
    *,
    owner=0,
    neighbour=-1,
    patch='"lowerWall"',
    x="0.0381",
    y="0",
    z="0",
    ax="0",
    ay="-0.001",
    az="0",
    area="0.001",
    mdot="0",
    dist="0.0001",
    taux="-3",
    tauy="0",
    tauz="0",
    method="first_order_one_sided_diagnostic",
    yplus="1.5",
    nu="10",
):
    return ",".join(
        [
            str(face_id),
            str(owner),
            str(neighbour),
            patch,
            x,
            y,
            z,
            ax,
            ay,
            az,
            area,
            mdot,
            dist,
            taux,
            tauy,
            tauz,
            method,
            yplus,
            nu,
        ]
    )


def wall_faces():
    """Vertical step face + five downstream faces crossing Cf=0 at x/h=5.5."""
    rows = [
        face_row(0, x="0", y="0.00635", ax="-0.001", ay="0", taux="0"),
    ]
    for i, (xh, tau) in enumerate(
        [(3, "-3"), (4, "-2"), (5, "-1"), (6, "1"), (7, "2")], start=1
    ):
        rows.append(face_row(i, x=repr(xh * H), taux=tau))
    return rows


def write_faces(tmp_path, rows, header=FACE_HEADER, name="face_fluxes.csv"):
    path = tmp_path / name
    path.write_text("\n".join([header, *rows]) + "\n", encoding="utf-8")
    return path


def cell_row(
    cell_id,
    *,
    x="0.0127",
    y="0.00635",
    z="0",
    vol="1e-06",
    ux="10",
    uy="0.5",
    uz="0",
    p="0",
    pstatic="-1",
    k="0.1",
    omega="100",
    nut="1e-05",
    temp="",
    wd="0.001",
    net="0",
):
    return ",".join(
        [
            str(cell_id),
            x,
            y,
            z,
            vol,
            ux,
            uy,
            uz,
            p,
            pstatic,
            k,
            omega,
            nut,
            temp,
            wd,
            net,
        ]
    )


def cells_grid():
    rows = []
    cid = 0
    for xh in (1, 4, 6, 10):
        for yh in (0.5, 1.5):
            rows.append(cell_row(cid, x=repr(xh * H), y=repr(yh * H), ux=str(xh + yh)))
            cid += 1
    return rows


def write_cells(tmp_path, rows, header=CELL_HEADER, name="cell_fields.csv"):
    path = tmp_path / name
    path.write_text("\n".join([header, *rows]) + "\n", encoding="utf-8")
    return path


def cf(path, **kw):
    kw.setdefault("rho", 1.2)
    kw.setdefault("u_ref", 44.2)
    kw.setdefault("step_height", H)
    return cf_and_reattachment(path, **kw)


def profiles(path, **kw):
    kw.setdefault("step_height", H)
    kw.setdefault("u_ref", 44.2)
    return extract_velocity_profiles(path, **kw)


def test_producer_form_faces_accepted(tmp_path):
    result = cf(write_faces(tmp_path, wall_faces()))
    assert result["reattachment_x_over_h_diagnostic"] == pytest.approx(5.5)
    assert len(result["cf_series"]) == 5
    assert result["wall_shear_methods"] == ["first_order_one_sided_diagnostic"]


def test_producer_form_cells_accepted(tmp_path):
    result = profiles(write_cells(tmp_path, cells_grid()))
    assert set(result) == {
        "x_over_h_1",
        "x_over_h_4",
        "x_over_h_6",
        "x_over_h_10",
    }
    for station in result.values():
        assert len(station["samples"]) == 2


FACE_MUTATIONS = [
    ("extra column", lambda r: r.__setitem__(1, r[1] + ",extra")),
    ("missing column", lambda r: r.__setitem__(1, r[1].rsplit(",", 1)[0])),
    ("blank line", lambda r: r.insert(2, "")),
    ("nonsequential face_id", lambda r: r.__setitem__(2, "9" + r[2][1:])),
    ("face_id leading zero", lambda r: r.__setitem__(1, "01" + r[1][1:])),
    (
        "owner negative",
        lambda r: r.__setitem__(1, face_row(1, owner=-1, x=repr(3 * H))),
    ),
    (
        "neighbour below -1",
        lambda r: r.__setitem__(1, face_row(1, neighbour=-2, x=repr(3 * H))),
    ),
    (
        "internal face with patch",
        lambda r: r.__setitem__(1, face_row(1, neighbour=3, x=repr(3 * H))),
    ),
    (
        "boundary face without patch",
        lambda r: r.__setitem__(1, face_row(1, patch='""', x=repr(3 * H))),
    ),
    (
        "unquoted patch",
        lambda r: r.__setitem__(1, face_row(1, patch="lowerWall", x=repr(3 * H))),
    ),
    ("quoted number", lambda r: r.__setitem__(1, face_row(1, x='"0.0381"'))),
    ("x underscore", lambda r: r.__setitem__(1, face_row(1, x="0.038_1"))),
    ("x padded", lambda r: r.__setitem__(1, face_row(1, x=" 0.0381"))),
    ("x plus sign", lambda r: r.__setitem__(1, face_row(1, x="+0.0381"))),
    ("x leading zero", lambda r: r.__setitem__(1, face_row(1, x="00.0381"))),
    ("x nan", lambda r: r.__setitem__(1, face_row(1, x="nan"))),
    ("x overflow", lambda r: r.__setitem__(1, face_row(1, x="1e999"))),
    ("x underflow to zero", lambda r: r.__setitem__(1, face_row(1, x="1e-999"))),
    (
        "garbage on unselected patch",
        lambda r: r.append(face_row(6, patch='"upperWall"', x="garbage")),
    ),
    ("area zero", lambda r: r.__setitem__(1, face_row(1, x=repr(3 * H), area="0"))),
    (
        "area negative",
        lambda r: r.__setitem__(1, face_row(1, x=repr(3 * H), area="-0.001")),
    ),
    (
        "area inconsistent with vector",
        lambda r: r.__setitem__(1, face_row(1, x=repr(3 * H), area="0.002")),
    ),
    (
        "unknown shear method",
        lambda r: r.__setitem__(1, face_row(1, x=repr(3 * H), method="banana")),
    ),
    (
        "empty shear method",
        lambda r: r.__setitem__(1, face_row(1, x=repr(3 * H), method="")),
    ),
    (
        "not_a_no_slip on lowerWall",
        lambda r: r.__setitem__(
            1,
            face_row(
                1,
                x=repr(3 * H),
                dist="",
                taux="",
                tauy="",
                tauz="",
                method="not_a_no_slip_wall",
                yplus="",
                nu="",
            ),
        ),
    ),
    (
        "shear fields with not_available",
        lambda r: r.__setitem__(
            1, face_row(1, x=repr(3 * H), method="not_available_non_dirichlet_wall")
        ),
    ),
    (
        "missing shear with first_order",
        lambda r: r.__setitem__(1, face_row(1, x=repr(3 * H), taux="")),
    ),
    ("distance zero", lambda r: r.__setitem__(1, face_row(1, x=repr(3 * H), dist="0"))),
    (
        "distance negative",
        lambda r: r.__setitem__(1, face_row(1, x=repr(3 * H), dist="-0.0001")),
    ),
    (
        "yplus negative",
        lambda r: r.__setitem__(1, face_row(1, x=repr(3 * H), yplus="-1")),
    ),
    (
        "nu ratio negative",
        lambda r: r.__setitem__(1, face_row(1, x=repr(3 * H), nu="-2")),
    ),
    (
        "mass flux garbage unselected",
        lambda r: r.append(
            face_row(
                6,
                patch='"inlet"',
                mdot="garbage",
                dist="",
                taux="",
                tauy="",
                tauz="",
                method="not_a_no_slip_wall",
                yplus="",
                nu="",
            )
        ),
    ),
    (
        "duplicate x conflicting shear",
        lambda r: r.append(face_row(6, x=repr(3 * H), taux="99")),
    ),
]


@pytest.mark.parametrize(
    "label,mutate", FACE_MUTATIONS, ids=[m[0] for m in FACE_MUTATIONS]
)
def test_face_mutations_rejected(tmp_path, label, mutate):
    rows = wall_faces()
    mutate(rows)
    with pytest.raises(ValueError):
        cf(write_faces(tmp_path, rows))


def test_face_header_mutations_rejected(tmp_path):
    for header in (
        FACE_HEADER + ",extra",
        FACE_HEADER.replace("patch", "patch_name"),
        "patch,x_m,area_y_m2,area_m2,wall_shear_x_Pa,wall_shear_method",
        "\ufeff" + FACE_HEADER,
    ):
        with pytest.raises(ValueError):
            cf(write_faces(tmp_path, wall_faces(), header=header))


def test_face_no_final_newline_rejected(tmp_path):
    path = write_faces(tmp_path, wall_faces())
    path.write_bytes(path.read_bytes().rstrip(b"\n"))
    with pytest.raises(ValueError):
        cf(path)


def test_face_symlink_and_fifo_rejected(tmp_path):
    target = write_faces(tmp_path, wall_faces())
    link = tmp_path / "link.csv"
    link.symlink_to(target)
    with pytest.raises(ValueError):
        cf(link)
    fifo = tmp_path / "fifo.csv"
    os.mkfifo(fifo)
    with pytest.raises(ValueError):
        cf(fifo)


def test_extruded_duplicate_x_identical_shear_deduped(tmp_path):
    rows = wall_faces()
    rows.append(face_row(6, x=repr(3 * H), z="0.01", taux="-3"))
    result = cf(write_faces(tmp_path, rows))
    assert len(result["cf_series"]) == 5


def test_multiple_zero_crossings_reported(tmp_path):
    rows = [face_row(0, x="0", y="0.00635", ax="-0.001", ay="0", taux="0")]
    for i, (xh, tau) in enumerate(
        [(3, "-3"), (4, "1"), (5, "-1"), (6, "1"), (7, "2")], start=1
    ):
        rows.append(face_row(i, x=repr(xh * H), taux=tau))
    result = cf(write_faces(tmp_path, rows))
    assert len(result["zero_crossings_x_over_h"]) == 2


@pytest.mark.parametrize(
    "kw",
    [
        {"rho": True},
        {"rho": "1.2"},
        {"rho": float("nan")},
        {"rho": 0},
        {"u_ref": -44.2},
        {"u_ref": None},
        {"step_height": 0},
        {"step_height": float("inf")},
    ],
)
def test_cf_params_validated(tmp_path, kw):
    with pytest.raises((ValueError, TypeError)):
        cf(write_faces(tmp_path, wall_faces()), **kw)


def test_cf_overflow_rejected(tmp_path):
    rows = wall_faces()
    rows[1] = face_row(1, x=repr(3 * H), taux="1e308")
    with pytest.raises(ValueError):
        cf(write_faces(tmp_path, rows), rho=1e-308, u_ref=1e-308)


CELL_MUTATIONS = [
    ("extra column", lambda r: r.__setitem__(0, r[0] + ",extra")),
    ("blank line", lambda r: r.insert(1, "")),
    ("nonsequential cell_id", lambda r: r.__setitem__(1, "9" + r[1][1:])),
    ("volume zero", lambda r: r.__setitem__(0, cell_row(0, vol="0"))),
    ("volume negative", lambda r: r.__setitem__(0, cell_row(0, vol="-1e-06"))),
    ("ux garbage", lambda r: r.__setitem__(0, cell_row(0, ux="garbage"))),
    ("ux underscore", lambda r: r.__setitem__(0, cell_row(0, ux="1_0"))),
    ("pressure nan", lambda r: r.__setitem__(0, cell_row(0, p="nan"))),
    ("k negative", lambda r: r.__setitem__(0, cell_row(0, k="-0.1"))),
    ("omega negative", lambda r: r.__setitem__(0, cell_row(0, omega="-100"))),
    ("nu_t negative", lambda r: r.__setitem__(0, cell_row(0, nut="-1e-05"))),
    ("partial SST fields", lambda r: r.__setitem__(0, cell_row(0, omega=""))),
    (
        "wall distance without SST",
        lambda r: r.__setitem__(0, cell_row(0, k="", omega="", nut="")),
    ),
    ("SST without wall distance", lambda r: r.__setitem__(0, cell_row(0, wd=""))),
    ("wall distance negative", lambda r: r.__setitem__(0, cell_row(0, wd="-0.001"))),
    (
        "temperature negative kelvin",
        lambda r: r.__setitem__(0, cell_row(0, temp="-300")),
    ),
    (
        "duplicate centre",
        lambda r: r.append(cell_row(8, x=repr(H), y=repr(0.5 * H), ux="1.5")),
    ),
    (
        "duplicate y conflicting velocity",
        lambda r: r.append(cell_row(8, x=repr(H), y=repr(0.5 * H), z="0.01", ux="99")),
    ),
]


@pytest.mark.parametrize(
    "label,mutate", CELL_MUTATIONS, ids=[m[0] for m in CELL_MUTATIONS]
)
def test_cell_mutations_rejected(tmp_path, label, mutate):
    rows = cells_grid()
    mutate(rows)
    with pytest.raises(ValueError):
        profiles(write_cells(tmp_path, rows))


def test_cell_header_mutation_rejected(tmp_path):
    with pytest.raises(ValueError):
        profiles(write_cells(tmp_path, cells_grid(), header=CELL_HEADER + ",x"))


def test_profiles_single_station_rejected(tmp_path):
    rows = [
        cell_row(0, x=repr(H), y=repr(0.5 * H)),
        cell_row(1, x=repr(H), y=repr(1.5 * H)),
    ]
    with pytest.raises(ValueError):
        profiles(write_cells(tmp_path, rows))


def test_profiles_equidistant_station_rejected(tmp_path):
    rows = []
    cid = 0
    # x/h = 0 and 2 are equidistant from the requested station 1.
    for xh in (0, 2, 4, 6, 10):
        for yh in (0.5, 1.5):
            rows.append(cell_row(cid, x=repr(xh * H), y=repr(yh * H)))
            cid += 1
    with pytest.raises(ValueError):
        profiles(write_cells(tmp_path, rows))


def test_profiles_extruded_identical_deduped(tmp_path):
    rows = cells_grid()
    rows.append(cell_row(8, x=repr(H), y=repr(0.5 * H), z="0.01", ux="1.5"))
    result = profiles(write_cells(tmp_path, rows))
    assert len(result["x_over_h_1"]["samples"]) == 2


@pytest.mark.parametrize(
    "kw",
    [
        {"step_height": 0},
        {"step_height": -H},
        {"step_height": float("nan")},
        {"step_height": True},
        {"u_ref": 0},
        {"u_ref": "44.2"},
    ],
)
def test_profile_params_validated(tmp_path, kw):
    with pytest.raises((ValueError, TypeError)):
        profiles(write_cells(tmp_path, cells_grid()), **kw)


def test_make_report_params_validated_before_gate(tmp_path):
    case = tmp_path / "case.h5"
    case.write_bytes(b"case")
    with pytest.raises((ValueError, TypeError)):
        make_report(
            output_dir=tmp_path / "run",
            case_path=case,
            algorithm="coupled",
            schur="pcd",
            preconditioner="pcd",
            process_exit_code=2,
            rho=float("nan"),
            u_ref=44.2,
            step_height=H,
        )


def test_make_report_case_symlink_rejected(tmp_path):
    case = tmp_path / "case.h5"
    case.write_bytes(b"case")
    link = tmp_path / "link.h5"
    link.symlink_to(case)
    with pytest.raises(ValueError):
        make_report(
            output_dir=tmp_path / "run",
            case_path=link,
            algorithm="coupled",
            schur="pcd",
            preconditioner="pcd",
            process_exit_code=2,
            rho=1.2,
            u_ref=44.2,
            step_height=H,
        )


def _cli_args(tmp_path, output):
    case = tmp_path / "case.h5"
    if not case.exists():
        case.write_bytes(b"case")
    return [
        "--run",
        str(tmp_path / "run"),
        "--case",
        str(case),
        "--algorithm",
        "coupled",
        "--schur",
        "pcd",
        "--preconditioner",
        "pcd",
        "--exit-code",
        "2",
        "--density",
        "1.2",
        "--u-ref",
        "44.2",
        "--output",
        str(output),
    ]


def test_cli_writes_report_and_exits_2(tmp_path):
    output = tmp_path / "report.json"
    assert main(_cli_args(tmp_path, output)) == 2
    assert output.is_file()


def test_cli_output_aliasing_case_refused(tmp_path):
    case = tmp_path / "case.h5"
    case.write_bytes(b"case")
    assert main(_cli_args(tmp_path, case)) == 2
    assert case.read_bytes() == b"case"


def test_cli_output_symlink_refused(tmp_path):
    target = tmp_path / "target.json"
    target.write_text("sentinel")
    link = tmp_path / "link.json"
    link.symlink_to(target)
    assert main(_cli_args(tmp_path, link)) == 2
    assert target.read_text() == "sentinel"


@pytest.mark.parametrize(
    "extra",
    [
        ["--dens", "1.2"],  # abbreviation
        ["--density", "2.0"],  # duplicate
        ["--density", "nan"],
        ["--density", "1_0"],
        ["--exit-code", "1_0"],
        ["--exit-code", "+2"],
    ],
)
def test_cli_strict_arguments(tmp_path, extra):
    output = tmp_path / "report.json"
    with pytest.raises(SystemExit) as excinfo:
        main([*_cli_args(tmp_path, output), *extra])
    assert excinfo.value.code != 0
    assert not output.exists()
