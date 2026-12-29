"""Validation regressions for the Fluent and SU2 I/O adapters."""

import sys
import types

import pytest
from cfdx.io.adapters.fluent import (
    FluentAdapter,
    _extract_cas_h5_reference_values,
    _infer_zone_type,
    _parse_model_settings,
    _parse_rp_materials,
    _parse_s_expressions,
)
from cfdx.io.adapters.su2 import Su2Adapter
from cfdx.io.interfaces import ConversionResult, SourceInfo
from cfdx.io.mapping_rules import MappingRules
from cfdx.io.schema import CaseSetup

MESH = """NDIME= 2
NELEM= 1
5 0 1 2 0
NPOIN= 3
0 0 0
1 0 1
0 1 2
NMARK= 1
MARKER_TAG= wall
MARKER_ELEMS= 1
3 0 1
"""


def _write(tmp_path, name, text):
    path = tmp_path / name
    path.write_text(text)
    return str(path)


# --- Fluent legacy .cas -------------------------------------------------


def test_fluent_truncated_coordinates_rejected(tmp_path):
    cas = _write(tmp_path, "a.cas", '(1 "x")\n(2 2 6\n 0 0 0\n 1 1\n)\n')
    with pytest.raises(ValueError, match="coordinates"):
        FluentAdapter().parse_cas(cas)


def test_fluent_extra_coordinates_rejected(tmp_path):
    cas = _write(tmp_path, "a.cas", "(2 1 6\n 0 0 0 9 9 9\n)\n")
    with pytest.raises(ValueError, match="coordinates"):
        FluentAdapter().parse_cas(cas)


def test_fluent_bad_node_ids_rejected(tmp_path):
    cas = _write(
        tmp_path,
        "a.cas",
        "(2 2 6\n 0 0 0\n 1 0 0\n)\n(3 1 9\n 2 0 99\n)\n",
    )
    with pytest.raises(ValueError):
        FluentAdapter().parse_cas(cas)


def test_fluent_zone_fields_and_negative_elements_rejected(tmp_path):
    cas = _write(
        tmp_path,
        "a.cas",
        '(2 1 6\n 0 0 0\n)\n(31 1 3\n 10 "wall" face wall -5 4\n)\n',
    )
    with pytest.raises(ValueError, match="zone"):
        FluentAdapter().parse_cas(cas)


def test_fluent_reparse_replaces_state(tmp_path):
    cas = _write(tmp_path, "a.cas", "(2 1 6\n 0 0 0\n)\n")
    adapter = FluentAdapter()
    assert adapter.parse_cas(cas)
    assert adapter.parse_cas(cas)
    assert len(adapter._points) == 1


def test_s_expressions_unbalanced_rejected():
    with pytest.raises(ValueError):
        _parse_s_expressions("(2 1 6\n 0 0 0\n")
    with pytest.raises(ValueError):
        _parse_s_expressions('(1 "abc)')
    with pytest.raises(ValueError):
        _parse_s_expressions("(2 1 6 0 0 0))\n")


def test_model_settings_validated_and_flags_not_paired():
    setup = CaseSetup()
    _parse_model_settings(
        ["ke-realizable-viscous", "SIMPLE", "time-step", "0.01"],
        setup,
        MappingRules.load_default(),
    )
    assert setup.numerics.coupled_solver == "SIMPLE"
    assert setup.time_step == 0.01
    for settings in (
        ["time-step", "nan"],
        ["time-step", "-1"],
        ["number-of-time-steps", "2.9"],
        ["number-of-time-steps", "inf"],
        ["end-time", "-5"],
    ):
        with pytest.raises(ValueError):
            _parse_model_settings(settings, CaseSetup(), MappingRules.load_default())


def test_zone_type_inference_is_token_based():
    assert _infer_zone_type("inlet_wall") == "wall"
    assert _infer_zone_type("asymmetric") == "wall"
    assert _infer_zone_type("symmetry_plane") == "symmetry"
    assert _infer_zone_type("velocity-inlet") == "velocity-inlet"


def test_rp_reference_values_and_materials_validated():
    with pytest.raises(ValueError):
        _extract_cas_h5_reference_values(
            {"reference-density": float("nan")}, CaseSetup()
        )
    with pytest.raises(ValueError):
        _extract_cas_h5_reference_values({"reference-length": -2}, CaseSetup())
    with pytest.raises(TypeError):
        _extract_cas_h5_reference_values(
            {"gravity?": True, "gravity/x": "abc"}, CaseSetup()
        )
    # reference-pressure 0 is Fluent's absolute-pressure formulation.
    setup = CaseSetup()
    _extract_cas_h5_reference_values({"reference-pressure": 0}, setup)
    assert setup.ref_pressure == 0.0
    with pytest.raises(ValueError):
        _parse_rp_materials(
            {"materials": [["air", "fluid", ["density", ("constant", -1.0)]]]},
            CaseSetup(),
        )
    with pytest.raises(ValueError):
        _parse_rp_materials(
            {"materials": [["air", "fluid", ["density", ("constant", 0.0)]]]},
            CaseSetup(),
        )
    # A solid legitimately has no viscosity/molecular weight: the 0.0
    # MaterialSpec default means unspecified, not invalid (mixing_elbow
    # aluminum in the real .cas.h5 fixture).
    setup = CaseSetup()
    _parse_rp_materials(
        {
            "materials": [
                [
                    "aluminum",
                    "solid",
                    ["density", ("constant", 2719)],
                    ["specific-heat", ("constant", 871)],
                    ["thermal-conductivity", ("constant", 202.4)],
                ]
            ]
        },
        setup,
    )
    assert [m.name for m in setup.materials] == ["aluminum"]
    assert setup.materials[0].density == 2719.0


def test_fluent_detect_requires_real_case(tmp_path):
    adapter = FluentAdapter()
    info = SourceInfo()
    assert not adapter.detect_source(str(tmp_path / "nope.cas.h5"), info)
    other = _write(tmp_path, "x.cas", "(hello world)\n")
    assert not adapter.detect_source(other, info)


def test_fluent_convert_directory_pairs_dat_by_stem(tmp_path):
    (tmp_path / "a.cas").write_text("(2 1 6\n 0 0 0\n)\n")
    (tmp_path / "b.cas").write_text("(2 2 6\n 0 0 0\n 1 0 0\n)\n")
    (tmp_path / "b.dat").write_text("results for b")
    adapter = FluentAdapter()
    result = ConversionResult(source=SourceInfo())
    assert adapter.convert(str(tmp_path), result)
    assert adapter.setup.source.case_name == "a"
    assert not any(f.feature == "fluent_dat" for f in result.gap_report.findings)


def test_fluent_cas_h5_face_connectivity_remapped(monkeypatch, tmp_path):
    class FakeMesh:
        def get_surface_ids(self):
            return [1, 2]

        def get_surface_names(self):
            return ["wall", "inlet"]

        def get_vertices(self, sid):
            if sid == 1:
                return [(0.0, 0.0, 0.0), (1.0, 0.0, 0.0), (0.0, 1.0, 0.0)]
            # Shares (1,0,0) and (0,1,0) with surface 1, in another order.
            return [(0.0, 1.0, 0.0), (1.0, 0.0, 0.0), (1.0, 1.0, 0.0)]

        def get_connectivity(self, sid):
            # pyfluent connectivity is 0-based surface-local.
            return [3, 0, 1, 2]

    class FakeCaseFile:
        def __init__(self, case_file_name):
            self.case_file_name = case_file_name

        def get_mesh(self):
            return FakeMesh()

        def num_dimensions(self):
            return 3

        def precision(self):
            return "double"

        def iter_count(self):
            return 0

        def rp_vars(self):
            return {}

    for name in (
        "ansys",
        "ansys.fluent",
        "ansys.fluent.core",
        "ansys.fluent.core.filereader",
        "ansys.fluent.core.filereader.case_file",
    ):
        monkeypatch.setitem(sys.modules, name, types.ModuleType(name))
    sys.modules["ansys.fluent.core.filereader.case_file"].CaseFile = FakeCaseFile

    # A real regular file: parse_cas_h5 refuses missing/FIFO paths
    # before handing them to pyfluent.
    cas_h5 = tmp_path / "case.cas.h5"
    cas_h5.write_bytes(b"fake")
    adapter = FluentAdapter()
    assert adapter.parse_cas_h5(str(cas_h5))
    assert len(adapter._points) == 4
    assert adapter._face_nodes[0] == [0, 1, 2]
    # Surface 2 local (0,1,2) is global (2,1,3), not (0,1,2).
    assert adapter._face_nodes[1] == [2, 1, 3]


# --- SU2 -----------------------------------------------------------------


def test_su2_unknown_element_type_rejected(tmp_path):
    mesh = _write(
        tmp_path,
        "m.su2",
        MESH.replace("5 0 1 2 0", "305 0 1 2 0"),
    )
    with pytest.raises(ValueError, match="unsupported SU2 element type"):
        Su2Adapter().parse_mesh(mesh)


def test_su2_permuted_point_indices_reordered(tmp_path):
    mesh = _write(
        tmp_path,
        "m.su2",
        "NDIME= 2\nNELEM= 1\n5 0 1 2 0\nNPOIN= 3\n0 0 1\n1 0 0\n0 1 2\nNMARK= 0\n",
    )
    adapter = Su2Adapter()
    assert adapter.parse_mesh(mesh)
    assert adapter._points[0][0] == 1.0
    assert adapter._points[1][0] == 0.0


def test_su2_reparse_replaces_boundary_conditions(tmp_path):
    mesh = _write(tmp_path, "m.su2", MESH)
    adapter = Su2Adapter()
    assert adapter.parse_mesh(mesh)
    assert adapter.parse_mesh(mesh)
    assert len(adapter.setup.boundary_conditions) == 1


def test_su2_header_spacing_and_comments(tmp_path):
    mesh = _write(
        tmp_path,
        "m.su2",
        "NDIME = 2 % two-dimensional\nNELEM= 1\n5 0 1 2 0\n"
        "NPOIN= 3\n0 0\n1 0\n0 1\nNMARK= 0\n",
    )
    adapter = Su2Adapter()
    assert adapter.parse_mesh(mesh)
    assert adapter.setup.mesh_info.dimension == 2


def test_su2_convert_malformed_mesh_is_blocking_gap(tmp_path):
    (tmp_path / "mesh.su2").write_text(MESH.replace("5 0 1 2 0", "5 0 1 99 0"))
    result = ConversionResult(source=SourceInfo())
    assert not Su2Adapter().convert(str(tmp_path), result)
    assert result.gap_report.has_blocking()


def test_su2_config_aoa_vector_carries_magnitude(tmp_path):
    cfg = _write(tmp_path, "c.cfg", "MACH_NUMBER= 0.5\nAOA= 30\n")
    adapter = Su2Adapter()
    assert adapter.parse_config(cfg)
    vector = adapter.setup.initial_condition.velocity_vector
    magnitude = sum(v * v for v in vector) ** 0.5
    assert magnitude == pytest.approx(adapter.setup.initial_condition.velocity)


def test_su2_config_visc_alone_applied_and_duplicates_rejected(tmp_path):
    cfg = _write(tmp_path, "c.cfg", "VISC= 1.8e-5\n")
    adapter = Su2Adapter()
    assert adapter.parse_config(cfg)
    assert adapter.setup.materials[0].dynamic_viscosity == 1.8e-5

    dup = _write(tmp_path, "d.cfg", "ITER= 10\nITER= 20\n")
    assert not adapter.parse_config(dup)
    # Failed parse leaves the previous parameters untouched.
    assert adapter._cfg_params == {"VISC": "1.8e-5"}


def test_su2_failed_config_does_not_mutate_setup(tmp_path):
    good = _write(tmp_path, "g.cfg", "MACH_NUMBER= 0.5\n")
    bad = _write(tmp_path, "b.cfg", "MACH_NUMBER= nan\n")
    adapter = Su2Adapter()
    assert adapter.parse_config(good)
    assert not adapter.parse_config(bad)
    assert adapter.setup.initial_condition.velocity == 170.0
    assert adapter.setup.source.case_name == "g"


def test_su2_solution_csv_bom_and_momentum_overflow(tmp_path):
    bom = _write(
        tmp_path,
        "sol.csv",
        "\ufeffDensity,Velocity_x,Velocity_y\n1.2,3,4\n",
    )
    scalars, vectors = Su2Adapter().parse_solution_csv(bom)
    assert "Density" in scalars
    assert vectors["Velocity"].shape == (1, 3)

    overflow = _write(
        tmp_path,
        "sol2.csv",
        "Density,Momentum_x,Momentum_y,Momentum_z\n1e-320,1,0,0\n",
    )
    _, vectors = Su2Adapter().parse_solution_csv(overflow)
    assert "Velocity" not in vectors


def test_su2_detect_requires_su2_content(tmp_path):
    adapter = Su2Adapter()
    info = SourceInfo()
    other = _write(tmp_path, "x.cfg", "% some other solver\nKEY=1\n")
    assert not adapter.detect_source(other, info)
    mesh = _write(tmp_path, "x.SU2", "NDIME= 2\n")
    assert adapter.detect_source(mesh, info)
    assert info.format == "su2"
