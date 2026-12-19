
#include "cfdx/physics/steady_incompressible_solver.h"
#include "cfdx/physics/bfs_convergence_accelerator.h"
#include "cfdx/physics/coupled_matrix_capture_v16.h"
#include "cfdx/physics/coupled_fingerprint_v40.h"
#include "cfdx/physics/production_boundary_contract.h"
#include "cfdx/core/boundary/profile_csv.h"
#include "cfdx/physics/continuation.h"
#include "cfdx/physics/production_energy_stage.h"
#include "cfdx/physics/production_turbulence_contract.h"
#include "cfdx/physics/production_sst_thermal_coupling.h"
#include "cfdx/physics/production_radiation_contract.h"
#include "cfdx/physics/production_radiation_s2s_stage.h"
#include "cfdx/physics/production_buoyancy_stage.h"
#include "cfdx/io/gmsh/gmsh_importer.h"
#include "cfdx/io/hdf5/hdf5_reader.h"
#include "cfdx/io/hdf5/case_hdf5_io.h"
#include "cfdx/io/restart/dat_restart.h"
#include "cfdx/io/probe/probe_csv.h"
#include "cfdx/io/runtime/convergence_history.h"
#include "cfdx/io/runtime/execution_summary.h"
#include "cfdx/io/vtu/vtu_writer.h"
#include "cfdx/physics/production_time_contract.h"
#include "cfdx/physics/wall_quadratic_forces.h"
#include "cfdx/physics/thermohydraulic_observables.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <csignal>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <limits>
#include <iostream>
#include <map>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#if defined(CFDX_HAS_HDF5) && CFDX_HAS_HDF5
#include <hdf5.h>
#endif

using namespace cfdx::core;
using namespace cfdx::io;
using namespace cfdx::physics;

namespace {
// A CFDX case with a generic .h5 name MUST NOT silently take the mesh-only
// loader: that route omits its physical BCs and can falsely converge at U=0.
// Inspect only the root metadata. Ordinary HDF5 meshes stay supported.
inline bool hdf5_contains_case_setup(const std::string& path)
{
#if defined(CFDX_HAS_HDF5) && CFDX_HAS_HDF5
    hid_t file = -1;
    H5E_BEGIN_TRY { file = H5Fopen(path.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT); }
    H5E_END_TRY;
    if (file < 0) return false; // Mesh importer gives the canonical error.
    const htri_t attribute = H5Aexists(file, "case_setup_json");
    (void)H5Fclose(file);
    if (attribute < 0)
        throw std::runtime_error("production solver: cannot inspect HDF5 case metadata");
    return attribute > 0;
#else
    (void)path;
    return false;
#endif
}

volatile std::sig_atomic_t g_stop_requested = 0;

void handle_stop_signal(int) noexcept
{
    g_stop_requested = 1;
}

struct Options {
    std::string mesh;
    std::filesystem::path output_dir;
    std::filesystem::path restart;
    std::size_t iterations = 2;
    // When --iterations is given explicitly it is authoritative and must be
    // able to raise the iteration budget above the case-level cap; the cap
    // only applies to the implicit default.
    bool iterations_set = false;
    bool adaptive_convergence = false;
    bool initial_velocity_field = false;
    bool initial_pressure_field = false;
    bool initial_sst_fields = false;
    bool initial_face_mass_flux = false;
    bool experimental_momentum_first_continuation = false;
    bool wall_forces_quadratic = false;
    // Explicit opt-in only; this path remains experimental and unqualified.
    bool experimental_sst = false;
    bool sst_implicit_production = false;
    bool sst_provisional = false;
    bool sst_coupled_2x2 = false;
    bool sst_pseudo_transient = false;
    bool v17_pseudo_momentum = false;
    double v17_pseudo_initial_cfl = 0.0;
    double v17_pseudo_min_cfl = 0.0;
    double v17_pseudo_max_cfl = 0.0;
    double v17_pseudo_growth = 0.0;
    double v17_pseudo_shrink = 0.0;
    // Explicit opt-in only; simpler k-epsilon alternative to SST with wall functions.
    bool experimental_kepsilon = false;
    bool benchmark_export = false;
    bool preflight_numerics = false;
    std::string high_low_checkpoint_prefix;
    // Opt-in exact pressure CSR capture for production BFS and other cases.
    std::string pressure_replay_prefix;
    std::vector<std::size_t> pressure_replay_iterations;
    // BFS convergence accelerator: PETSc/OpenFOAM-inspired settings.
    bool bfs_converged = false;
    bool bfs_fieldsplit = false;
    bool bfs_pimple = false;
    std::vector<IncompressiblePointProbe> probes;
    std::filesystem::path probe_csv;
    bool probe_stream = false;    bool cell_hotspots = false;
    bool cell_map_full = false;
    std::size_t cell_hotspots_every = 5;
    std::filesystem::path momentum_budget_csv;
    std::size_t momentum_budget_every = 5;
    bool momentum_budget_all_cells = false;

};

std::string encode_probe_name_hex(const std::string& name)
{
    constexpr char digits[] = "0123456789abcdef";
    std::string encoded;
    encoded.reserve(name.size() * 2);
    for (const char raw_byte : name) {
        const auto byte = static_cast<unsigned char>(raw_byte);
        encoded.push_back(digits[byte >> 4]);
        encoded.push_back(digits[byte & 0x0f]);
    }
    return encoded;
}


// Parses `--probe <name>:<x>,<y>,<z>:<field>`.
//
// A probe has to be declarable from a run, otherwise sampling exists only inside
// the C++ API and no run can produce a probe artifact. The field is the probe's
// enum name, so an unsupported one is rejected at parse time rather than
// silently producing a column of the wrong quantity.
IncompressiblePointProbe parse_probe(const std::string& spec)
{
    const auto first = spec.find(':');
    if (first == std::string::npos)
        throw std::invalid_argument("--probe expects <name>:<x>,<y>,<z>:<field>");
    const auto second = spec.find(':', first + 1);
    if (second == std::string::npos)
        throw std::invalid_argument("--probe expects <name>:<x>,<y>,<z>:<field>");
    const std::string name = spec.substr(0, first);
    if (name.empty())
        throw std::invalid_argument("--probe name must not be empty");

    std::vector<double> coordinates;
    const std::string point = spec.substr(first + 1, second - first - 1);
    std::size_t begin = 0;
    while (begin <= point.size()) {
        const auto comma = point.find(',', begin);
        const std::string token = point.substr(
            begin, comma == std::string::npos ? std::string::npos : comma - begin);
        try {
            coordinates.push_back(std::stod(token));
        } catch (const std::exception&) {
            throw std::invalid_argument("--probe coordinates must be numeric: " + token);
        }
        if (comma == std::string::npos) break;
        begin = comma + 1;
    }
    if (coordinates.size() != 3)
        throw std::invalid_argument("--probe expects exactly three coordinates");

    const std::string field_name = spec.substr(second + 1);
    IncompressibleProbeField field;
    if (field_name == "p" || field_name == "pressure")
        field = IncompressibleProbeField::PRESSURE;
    else if (field_name == "u_x")
        field = IncompressibleProbeField::U_X;
    else if (field_name == "u_y")
        field = IncompressibleProbeField::U_Y;
    else if (field_name == "u_z")
        field = IncompressibleProbeField::U_Z;
    else if (field_name == "u_mag" || field_name == "u_magnitude")
        field = IncompressibleProbeField::U_MAGNITUDE;
    else
        throw std::invalid_argument(
            "--probe field must be one of p, u_x, u_y, u_z, u_mag: " + field_name);

    IncompressiblePointProbe probe;
    probe.name = name;
    probe.location = Vec3{coordinates[0], coordinates[1], coordinates[2]};
    probe.field = field;
    return probe;
}


struct LoadedCaseNumerics {
    bool from_case = false;
};

void apply_explicit_case_numerics(
    const cfdx::io::CaseSetup& setup,
    IncompressibleSolverControls& controls)
{
    if (!setup.has_explicit_numerics || !setup.numerical_report.valid())
        throw std::invalid_argument(
            "production solver requires a valid explicit numerics.selection block");

    bool pressure_velocity_selected = false;
    bool convection_selected = false;
    bool gradient_selected = false;
    bool schur_selected = false;
    for (const auto& selection : setup.numerical_report.resolved) {
        if (selection.family == NumericalMethodFamily::PressureVelocity) {
            pressure_velocity_selected = true;
            if (selection.method_id == "pressure_velocity.simple")
                controls.algorithm = PressureVelocityAlgorithm::SIMPLE;
            else if (selection.method_id == "pressure_velocity.simplec")
                controls.algorithm = PressureVelocityAlgorithm::SIMPLEC;
            else if (selection.method_id == "pressure_velocity.piso")
                controls.algorithm = PressureVelocityAlgorithm::PISO;
            else if (selection.method_id == "pressure_velocity.pimple")
                controls.algorithm = PressureVelocityAlgorithm::PIMPLE;
            else if (selection.method_id == "pressure_velocity.fractional_step")
                controls.algorithm = PressureVelocityAlgorithm::FRACTIONAL_STEP;
            else if (selection.method_id == "pressure_velocity.coupled")
                controls.algorithm = PressureVelocityAlgorithm::COUPLED;
            else
                throw std::invalid_argument(
                    "unsupported resolved pressure-velocity selection: " +
                    selection.method_id);
        } else if (selection.family == NumericalMethodFamily::Gradient) {
            gradient_selected = true;
            if (selection.method_id != "gradient.gauss_cell")
                throw std::invalid_argument(
                    "production solver does not yet consume resolved gradient selection: " +
                    selection.method_id);
        } else if (selection.family == NumericalMethodFamily::Convection) {
            convection_selected = true;
            if (selection.method_id == "convection.upwind")
                controls.convection_scheme = ConvectionScheme::UPWIND;
            else if (selection.method_id == "convection.second_order_upwind")
                controls.convection_scheme = ConvectionScheme::SECOND_ORDER_UPWIND;
            else if (selection.method_id.rfind("convection.tvd.", 0) == 0)
                controls.convection_scheme = ConvectionScheme::TVD;
            else
                throw std::invalid_argument(
                    "unsupported resolved convection selection: " +
                    selection.method_id);
        } else if (selection.family == NumericalMethodFamily::LinearSolver) {
            if (selection.method_id == "linear.cg") {
                controls.momentum_linear_solver.krylov = KrylovModel::CG;
                controls.pressure_linear_solver.krylov = KrylovModel::CG;
                controls.coupled_linear_solver.krylov = KrylovModel::CG;
            } else if (selection.method_id == "linear.bicgstab") {
                controls.momentum_linear_solver.krylov = KrylovModel::BiCGStab;
                controls.pressure_linear_solver.krylov = KrylovModel::BiCGStab;
                controls.coupled_linear_solver.krylov = KrylovModel::BiCGStab;
            } else if (selection.method_id == "linear.gmres") {
                controls.momentum_linear_solver.krylov = KrylovModel::GMRES;
                controls.pressure_linear_solver.krylov = KrylovModel::GMRES;
                controls.coupled_linear_solver.krylov = KrylovModel::GMRES;
            } else if (selection.method_id == "linear.fgmres") {
                controls.momentum_linear_solver.krylov = KrylovModel::FGMRES;
                controls.pressure_linear_solver.krylov = KrylovModel::FGMRES;
                controls.coupled_linear_solver.krylov = KrylovModel::FGMRES;
            } else {
                throw std::invalid_argument(
                    "unsupported resolved linear-solver selection: " +
                    selection.method_id);
            }
        } else if (selection.family == NumericalMethodFamily::Initialization) {
            if (selection.method_id == "initialization.provided") {
                controls.initialization.mode = InitializationMode::Provided;
            } else if (selection.method_id == "initialization.uniform") {
                controls.initialization.mode = InitializationMode::Uniform;
            } else if (selection.method_id == "initialization.restart") {
                controls.initialization.mode = InitializationMode::Restart;
            } else {
                throw std::invalid_argument(
                    "unsupported resolved initialization selection: " +
                    selection.method_id);
            }
        } else if (selection.family == NumericalMethodFamily::Temporal) {
            throw std::invalid_argument(
                "steady production solver does not consume a temporal selection: " +
                selection.method_id);
        } else if (selection.family == NumericalMethodFamily::Schur) {
            schur_selected = true;
            if (selection.method_id.rfind("schur.", 0) != 0)
                throw std::invalid_argument(
                    "unsupported resolved Schur selection: " + selection.method_id);
            CoupledSchurModel model = CoupledSchurModel::BlockLocal;
            if (!parse_coupled_schur_model(selection.method_id.substr(6), model))
                throw std::invalid_argument(
                    "unsupported resolved Schur selection: " + selection.method_id);
            controls.coupling.schur_model = model;
        } else if (selection.family == NumericalMethodFamily::Preconditioner) {
            PreconditionerModel model = PreconditionerModel::Auto;
            if (selection.method_id == "preconditioner.native_amg")
                model = PreconditionerModel::NativeAMG;
            else if (selection.method_id == "preconditioner.smoothed_aggregation_amg")
                model = PreconditionerModel::SmoothedAggregationAMG;
            else if (selection.method_id == "preconditioner.native_fieldsplit")
                model = PreconditionerModel::NativeFieldSplit;
            else if (selection.method_id == "preconditioner.coupled_block_schur")
                model = PreconditionerModel::CoupledBlockSchur;
            else if (selection.method_id == "preconditioner.pcd")
                model = PreconditionerModel::PCD;
            else if (selection.method_id == "preconditioner.mgr")
                model = PreconditionerModel::MGR;
            else if (selection.method_id == "preconditioner.braess_sarazin")
                model = PreconditionerModel::BraessSarazin;
            else
                throw std::invalid_argument(
                    "unsupported resolved preconditioner selection: " +
                    selection.method_id);
            controls.momentum_linear_solver.preconditioner = model;
            controls.pressure_linear_solver.preconditioner = model;
            controls.coupled_linear_solver.preconditioner = model;
        }
    }

    if (!pressure_velocity_selected)
        throw std::invalid_argument(
            "case numerics.selection does not select pressure_velocity");
    if (!convection_selected)
        throw std::invalid_argument(
            "case numerics.selection does not select convection");
    if (!gradient_selected)
        throw std::invalid_argument(
            "case numerics.selection does not select a consumed gradient method");
    if (controls.algorithm == PressureVelocityAlgorithm::COUPLED && !schur_selected)
        throw std::invalid_argument(
            "coupled production solver requires an explicit Schur numerical selection");
}

// Writes a text artifact atomically: the payload goes to a temporary
// sibling first and is then renamed, so a reader never observes a
// half-written artifact.
void write_text_file_atomic(
    const std::filesystem::path& path, const std::string& content)
{
    auto temporary = path;
    temporary += ".tmp";
    {
        std::ofstream out(temporary, std::ios::binary | std::ios::trunc);
        if (!out)
            throw std::runtime_error(
                "production solver: cannot open " + temporary.string());
        out << content;
        if (!out)
            throw std::runtime_error(
                "production solver: cannot write " + temporary.string());
    }
    std::filesystem::rename(temporary, path);
}

// JSON string escaping: patch names come from the case/mesh and are not
// guaranteed to be JSON-safe. Quotes, backslashes and control characters
// are escaped; everything else passes through as UTF-8. Without this, a
// patch name like a"b would produce an artifact no parser can read.
std::string json_escape(const std::string& text)
{
    static const char* hex = "0123456789abcdef";
    std::string out;
    out.reserve(text.size() + 2);
    for (const char c : text) {
        switch (c) {
        case '"': out += "\\\""; break;
        case '\\': out += "\\\\"; break;
        case '\b': out += "\\b"; break;
        case '\f': out += "\\f"; break;
        case '\n': out += "\\n"; break;
        case '\r': out += "\\r"; break;
        case '\t': out += "\\t"; break;
        default: {
            const auto uc = static_cast<unsigned char>(c);
            if (uc < 0x20) {
                out += "\\u00";
                out += hex[(uc >> 4) & 0xF];
                out += hex[uc & 0xF];
            } else {
                out += c;
            }
            break;
        }
        }
    }
    return out;
}

// JSON number: a non-finite double must never serialize as NaN/Infinity,
// which are not valid JSON numbers. It becomes null so the artifact stays
// machine-readable in every failure mode while the explicit convergence
// gates carry the actual failure.
std::string json_number(double value)
{
    if (!std::isfinite(value))
        return "null";
    std::ostringstream out;
    out << std::setprecision(17) << value;
    return out.str();
}

// Machine-readable convergence history of the T2 energy stage. The
// independent conservation residual is reported per iteration so the
// artifact carries the audit, not only the assembled residual. The
// blocking gates (linear, global balance, local balance) and their
// normalization scale are explicit: a reader can reconstruct why a run
// was declared converged or not without re-running the audit.
std::string energy_convergence_json(
    const ProductionEnergyStageResult& energy)
{
    std::ostringstream out;
    out << "{\n";
    out << "  \"converged\": " << (energy.converged ? "true" : "false")
        << ",\n";
    out << "  \"linear_solver_converged\": "
        << (energy.linear_solver_converged ? "true" : "false") << ",\n";
    out << "  \"linear_solver_status\": " << energy.linear_solver_status << ",\n";
    out << "  \"linear_residual_relative\": "
        << json_number(energy.linear_residual_relative) << ",\n";
    out << "  \"global_energy_balance_passed\": "
        << (energy.global_energy_balance_passed ? "true" : "false") << ",\n";
    out << "  \"local_energy_balance_passed\": "
        << (energy.local_energy_balance_passed ? "true" : "false") << ",\n";
    out << "  \"temperature_admissibility_passed\": "
        << (energy.temperature_admissibility_passed ? "true" : "false") << ",\n";
    out << "  \"nonpositive_temperature\": " << energy.nonpositive_temperature
        << ",\n";
    out << "  \"iterations\": " << energy.iterations << ",\n";
    out << "  \"independent_conservation_residual\": "
        << json_number(energy.independent_conservation_residual) << ",\n";
    out << "  \"independent_conservation_normalized\": "
        << json_number(energy.independent_conservation_normalized) << ",\n";
    out << "  \"audit_power_scale\": "
        << json_number(energy.audit_power_scale) << ",\n";
    out << "  \"global_balance_normalized\": "
        << json_number(energy.global_balance_normalized) << ",\n";
    out << "  \"max_cell_residual\": "
        << json_number(energy.max_cell_residual) << ",\n";
    out << "  \"worst_cell\": " << energy.worst_cell << ",\n";
    out << "  \"local_balance_normalized\": "
        << json_number(energy.local_balance_normalized) << ",\n";
    out << "  \"max_cell_residual_normalized\": "
        << json_number(energy.max_cell_residual_normalized) << ",\n";
    out << "  \"worst_cell_normalized\": "
        << energy.worst_cell_normalized << ",\n";
    out << "  \"nonfinite_faces\": " << energy.nonfinite_faces << ",\n";
    out << "  \"nonfinite_cells\": " << energy.nonfinite_cells << ",\n";
    out << "  \"history\": [\n";
    for (std::size_t i = 0; i < energy.history.size(); ++i) {
        const auto& entry = energy.history[i];
        out << "    {\"iteration\": " << entry.iteration
            << ", \"residual\": " << json_number(entry.residual)
            << ", \"backward_error\": "
            << json_number(entry.backward_error)
            << ", \"linear_residual_relative\": "
            << json_number(entry.linear_residual_relative)
            << ", \"linear_solver_status\": " << entry.linear_solver_status
            << ", \"linear_solver_converged\": "
            << (entry.linear_solver_converged ? "true" : "false")
            << ", \"independent_conservation_normalized\": "
            << json_number(entry.independent_conservation_normalized)
            << "}";
        out << (i + 1 == energy.history.size() ? "\n" : ",\n");
    }
    out << "  ]\n";
    out << "}\n";
    return out.str();
}

// Machine-readable physical summary of the T2 energy stage: temperature
// extrema, source and boundary power, and per-patch fluxes (positive
// leaving the domain).
std::string energy_summary_json(const ProductionEnergyStageResult& energy)
{
    std::ostringstream out;
    out << "{\n";
    out << "  \"min_temperature\": "
        << json_number(energy.min_temperature) << ",\n";
    out << "  \"max_temperature\": "
        << json_number(energy.max_temperature) << ",\n";
    out << "  \"total_source_power\": "
        << json_number(energy.total_source_power) << ",\n";
    out << "  \"boundary_flux_out\": "
        << json_number(energy.boundary_flux_out) << ",\n";
    out << "  \"nonfinite_temperature\": " << energy.nonfinite_temperature
        << ",\n";
    out << "  \"nonpositive_temperature\": " << energy.nonpositive_temperature
        << ",\n";
    out << "  \"temperature_admissibility_passed\": "
        << (energy.temperature_admissibility_passed ? "true" : "false") << ",\n";
    out << "  \"volumetric_power\": "
        << json_number(energy.volumetric_power) << ",\n";
    out << "  \"patches\": [\n";
    std::size_t index = 0;
    for (const auto& entry : energy.patch_flux_out) {
        out << "    {\"name\": \"" << json_escape(entry.first)
            << "\", \"flux_out\": " << json_number(entry.second) << "}";
        out << (++index == energy.patch_flux_out.size() ? "\n" : ",\n");
    }
    out << "  ]\n";
    out << "}\n";
    return out.str();
}

// JSON summary of the external S2S radiation + energy iteration (issue
// #885 step 3): the coupled fixed-point verdict, its separate blocking
// criteria (unrelaxed radiative fixed-point residual, wall-temperature
// stationarity), the per-iteration convergence history, and the
// per-surface radiosity data of the final radiative response.
std::string radiation_s2s_json(const ProductionS2SOuterLoopResult& stage)
{
    std::ostringstream out;
    out << "{\n";
    out << "  \"converged\": " << (stage.converged ? 1 : 0) << ",\n";
    out << "  \"fixed_point_flux_passed\": "
        << (stage.fixed_point_flux_passed ? 1 : 0) << ",\n";
    out << "  \"fixed_point_wall_temperature_passed\": "
        << (stage.fixed_point_wall_temperature_passed ? 1 : 0) << ",\n";
    out << "  \"outer_iterations\": " << stage.outer_iterations << ",\n";
    out << "  \"max_flux_fixed_point_normalized\": "
        << json_number(stage.max_flux_fixed_point_normalized) << ",\n";
    out << "  \"max_wall_temperature_change_normalized\": "
        << json_number(stage.max_wall_temperature_change_normalized)
        << ",\n";
    out << "  \"max_wall_temperature_lag\": "
        << json_number(stage.max_wall_temperature_lag) << ",\n";
    out << "  \"outer_history\": [\n";
    for (std::size_t i = 0; i < stage.history.size(); ++i) {
        const auto& entry = stage.history[i];
        out << "    {\"iteration\": " << entry.iteration
            << ", \"energy_converged\": "
            << (entry.energy_converged ? 1 : 0)
            << ", \"radiation_converged\": "
            << (entry.radiation_converged ? 1 : 0)
            << ", \"max_flux_fixed_point_normalized\": "
            << json_number(entry.max_flux_fixed_point_normalized)
            << ", \"max_wall_temperature_change_normalized\": "
            << json_number(entry.max_wall_temperature_change_normalized)
            << "}";
        out << (i + 1 == stage.history.size() ? "\n" : ",\n");
    }
    out << "  ],\n";
    const ProductionS2SRadiationResult& radiation = stage.radiation;
    out << "  \"radiation\": {\n";
    out << "    \"balance_passed\": "
        << (radiation.balance_passed ? 1 : 0) << ",\n";
    out << "    \"surface_identity_passed\": "
        << (radiation.surface_identity_passed ? 1 : 0) << ",\n";
    out << "    \"total_net_power\": "
        << json_number(radiation.total_net_power) << ",\n";
    out << "    \"balance_scale\": "
        << json_number(radiation.balance_scale) << ",\n";
    out << "    \"balance_normalized\": "
        << json_number(radiation.balance_normalized) << ",\n";
    out << "    \"max_surface_identity_normalized\": "
        << json_number(radiation.max_surface_identity_normalized) << ",\n";
    out << "    \"surface_count\": " << radiation.surface_count << ",\n";
    out << "    \"surfaces\": [\n";
    for (std::size_t index = 0; index < radiation.surface_names.size();
         ++index) {
        const std::string& name = radiation.surface_names[index];
        out << "      {\"name\": \"" << json_escape(name)
            << "\", \"area\": " << json_number(radiation.areas[index])
            << ", \"emissivity\": "
            << json_number(radiation.emissivities[index])
            << ", \"wall_temperature\": "
            << json_number(radiation.wall_temperatures[index])
            << ", \"net_flux\": "
            << json_number(radiation.net_flux[index])
            << ", \"net_power\": "
            << json_number(radiation.net_power[index])
            << ", \"injected_heat_flux\": "
            << json_number(radiation.injected_heat_flux.at(name))
            << ", \"applied_heat_flux\": "
            << json_number(radiation.applied_heat_flux.at(name)) << "}";
        out << (index + 1 == radiation.surface_names.size() ? "\n"
                                                            : ",\n");
    }
    out << "    ]\n";
    out << "  }\n";
    out << "}\n";
    return out.str();
}

void write_quadratic_wall_forces(
    const Mesh& mesh,
    const Field<double, Location::CELL>& velocity,
    const Field<double, Location::CELL>& pressure,
    const VelocityBoundaryConditions& velocity_bcs,
    const ScalarBoundaryConditions& pressure_bcs,
    double dynamic_viscosity,
    const std::filesystem::path& output_dir)
{
    if (!(dynamic_viscosity > 0.0) || !std::isfinite(dynamic_viscosity))
        throw std::invalid_argument(
            "quadratic wall forces require finite positive dynamic viscosity");

    const auto geometry = build_fv_geometry(mesh);
    std::vector<double> cell_pressure(mesh.n_cells());
    std::vector<Vec3> cell_velocity(mesh.n_cells());
    for (std::size_t cell = 0; cell < mesh.n_cells(); ++cell) {
        cell_pressure[cell] = pressure(cell);
        cell_velocity[cell] = Vec3{
            velocity(cell, 0), velocity(cell, 1), velocity(cell, 2)};
    }

    std::vector<forces::SurfaceSample> surface;
    std::vector<std::string> wall_patch_names;
    double total_area = 0.0;
    for (std::size_t patch_id = 0;
         patch_id < mesh.boundary().n_patches(); ++patch_id) {
        const auto& patch = mesh.boundary().patch(patch_id);
        if (patch.type != PatchType::WALL)
            continue;

        const auto velocity_it = velocity_bcs.find(patch.name);
        if (velocity_it == velocity_bcs.end() ||
            velocity_it->second.type != VelocityBoundaryCondition::Type::FIXED_VALUE)
            throw std::invalid_argument(
                "quadratic wall forces require prescribed FIXED_VALUE velocity on WALL patch '" +
                patch.name + "'");
        const auto pressure_it = pressure_bcs.find(patch.name);
        if (pressure_it == pressure_bcs.end())
            throw std::invalid_argument(
                "quadratic wall forces have no pressure boundary contract for WALL patch '" +
                patch.name + "'");

        std::vector<double> wall_pressure(mesh.n_faces(), 0.0);
        std::vector<Vec3> wall_velocity(mesh.n_faces());
        for (const auto face : patch.face_ids) {
            if (face >= mesh.n_faces())
                throw std::invalid_argument(
                    "quadratic wall forces: patch face index is out of range");
            const auto owner = mesh.ownership().owner(face);
            if (owner >= mesh.n_cells())
                throw std::invalid_argument(
                    "quadratic wall forces: invalid owner cell");
            if (pressure_it->second.type == ScalarBoundaryType::FIXED_VALUE) {
                wall_pressure[face] = pressure_it->second.value;
            } else if (pressure_it->second.type == ScalarBoundaryType::ZERO_GRADIENT) {
                wall_pressure[face] = pressure(owner);
            } else {
                throw std::invalid_argument(
                    "quadratic wall forces do not support FIXED_GRADIENT pressure on WALL patch '" +
                    patch.name + "'");
            }
            wall_velocity[face] = velocity_it->second.value;
        }

        auto patch_surface = reconstruct_quadratic_wall_surface(
            mesh, geometry, patch_id, cell_pressure, cell_velocity,
            wall_pressure, wall_velocity, dynamic_viscosity, 4);
        for (const auto& sample : patch_surface)
            total_area += sample.area;
        surface.insert(surface.end(), patch_surface.begin(), patch_surface.end());
        wall_patch_names.push_back(patch.name);
    }

    if (surface.empty() || !(total_area > 0.0) || !std::isfinite(total_area))
        throw std::invalid_argument(
            "quadratic wall forces found no finite, positive-area WALL surface");

    // The artifact reports dimensional forces/moments only. A user-defined
    // rho_inf/U_inf/reference area is required before publishing Cd/Cl/Cm.
    forces::Reference reference;
    reference.area = total_area;
    reference.length = 1.0;
    reference.pressure_ref = 0.0;
    const auto integrated = forces::integrate(surface, reference);

    std::ostringstream out;
    out << "{\n"
        << "  \"format\": \"CFDX-WALL-FORCES\",\n"
        << "  \"schema_version\": 1,\n"
        << "  \"method\": \"quadratic_wls_3d\",\n"
        << "  \"normal_convention\": \"body_to_fluid\",\n"
        << "  \"pressure_reference_pa\": 0,\n"
        << "  \"moment_center_m\": [0, 0, 0],\n"
        << "  \"force_definition\": \"fluid_on_body = -p*n_body + tau*n_body\",\n"
        << "  \"dynamic_viscosity_pa_s\": " << json_number(dynamic_viscosity) << ",\n"
        << "  \"surface_face_count\": " << surface.size() << ",\n"
        << "  \"surface_area_m2\": " << json_number(total_area) << ",\n"
        << "  \"wall_patches\": [";
    for (std::size_t i = 0; i < wall_patch_names.size(); ++i) {
        if (i != 0) out << ", ";
        out << "\"" << json_escape(wall_patch_names[i]) << "\"";
    }
    out << "],\n"
        << "  \"pressure_force_n\": ["
        << json_number(integrated.pressure_force.x) << ", "
        << json_number(integrated.pressure_force.y) << ", "
        << json_number(integrated.pressure_force.z) << "],\n"
        << "  \"viscous_force_n\": ["
        << json_number(integrated.viscous_force.x) << ", "
        << json_number(integrated.viscous_force.y) << ", "
        << json_number(integrated.viscous_force.z) << "],\n"
        << "  \"total_force_n\": ["
        << json_number(integrated.total_force.x) << ", "
        << json_number(integrated.total_force.y) << ", "
        << json_number(integrated.total_force.z) << "],\n"
        << "  \"total_moment_nm\": ["
        << json_number(integrated.total_moment.x) << ", "
        << json_number(integrated.total_moment.y) << ", "
        << json_number(integrated.total_moment.z) << "],\n"
        << "  \"nondimensional_coefficients\": null\n"
        << "}\n";
    write_text_file_atomic(output_dir / "wall_forces.json", out.str());
    std::cout << "Quadratic 3-D wall forces: " << surface.size()
              << " faces, area " << total_area
              << " m2; wrote wall_forces.json\n";
}

Options parse(int argc, char** argv)
{
    Options o;
    for (int i = 1; i < argc; ++i) {
        const std::string arg = argv[i];
        auto value = [&](const char* name) -> std::string {
            if (i + 1 >= argc) throw std::invalid_argument(std::string("missing value for ") + name);
            return argv[++i];
        };
        if (arg == "--mesh") o.mesh = value("--mesh");
        else if (arg == "--output-dir") o.output_dir = value("--output-dir");
        else if (arg == "--restart") o.restart = value("--restart");
        else if (arg == "--iterations") {
            o.iterations = std::stoull(value("--iterations"));
            o.iterations_set = true;
        }
        else if (arg == "--adaptive-convergence") o.adaptive_convergence = true;
        else if (arg == "--initial-velocity-field") o.initial_velocity_field = true;
        else if (arg == "--initial-pressure-field") o.initial_pressure_field = true;
        else if (arg == "--initial-sst-fields") o.initial_sst_fields = true;
        else if (arg == "--initial-face-mass-flux") o.initial_face_mass_flux = true;
        else if (arg == "--experimental-momentum-first-continuation")
            o.experimental_momentum_first_continuation = true;
        else if (arg == "--wall-forces-quadratic") o.wall_forces_quadratic = true;
        else if (arg == "--experimental-sst") o.experimental_sst = true;
        else if (arg == "--sst-implicit-production") o.sst_implicit_production = true;
        else if (arg == "--sst-provisional") o.sst_provisional = true;
        else if (arg == "--sst-coupled-2x2") o.sst_coupled_2x2 = true;
        else if (arg == "--sst-pseudo-transient") o.sst_pseudo_transient = true;
        else if (arg == "--v17-pseudo-momentum") o.v17_pseudo_momentum = true;
        else if (arg == "--v17-pseudo-initial-cfl") {
            std::size_t used = 0;
            try { o.v17_pseudo_initial_cfl = std::stod(value("--v17-pseudo-initial-cfl"), &used); }
            catch (const std::exception&) { throw std::invalid_argument("--v17-pseudo-initial-cfl must be a number"); }
        }
        else if (arg == "--v17-pseudo-min-cfl") {
            std::size_t used = 0;
            try { o.v17_pseudo_min_cfl = std::stod(value("--v17-pseudo-min-cfl"), &used); }
            catch (const std::exception&) { throw std::invalid_argument("--v17-pseudo-min-cfl must be a number"); }
        }
        else if (arg == "--v17-pseudo-max-cfl") {
            std::size_t used = 0;
            try { o.v17_pseudo_max_cfl = std::stod(value("--v17-pseudo-max-cfl"), &used); }
            catch (const std::exception&) { throw std::invalid_argument("--v17-pseudo-max-cfl must be a number"); }
        }
        else if (arg == "--v17-pseudo-growth") {
            std::size_t used = 0;
            try { o.v17_pseudo_growth = std::stod(value("--v17-pseudo-growth"), &used); }
            catch (const std::exception&) { throw std::invalid_argument("--v17-pseudo-growth must be a number"); }
        }
        else if (arg == "--v17-pseudo-shrink") {
            std::size_t used = 0;
            try { o.v17_pseudo_shrink = std::stod(value("--v17-pseudo-shrink"), &used); }
            catch (const std::exception&) { throw std::invalid_argument("--v17-pseudo-shrink must be a number"); }
        }
        else if (arg == "--experimental-kepsilon") o.experimental_kepsilon = true;
        else if (arg == "--benchmark-export") o.benchmark_export = true;
        else if (arg == "--preflight-numerics") o.preflight_numerics = true;
        else if (arg == "--high-low-checkpoint-prefix")
            o.high_low_checkpoint_prefix = value("--high-low-checkpoint-prefix");
        else if (arg == "--pressure-replay-prefix")
            o.pressure_replay_prefix = value("--pressure-replay-prefix");
        else if (arg == "--pressure-replay-iterations")
            o.pressure_replay_iterations = cfdx::core::parse_linear_capture_iterations(
                value("--pressure-replay-iterations"));
        else if (arg == "--bfs-converged") o.bfs_converged = true;
        else if (arg == "--bfs-fieldsplit") o.bfs_fieldsplit = true;
        else if (arg == "--bfs-pimple") o.bfs_pimple = true;
        else if (arg == "--probe") o.probes.push_back(parse_probe(value("--probe")));
        else if (arg == "--probe-csv") o.probe_csv = value("--probe-csv");
        else if (arg == "--probe-stream") o.probe_stream = true;
        else if (arg == "--cell-hotspots") o.cell_hotspots = true;
        else if (arg == "--cell-map-full") { o.cell_map_full = true; o.cell_hotspots = true; }
        else if (arg == "--cell-hotspots-every") {
            const auto raw = value("--cell-hotspots-every");
            std::size_t used = 0;
            try { o.cell_hotspots_every = std::stoull(raw, &used); }
            catch (const std::exception&) {
                throw std::invalid_argument("invalid --cell-hotspots-every");
            }
            if (used != raw.size() || o.cell_hotspots_every < 1 || o.cell_hotspots_every > 100000)
                throw std::invalid_argument("--cell-hotspots-every must be in [1,100000]");
        }
        else if (arg == "--momentum-budget-csv")
            o.momentum_budget_csv = value("--momentum-budget-csv");
        else if (arg == "--momentum-budget-every") {
            const auto raw = value("--momentum-budget-every");
            std::size_t used = 0;
            try { o.momentum_budget_every = std::stoull(raw, &used); }
            catch (const std::exception&) {
                throw std::invalid_argument("invalid --momentum-budget-every");
            }
            if (used != raw.size() || o.momentum_budget_every < 1 ||
                o.momentum_budget_every > 100000)
                throw std::invalid_argument("--momentum-budget-every must be in [1,100000]");
        }
        else if (arg == "--momentum-budget-all-cells")
            o.momentum_budget_all_cells = true;
        else if (arg == "--help") {
            std::cout << "cfdx_production_solver --mesh PATH --output-dir DIR "
                         "[--restart DAT] [--iterations N] [--adaptive-convergence]\n"
                         "  [--initial-velocity-field] (initialize U from /fields/vector/U)\n"
                         "  [--initial-pressure-field] (initialize p from /fields/scalar/p; requires imported U)\n"
                         "  [--initial-sst-fields] (initial k and omega from /fields/scalar)\n"
                         "  [--initial-face-mass-flux] (projected /fields/face/mdot; requires initial velocity)\n"
                         "  [--experimental-momentum-first-continuation] (momentum-only then strict SST; NOT qualified)\n"
                         "  [--wall-forces-quadratic] (opt-in 3-D quadratic WLS wall-force artifact; rank-deficient stencils fail)\n"
                         "  [--experimental-sst] (explicit experimental k-omega SST opt-in; not qualified)\n"
                         "  [--sst-implicit-production] (linearize production P_k implicitly; opt-in)\n"
                         "  [--sst-provisional] (loose coupling: SST progresses per outer step)\n"
                         "  [--sst-coupled-2x2] (coupled 2x2 k/omega Newton solver with cross terms)\n"
                         "  [--sst-pseudo-transient] (pseudo-time stepping on k/omega; relaxed tolerance)\n"
                         "  [--v17-pseudo-momentum] (pseudo-time stepping on momentum; stabilizes pressure-velocity)\n"
                         "  [--v17-pseudo-initial-cfl VAL] (initial pseudo-CFL for momentum, default 0.3)\n"
                         "  [--v17-pseudo-min-cfl VAL] (minimum pseudo-CFL, default 0.03)\n"
                         "  [--v17-pseudo-max-cfl VAL] (maximum pseudo-CFL, default 3.0)\n"
                         "  [--experimental-kepsilon] (explicit experimental k-epsilon with wall functions; not qualified)\n"
                         "  [--benchmark-export] (raw cell/face CSV, wall shear diagnostic and mass balance)\n"
                         "  [--preflight-numerics] (resolve case numerical methods without solving)\n"
                         "  [--high-low-checkpoint-prefix PATH] (DAT6 per committed high/low iteration)\n"
                         "  [--pressure-replay-prefix PATH --pressure-replay-iterations 1,20]\n"
                         "    (diagnostic post-gauge pressure CSR, RHS, initial guess; opt-in)\n"
                         "  [--probe <name>:<x>,<y>,<z>:<field>]... [--probe-csv PATH]\n"
                         "  probe field: p | u_x | u_y | u_z | u_mag\n"
                         "  [--bfs-converged] (PETSc/OpenFOAM-inspired converged BFS settings)\n"
                         "  [--bfs-fieldsplit] (PETSc PCFIELDSPLIT Full Schur for coupled U-p)\n"
                          "  [--bfs-pimple] (OpenFOAM-style PIMPLE multiple pressure correctors)\n"
                          ;
            std::cout << "  --cell-hotspots [--cell-hotspots-every N] (accepted-state residual trace)\n"
                          "  --cell-map-full (opt-in bounded binary per-cell residual maps)\n";
            std::cout << "  --probe-stream emits committed samples as CFDX_PROBE_SAMPLE_V1 stdout records\n";
            std::cout << "  --momentum-budget-csv FILE [--momentum-budget-every N]\n"
                         "    (accepted-state signed face/CSR momentum budget; top 12 cells by default)\n"
                         "  --momentum-budget-all-cells (export every cell; requires --momentum-budget-csv)\n";
            std::exit(0);
        } else {
            throw std::invalid_argument("unknown option: " + arg);
        }
    }
    if (o.mesh.empty() || o.output_dir.empty() || o.iterations == 0)
        throw std::invalid_argument("--mesh, --output-dir and positive --iterations are required");
    // Asking for an export with nothing to sample would otherwise produce an
    // empty file, or worse a file with a header and no data.
    if (!o.probe_csv.empty() && o.probes.empty())
        throw std::invalid_argument("--probe-csv requires at least one --probe");
    if (o.momentum_budget_all_cells && o.momentum_budget_csv.empty())
        throw std::invalid_argument("--momentum-budget-all-cells requires --momentum-budget-csv");
    if (!o.momentum_budget_csv.empty() &&
        (o.momentum_budget_csv.is_absolute() ||
         o.momentum_budget_csv.has_parent_path() ||
         o.momentum_budget_csv.filename() != o.momentum_budget_csv))
        throw std::invalid_argument(
            "--momentum-budget-csv must be a filename inside --output-dir");
    if (o.probe_stream && o.probes.empty())
        throw std::invalid_argument("--probe-stream requires at least one --probe");
    if (o.pressure_replay_prefix.empty() != o.pressure_replay_iterations.empty())
        throw std::invalid_argument(
            "--pressure-replay-prefix and --pressure-replay-iterations must be supplied together");
    for (std::size_t i = 0; i < o.probes.size(); ++i)
        for (std::size_t j = i + 1; j < o.probes.size(); ++j)
            if (o.probes[i].name == o.probes[j].name)
                throw std::invalid_argument("duplicate probe name: " + o.probes[i].name);
    std::filesystem::create_directories(o.output_dir);
    return o;
}
}

// ---------------------------------------------------------------------------
// Read a two-column CSV (coord,value) for an inlet spatial profile.
// First line is treated as a header if it does not parse as two doubles.
// Returns a TableOverSpaceValueProvider over axis (default y).
// ---------------------------------------------------------------------------
static std::shared_ptr<const cfdx::core::ValueProvider>
read_inlet_profile(const std::string& path, int axis) {
    return cfdx::core::read_spatial_profile_csv(path, axis);
}

int main(int argc, char** argv)
{
    std::signal(SIGINT, handle_stop_signal);
    std::signal(SIGTERM, handle_stop_signal);
    std::filesystem::path execution_output_dir;
    std::optional<IncompressibleSolveResult> execution_result;
    try {
        const Options options = parse(argc, argv);
        execution_output_dir = options.output_dir;
        Mesh mesh;
        const std::string mesh_path = options.mesh;
        CaseSetup case_setup;
        SourceInfo case_source;
        GapAnalysis case_gap;
        // A CFDX case is distinct from a generic mesh HDF5 file.  The
        // suffix is 8 characters (".cfdx.h5"); the previous 9-character
        // check could never match a valid case path and silently routed
        // .cfdx.h5 files through the mesh-only HDF5 reader.  That bypassed
        // case numerics, boundary conditions and initialization metadata.
        const bool is_case_hdf5 =
            mesh_path.size() >= 8 &&
            mesh_path.substr(mesh_path.size() - 8) == ".cfdx.h5";
        bool ok = false;
        if (is_case_hdf5) {
            ok = read_case_cfdx_h5(mesh_path, mesh, case_source, case_setup, case_gap);
            if (!ok)
                throw std::runtime_error("production solver: CFDX case load failed");
        } else if (mesh_path.size() >= 3 &&
                   mesh_path.substr(mesh_path.size() - 3) == ".h5") {
            if (hdf5_contains_case_setup(mesh_path))
                throw std::invalid_argument(
                    "production solver: HDF5 contains case_setup_json but file "
                    "does not end in .cfdx.h5; rename it to load the physical case "
                    "(case boundaries/initialization must not be ignored)");
            ok = read_mesh_hdf5(mesh_path, mesh);
        } else {
            ok = gmsh::import_gmsh_mesh(mesh_path, mesh);
        }
        if (!ok || mesh.n_cells() == 0)
            throw std::runtime_error("production solver: mesh import failed");
        if (options.experimental_sst && !is_case_hdf5)
            throw std::invalid_argument(
                "production solver: --experimental-sst requires a .cfdx.h5 case");

        // The declared energy model is validated fail-closed as soon as the
        // case is loaded, before any expensive flow computation: an unknown
        // or unsupported declaration must fail the run up front instead of
        // being discovered after the carrier solve, even when the energy
        // stage itself would not run. The buoyant model additionally
        // requires its coupling declarations (gravity vector, thermal
        // expansion coefficient, reference temperature) to be valid at
        // load time; the flow-energy buoyancy outer loop below is the only
        // solver path that may run it.
        if (is_case_hdf5) {
            validate_production_steady_time_selection(case_setup, "production solver");
            validate_production_turbulence_selection(
                case_setup, options.experimental_sst, options.experimental_kepsilon);
            validate_production_energy_model(case_setup);
            validate_production_radiation_selection(case_setup);
            validate_production_buoyancy_model(case_setup);
            // Supported-by-this-executable gate: the schema accepts more
            // energy models than this incompressible frozen-flow solver
            // implements. "solid_conduction" needs the dedicated thermal
            // solver and "compressible" needs a compressible solver;
            // running this executable on them would silently compute a
            // different physics than the case declares (an incompressible
            // isothermal flow), so they are rejected with an explicit
            // routing message instead of being accepted and ignored.
            if (case_setup.energy_model == "solid_conduction")
                throw std::invalid_argument(
                    "production solver: energy_model 'solid_conduction' is "
                    "not solved by this executable; use the dedicated "
                    "thermal solver");
            if (case_setup.energy_model == "compressible")
                throw std::invalid_argument(
                    "production solver: energy_model 'compressible' is not "
                    "solved by this executable (incompressible carrier "
                    "only); use a compressible solver for this case");
        }

        if (options.preflight_numerics) {
            if (!is_case_hdf5)
                throw std::invalid_argument("--preflight-numerics requires a .cfdx.h5 case");
            IncompressibleSolverControls selection_controls;
            apply_explicit_case_numerics(case_setup, selection_controls);
            std::cout << "Resolved numerical selections:\n"
                      << cfdx::core::format_numerics_report(case_setup.numerical_report);
            return 0;
        }

        if (options.initial_pressure_field && (!options.initial_velocity_field ||
            !options.restart.empty() || !is_case_hdf5))
            throw std::invalid_argument(
                "--initial-pressure-field requires --initial-velocity-field, HDF5, and no DAT restart");
        if (options.initial_sst_fields && (!options.experimental_sst ||
            !options.restart.empty() || !is_case_hdf5))
            throw std::invalid_argument(
                "--initial-sst-fields requires --experimental-sst, HDF5, and no DAT restart");
        if (options.initial_face_mass_flux && (!options.initial_velocity_field ||
            !options.restart.empty() || !is_case_hdf5))
            throw std::invalid_argument(
                "--initial-face-mass-flux requires --initial-velocity-field, HDF5, and no DAT restart");
        Field<double, Location::CELL> U(mesh.n_cells(), "U", "m/s", 3);
        Field<double, Location::CELL> p(mesh.n_cells(), "p", "Pa", 1);

        if (options.initial_velocity_field) {
            if (!is_case_hdf5)
                throw std::invalid_argument(
                    "production solver: --initial-velocity-field requires a .cfdx.h5 case");
            std::vector<std::pair<std::string, Vec3CellField>> imported_vectors;
            if (!read_vector_fields_hdf5(mesh_path, imported_vectors))
                throw std::runtime_error(
                    "production solver: failed to read vector fields from case HDF5");
            const Vec3CellField* imported_u = nullptr;
            for (const auto& entry : imported_vectors) {
                if (entry.first == "U") {
                    if (imported_u != nullptr)
                        throw std::invalid_argument(
                            "production solver: duplicate imported U fields");
                    imported_u = &entry.second;
                }
            }
            if (imported_u == nullptr)
                throw std::invalid_argument(
                    "production solver: --initial-velocity-field requested but field 'U' is absent");
            if (imported_u->size() != mesh.n_cells())
                throw std::invalid_argument(
                    "production solver: imported U cell count does not match mesh");
            for (std::size_t cell = 0; cell < mesh.n_cells(); ++cell) {
                const auto value = (*imported_u)(cell);
                if (!std::isfinite(value.x) || !std::isfinite(value.y) ||
                    !std::isfinite(value.z))
                    throw std::invalid_argument(
                        "production solver: imported U contains non-finite values");
                U.set(cell, value.x, value.y, value.z);
            }
            std::cout << "Imported cell-centred velocity field U from case HDF5; "
                         "pressure initialization remains case-declared.\n";

            // Preserve machine-readable evidence of the exact imported field.
            // This artifact is written before solver setup can reject unrelated
            // case contracts, making import failures distinguishable from later
            // production-solver qualification failures.
            std::ostringstream imported_velocity_json;
            imported_velocity_json << "{\n  \"field\": \"U\",\n"
                                   << "  \"location\": \"cell\",\n"
                                   << "  \"cell_count\": " << U.size() << ",\n"
                                   << "  \"values\": [";
            for (std::size_t cell = 0; cell < U.size(); ++cell) {
                if (cell != 0)
                    imported_velocity_json << ",";
                imported_velocity_json << "\n    [" << json_number(U(cell, 0))
                                       << ", " << json_number(U(cell, 1))
                                       << ", " << json_number(U(cell, 2)) << "]";
            }
            if (U.size() != 0)
                imported_velocity_json << "\n  ";
            imported_velocity_json << "]\n}\n";
            write_text_file_atomic(
                options.output_dir / "imported_velocity_field.json",
                imported_velocity_json.str());
        }

        // The initial state is declared, not inferred. When the case carries an
        // explicit initial_condition block it is mapped onto the fields through
        // the uniform strategy; otherwise the caller-provided state is kept.
        // A restart, when requested, replaces it below.
        InitializationControls initialization;
        if (is_case_hdf5 && case_setup.has_initial_condition) {
            const auto& ic = case_setup.initial_condition;
            initialization.mode = options.initial_velocity_field
                ? InitializationMode::Provided : InitializationMode::Uniform;
            if (options.initial_velocity_field)
                p.fill(ic.pressure);
            if (!ic.velocity_vector.empty()) {
                if (ic.velocity_vector.size() != 3)
                    throw std::runtime_error(
                        "production solver: initial_condition.velocity_vector must have 3 components");
                initialization.uniform_velocity = cfdx::core::Vec3{
                    ic.velocity_vector[0], ic.velocity_vector[1], ic.velocity_vector[2]};
            } else {
                initialization.uniform_velocity =
                    cfdx::core::Vec3{ic.velocity, ic.velocity, ic.velocity};
            }
            initialization.uniform_pressure = ic.pressure;
        }
        if (options.initial_velocity_field && !case_setup.has_initial_condition)
            initialization.mode = InitializationMode::Provided;

        // A nonuniform pressure seed is useful for high-aspect-ratio BFS
        // meshes whose first segregated pressure correction is very large.
        // Import it only on explicit request, after uniform initialization
        // has been established. The solver still reassembles its own FV
        // equations and uses every original residual/conservation gate.
        if (options.initial_pressure_field) {
            std::vector<std::pair<std::string, ScalarCellField>> scalars;
            if (!read_scalar_fields_hdf5(mesh_path, scalars))
                throw std::invalid_argument(
                    "initial pressure fields cannot be read from case HDF5");
            const ScalarCellField* imported_p = nullptr;
            for (const auto& [name, field] : scalars) {
                if (name != "p") continue;
                if (imported_p)
                    throw std::invalid_argument("duplicate imported pressure field");
                imported_p = &field;
            }
            if (!imported_p)
                throw std::invalid_argument(
                    "--initial-pressure-field requested but scalar field 'p' is absent");
            if (imported_p->size() != mesh.n_cells() || imported_p->dimension() != 1)
                throw std::invalid_argument("imported pressure field shape mismatch");
            double pmin = std::numeric_limits<double>::infinity();
            double pmax = -std::numeric_limits<double>::infinity();
            for (std::size_t cell = 0; cell < mesh.n_cells(); ++cell) {
                const double value = (*imported_p)(cell);
                if (!std::isfinite(value))
                    throw std::invalid_argument("imported pressure field is not finite");
                p(cell) = value;
                pmin = std::min(pmin, value);
                pmax = std::max(pmax, value);
            }
            std::cout << "INITIAL_PRESSURE_FIELD_IMPORTED cells=" << mesh.n_cells()
                      << " min=" << std::setprecision(17) << pmin
                      << " max=" << pmax
                      << " (initial guess only; NOT a convergence certificate)\n";
        }

        if (is_case_hdf5)
            validate_production_boundary_unique_names(case_setup);
        VelocityBoundaryConditions ubc;
        ScalarBoundaryConditions pbc;
        for (std::size_t i = 0; i < mesh.boundary().n_patches(); ++i) {
            const auto& patch = mesh.boundary().patch(i);
            if (!is_case_hdf5) {
                ubc[patch.name] = {
                    VelocityBoundaryCondition::Type::FIXED_VALUE,
                    {0.0, 0.0, 0.0}};
                pbc[patch.name] = {ScalarBoundaryType::ZERO_GRADIENT, 0.0, 0.0};
                continue;
            }

            const auto* bc = case_setup.find_boundary(patch.name);
            if (bc == nullptr)
                throw std::invalid_argument(
                    "production solver: case has no boundary condition for mesh patch '" +
                    patch.name + "'");
            // A physical label must never be silently interpreted as an
            // unrelated generic zero-gradient condition.
            validate_production_incompressible_boundary(*bc, patch.type);
            validate_native_flow_field_overrides(*bc);

            if (const auto* native_u = bc->find_field("velocity")) {
                if (native_u->type == "FIXED_VALUE")
                    ubc[patch.name] = {
                        VelocityBoundaryCondition::Type::FIXED_VALUE,
                        {native_u->value[0], native_u->value[1], native_u->value[2]}};
                else
                    ubc[patch.name] = {VelocityBoundaryCondition::Type::ZERO_GRADIENT,
                        {0.0, 0.0, 0.0}};
            } else if (bc->value_type == BCValueType::FIXED ||
                bc->value_type == BCValueType::WALL_NO_SLIP ||
                bc->value_type == BCValueType::WALL_THERMAL) {
                // Non-uniform inlet profile (e.g. Driver-Seegmiller BL u(y) from CSV)
                if (bc->inlet_profile.has_value() && bc->inlet_profile->enabled) {
                    const auto& profile = *bc->inlet_profile;
                    std::shared_ptr<const cfdx::core::ValueProvider> ux_provider;
                    if (!profile.profile_file.empty()) {
                        ux_provider = read_inlet_profile(profile.profile_file, profile.axis);
                    } else if (profile.coords.size() >= 2 &&
                               profile.coords.size() == profile.values.size()) {
                        ux_provider = std::make_shared<
                            const cfdx::core::TableOverSpaceValueProvider>(
                                profile.coords, profile.values, profile.axis);
                    } else {
                        throw std::invalid_argument(
                            "production solver: enabled inlet profile on patch '" +
                            patch.name + "' requires a CSV file or at least two inline samples");
                    }
                    auto zero_provider =
                        std::make_shared<const cfdx::core::ConstantValueProvider>(0.0);
                    VelocityBoundaryCondition prof_bc;
                    prof_bc.type = VelocityBoundaryCondition::Type::PROFILE;
                    prof_bc.ux_provider = std::move(ux_provider);
                    prof_bc.uy_provider = zero_provider;
                    prof_bc.uz_provider = zero_provider;
                    ubc[patch.name] = prof_bc;
                } else {
                    cfdx::core::Vec3 value{0.0, 0.0, 0.0};
                    if (!bc->velocity_vector.empty()) {
                        if (bc->velocity_vector.size() != 3)
                            throw std::invalid_argument(
                                "production solver: velocity_vector must have 3 components for patch '" +
                                patch.name + "'");
                        value = cfdx::core::Vec3{
                            bc->velocity_vector[0],
                            bc->velocity_vector[1],
                            bc->velocity_vector[2]};
                    } else if (bc->velocity_magnitude != 0.0) {
                        value = cfdx::core::Vec3{bc->velocity_magnitude, 0.0, 0.0};
                    }
                    ubc[patch.name] = {
                        VelocityBoundaryCondition::Type::FIXED_VALUE, value};
                }
            } else if (bc->value_type == BCValueType::ZERO_GRADIENT ||
                       bc->value_type == BCValueType::WALL_SLIP ||
                       bc->type == BCType::OUTLET ||
                       bc->type == BCType::PRESSURE_OUTLET ||
                       bc->type == BCType::SYMMETRY) {
                ubc[patch.name] = {
                    VelocityBoundaryCondition::Type::ZERO_GRADIENT,
                    {0.0, 0.0, 0.0}};
            } else {
                throw std::invalid_argument(
                    "production solver: unsupported velocity BC '" +
                    patch.name + "'");
            }

            if (const auto* native_p = bc->find_field("pressure")) {
                if (native_p->type == "FIXED_VALUE")
                    pbc[patch.name] = {ScalarBoundaryType::FIXED_VALUE,
                        native_p->value[0], 0.0};
                else if (native_p->type == "FIXED_GRADIENT")
                    pbc[patch.name] = {ScalarBoundaryType::FIXED_GRADIENT,
                        0.0, native_p->gradient};
                else
                    pbc[patch.name] = {ScalarBoundaryType::ZERO_GRADIENT, 0.0, 0.0};
            } else if (bc->value_type == BCValueType::OUTLET_PRESSURE) {
                pbc[patch.name] = {
                    ScalarBoundaryType::FIXED_VALUE, bc->pressure, 0.0};
            } else {
                pbc[patch.name] = {
                    ScalarBoundaryType::ZERO_GRADIENT, 0.0, 0.0};
            }
        }

        IncompressibleSolverControls controls;
        double v32_initial_fraction_override=1.0e-6;
        controls.convergence.max_iterations = options.iterations;
        if (is_case_hdf5) {
            apply_explicit_case_numerics(case_setup, controls);
            // A parsed relaxation value that is silently ignored prevents
            // a difficult SST separation case from being stabilized by its
            // declared numerical input. Carry the case-level controls into
            // SIMPLE/SIMPLEC/PISO; do not substitute hidden defaults.
            const double requested_alpha_u =
                case_setup.numerics.under_relaxation_momentum;
            const double requested_alpha_p =
                case_setup.numerics.under_relaxation_pressure;
            if (!std::isfinite(requested_alpha_u) ||
                !(requested_alpha_u > 0.0) || requested_alpha_u > 1.0 ||
                !std::isfinite(requested_alpha_p) ||
                !(requested_alpha_p > 0.0) || requested_alpha_p > 1.0)
                throw std::invalid_argument(
                    "production solver: case momentum/pressure relaxation "
                    "must be finite and in (0,1]");
            controls.coupling.alpha_u = requested_alpha_u;
            controls.coupling.alpha_p = requested_alpha_p;
            std::cout << "Case under-relaxation alpha_u=" << requested_alpha_u
                      << " alpha_p=" << requested_alpha_p << '\n';
            std::cout << "Resolved numerical selections:\n"
                      << cfdx::core::format_numerics_report(case_setup.numerical_report);
            // The case-level max_iterations is a default cap; an explicit
            // --iterations flag is authoritative and overrides it (so a
            // continuation run can exceed the case budget).
            if (!options.iterations_set && case_setup.numerics.max_iterations > 0)
                controls.convergence.max_iterations =
                    std::min<std::size_t>(
                        controls.convergence.max_iterations,
                        static_cast<std::size_t>(case_setup.numerics.max_iterations));
            // Case-level uniform body force. The solver consumes it per unit
            // mass (it multiplies by density internally), so the case declares
            // an acceleration vector in m/s^2. An absent block leaves the
            // solver default untouched.
            if (!case_setup.body_force.empty()) {
                if (case_setup.body_force.size() != 3)
                    throw std::invalid_argument(
                        "production solver: case body_force must have 3 components");
                controls.body_force = cfdx::core::Vec3{
                    case_setup.body_force[0],
                    case_setup.body_force[1],
                    case_setup.body_force[2]};
            }
            // Material properties: a single material declaring ANY fluid
            // property must declare BOTH a finite positive density and a
            // finite positive dynamic viscosity (nu = mu / rho). A partial
            // declaration is rejected instead of silently letting the
            // solver defaults substitute for the declared fluid: the flow
            // must be solved with the material the case declares, or the
            // velocity field and mass flux are computed with a different
            // physics than the case advertises. A material block that
            // declares no fluid property at all (e.g. thermal-only) keeps
            // the solver defaults, and more than one declared material is
            // rejected: the production path must not silently pick a
            // winner.
            if (case_setup.materials.size() == 1) {
                const auto& material = case_setup.materials.front();
                const bool declares_fluid_properties =
                    material.density != 0.0 ||
                    material.dynamic_viscosity != 0.0;
                if (declares_fluid_properties) {
                    if (!std::isfinite(material.density) ||
                        !(material.density > 0.0) ||
                        !std::isfinite(material.dynamic_viscosity) ||
                        !(material.dynamic_viscosity > 0.0))
                        throw std::invalid_argument(
                            "production solver: the case material declares "
                            "fluid properties; density and "
                            "dynamic_viscosity must then both be finite and "
                            "positive instead of silently falling back to "
                            "solver defaults");
                    controls.density = material.density;
                    controls.kinematic_viscosity =
                        material.dynamic_viscosity / material.density;
                }
            } else if (case_setup.materials.size() > 1) {
                throw std::invalid_argument(
                    "production solver: case declares more than one material; "
                    "material selection is not supported");
            }
        } else {
            controls.algorithm = PressureVelocityAlgorithm::SIMPLE;
            controls.convection_scheme = ConvectionScheme::UPWIND;
        }
        controls.convergence.continuity_tolerance = 1e-12;
        controls.linear_max_iterations = 1000;
        controls.linear_tolerance = 1e-11;
        // Optional algebraic equilibration for ill-scaled imported meshes.
        // The linear dispatcher reconstructs the physical solution and checks
        // its *unscaled true residual* at the original tolerance. This does
        // not relax any of the nonlinear/physical qualification criteria.
        if (is_case_hdf5) {
            // A coupled restart is independent of pressure_gmres_restart.
            // Keep the existing defaults unless the case explicitly requests it.
            const auto coupled_restart = case_setup.numerics.raw_settings.find(
                "coupled_gmres_restart");
            if (coupled_restart != case_setup.numerics.raw_settings.end()) {
                const auto& value = coupled_restart->second;
                if (controls.algorithm != PressureVelocityAlgorithm::COUPLED ||
                    (controls.coupled_linear_solver.krylov != KrylovModel::FGMRES &&
                     controls.coupled_linear_solver.krylov != KrylovModel::GMRES) ||
                    options.bfs_converged || options.bfs_fieldsplit || options.bfs_pimple)
                    throw std::invalid_argument(
                        "coupled_gmres_restart requires explicit COUPLED GMRES/FGMRES without CLI overrides");
                if (value.empty() || value.size() > 4 ||
                    value.find_first_not_of("0123456789") != std::string::npos ||
                    std::stoi(value) < 1 || std::stoi(value) > 1024)
                    throw std::invalid_argument("coupled_gmres_restart must be an integer in [1, 1024]");
                controls.coupled_linear_solver.gmres_restart = std::stoi(value);
            }
            // Auxiliary pressure-space BCs for the PCD Schur model only.
            // A preconditioner experiment, never a modification of physical p/U BCs.
            const auto pcd_inflow = case_setup.numerics.raw_settings.find(
                "pcd_pressure_inflow_dirichlet_experimental");
            if (pcd_inflow != case_setup.numerics.raw_settings.end()) {
                if (pcd_inflow->second != "1" ||
                    controls.algorithm != PressureVelocityAlgorithm::COUPLED ||
                    controls.coupling.schur_model != CoupledSchurModel::PCD)
                    throw std::invalid_argument(
                        "pcd_pressure_inflow_dirichlet_experimental=1 "
                        "requires COUPLED with PCD Schur");
                controls.coupling.pcd_pressure_inflow_dirichlet_experimental = true;
                std::cout << "PCD auxiliary pressure-inflow Dirichlet: experimental "
                          << "(physical BCs and convergence gates unchanged)\n";
            }
            const auto schur_guard = case_setup.numerics.raw_settings.find(
                "schur_action_growth_guard_experimental");
            if (schur_guard != case_setup.numerics.raw_settings.end()) {
                if (schur_guard->second != "1" ||
                    controls.algorithm != PressureVelocityAlgorithm::COUPLED)
                    throw std::invalid_argument(
                        "schur_action_growth_guard_experimental=1 requires COUPLED");
                controls.coupling.schur_action_growth_guard_experimental = true;
                std::cout << "COUPLED six-Schur true-matrix action guard: "
                          << "1e10 (experimental; no fallback)\n";
            }
            const auto scaling = case_setup.numerics.raw_settings.find(
                "pressure_linear_scaling");
            if (scaling != case_setup.numerics.raw_settings.end()) {
                if (scaling->second == "none")
                    controls.pressure_linear_solver.scaling = LinearScalingModel::None;
                else if (scaling->second == "row_column")
                    controls.pressure_linear_solver.scaling = LinearScalingModel::RowColumn;
                else if (scaling->second == "symmetric_diagonal")
                    controls.pressure_linear_solver.scaling = LinearScalingModel::SymmetricDiagonal;
                else
                    throw std::invalid_argument(
                        "production solver: pressure_linear_scaling must be "
                        "none, row_column, or symmetric_diagonal");
                std::cout << "Pressure algebraic scaling: " << scaling->second
                          << " (physical true-residual gate retained)\n";
            }
            // Pressure and momentum are different linear operators. Keep the
            // case's global momentum selection, but allow an explicit SPD
            // pressure-only Krylov/AMG selection on stretched meshes.
            const auto pressure_krylov = case_setup.numerics.raw_settings.find(
                "pressure_krylov");
            if (pressure_krylov != case_setup.numerics.raw_settings.end()) {
                const auto& v = pressure_krylov->second;
                if (v == "auto") controls.pressure_linear_solver.krylov = KrylovModel::Auto;
                else if (v == "cg") controls.pressure_linear_solver.krylov = KrylovModel::CG;
                else if (v == "gmres") controls.pressure_linear_solver.krylov = KrylovModel::GMRES;
                else if (v == "fgmres") controls.pressure_linear_solver.krylov = KrylovModel::FGMRES;
                else if (v == "bicgstab") controls.pressure_linear_solver.krylov = KrylovModel::BiCGStab;
                else throw std::invalid_argument("invalid pressure_krylov; expected auto, cg, gmres, fgmres or bicgstab");
                std::cout << "Pressure Krylov: " << v << "\n";
            }
            const auto pressure_pc = case_setup.numerics.raw_settings.find(
                "pressure_preconditioner");
            if (pressure_pc != case_setup.numerics.raw_settings.end()) {
                const auto& v = pressure_pc->second;
                if (v == "auto") controls.pressure_linear_solver.preconditioner = PreconditionerModel::Auto;
                else if (v == "none") controls.pressure_linear_solver.preconditioner = PreconditionerModel::None;
                else if (v == "jacobi") controls.pressure_linear_solver.preconditioner = PreconditionerModel::Jacobi;
                else if (v == "ilu0") controls.pressure_linear_solver.preconditioner = PreconditionerModel::ILU0;
                else if (v == "anisotropic_line_amg") controls.pressure_linear_solver.preconditioner = PreconditionerModel::AnisotropicLineAMG;
                else if (v == "native_amg") controls.pressure_linear_solver.preconditioner = PreconditionerModel::NativeAMG;
                else if (v == "smoothed_aggregation_amg") controls.pressure_linear_solver.preconditioner = PreconditionerModel::SmoothedAggregationAMG;
                else throw std::invalid_argument("invalid pressure_preconditioner; expected auto, none, jacobi, ilu0, native_amg, anisotropic_line_amg or smoothed_aggregation_amg");
                std::cout << "Pressure preconditioner: " << v << "\n";
            }
            const auto interpolation = case_setup.numerics.raw_settings.find(
                "pressure_face_interpolation");
            if (interpolation != case_setup.numerics.raw_settings.end()) {
                if (interpolation->second == "arithmetic")
                    controls.pressure_projected_face_interpolation = false;
                else if (interpolation->second == "projected")
                    controls.pressure_projected_face_interpolation = true;
                else throw std::invalid_argument(
                    "invalid pressure_face_interpolation; expected arithmetic or projected");
                std::cout << "Pressure face interpolation: "
                          << interpolation->second << " (SIMPLE-only experimental)\n";
            }
            const auto pressure_tol = case_setup.numerics.raw_settings.find(
                "pressure_linear_tolerance");
            if (pressure_tol != case_setup.numerics.raw_settings.end()) {
                std::size_t consumed = 0;
                double value = 0.0;
                try { value = std::stod(pressure_tol->second, &consumed); }
                catch (const std::exception&) { throw std::invalid_argument("invalid pressure_linear_tolerance"); }
                if (consumed != pressure_tol->second.size() ||
                    !(value > 0.0) || !std::isfinite(value))
                    throw std::invalid_argument("invalid pressure_linear_tolerance");
                controls.pressure_linear_tolerance = value;
                std::cout << "Pressure true-residual target: " << value
                          << " (physical conservation gate unchanged)\n";
            }
            const auto refine_setting = case_setup.numerics.raw_settings.find(
                "pressure_iterative_refinement_steps");
            if (refine_setting != case_setup.numerics.raw_settings.end()) {
                const auto& value = refine_setting->second;
                if (value.size() != 1 || value[0] < '0' || value[0] > '8')
                    throw std::invalid_argument(
                        "pressure_iterative_refinement_steps must be an integer from 0 to 8");
                controls.pressure_linear_solver.residual_refinement_steps =
                    static_cast<std::size_t>(value[0] - '0');
                std::cout << "Pressure original-system refinement steps: "
                          << controls.pressure_linear_solver.residual_refinement_steps
                          << " (opt-in; original FP64 tolerance unchanged)\n";
            }
            const auto pressure_budget = case_setup.numerics.raw_settings.find(
                "pressure_linear_max_iterations");
            if (pressure_budget != case_setup.numerics.raw_settings.end()) {
                std::size_t consumed = 0;
                unsigned long value = 0;
                try { value = std::stoul(pressure_budget->second, &consumed, 10); }
                catch (const std::exception&) { throw std::invalid_argument("invalid pressure_linear_max_iterations"); }
                if (consumed != pressure_budget->second.size() || value < 1 || value > 100000)
                    throw std::invalid_argument("invalid pressure_linear_max_iterations");
                controls.pressure_linear_max_iterations = value;
                std::cout << "Pressure max iterations: " << value << "\n";
            }
            // Diagnostic-only iteration cap: shorten a failed coupled solve to
            // expose the *independently recomputed* U/p block residuals.
            // This never changes the requested linear tolerance, physical
            // acceptance or the default 2000-iteration production budget.
            const auto coupled_diag_budget = case_setup.numerics.raw_settings.find(
                "coupled_linear_diagnostic_max_iterations_v16");
            if (coupled_diag_budget != case_setup.numerics.raw_settings.end()) {
                const auto& raw = coupled_diag_budget->second;
                std::size_t consumed = 0;
                unsigned long value = 0;
                try { value = std::stoul(raw, &consumed, 10); }
                catch (const std::exception&) {
                    throw std::invalid_argument("invalid coupled_linear_diagnostic_max_iterations_v16");
                }
                if (consumed != raw.size() || value < 1 || value > 2000)
                    throw std::invalid_argument("invalid coupled_linear_diagnostic_max_iterations_v16");
                controls.coupling.coupled_max_iterations = value;
                std::cout << "COUPLED_LINEAR_DIAGNOSTIC_BUDGET_V16 iterations=" << value
                          << " tolerance_unchanged=1 physical_qualification=0\n";
            }
            if (const char* tol = std::getenv("CFDX_COUPLED_LINEAR_TOL")) {
                try {
                    std::size_t used = 0;
                    const double v = std::stod(tol, &used);
                    if (used != std::string(tol).size() || !(v > 0.0) || !std::isfinite(v))
                        throw std::invalid_argument("invalid CFDX_COUPLED_LINEAR_TOL");
                    controls.coupling.coupled_linear_tolerance = v;
                    std::cout << "COUPLED_LINEAR_TOL_OVERRIDE tolerance=" << v << "\n";
                } catch (const std::exception&) {
                    throw std::invalid_argument("invalid CFDX_COUPLED_LINEAR_TOL");
                }
            }
            // The same lightweight fingerprint can be enabled on 712 and
            // 20,540 cells, unlike the bounded V16 MatrixMarket export.
            // It is read-only evidence, *not* a convergence metric or SHA.
            const auto fingerprint_setting=case_setup.numerics.raw_settings.find(
                "coupled_matrix_fingerprint_v40");
            const bool fingerprint_v40=fingerprint_setting!=
                case_setup.numerics.raw_settings.end() &&
                fingerprint_setting->second=="true";
            if (fingerprint_setting!=case_setup.numerics.raw_settings.end() &&
                fingerprint_setting->second!="true" &&
                fingerprint_setting->second!="false")
                throw std::invalid_argument("invalid coupled_matrix_fingerprint_v40 boolean");
            const auto coupled_capture_setting = case_setup.numerics.raw_settings.find(
                "coupled_diagnostic_capture_prefix_v16");
            if (fingerprint_v40 ||
                coupled_capture_setting != case_setup.numerics.raw_settings.end()) {
                std::filesystem::path prefix;
                const bool do_capture = coupled_capture_setting !=
                    case_setup.numerics.raw_settings.end();
                if (do_capture) {
                    const auto& raw=coupled_capture_setting->second;
                    if (raw.empty() || raw.size()>1024)
                        throw std::invalid_argument("invalid coupled_diagnostic_capture_prefix_v16");
                    prefix=std::filesystem::path(raw);
                }
                const auto recorded=std::make_shared<bool>(false);
                controls.coupled_assembly_callback=[prefix,recorded,do_capture,fingerprint_v40](
                    const CoupledAssemblySnapshot& snapshot) {
                    if (*recorded) return;
                    if (!snapshot.matrix || !snapshot.rhs || !snapshot.initial_guess)
                        throw std::runtime_error("V40 coupled capture: missing production snapshot");
                    if (fingerprint_v40) {
                        const auto digest=fingerprint_coupled_v40(
                            *snapshot.matrix,*snapshot.rhs,*snapshot.initial_guess);
                        std::cerr << "COUPLED_MATRIX_FINGERPRINT_V40"
                                  << " A=" << digest.A << " b=" << digest.b
                                  << " x0=" << digest.x0
                                  << " rows=" << snapshot.matrix->n_rows()
                                  << " nnz=" << snapshot.matrix->nnz()
                                  << " fnv64_not_sha256=1 physical_converged=0\n";
                    }
                    if (do_capture) {
                        capture_coupled_matrix_v16(*snapshot.matrix,*snapshot.rhs,
                                                   *snapshot.initial_guess,prefix);
                        std::cerr << "COUPLED_MATRIX_CAPTURE_V16 n="
                                  << snapshot.matrix->n_rows()
                                  << " nnz=" << snapshot.matrix->nnz()
                                  << " original_operator_unchanged=1 physical_qualified=0\n";
                    }
                    *recorded=true;
                };
            }
            const auto restart = case_setup.numerics.raw_settings.find(
                "pressure_gmres_restart");
            if (restart != case_setup.numerics.raw_settings.end()) {
                std::size_t consumed = 0;
                int value = 0;
                try {
                    value = std::stoi(restart->second, &consumed, 10);
                } catch (const std::exception&) {
                    throw std::invalid_argument(
                        "production solver: pressure_gmres_restart must be an integer 1..2048");
                }
                if (consumed != restart->second.size() || value < 1 || value > 2048)
                    throw std::invalid_argument(
                        "production solver: pressure_gmres_restart must be an integer 1..2048");
                controls.pressure_linear_solver.gmres_restart = value;
                std::cout << "Pressure GMRES restart: " << value
                          << " (linear tolerance unchanged)\n";
            }
        }
        controls.acceleration.adaptive_linear_tolerance =
            options.adaptive_convergence;
        controls.acceleration.adaptive_pressure_correctors =
            options.adaptive_convergence;
        // N10 diagnostic mode: expose the solver's existing per-iteration
        // convergence metrics without changing any convergence criterion.
        // This is intentionally diagnostic-only; the production result still
        // requires the authoritative convergence gates below.
        controls.diagnostics.iteration_trace = true;
        controls.diagnostics.iteration_trace_frequency = 1;
        if (options.cell_hotspots) {
            // Never touch existing trace artifacts when diagnostics are OFF.
            // Reject unsafe destinations instead of following links.
            const auto trace_path = options.output_dir / "cell_convergence.jsonl";
            const auto map_path = options.output_dir / "cell_convergence_map.bin";
            for (const auto& path : {trace_path, map_path}) {
                if (std::filesystem::is_symlink(path) ||
                    (std::filesystem::exists(path) && !std::filesystem::is_regular_file(path)))
                    throw std::invalid_argument("cell convergence output must be a regular file, not a symlink");
            }
            controls.diagnostics.cell_convergence_trace_path = trace_path.string();
            controls.diagnostics.cell_convergence_mesh_source =
                std::filesystem::absolute(options.mesh).lexically_normal().string();
            controls.diagnostics.cell_convergence_every = options.cell_hotspots_every;
            if (options.cell_map_full)
                controls.diagnostics.cell_convergence_full_map_path = map_path.string();
        }
        if (is_case_hdf5) {
            const auto& raw=case_setup.numerics.raw_settings;
            const auto flag=[&](const char* name) {
                const auto it=raw.find(name);
                if (it==raw.end()) return false;
                if (it->second!="true" && it->second!="false")
                    throw std::invalid_argument(std::string(name)+" must be true or false");
                return it->second=="true";
            };
            const auto number=[&](const char* name, double fallback) {
                const auto it=raw.find(name);
                if (it==raw.end()) return fallback;
                std::size_t used=0;
                double result=0.0;
                try { result=std::stod(it->second,&used); }
                catch (const std::exception&) {
                    throw std::invalid_argument(std::string(name)+" must be a number");
                }
                if (used!=it->second.size() || !std::isfinite(result))
                    throw std::invalid_argument(std::string(name)+" must be finite");
                return result;
            };
            controls.diagnostics.flux_patch_audit=flag("v17_flux_patch_audit");
            controls.pressure_compensated_assembly=flag("pressure_compensated_assembly");
            controls.pressure_compensated_refinement_diagnostic=flag("pressure_compensated_refinement_diagnostic");
            controls.pressure_high_low_production=flag("pressure_high_low_production");
            controls.require_post_sst_momentum_reassembly=
                flag("v7_post_sst_momentum_gate");
            controls.require_global_nonlinear_certificate_v8 =
                flag("v8_global_nonlinear_residual");
            controls.joint_globalization_v13_experimental=
                flag("v13_joint_globalization");
            controls.monotone_global_merit_v14_experimental=
                flag("v14_monotone_global_merit");
            controls.coupled_outer_step_v43_experimental=
                number("coupled_outer_step_v43_experimental",0.0);
            controls.coupled_period_four_mean_v43_experimental=
                flag("coupled_period_four_mean_v43_experimental");
            controls.coupled_period_four_full_state_v44_experimental=
                flag("coupled_period_four_full_state_v44_experimental");
            controls.coupled_period_four_damping_v45_experimental=
                number("coupled_period_four_damping_v45_experimental",0.0);
            // Restored while rebasing V58: these switches were absent from the
            // uploaded V36-style ZIP despite being available in the FV solver.
            // Opt-in only; neither activates a new accepted physical state.
            controls.coupled_composite_backtracking_v47_experimental=
                flag("coupled_composite_backtracking_v47_experimental");
            controls.coupled_flux_homotopy_v48_experimental=
                flag("coupled_flux_homotopy_v48_experimental");
            if(controls.coupled_flux_homotopy_v48_experimental)
                std::cout << "V48 Rhie-Chow inverse-diagonal homotopy experimental; "
                          << "requires V47, no restart, and beta=1 to certify convergence\n";
            const double v47_retries=number(
                "coupled_composite_backtracking_retries_v47",10.0);
            if(v47_retries<1.0 || v47_retries>12.0 ||
               std::floor(v47_retries)!=v47_retries)
                throw std::invalid_argument(
                    "coupled_composite_backtracking_retries_v47 must be an integer 1..12");
            controls.coupled_composite_backtracking_retries_v47=
                static_cast<std::size_t>(v47_retries);
            if(raw.count("coupled_composite_backtracking_retries_v47") &&
               !controls.coupled_composite_backtracking_v47_experimental)
                throw std::invalid_argument(
                    "V47 retries require coupled_composite_backtracking_v47_experimental=true");
            if(controls.coupled_composite_backtracking_v47_experimental)
                std::cout << "V47 composite COUPLED backtracking experimental, retries="
                          << controls.coupled_composite_backtracking_retries_v47
                          << "; SST re-solved and V13/V14 physical gates unchanged\n";
            const double v45_damping_steps=number(
                "coupled_period_four_damping_steps_v45",12.0);
            if (v45_damping_steps<1.0 || v45_damping_steps>128.0 ||
                std::floor(v45_damping_steps)!=v45_damping_steps)
                throw std::invalid_argument(
                    "coupled_period_four_damping_steps_v45 must be an integer 1..128");
            controls.coupled_period_four_damping_steps_v45=
                static_cast<std::size_t>(v45_damping_steps);
            if (raw.count("coupled_period_four_damping_steps_v45") &&
                controls.coupled_period_four_damping_v45_experimental==0.0)
                throw std::invalid_argument(
                    "V45 damping steps require an active V45 damping beta");
            if (controls.coupled_period_four_damping_v45_experimental>0.0)
                std::cout<<"V45 bounded cycle-escape carrier damping beta="
                         <<controls.coupled_period_four_damping_v45_experimental
                         <<" accepted_steps="<<controls.coupled_period_four_damping_steps_v45
                         <<" (experimental; V44 SST closure, V7/V8 gates unchanged)\n";
            if (controls.coupled_period_four_full_state_v44_experimental)
                std::cout<<"V44 full 6-field phase predictor (experimental; "
                            "nu_t reconstructed, physical gates unchanged)\n";
            if (controls.coupled_period_four_mean_v43_experimental)
                std::cout<<"V43 four-phase COUPLED predictor (experimental; "
                            "no criterion changes, only on proven committed field orbit)\n";
            if (controls.coupled_outer_step_v43_experimental != 0.0)
                std::cout<<"V43 COUPLED nonlinear carrier step beta="
                         <<controls.coupled_outer_step_v43_experimental
                         <<" (experimental; SST+V7/V8 physical gates unchanged)\n";
            controls.outer_ptc_v31_experimental=
                flag("v31_outer_coupled_ptc_experimental");
            controls.outer_ptc_balance_v32_experimental=
                flag("v32_outer_ptc_balance_experimental");
            if (controls.outer_ptc_balance_v32_experimental)
                v32_initial_fraction_override=
                    number("v32_outer_ptc_initial_fraction_experimental",1.0e-6);
            if (raw.count("v32_outer_ptc_limit_momentum_experimental"))
                controls.outer_ptc_balance_momentum_v32=
                    flag("v32_outer_ptc_limit_momentum_experimental");
            if (raw.count("v32_outer_ptc_limit_sst_experimental"))
                controls.outer_ptc_balance_sst_v32=
                    flag("v32_outer_ptc_limit_sst_experimental");
            if (controls.monotone_global_merit_v14_experimental)
                std::cout << "V14 strictly contracting physical U,p,k,omega,nu_t merit: "
                             "EXPERIMENTAL; rollback, all physical gates unchanged\n";
            if (controls.joint_globalization_v13_experimental)
                std::cout << "V13 joint U,p,k,omega post-SST trial guard: "
                             "EXPERIMENTAL, physical gates unchanged\n";
            if (controls.require_global_nonlinear_certificate_v8)
                std::cout << "V8 independent U-p-k-omega residual: "
                             "EXPERIMENTAL for all Schur variants; no physical tolerances changed\n";
            if (controls.require_post_sst_momentum_reassembly)
                std::cout << "V7 cross-equation momentum residual after SST: "
                             "EXPERIMENTAL physical gate, tolerances unchanged\n";
            if (controls.pressure_high_low_production)
                std::cout << "V6 full Rhie-Chow high/low pressure PRODUCTION: EXPERIMENTAL, not BFS-qualified\n";
            controls.v18_full_flux_pressure_oracle=flag("v18_full_flux_pressure_oracle");
            controls.v18_sparse_flux_pressure_jacobian=flag("v18_sparse_flux_pressure_jacobian");
            controls.v18_bicgstab_pressure=flag("v18_bicgstab_pressure");
            controls.v18_umfpack_pressure=flag("v18_umfpack_pressure");
            controls.v19_full_pressure_flux_step=flag("v19_full_pressure_flux_step");
            // Experimental PCD research knobs are an explicit HDF5 contract.
            // Reject them on SIMPLE/SIMPLEC or another Schur instead of silently
            // ignoring a method that the case requests. These affect only the
            // preconditioner, not the FV equations or the physical tolerances.
            const bool is_pcd_coupled =
                controls.algorithm == PressureVelocityAlgorithm::COUPLED &&
                controls.coupling.schur_model == CoupledSchurModel::PCD;
            const auto pcd_flag = [&](const char* name, bool& destination) {
                if (raw.find(name) == raw.end()) return;
                if (!is_pcd_coupled)
                    throw std::invalid_argument(
                        std::string(name) + " requires COUPLED with PCD Schur");
                destination = flag(name);
                std::cout << "PCD research " << name << "="
                          << (destination ? 1 : 0)
                          << " (preconditioner only, physics criteria unchanged)\n";
            };
            pcd_flag("pcd_kp_direct_umfpack_experimental",
                     controls.coupling.pcd_kp_direct_umfpack_experimental);
            pcd_flag("pcd_kp_direct_native_multifrontal_experimental",
                     controls.coupling.pcd_kp_direct_native_multifrontal_experimental);
            pcd_flag("pcd_kp_direct_native_multifrontal_minimum_degree_experimental",
                     controls.coupling.pcd_kp_direct_native_multifrontal_minimum_degree_experimental);
            pcd_flag("pcd_fp_row_equilibration_experimental",
                     controls.coupling.pcd_fp_row_equilibration_experimental);
            pcd_flag("pcd_fp_quality_guard_experimental",
                     controls.coupling.pcd_fp_quality_guard_experimental);
            pcd_flag("pcd_fp_second_pass_experimental",
                     controls.coupling.pcd_fp_second_pass_experimental);
            pcd_flag("pcd_fp_recirculation_anchor_experimental",
                     controls.coupling.pcd_fp_recirculation_anchor_experimental);
            if (const auto it=raw.find("pcd_fp_bisided_basis_file_experimental");
                it!=raw.end()) {
                if (!is_pcd_coupled || it->second.empty())
                    throw std::invalid_argument("V14 Fp basis requires COUPLED/PCD and a path");
                controls.coupling.pcd_fp_bisided_basis_file_experimental=it->second;
                std::cout << "V14 Fp certified bilateral deflation enabled: "
                             "exact current CSR required; preconditioner only\n";
            }

            if (const auto it=raw.find("pcd_fp_bisided_basis_directory_v15_experimental");
                it!=raw.end()) {
                if (!is_pcd_coupled || it->second.empty())
                    throw std::invalid_argument("V15 Fp directory requires COUPLED/PCD and a path");
                controls.coupling.pcd_fp_bisided_basis_directory_v15_experimental=it->second;
                std::cout << "V15 Fp exact-CSR certificate registry: fail closed on new coefficient fingerprint\n";
            }
            pcd_flag("pcd_fp_full_rank_action_v15_experimental",
                     controls.coupling.pcd_fp_full_rank_action_v15_experimental);
            pcd_flag("pcd_fp_refine_projected_v16_experimental",
                     controls.coupling.pcd_fp_refine_projected_v16_experimental);
            pcd_flag("pcd_blocklocal_recovery_v42_experimental",
                     controls.coupling.pcd_blocklocal_recovery_v42_experimental);
            if (const auto it=raw.find("pcd_blocklocal_preflight_iterations_v42");
                it!=raw.end()) {
                if (!is_pcd_coupled ||
                    !controls.coupling.pcd_blocklocal_recovery_v42_experimental)
                    throw std::invalid_argument(
                        "V42 PCD preflight needs COUPLED/PCD and explicit BlockLocal recovery");
                std::size_t consumed=0;
                unsigned long value=0;
                try { value=std::stoul(it->second,&consumed,10); }
                catch (const std::exception&) {
                    throw std::invalid_argument("invalid V42 PCD preflight iteration count");
                }
                if (consumed!=it->second.size() || value<1 ||
                    value>controls.coupling.coupled_max_iterations)
                    throw std::invalid_argument("invalid V42 PCD preflight iteration count");
                controls.coupling.pcd_blocklocal_preflight_iterations_v42=value;
                std::cout << "V42_PCD_PREFLIGHT_BUDGET=" << value
                          << " strict_tolerance_unchanged=1 opt_in=1\n";
            }
            if (raw.find("coupled_monolithic_ilut_fallback_v16_experimental") != raw.end()) {
                if (controls.algorithm != PressureVelocityAlgorithm::COUPLED)
                    throw std::invalid_argument(
                        "V16 monolithic ILUT recovery requires COUPLED");
                controls.coupling.coupled_monolithic_ilut_fallback_v16_experimental=
                    flag("coupled_monolithic_ilut_fallback_v16_experimental");
                if (controls.coupling.coupled_monolithic_ilut_fallback_v16_experimental)
                    std::cout << "V16 explicit SMALL-SYSTEM monolithic ILUT recovery "
                                 "enabled; no automatic solver substitution, no relaxed physics\n";
            }
            pcd_flag("pcd_lumped_mass_commutator_experimental",
                     controls.coupling.pcd_lumped_mass_commutator_experimental);
            pcd_flag("pcd_reverse_lumped_mass_v39_experimental",
                     controls.coupling.pcd_reverse_lumped_mass_v39_experimental);
            if (controls.coupling.pcd_lumped_mass_commutator_experimental &&
                controls.coupling.pcd_reverse_lumped_mass_v39_experimental)
                throw std::invalid_argument(
                    "V39 reverse PCD cannot coexist with original commutator");
            // V21 opt-in for the existing hysteretic relaxation controller.
            // It uses momentum/flux coupling, not projected continuity, for
            // alpha_p whenever V19 full-flux SIMPLE is active.
            controls.adaptive_relaxation.enabled=flag("v21_adaptive_relaxation");
            if (controls.adaptive_relaxation.enabled &&
                !controls.v19_full_pressure_flux_step)
                throw std::invalid_argument(
                    "V21 coupling adaptation requires V19 full pressure flux step");
            if (controls.adaptive_relaxation.enabled)
                std::cout << "V21 momentum/flux adaptive relaxation: EXPERIMENTAL\n";
            if (controls.v19_full_pressure_flux_step)
                std::cout << "V19 full pressure flux step, relaxed physical pressure: "
                          << "EXPERIMENTAL, not qualified\n";
            if (controls.v18_full_flux_pressure_oracle)
                std::cout << "V18 reference pressure Schur Jacobian: ENABLED "
                          << "(small-mesh diagnostic only, never qualified)\n";
            controls.pressure_continuity_line_search.enabled=
                flag("v17_pressure_line_search");
            if (controls.pressure_continuity_line_search.enabled)
                controls.pressure_continuity_line_search.max_trials=12;
            auto& pseudo=controls.pseudo_momentum;
            pseudo.enabled=flag("v17_pseudo_momentum");
            pseudo.initial_cfl=number("v17_pseudo_initial_cfl",pseudo.initial_cfl);
            pseudo.minimum_cfl=number("v17_pseudo_min_cfl",pseudo.minimum_cfl);
            pseudo.maximum_cfl=number("v17_pseudo_max_cfl",pseudo.maximum_cfl);
            pseudo.growth=number("v17_pseudo_growth",pseudo.growth);
            pseudo.shrink=number("v17_pseudo_shrink",pseudo.shrink);
            validate_v17_pseudo_momentum_controls(pseudo);
            if (pseudo.enabled)
                std::cout << "V17 experimental steady pseudo-momentum: initial CFL="
                          << pseudo.initial_cfl << " range=[" << pseudo.minimum_cfl
                          << "," << pseudo.maximum_cfl << "] (not a physical transient)\n";
            // CLI overrides for --v17-pseudo-momentum and CFL settings.
            // Case-file raw_settings take effect first; CLI flags override.
            if (options.v17_pseudo_momentum) {
                pseudo.enabled = true;
                std::cout << "V17 experimental steady pseudo-momentum: CLI-enabled\n";
            }
            if (options.v17_pseudo_initial_cfl > 0.0)
                pseudo.initial_cfl = options.v17_pseudo_initial_cfl;
            if (options.v17_pseudo_min_cfl > 0.0)
                pseudo.minimum_cfl = options.v17_pseudo_min_cfl;
            if (options.v17_pseudo_max_cfl > 0.0)
                pseudo.maximum_cfl = options.v17_pseudo_max_cfl;
            if (options.v17_pseudo_growth > 0.0)
                pseudo.growth = options.v17_pseudo_growth;
            if (options.v17_pseudo_shrink > 0.0)
                pseudo.shrink = options.v17_pseudo_shrink;
            if (options.v17_pseudo_momentum || pseudo.enabled)
                validate_v17_pseudo_momentum_controls(pseudo);
            if (controls.diagnostics.flux_patch_audit)
                std::cout << "V17 authoritative Rhie-Chow patch flux audit enabled\n";
        }
        controls.pressure_reference_cell = 0;
        controls.pressure_reference_value = 0.0;
        controls.probes = options.probes;
        if (options.probe_stream) {
            controls.probe_callback = [&options](
                const IncompressibleProbeSample& sample) {
                const auto probe = std::find_if(
                    options.probes.begin(), options.probes.end(),
                    [&sample](const IncompressiblePointProbe& candidate) {
                        return candidate.name == sample.name;
                    });
                if (probe == options.probes.end())
                    throw std::logic_error(
                        "probe stream received a sample without a configured probe");
                std::cout << "CFDX_PROBE_SAMPLE_V1\t"
                          << encode_probe_name_hex(sample.name) << '\t'
                          << probe_field_cli(probe->field) << '\t'
                          << probe_field_unit(probe->field) << '\t'
                          << sample.iteration << '\t'
                          << format_probe_csv_value(sample.time) << '\t'
                          << format_probe_csv_value(sample.value) << '\n'
                          << std::flush;
            };
        }

        // The declared initialization strategy is applied by the solver, before
        // the first residual is formed. An explicit --restart request therefore
        // overrides the case-derived uniform state.
        controls.initialization = initialization;
        if (!options.restart.empty())
            controls.initialization.mode = InitializationMode::Restart;
        if (options.initial_face_mass_flux) {
#if defined(CFDX_HAS_HDF5) && CFDX_HAS_HDF5
            const auto fail = [](const char* why) -> void {
                throw std::invalid_argument(
                    std::string("hybrid /fields/face/mdot: ") + why);
            };
            hid_t file=H5Fopen(mesh_path.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT);
            if (file<0) fail("cannot open HDF5");
            hid_t ds=H5Dopen2(file,"/fields/face/mdot",H5P_DEFAULT);
            if (ds<0) { H5Fclose(file); fail("missing dataset"); }
            hid_t space=H5Dget_space(ds);
            hsize_t dims[1]={0};
            if (space<0 || H5Sget_simple_extent_ndims(space)!=1 ||
                H5Sget_simple_extent_dims(space,dims,nullptr)<0 ||
                dims[0]!=mesh.n_faces()) {
                if (space>=0) H5Sclose(space);
                H5Dclose(ds); H5Fclose(file);
                fail("invalid face field shape");
            }
            controls.initial_face_mass_flux.resize(mesh.n_faces());
            const auto read_result=H5Dread(ds,H5T_NATIVE_DOUBLE,H5S_ALL,H5S_ALL,
                                        H5P_DEFAULT,controls.initial_face_mass_flux.data());
            H5Sclose(space); H5Dclose(ds); H5Fclose(file);
            if (read_result<0) fail("cannot read dataset");
#else
            throw std::invalid_argument("hybrid face flux requires HDF5-enabled CFDX");
#endif
        }

        if (!options.pressure_replay_prefix.empty()) {
            controls.pressure_replay_prefix = options.pressure_replay_prefix;
            controls.pressure_replay_iterations = options.pressure_replay_iterations;
            const std::filesystem::path capture_path(options.pressure_replay_prefix);
            if (!capture_path.parent_path().empty())
                std::filesystem::create_directories(capture_path.parent_path());
            std::cout << "Pressure CSR replay capture enabled: "
                      << options.pressure_replay_prefix << " ("
                      << options.pressure_replay_iterations.size()
                      << " selected iterations; retries can overwrite a capture)\n";
        }

        // Own all SST runtime objects in main for the complete solver call.
        // The default production selector stays fail-closed; this branch can
        // only be entered through the explicit --experimental-sst opt-in.
        std::optional<SSTProductionState> experimental_sst_state;
        SSTProductionRuntime experimental_sst_runtime;
        std::optional<KEpsilonProductionState> experimental_kepsilon_state;
        KEpsilonProductionRuntime experimental_kepsilon_runtime;
        DatRestartFields solver_restart_fields{};
        // The restored Rhie-Chow face mass flux is part of the iteration
        // state: it is read from the DAT into this caller-owned field and
        // consumed by the solver after its own initialization transaction.
        std::optional<Field<double, Location::FACE>> restart_face_flux;
        if (!options.restart.empty() && !controls.pressure_high_low_production &&
            (options.experimental_sst || controls.v19_full_pressure_flux_step)) {
            // DAT v4 checkpoints created before the optional face_fields
            // section remain valid for established non-SST restart paths.
            // Experimental SST and the V19 split pressure/flux policy need
            // the authoritative mdot to replay the same momentum predictor.
            // Do not silently reconstruct mdot from U and relaxed p here.
            // DAT6 restores p_low and mdot atomically inside the FV solver;
            // it owns both targets and rejects conflicting caller pointers.
            restart_face_flux.emplace(mesh.n_faces(), "mdot", "kg/s", 1);
            solver_restart_fields.face_mass_flux = &*restart_face_flux;
        }
        if (options.experimental_sst) {
            if (production_s2s_radiation_requested(case_setup))
                throw std::invalid_argument(
                    "production solver: experimental SST-radiation coupling is "
                    "not implemented; cannot assert a physical energy balance");
            if (production_energy_requested(case_setup))
                (void)require_production_sst_turbulent_prandtl(case_setup);

            TurbulenceTransportControls sst_controls;
            sst_controls.model = TurbulenceModel::SST;
            sst_controls.density = controls.density;
            sst_controls.molecular_viscosity = controls.kinematic_viscosity;
            const auto sweeps = case_setup.numerics.raw_settings.find(
                "sst_frozen_blending_sweeps");
            if (sweeps != case_setup.numerics.raw_settings.end()) {
                const auto& value = sweeps->second;
                if (value.empty() || value.find_first_not_of("0123456789") != std::string::npos)
                    throw std::invalid_argument("sst_frozen_blending_sweeps requires an integer in [1, 200]");
                const auto count = std::stoul(value);
                if (count < 1 || count > 200)
                    throw std::invalid_argument("sst_frozen_blending_sweeps must be in [1, 200]");
                sst_controls.sst_frozen_blending_sweeps = count;
            }
            const auto damping = case_setup.numerics.raw_settings.find(
                "sst_picard_damping");
            if (damping != case_setup.numerics.raw_settings.end()) {
                std::size_t used = 0;
                double value=0.0;
                try { value=std::stod(damping->second, &used); }
                catch (const std::exception&) {
                    throw std::invalid_argument("invalid sst_picard_damping");
                }
                if (used != damping->second.size() ||
                    !std::isfinite(value) || !(value>0.0 && value<=1.0))
                    throw std::invalid_argument("sst_picard_damping must be in (0,1]");
                sst_controls.sst_picard_damping = value;
                std::cout << "SST Picard damping: " << value
                          << " (equation and convergence gates unchanged)\n";
            }
            const auto relative_gate = case_setup.numerics.raw_settings.find(
                "sst_scale_aware_convergence");
            if (relative_gate != case_setup.numerics.raw_settings.end()) {
                if (relative_gate->second != "true" && relative_gate->second != "false")
                    throw std::invalid_argument(
                        "sst_scale_aware_convergence must be true or false");
                sst_controls.sst_scale_aware_convergence =
                    relative_gate->second == "true";
                std::cout << "SST scale-aware convergence: "
                          << (sst_controls.sst_scale_aware_convergence ? "enabled" : "disabled")
                          << " (true equation residual, linear and physical gates retained)\n";
            }
            const auto sst_newton_setting = case_setup.numerics.raw_settings.find(
                "sst_omega_newton_sink");
            if (sst_newton_setting != case_setup.numerics.raw_settings.end()) {
                if (sst_newton_setting->second != "true" &&
                    sst_newton_setting->second != "false")
                    throw std::invalid_argument("sst_omega_newton_sink must be true or false");
                sst_controls.sst_omega_newton_sink = sst_newton_setting->second == "true";
                std::cout << "SST omega Newton sink: "
                          << (sst_controls.sst_omega_newton_sink ? "enabled" : "disabled") << "\n";
            }
            const auto sst_gs_setting = case_setup.numerics.raw_settings.find(
                "sst_sequential_omega_first");
            if (sst_gs_setting != case_setup.numerics.raw_settings.end()) {
                if (sst_gs_setting->second != "true" &&
                    sst_gs_setting->second != "false")
                    throw std::invalid_argument("sst_sequential_omega_first must be true or false");
                sst_controls.sst_sequential_omega_first = sst_gs_setting->second == "true";
                std::cout << "SST omega-first Picard: "
                          << (sst_controls.sst_sequential_omega_first ? "enabled" : "disabled") << "\n";
            }
            const auto sst_wall_setting = case_setup.numerics.raw_settings.find(
                "sst_wall_omega_factor");
            if (sst_wall_setting != case_setup.numerics.raw_settings.end()) {
                if (sst_wall_setting->second != "6" &&
                    sst_wall_setting->second != "60")
                    throw std::invalid_argument("sst_wall_omega_factor must be 6 or 60");
                sst_controls.sst_wall_omega_factor = std::stod(sst_wall_setting->second);
                std::cout << "SST wall omega face factor: "
                          << sst_controls.sst_wall_omega_factor
                          << " (not an OpenFOAM wall function)\n";
            }
            // V41: reject a misleading near-match that was previously ignored.
            // Silent fallback to 0.7 can invalidate controlled BFS A/B sweeps.
            if (case_setup.numerics.raw_settings.count("sst_linear_relaxation"))
                throw std::invalid_argument(
                    "unknown sst_linear_relaxation; use sst_transport_linear_relaxation");
            const auto sst_linear_relaxation = case_setup.numerics.raw_settings.find(
                "sst_transport_linear_relaxation");
            if (sst_linear_relaxation != case_setup.numerics.raw_settings.end()) {
                std::size_t parsed=0;
                double alpha=0.0;
                try { alpha=std::stod(sst_linear_relaxation->second,&parsed); }
                catch (const std::exception&) {
                    throw std::invalid_argument("invalid sst_transport_linear_relaxation");
                }
                if (parsed!=sst_linear_relaxation->second.size() ||
                    !std::isfinite(alpha) || alpha<=0.0 || alpha>1.0)
                    throw std::invalid_argument("sst_transport_linear_relaxation must be in (0,1]");
                sst_controls.sst_linear_relaxation=alpha;
            }
            for (const auto& setting : {std::pair<const char*,bool*>{
                     "sst_compensated_residual_gate", &sst_controls.sst_compensated_residual_gate},
                     {"sst_nonlinear_line_search", &sst_controls.sst_nonlinear_line_search},
                     {"sst_two_cycle_rescue_v41_experimental",
                      &sst_controls.sst_two_cycle_rescue_v41_experimental},
                     {"sst_anderson_m2_v20_experimental", &sst_controls.sst_anderson_m2_v20},
                     {"sst_jfnk_v22_experimental", &sst_controls.sst_jfnk_v22_experimental},
                     {"sst_consistent_inner_picard_experimental", &sst_controls.sst_consistent_inner_picard_experimental},
                     {"sst_implicit_spatial_rescue_v82_experimental",
                      &sst_controls.sst_implicit_spatial_rescue_v82_experimental},
                     {"sst_implicit_production_experimental",
                      &sst_controls.sst_implicit_production_experimental},
                     {"sst_block_preconditioner_v23_experimental",
                      &sst_controls.sst_block_preconditioner_v23_experimental},
                     {"sst_branch_preconditioner_v34_experimental",
                      &sst_controls.sst_branch_preconditioner_v34_experimental},
                     {"sst_spatial_block_preconditioner_v24_experimental",
                      &sst_controls.sst_spatial_block_preconditioner_v24_experimental},
                     {"sst_log_globalization_v25_experimental",
                      &sst_controls.sst_log_globalization_v25_experimental},
                     {"sst_smooth_globalization_v26_experimental",
                      &sst_controls.sst_smooth_globalization_v26_experimental},
                     {"sst_subspace_trust_v27_experimental",
                      &sst_controls.sst_subspace_trust_v27_experimental},
                     {"sst_adaptive_trust_v28_experimental",
                      &sst_controls.sst_adaptive_trust_v28_experimental},
                     {"sst_pseudo_transient_v29_experimental",
                      &sst_controls.sst_pseudo_transient_v29_experimental},
                     {"sst_coupled_ptc_v30_experimental",
                      &sst_controls.sst_coupled_ptc_v30_experimental},
                     {"sst_weighted_wall_matrix_v29_experimental",
                      &sst_controls.sst_weighted_wall_matrix_v29_experimental},
                     {"sst_owner_consistent_projection_v21_experimental",
                      &sst_controls.sst_owner_consistent_projection_v21},
                     {"sst_coupled_2x2_komega", &sst_controls.sst_coupled_2x2_komega},
                     {"sst_adaptive_relaxation", &sst_controls.sst_adaptive_relaxation}}) {
                const auto found=case_setup.numerics.raw_settings.find(setting.first);
                if (found != case_setup.numerics.raw_settings.end()) {
                    if (found->second != "true" && found->second != "false")
                        throw std::invalid_argument(std::string(setting.first)+" must be true or false");
                    *setting.second = found->second == "true";
                    std::cout << "Experimental " << setting.first << "=" << found->second
                              << " (global physical gates unchanged)\n";
                }
            }
            // CLI override for implicit production (takes precedence over raw_settings)
            if (options.sst_implicit_production) {
                sst_controls.sst_implicit_production_experimental = true;
                std::cout << "SST implicit production: enabled (CLI override)\n";
            }
            {
                const auto pl = case_setup.numerics.raw_settings.find(
                    "sst_production_limiter");
                if (pl != case_setup.numerics.raw_settings.end()) {
                    char* end = nullptr;
                    const double val = std::strtod(pl->second.c_str(), &end);
                    if (end != pl->second.c_str() + pl->second.size() ||
                        !std::isfinite(val) || val <= 0.0)
                        throw std::invalid_argument(
                            "sst_production_limiter must be a positive finite number");
                    sst_controls.sst_production_limiter = val;
                    experimental_sst_runtime.transport.sst_production_limiter = val;
                    std::cout << "SST production limiter=" << val << "\n";
                }
                const auto wpl = case_setup.numerics.raw_settings.find(
                    "sst_wall_production_limiter");
                if (wpl != case_setup.numerics.raw_settings.end()) {
                    char* end = nullptr;
                    const double val = std::strtod(wpl->second.c_str(), &end);
                    if (end != wpl->second.c_str() + wpl->second.size() ||
                        !std::isfinite(val) || val <= 0.0)
                        throw std::invalid_argument(
                            "sst_wall_production_limiter must be a positive finite number");
                    sst_controls.sst_wall_production_limiter = val;
                    experimental_sst_runtime.transport.sst_wall_production_limiter = val;
                    std::cout << "SST wall production limiter=" << val << "\n";
                }
            }
            const auto molecular_wall_diffusion = case_setup.numerics.raw_settings.find(
                "sst_molecular_wall_diffusion");
            if (molecular_wall_diffusion != case_setup.numerics.raw_settings.end()) {
                if (molecular_wall_diffusion->second != "true" &&
                    molecular_wall_diffusion->second != "false")
                    throw std::invalid_argument("sst_molecular_wall_diffusion must be true or false");
                sst_controls.sst_molecular_wall_diffusion =
                    molecular_wall_diffusion->second == "true";
            }
            std::cout << "SST molecular boundary diffusion: "
                      << (sst_controls.sst_molecular_wall_diffusion ? "experimental" : "legacy")
                      << " (only fixed-value wall faces; no wall function)\n";
            {
                const auto wnm = case_setup.numerics.raw_settings.find(
                    "sst_wall_nut_momentum");
                if (wnm != case_setup.numerics.raw_settings.end()) {
                    if (wnm->second != "true" && wnm->second != "false")
                        throw std::invalid_argument("sst_wall_nut_momentum must be true or false");
                    sst_controls.wall_nut_momentum = wnm->second == "true";
                    experimental_sst_runtime.transport.wall_nut_momentum =
                        sst_controls.wall_nut_momentum;
                }
                if (sst_controls.wall_nut_momentum)
                    std::cout << "SST wall momentum: effective viscosity (mu+nut) at wall faces\n";
                const auto wnmr = case_setup.numerics.raw_settings.find(
                    "sst_wall_nut_momentum_relaxation");
                if (wnmr != case_setup.numerics.raw_settings.end()) {
                    char* end = nullptr;
                    const double val = std::strtod(wnmr->second.c_str(), &end);
                    if (end != wnmr->second.c_str() + wnmr->second.size() ||
                        !std::isfinite(val) || val <= 0.0 || val > 1.0)
                        throw std::invalid_argument(
                            "sst_wall_nut_momentum_relaxation must be in (0, 1]");
                    sst_controls.wall_nut_momentum_relaxation = val;
                    experimental_sst_runtime.transport.wall_nut_momentum_relaxation = val;
                    if (sst_controls.wall_nut_momentum)
                        std::cout << "SST wall momentum relaxation=" << val << "\n";
                }
            }
            const auto correction_v19=case_setup.numerics.raw_settings.find(
                "v19_sst_equilibrated_defect_correction_experimental");
            if (correction_v19!=case_setup.numerics.raw_settings.end()) {
                if (correction_v19->second!="enabled" && correction_v19->second!="disabled")
                    throw std::invalid_argument(
                        "v19_sst_equilibrated_defect_correction_experimental must be enabled or disabled");
                sst_controls.sst_equilibrated_defect_correction_v19 =
                    correction_v19->second=="enabled";
            }
            if (sst_controls.sst_coupled_ptc_v30_experimental)
                sst_controls.sst_continuation_state_v30 =
                    &experimental_sst_runtime.coupled_ptc_v30;
            validate_turbulence_controls(sst_controls);

            const auto boundary_contract =
                make_sst_runtime_boundary_contract(case_setup);
            std::vector<std::string> wall_patch_names;
            for (std::size_t patch_index = 0;
                 patch_index < mesh.boundary().n_patches(); ++patch_index) {
                const auto& patch = mesh.boundary().patch(patch_index);
                const auto* bc = case_setup.find_boundary(patch.name);
                if (bc == nullptr)
                    throw std::invalid_argument(
                        "production solver: SST runtime has no case boundary metadata for patch '" +
                        patch.name + "'");
                const bool declared_wall =
                    bc->type == BCType::WALL ||
                    bc->value_type == BCValueType::WALL_NO_SLIP ||
                    bc->value_type == BCValueType::WALL_SLIP ||
                    bc->value_type == BCValueType::WALL_THERMAL;
                if (declared_wall) {
                    if (patch.type != PatchType::WALL)
                        throw std::invalid_argument(
                            "production solver: SST case declares wall patch '" +
                            patch.name + "' but mesh patch is not WALL");
                    wall_patch_names.push_back(patch.name);
                }
            }
            if (wall_patch_names.empty())
                throw std::invalid_argument(
                    "production solver: experimental SST requires at least one "
                    "explicit wall patch for wall-distance reconstruction");

            std::map<std::string, std::array<double, 3>> fixed_velocity_values;
            for (const auto& [name, bc] : ubc) {
                if (bc.type == VelocityBoundaryCondition::Type::FIXED_VALUE)
                    fixed_velocity_values.emplace(
                        name, std::array<double, 3>{bc.value.x, bc.value.y, bc.value.z});
            }

            const FvGeometry sst_geometry = build_fv_geometry(mesh);
            if (!options.restart.empty()) {
                experimental_sst_state.emplace(mesh.n_cells());
                const auto wall_distance = compute_mesh_cell_wall_distance(
                    mesh, sst_geometry, wall_patch_names);
                // Stage and validate U, p, k, omega and derived SST fields
                // before changing live fields. The solver re-reads the same
                // checkpoint through its normal initialization transaction.
                (void)restore_sst_production_state_from_dat(
                    options.restart.string(), mesh, U, p,
                    *experimental_sst_state, wall_distance.distance,
                    sst_controls, fixed_velocity_values, true);

                // Stage A: state immediately after the driver's SST DAT
                // hydration helper, before the solver performs its own read.
                std::ostringstream driver_sst_json;
                driver_sst_json << "{\"stage\":\"after_driver_sst_dat_restore\"";
                const auto write_driver_scalar = [&](const char* name, const auto& field) {
                    driver_sst_json << ",\"" << name << "\":[";
                    for (std::size_t cell = 0; cell < mesh.n_cells(); ++cell) {
                        if (cell != 0) driver_sst_json << ",";
                        driver_sst_json << json_number(field(cell));
                    }
                    driver_sst_json << "]";
                };
                driver_sst_json << ",\"U\":[";
                for (std::size_t cell = 0; cell < mesh.n_cells(); ++cell) {
                    if (cell != 0) driver_sst_json << ",";
                    driver_sst_json << "[" << json_number(U(cell, 0)) << ","
                                    << json_number(U(cell, 1)) << ","
                                    << json_number(U(cell, 2)) << "]";
                }
                driver_sst_json << "]";
                write_driver_scalar("p", p);
                write_driver_scalar("k", experimental_sst_state->k);
                write_driver_scalar("omega", experimental_sst_state->omega);
                write_driver_scalar("nu_t", experimental_sst_state->nu_t);
                write_driver_scalar("strain_rate", experimental_sst_state->strain_rate);
                write_driver_scalar("wall_distance", experimental_sst_state->wall_distance);
                driver_sst_json << ",\"fixed_velocity_values\":{";
                bool first_driver_patch = true;
                for (const auto& [patch, bc] : fixed_velocity_values) {
                    if (!first_driver_patch) driver_sst_json << ",";
                    first_driver_patch = false;
                    driver_sst_json << "\"" << json_escape(patch) << "\":["
                                    << json_number(bc[0]) << ","
                                    << json_number(bc[1]) << ","
                                    << json_number(bc[2]) << "]";
                }
                driver_sst_json << "}}";
                write_text_file_atomic(
                    options.output_dir / "sst_driver_pre_solver_state.json",
                    driver_sst_json.str());
            } else {
                if (!case_setup.has_initial_condition ||
                    case_setup.initial_condition.scalar_fields.find("k") ==
                        case_setup.initial_condition.scalar_fields.end() ||
                    case_setup.initial_condition.scalar_fields.find("omega") ==
                        case_setup.initial_condition.scalar_fields.end())
                    throw std::invalid_argument(
                        "production solver: experimental SST requires explicit "
                        "initial_condition.scalar_fields.k and .omega, or a DAT restart");
                experimental_sst_state.emplace(
                    initialize_sst_production_state_from_mesh(
                        mesh, case_setup, sst_controls, U,
                        fixed_velocity_values, wall_patch_names));
                if (options.initial_sst_fields) {
                    std::vector<std::pair<std::string,ScalarCellField>> scalars;
                    if (!read_scalar_fields_hdf5(mesh_path,scalars))
                        throw std::invalid_argument("hybrid SST fields cannot be read from HDF5");
                    bool found_k=false, found_omega=false;
                    for (const auto& [name,field]:scalars) {
                        if (name!="k" && name!="omega") continue;
                        if (field.size()!=mesh.n_cells() || field.dimension()!=1)
                            throw std::invalid_argument("hybrid SST scalar shape mismatch");
                        bool& found=name=="k" ? found_k : found_omega;
                        if (found)
                            throw std::invalid_argument("duplicate hybrid SST scalar");
                        found=true;
                        for (std::size_t c=0;c<mesh.n_cells();++c) {
                            const double value=field(c);
                            if (!std::isfinite(value) ||
                                !(value>=(name=="k" ? sst_controls.k_min : sst_controls.omega_min)))
                                throw std::invalid_argument("hybrid SST field contains an invalid or subfloor value");
                            if (name=="k") experimental_sst_state->k(c)=value;
                            else experimental_sst_state->omega(c)=value;
                        }
                    }
                    if (!found_k || !found_omega)
                        throw std::invalid_argument("hybrid SST requires k and omega datasets");
                    refresh_sst_production_derived_state_from_mesh(
                        *experimental_sst_state,mesh,sst_controls,U,
                        fixed_velocity_values,wall_patch_names);
                    std::cout << "HYBRID_INITIAL_SST_FIELDS imported nonuniform k and omega"
                                 " (derived nut refreshed; NOT qualified)\n";
                }
            }

            // A case/HDF5 initial pressure is physical static pressure, but
            // the SST momentum unknown is p* = p_static + 2/3 rho k. The
            // imported/declared U and p fields are now made explicit so the
            // solver's generic uniform initializer cannot overwrite this
            // cell-wise modified-pressure state. DAT restart pressure is
            // already p* and deliberately bypasses this conversion.
            if (options.restart.empty()) {
                if (!options.initial_velocity_field) {
                    for (std::size_t cell = 0; cell < mesh.n_cells(); ++cell)
                        U.set(cell, initialization.uniform_velocity.x,
                              initialization.uniform_velocity.y,
                              initialization.uniform_velocity.z);
                }
                if (!options.initial_pressure_field)
                    p.fill(case_setup.initial_condition.pressure);
                convert_sst_static_pressure_initial_field(
                    p, *experimental_sst_state, sst_controls.density);
                initialization.mode = InitializationMode::Provided;
            }

            // Keep pressure BCs as physical static pressure. Build a face-wise
            // modified-pressure snapshot; ZERO_GRADIENT k uses each face owner.
            experimental_sst_runtime.state = &*experimental_sst_state;
            experimental_sst_runtime.transport = sst_controls;
            experimental_sst_runtime.k_boundary_conditions = boundary_contract.k;
            update_sst_static_pressure_face_values(
                mesh, *experimental_sst_state, sst_controls.density,
                pbc, experimental_sst_runtime.k_boundary_conditions,
                *experimental_sst_runtime.pressure_face_values, 1);
            for (auto& [patch_name, pressure_bc] : pbc) {
                (void)patch_name;
                if (pressure_bc.type == ScalarBoundaryType::FIXED_VALUE)
                    pressure_bc.face_values = experimental_sst_runtime.pressure_face_values;
            }
            experimental_sst_runtime.omega_boundary_conditions = boundary_contract.omega;
            experimental_sst_runtime.wall_patch_names = wall_patch_names;
            experimental_sst_runtime.wall_omega_sst_patches =
                boundary_contract.wall_omega_sst_patches;
            // Larger SST inner budgets may be needed for high-Re separated
            // flows. This setting changes only the work budget, never the
            // fixed 1e-8 acceptance tolerance or conservation gates.
            std::size_t sst_inner_budget = 100;
            const auto budget_it = case_setup.numerics.raw_settings.find(
                "sst_transport_max_iterations");
            if (budget_it != case_setup.numerics.raw_settings.end()) {
                const auto& declared = budget_it->second;
                std::size_t end = 0;
                unsigned long parsed = 0;
                try {
                    parsed = std::stoul(declared, &end, 10);
                } catch (const std::exception&) {
                    throw std::invalid_argument(
                        "SST transport budget must be a decimal integer in [1, 2000]");
                }
                if (end != declared.size() || parsed < 1 || parsed > 2000)
                    throw std::invalid_argument(
                        "SST transport budget must be a decimal integer in [1, 2000]");
                sst_inner_budget = static_cast<std::size_t>(parsed);
            }
            experimental_sst_runtime.max_transport_iterations = sst_inner_budget;
            // Pseudo-transient mode uses a relaxed transport tolerance so the
            // turbulence only PROGRESSES at each outer step; full convergence
            // is deferred to certification.
            if (options.sst_pseudo_transient) {
                experimental_sst_runtime.transport_tolerance =
                    case_setup.numerics.raw_settings.count("sst_transport_tolerance_relaxed")
                        ? 0.0 // will be read below
                        : 1e-4;
            } else {
                experimental_sst_runtime.transport_tolerance = 1e-8;
            }
            const auto bootstrap = case_setup.numerics.raw_settings.find("sst_bootstrap_iterations");
            if (bootstrap != case_setup.numerics.raw_settings.end()) {
                const auto& value = bootstrap->second;
                if (value.empty() || value.find_first_not_of("0123456789") != std::string::npos)
                    throw std::invalid_argument("sst_bootstrap_iterations requires an integer in [1, 200]");
                const auto count = std::stoul(value);
                if (count < 1 || count > 200)
                    throw std::invalid_argument("sst_bootstrap_iterations must be in [1, 200]");
                experimental_sst_runtime.bootstrap_transport_iterations = count;
            }
            const auto post_cert = case_setup.numerics.raw_settings.find(
                "sst_certification_use_post_momentum");
            if (post_cert != case_setup.numerics.raw_settings.end()) {
                if (post_cert->second != "true" && post_cert->second != "false")
                    throw std::invalid_argument("sst_certification_use_post_momentum expects true or false");
                experimental_sst_runtime.certification_use_post_sst_momentum =
                    post_cert->second == "true";
                if (experimental_sst_runtime.certification_use_post_sst_momentum &&
                    !controls.require_post_sst_momentum_reassembly)
                    throw std::invalid_argument("SST post-momentum certification requires v7_post_sst_momentum_gate");
            }
            // Loose-coupling SST inner budget: after bootstrap, SST only
            // progresses at each outer step; full convergence is deferred to
            // certification. Default 20 iterations per outer step.
            const auto loose_it = case_setup.numerics.raw_settings.find(
                "sst_transport_loose_iterations");
            if (loose_it != case_setup.numerics.raw_settings.end()) {
                const auto& declared = loose_it->second;
                std::size_t end = 0;
                unsigned long parsed = 0;
                try {
                    parsed = std::stoul(declared, &end, 10);
                } catch (const std::exception&) {
                    throw std::invalid_argument(
                        "SST transport loose iterations must be a decimal integer in [1, 200]");
                }
                if (end != declared.size() || parsed < 1 || parsed > 200)
                    throw std::invalid_argument(
                        "SST transport loose iterations must be a decimal integer in [1, 200]");
                experimental_sst_runtime.loose_transport_iterations =
                    static_cast<std::size_t>(parsed);
            }
            {
                const auto tol_it = case_setup.numerics.raw_settings.find(
                    "sst_transport_tolerance");
                if (tol_it != case_setup.numerics.raw_settings.end()) {
                    std::size_t parsed = 0;
                    double tol = 0.0;
                    try { tol = std::stod(tol_it->second, &parsed); }
                    catch (const std::exception&) {
                        throw std::invalid_argument("invalid sst_transport_tolerance");
                    }
                    if (parsed != tol_it->second.size() ||
                        !std::isfinite(tol) || tol <= 0.0)
                        throw std::invalid_argument(
                            "sst_transport_tolerance must be finite and positive");
                    experimental_sst_runtime.transport_tolerance = tol;
                }
            }
            // Relaxed transport tolerance for pseudo-transient mode.
            {
                const auto tol_it = case_setup.numerics.raw_settings.find(
                    "sst_transport_tolerance_relaxed");
                if (tol_it != case_setup.numerics.raw_settings.end()) {
                    std::size_t parsed = 0;
                    double tol = 0.0;
                    try { tol = std::stod(tol_it->second, &parsed); }
                    catch (const std::exception&) {
                        throw std::invalid_argument("invalid sst_transport_tolerance_relaxed");
                    }
                    if (parsed != tol_it->second.size() ||
                        !std::isfinite(tol) || tol <= 0.0 || tol > 1e-2)
                        throw std::invalid_argument(
                            "sst_transport_tolerance_relaxed must be finite, positive, and <= 1e-2");
                    experimental_sst_runtime.transport_tolerance = tol;
                    if (options.sst_pseudo_transient)
                        std::cout << "SST relaxed transport tolerance: " << tol << "\n";
                }
            }
            {
                const auto kf_it = case_setup.numerics.raw_settings.find(
                    "sst_max_k_floor_events");
                if (kf_it != case_setup.numerics.raw_settings.end()) {
                    std::size_t end = 0;
                    unsigned long parsed = 0;
                    try { parsed = std::stoul(kf_it->second, &end, 10); }
                    catch (const std::exception&) {
                        throw std::invalid_argument("invalid sst_max_k_floor_events");
                    }
                    if (end != kf_it->second.size() || parsed > 100000)
                        throw std::invalid_argument(
                            "sst_max_k_floor_events must be a non-negative integer");
                    sst_controls.sst_max_k_floor_events =
                        static_cast<std::size_t>(parsed);
                    experimental_sst_runtime.transport.sst_max_k_floor_events =
                        sst_controls.sst_max_k_floor_events;
                }
            }
            {
                const auto of_it = case_setup.numerics.raw_settings.find(
                    "sst_max_omega_floor_events");
                if (of_it != case_setup.numerics.raw_settings.end()) {
                    std::size_t end = 0;
                    unsigned long parsed = 0;
                    try { parsed = std::stoul(of_it->second, &end, 10); }
                    catch (const std::exception&) {
                        throw std::invalid_argument("invalid sst_max_omega_floor_events");
                    }
                    if (end != of_it->second.size() || parsed > 100000)
                        throw std::invalid_argument(
                            "sst_max_omega_floor_events must be a non-negative integer");
                    sst_controls.sst_max_omega_floor_events =
                        static_cast<std::size_t>(parsed);
                    experimental_sst_runtime.transport.sst_max_omega_floor_events =
                        sst_controls.sst_max_omega_floor_events;
                }
            }
            {
                const auto urf_it = case_setup.numerics.raw_settings.find(
                    "sst_simple_relaxation");
                if (urf_it != case_setup.numerics.raw_settings.end()) {
                    char* end = nullptr;
                    const double parsed = std::strtod(
                        urf_it->second.c_str(), &end);
                    if (end != urf_it->second.c_str() + urf_it->second.size() ||
                        !(parsed > 0.0 && parsed <= 1.0) || !std::isfinite(parsed))
                        throw std::invalid_argument(
                            "sst_simple_relaxation must be a finite value in (0,1]");
                    sst_controls.sst_simple_relaxation = parsed;
                    experimental_sst_runtime.transport.sst_simple_relaxation =
                        parsed;
                    std::cout << "SST simple k/omega relaxation urf="
                              << parsed << "\n";
                }
            }
            {
                const auto nut_it = case_setup.numerics.raw_settings.find(
                    "sst_nu_t_relaxation");
                if (nut_it != case_setup.numerics.raw_settings.end()) {
                    char* end = nullptr;
                    const double parsed = std::strtod(
                        nut_it->second.c_str(), &end);
                    if (end != nut_it->second.c_str() + nut_it->second.size() ||
                        !(parsed > 0.0 && parsed <= 1.0) || !std::isfinite(parsed))
                        throw std::invalid_argument(
                            "sst_nu_t_relaxation must be a finite value in (0,1]");
                    sst_controls.sst_nu_t_relaxation = parsed;
                    experimental_sst_runtime.transport.sst_nu_t_relaxation =
                        parsed;
                    std::cout << "SST nu_t relaxation urf=" << parsed << "\n";
                }
            }
            const auto provisional = case_setup.numerics.raw_settings.find(
                "sst_outer_provisional");
            if (provisional != case_setup.numerics.raw_settings.end()) {
                if (provisional->second == "enabled")
                    experimental_sst_runtime.allow_bounded_provisional_transport = true;
                else if (provisional->second != "disabled")
                    throw std::invalid_argument(
                        "sst_outer_provisional must be enabled or disabled");
                std::cout << "SST bounded provisional outer coupling: "
                          << provisional->second
                          << " (final SST and conservation gates UNCHANGED)\n";
            }
            // CLI override for provisional outer coupling (loose coupling:
            // SST progresses at each outer step, full convergence deferred
            // to certification).
            if (options.sst_provisional) {
                experimental_sst_runtime.allow_bounded_provisional_transport = true;
                std::cout << "SST bounded provisional outer coupling: enabled (CLI override)\n";
            }
            // CLI override for coupled 2x2 k/omega solver (full Jacobian with
            // cross terms, applied at every transport iteration).
            if (options.sst_coupled_2x2) {
                sst_controls.sst_coupled_2x2_komega = true;
                std::cout << "SST coupled 2x2 k/omega solver: enabled (CLI override)\n";
            }
            // CLI override for pseudo-transient k/omega transport: adds an
            // artificial mass term (k - k_old)/dt to damp the stiff source
            // coupling on wall-resolved meshes, and relaxes the transport
            // tolerance to sst_transport_tolerance_relaxed.
            if (options.sst_pseudo_transient) {
                sst_controls.sst_pseudo_transient_experimental = true;
                std::cout << "SST pseudo-transient k/omega transport: enabled (CLI override)\n";
            }
            // Read pseudo-transient dt from raw_settings (default 0.05).
            const auto dt_it = case_setup.numerics.raw_settings.find(
                "sst_pseudo_transient_dt");
            if (dt_it != case_setup.numerics.raw_settings.end()) {
                const auto& declared = dt_it->second;
                char* end = nullptr;
                const double parsed = std::strtod(declared.c_str(), &end);
                if (end != declared.c_str() + declared.size() || parsed < 0.0)
                    throw std::invalid_argument(
                        "sst_pseudo_transient_dt must be a non-negative floating-point number");
                sst_controls.sst_pseudo_transient_dt = parsed;
                if (parsed > 0.0)
                    std::cout << "SST pseudo-transient dt: " << parsed << "\n";
            }
            const auto v83_progress = case_setup.numerics.raw_settings.find(
                "v83_provisional_outer_merit_progress");
            if (v83_progress != case_setup.numerics.raw_settings.end()) {
                if (v83_progress->second != "enabled" &&
                    v83_progress->second != "disabled")
                    throw std::invalid_argument(
                        "v83_provisional_outer_merit_progress must be enabled or disabled");
                experimental_sst_runtime.sst_provisional_merit_progress_v83_experimental =
                    v83_progress->second == "enabled";
                if (experimental_sst_runtime.sst_provisional_merit_progress_v83_experimental) {
                    if (!experimental_sst_runtime.allow_bounded_provisional_transport)
                        throw std::invalid_argument(
                            "V83 requires sst_outer_provisional=enabled");
                    std::cout << "V83 bounded inexact outer progress: EXPERIMENTAL, "
                                 "physical U/p/flux/SST merit required; final SST gate UNCHANGED\n";
                }
            }
            const auto skip_save = case_setup.numerics.raw_settings.find(
                "skip_transactional_save");
            if (skip_save != case_setup.numerics.raw_settings.end()) {
                if (skip_save->second == "enabled")
                    experimental_sst_runtime.skip_transactional_save = true;
                else if (skip_save->second != "disabled")
                    throw std::invalid_argument(
                        "skip_transactional_save must be enabled or disabled");
                std::cout << "SST transactional save/restore: "
                          << skip_save->second
                          << " (benchmarking only, rollback disabled)\n";
            }
            const auto v84_window = case_setup.numerics.raw_settings.find(
                "v84_bounded_nonmonotone_outer_progress");
            if (v84_window != case_setup.numerics.raw_settings.end()) {
                if (v84_window->second != "enabled" && v84_window->second != "disabled")
                    throw std::invalid_argument(
                        "v84_bounded_nonmonotone_outer_progress must be enabled or disabled");
                controls.nonmonotone_outer_progress_v84_experimental =
                    v84_window->second == "enabled";
                if (controls.nonmonotone_outer_progress_v84_experimental)
                    std::cout << "V84 finite-window full FV progress EXPERIMENTAL; "
                                 "V8 final convergence thresholds UNCHANGED\n";
            }
            const auto v85_window = case_setup.numerics.raw_settings.find(
                "v85_bounded_nonmonotone_outer_progress");
            if (v85_window != case_setup.numerics.raw_settings.end()) {
                if (v85_window->second != "enabled" && v85_window->second != "disabled")
                    throw std::invalid_argument(
                        "v85_bounded_nonmonotone_outer_progress must be enabled or disabled");
                controls.bounded_outer_progress_v85_experimental =
                    v85_window->second == "enabled";
                if (controls.bounded_outer_progress_v85_experimental)
                    std::cout << "V85 six-state recoverable SST window EXPERIMENTAL; "
                                 "V8 final convergence thresholds UNCHANGED\n";
            }
            const auto v86_trust = case_setup.numerics.raw_settings.find(
                "v86_bfs_physical_trust_region");
            if (v86_trust != case_setup.numerics.raw_settings.end()) {
                if (v86_trust->second!="enabled" && v86_trust->second!="disabled")
                    throw std::invalid_argument(
                        "v86_bfs_physical_trust_region must be enabled or disabled");
                if (v86_trust->second=="enabled") {
                    const auto inlet=ubc.find("inlet");
                    if (inlet==ubc.end() ||
                        inlet->second.type!=VelocityBoundaryCondition::Type::FIXED_VALUE)
                        throw std::invalid_argument(
                            "V86 BFS trust region requires fixed velocity inlet");
                    controls.bfs_inlet_speed_v86=inlet->second.value.mag();
                    controls.bfs_field_trust_v86_experimental=true;
                    std::cout<<"V86 BFS field trust enabled, U_inlet="
                             <<controls.bfs_inlet_speed_v86
                             <<" (velocity<=2 Uin, k<=0.03 Uin^2; NOT a physical certificate)\n";
                }
            }
            const auto v87_screen = case_setup.numerics.raw_settings.find(
                "v87_bfs_early_velocity_screen");
            if (v87_screen != case_setup.numerics.raw_settings.end()) {
                if (v87_screen->second!="enabled" && v87_screen->second!="disabled")
                    throw std::invalid_argument(
                        "v87_bfs_early_velocity_screen must be enabled or disabled");
                controls.bfs_early_velocity_screen_v87_experimental =
                    v87_screen->second=="enabled";
                if (controls.bfs_early_velocity_screen_v87_experimental)
                    std::cout << "V87 pre-SST velocity screen EXPERIMENTAL; "
                              << "V86 post-SST guard and final thresholds UNCHANGED\n";
            }
            const auto v88_step=case_setup.numerics.raw_settings.find(
                "v88_bfs_local_step_trust");
            if (v88_step != case_setup.numerics.raw_settings.end()) {
                if (v88_step->second!="enabled" && v88_step->second!="disabled")
                    throw std::invalid_argument(
                        "v88_bfs_local_step_trust must be enabled or disabled");
                controls.bfs_local_step_trust_v88_experimental =
                    v88_step->second=="enabled";
                if (controls.bfs_local_step_trust_v88_experimental)
                    std::cout << "V88 pre-SST LOCAL delta-U trust enabled "
                              << "(default 0.5 Uin, same final physical thresholds; EXPERIMENTAL)\n";
            }
            const auto v89_trust=case_setup.numerics.raw_settings.find(
                "v89_bfs_pressure_transverse_trust");
            if (v89_trust!=case_setup.numerics.raw_settings.end()) {
                if(v89_trust->second!="enabled" && v89_trust->second!="disabled")
                    throw std::invalid_argument("v89_bfs_pressure_transverse_trust must be enabled or disabled");
                controls.bfs_pressure_transverse_trust_v89_experimental =
                    v89_trust->second=="enabled";
                if (controls.bfs_pressure_transverse_trust_v89_experimental)
                    std::cout << "V89 pre/post SST gauge-invariant pressure and transverse "
                              << "momentum trust EXPERIMENTAL (full U/p/k/omega final gates unchanged)\n";
            }
            const auto v90_pseudo = case_setup.numerics.raw_settings.find(
                "v90_pseudo_provisional_momentum");
            if (v90_pseudo != case_setup.numerics.raw_settings.end()) {
                if (v90_pseudo->second != "enabled" && v90_pseudo->second != "disabled")
                    throw std::invalid_argument(
                        "v90_pseudo_provisional_momentum must be enabled or disabled");
                controls.bfs_pseudo_provisional_v90_experimental =
                    v90_pseudo->second == "enabled";
                if (controls.bfs_pseudo_provisional_v90_experimental) {
                    // Explicit configuration is REQUIRED; no arbitrary hidden cap.
                    const auto cap_it = case_setup.numerics.raw_settings.find(
                        "v90_pseudo_maximum_diagonal_fraction");
                    if (cap_it == case_setup.numerics.raw_settings.end())
                        throw std::invalid_argument("V90 requires explicit pseudo diagonal cap");
                    std::size_t consumed = 0;
                    double cap = 0.0;
                    try { cap = std::stod(cap_it->second, &consumed); }
                    catch (const std::exception&) {
                        throw std::invalid_argument("invalid V90 pseudo diagonal cap");
                    }
                    if (consumed != cap_it->second.size() || !std::isfinite(cap) ||
                        cap <= 0.0 || cap > 1.0)
                        throw std::invalid_argument("V90 pseudo diagonal cap must be in (0,1]");
                    controls.pseudo_momentum.maximum_diagonal_fraction = cap;
                    std::cout << "V90 bounded pseudo-momentum plus provisional SST: "
                                 "EXPERIMENTAL, cap=" << cap
                              << ", true steady U/p/k/omega residuals required; "
                                 "NO final certificate from pseudo mass\n";
                }
            }
            std::cout << "SST transport max inner iterations "
                      << sst_inner_budget << " (unchanged tolerance 1e-8)\n";
            if (!boundary_contract.wall_omega_sst_patches.empty()) {
                experimental_sst_runtime.omega_face_values =
                    make_sst_wall_omega_face_values(
                        mesh, sst_geometry,
                        boundary_contract.wall_omega_sst_patches, sst_controls);
                require_supported_sst_runtime_boundaries(
                    boundary_contract, mesh, sst_geometry,
                    &experimental_sst_runtime.omega_face_values);
            } else {
                require_supported_sst_runtime_boundaries(
                    boundary_contract, mesh, sst_geometry, nullptr);
            }
            controls.sst_runtime = &experimental_sst_runtime;
            if (controls.outer_ptc_balance_v32_experimental) {
                experimental_sst_runtime.outer_ptc_balance_v32.fraction=
                    v32_initial_fraction_override;
                experimental_sst_runtime.outer_ptc_balance_v32.validate();
            }
            if (is_case_hdf5) {
                const auto it=case_setup.numerics.raw_settings.find(
                    "v15_stage_openfoam_wall_triplet_reference");
                if (it!=case_setup.numerics.raw_settings.end()) {
                    if (it->second!="true" && it->second!="false")
                        throw std::invalid_argument(
                            "v15_stage_openfoam_wall_triplet_reference must be true or false");
                    experimental_sst_runtime.stage_openfoam_wall_triplet_v15 =
                        it->second=="true";
                    if (experimental_sst_runtime.stage_openfoam_wall_triplet_v15)
                        std::cout << "V15 atomic wall triplet staged at accepted states; "
                                     "REFERENCE ONLY; no FV wall operator changed\n";
                }
            }
            const auto active_wall_v17 = case_setup.numerics.raw_settings.find(
                "v17_openfoam_wall_operator_experimental");
            if (active_wall_v17 != case_setup.numerics.raw_settings.end()) {
                if (active_wall_v17->second != "enabled" &&
                    active_wall_v17->second != "disabled")
                    throw std::invalid_argument(
                        "v17_openfoam_wall_operator_experimental must be enabled or disabled");
                if (active_wall_v17->second == "enabled") {
                    if (!sst_controls.sst_molecular_wall_diffusion)
                        throw std::invalid_argument(
                            "V17 active wall operator requires sst_molecular_wall_diffusion=true");
                    if (boundary_contract.wall_omega_sst_patches.size()!=wall_patch_names.size())
                        throw std::invalid_argument(
                            "V17 active wall operator requires omegaWallFunction on every WALL patch");
                    for (const auto& bc : case_setup.boundary_conditions) {
                        if (bc.type != BCType::WALL) continue;
                        bool kqr=false;
                        for (const auto& scalar : bc.sst_scalar_conditions)
                            if (scalar.field=="k" &&
                                scalar.type==cfdx::io::SSTScalarBoundaryType::WALL_KQ_R)
                                kqr=true;
                        if (!kqr)
                            throw std::invalid_argument(
                                "V17 active wall operator requires kqRWallFunction on every WALL patch");
                        const auto wall_velocity=fixed_velocity_values.find(bc.patch_name);
                        if (wall_velocity==fixed_velocity_values.end() ||
                            wall_velocity->second!=std::array<double,3>{0.,0.,0.})
                            throw std::invalid_argument(
                                "V17 active wall operator requires explicit stationary noSlip walls");
                    }
                    if (controls.pseudo_momentum.enabled || controls.transient.enabled)
                        throw std::invalid_argument(
                            "V17 active wall operator supports steady solve without pseudo-momentum only");
                    experimental_sst_runtime.active_openfoam_wall_operator_v17=true;
                    std::cout << "V17 ACTIVE wall operator: nut face momentum,"
                                 " omega face SST and G owner SST."
                                 " OpenFOAM-equivalence=NOT_CERTIFIED\n";
                }
            }
            const auto owner_wall_v18=case_setup.numerics.raw_settings.find(
                "v18_omega_wall_owner_constraints_experimental");
            if (owner_wall_v18!=case_setup.numerics.raw_settings.end()) {
                if (owner_wall_v18->second!="enabled" && owner_wall_v18->second!="disabled")
                    throw std::invalid_argument(
                        "v18_omega_wall_owner_constraints_experimental must be enabled or disabled");
                if (owner_wall_v18->second=="enabled") {
                    experimental_sst_runtime.omega_wall_owner_constraints_v18=true;
                    std::cout << "V18 experimental omega OWNER constraint active; "
                                 "area-weighted corner targets, equation rows and "
                                 "returned residual recomputed; OpenFOAM-equivalence=NOT_CERTIFIED\n";
                }
            }
            const auto corner_v19=case_setup.numerics.raw_settings.find(
                "v19_omega_corner_equal_faces_experimental");
            if (corner_v19!=case_setup.numerics.raw_settings.end()) {
                if (corner_v19->second!="enabled" && corner_v19->second!="disabled")
                    throw std::invalid_argument(
                        "v19_omega_corner_equal_faces_experimental must be enabled or disabled");
                if (corner_v19->second=="enabled") {
                    if (!experimental_sst_runtime.omega_wall_owner_constraints_v18)
                        throw std::invalid_argument(
                            "V19 corner face-count policy requires V18 omega-owner constraints");
                    experimental_sst_runtime.omega_wall_corner_face_count_v19=true;
                }
            }
            std::cout << "V19 SST equilibrated correction="
                      << sst_controls.sst_equilibrated_defect_correction_v19
                      << " omega corner equal-faces="
                      << experimental_sst_runtime.omega_wall_corner_face_count_v19
                      << " (experimental, NOT OpenFOAM qualified)\n";
            solver_restart_fields.k = &experimental_sst_state->k;
            solver_restart_fields.omega = &experimental_sst_state->omega;
            std::cerr
                << "WARNING: experimental SST runtime explicitly enabled. "
                    "This path is not physically qualified and does not enable "
                    "the general RANS selector.\n";
        }

        if (options.experimental_kepsilon && !options.experimental_sst) {
            if (production_s2s_radiation_requested(case_setup))
                throw std::invalid_argument(
                    "production solver: experimental KEpsilon-radiation coupling is "
                    "not implemented");
            TurbulenceTransportControls ke_controls;
            ke_controls.model = TurbulenceModel::KEPSILON;
            ke_controls.density = controls.density;
            ke_controls.molecular_viscosity = controls.kinematic_viscosity;
            // Default k-epsilon constants.
            ke_controls.C_mu = 0.09;
            ke_controls.C1 = 1.44;
            ke_controls.C2 = 1.92;
            ke_controls.sigma_k = 1.0;
            ke_controls.sigma_epsilon = 1.3;
            // Read from case raw_settings if provided.
            const auto read_double = [&](const char* key, double& out) {
                auto it = case_setup.numerics.raw_settings.find(key);
                if (it != case_setup.numerics.raw_settings.end()) {
                    std::size_t used = 0;
                    double value = 0.0;
                    try { value = std::stod(it->second, &used); }
                    catch (const std::exception&) {
                        throw std::invalid_argument(std::string("invalid ") + key);
                    }
                    if (used != it->second.size() || !std::isfinite(value))
                        throw std::invalid_argument(std::string("invalid ") + key);
                    out = value;
                }
            };
            read_double("ke_C_mu", ke_controls.C_mu);
            read_double("ke_C1", ke_controls.C1);
            read_double("ke_C2", ke_controls.C2);
            read_double("ke_sigma_k", ke_controls.sigma_k);
            read_double("ke_sigma_epsilon", ke_controls.sigma_epsilon);
            read_double("ke_transport_linear_relaxation", ke_controls.sst_linear_relaxation);
            read_double("ke_simple_relaxation", ke_controls.ke_simple_relaxation);
            read_double("ke_k_min", ke_controls.k_min);
            read_double("ke_epsilon_min", ke_controls.epsilon_min);
            read_double("ke_nu_t_limit_factor", ke_controls.ke_nu_t_limit_factor);
            // Read k-epsilon convection scheme from raw_settings.
            // UPWIND (default, first-order) causes excessive numerical diffusion
            // in separated shear layers → premature reattachment on BFS.
            // SECOND_ORDER_UPWIND or TVD_VANLEER reduce numerical diffusion.
            const auto ke_conv_scheme_it = case_setup.numerics.raw_settings.find(
                "ke_convection_scheme");
            if (ke_conv_scheme_it != case_setup.numerics.raw_settings.end()) {
                const std::string& conv_str = ke_conv_scheme_it->second;
                if (conv_str == "UPWIND" || conv_str == "upwind") {
                    ke_controls.ke_convection_scheme = ConvectionScheme::UPWIND;
                } else if (conv_str == "SECOND_ORDER_UPWIND" ||
                           conv_str == "second_order_upwind" ||
                           conv_str == "SOU") {
                    ke_controls.ke_convection_scheme = ConvectionScheme::SECOND_ORDER_UPWIND;
                } else if (conv_str == "TVD_VANLEER" || conv_str == "tvd_vanleer" ||
                           conv_str == "VANLEER") {
                    ke_controls.ke_convection_scheme = ConvectionScheme::TVD_VANLEER;
                } else if (conv_str == "TVD" || conv_str == "tvd") {
                    ke_controls.ke_convection_scheme = ConvectionScheme::TVD;
                } else if (conv_str == "MUSCL_CELL_LIMITED" ||
                           conv_str == "muscl_cell_limited") {
                    ke_controls.ke_convection_scheme = ConvectionScheme::MUSCL_CELL_LIMITED;
                } else {
                    throw std::invalid_argument(
                        "invalid ke_convection_scheme: must be UPWIND, SECOND_ORDER_UPWIND, "
                        "TVD_VANLEER, TVD, or MUSCL_CELL_LIMITED");
                }
                std::cout << "KEpsilon convection scheme: " << conv_str << "\n";
            }
            // Read k-epsilon model variant from raw_settings (kepsilon or realizable_kepsilon).
            const auto ke_model_it = case_setup.numerics.raw_settings.find("ke_model");
            if (ke_model_it != case_setup.numerics.raw_settings.end()) {
                const std::string& model_str = ke_model_it->second;
                if (model_str == "kepsilon" || model_str == "ke" || model_str == "k-epsilon") {
                    ke_controls.model = TurbulenceModel::KEPSILON;
                } else if (model_str == "realizable_kepsilon" || model_str == "realizable-ke" ||
                           model_str == "realizable_ke" || model_str == "realizable") {
                    ke_controls.model = TurbulenceModel::REALIZABLE_KEPSILON;
                    // Realizable defaults (OpenFOAM realizableKE).
                    ke_controls.C_mu = 0.09;
                    ke_controls.C1 = 1.44;
                    ke_controls.C2 = 1.9;
                    ke_controls.sigma_k = 1.0;
                    ke_controls.sigma_epsilon = 1.2;
                    ke_controls.realizable_A0 = 4.0;
                } else {
                    throw std::invalid_argument(
                        "invalid ke_model: must be 'kepsilon' or 'realizable_kepsilon'");
                }
                std::cout << "KEpsilon model variant: " << model_str << "\n";
            }
            const auto ke_max_iter = case_setup.numerics.raw_settings.find(
                "ke_transport_max_iterations");
            if (ke_max_iter != case_setup.numerics.raw_settings.end()) {
                std::size_t used = 0;
                std::size_t value = std::stoul(ke_max_iter->second, &used);
                if (used != ke_max_iter->second.size() || value == 0)
                    throw std::invalid_argument("ke_transport_max_iterations must be >0");
                experimental_kepsilon_runtime.max_transport_iterations = value;
            }
            const auto ke_tol = case_setup.numerics.raw_settings.find(
                "ke_transport_tolerance");
            if (ke_tol != case_setup.numerics.raw_settings.end()) {
                std::size_t used = 0;
                double value = std::stod(ke_tol->second, &used);
                if (used != ke_tol->second.size() || !std::isfinite(value) || value <= 0.0)
                    throw std::invalid_argument("ke_transport_tolerance must be >0");
                experimental_kepsilon_runtime.transport_tolerance = value;
            }
            // Boundary conditions: reuse k conditions from case, create epsilon conditions.
            // First pass: collect k and omega fixed values by patch so epsilon
            // can be derived consistently: epsilon = beta_star * k * omega.
            std::map<std::string, double> omega_fixed_by_patch;
            for (const auto& patch : case_setup.boundary_conditions) {
                for (const auto& cond : patch.sst_scalar_conditions) {
                    if (cond.field == "omega" &&
                        cond.type == cfdx::io::SSTScalarBoundaryType::FIXED_VALUE) {
                        omega_fixed_by_patch[patch.patch_name] = cond.value;
                    }
                }
            }
            // beta_star: epsilon = beta_star * k * omega (consistent with SST).
            const double beta_star = 0.09;
            for (const auto& patch : case_setup.boundary_conditions) {
                for (const auto& cond : patch.sst_scalar_conditions) {
                    if (cond.field == "k") {
                        ScalarBoundaryCondition bc;
                        switch (cond.type) {
                            case cfdx::io::SSTScalarBoundaryType::WALL_K_ZERO:
                                bc.type = ScalarBoundaryType::FIXED_VALUE;
                                bc.value = 0.0;
                                break;
                            case cfdx::io::SSTScalarBoundaryType::FIXED_VALUE:
                                bc.type = ScalarBoundaryType::FIXED_VALUE;
                                bc.value = cond.value;
                                break;
                            case cfdx::io::SSTScalarBoundaryType::ZERO_GRADIENT:
                                bc.type = ScalarBoundaryType::ZERO_GRADIENT;
                                bc.value = 0.0;
                                break;
                            default:
                                bc.type = ScalarBoundaryType::ZERO_GRADIENT;
                                bc.value = 0.0;
                                break;
                        }
                        experimental_kepsilon_runtime.k_boundary_conditions.emplace(
                            patch.patch_name, bc);
                        // Epsilon: derive from k*omega when both are FIXED_VALUE
                        // (physically consistent), otherwise rough fallback.
                        ScalarBoundaryCondition eps_bc;
                        if (cond.type == cfdx::io::SSTScalarBoundaryType::WALL_K_ZERO) {
                            eps_bc.type = ScalarBoundaryType::ZERO_GRADIENT;
                            eps_bc.value = 0.0;
                        } else if (cond.type == cfdx::io::SSTScalarBoundaryType::FIXED_VALUE) {
                            eps_bc.type = ScalarBoundaryType::FIXED_VALUE;
                            auto omega_it = omega_fixed_by_patch.find(patch.patch_name);
                            if (omega_it != omega_fixed_by_patch.end()) {
                                eps_bc.value = beta_star * cond.value * omega_it->second;
                                std::cout << "KEpsilon inlet epsilon from k*omega: "
                                          << eps_bc.value
                                          << " (k=" << cond.value
                                          << ", omega=" << omega_it->second << ")\n";
                            } else {
                                eps_bc.value = cond.value * 0.1;
                                std::cout << "KEpsilon epsilon fallback k*0.1: "
                                          << eps_bc.value << " (no omega on patch "
                                          << patch.patch_name << ")\n";
                            }
                        } else {
                            eps_bc.type = ScalarBoundaryType::ZERO_GRADIENT;
                            eps_bc.value = 0.0;
                        }
                        experimental_kepsilon_runtime.epsilon_boundary_conditions.emplace(
                            patch.patch_name, eps_bc);
                    }
                }
            }
            // Collect wall patches for wall functions.
            for (const auto& patch : case_setup.boundary_conditions) {
                bool is_wall = (patch.type == BCType::WALL ||
                                patch.value_type == BCValueType::WALL_NO_SLIP ||
                                patch.value_type == BCValueType::WALL_SLIP ||
                                patch.value_type == BCValueType::WALL_THERMAL);
                if (is_wall)
                    experimental_kepsilon_runtime.wall_patch_names.push_back(patch.patch_name);
            }
            // Initialize state.
            experimental_kepsilon_state.emplace(mesh.n_cells());
            // Wall distance and strain rate are refreshed in the solver loop;
            // initialize k/epsilon from case initial_condition if available,
            // otherwise use physically-motivated defaults.
            double init_k = 1e-3;
            double init_eps = 1e-4;
            if (case_setup.has_initial_condition) {
                auto it_k = case_setup.initial_condition.scalar_fields.find("k");
                if (it_k != case_setup.initial_condition.scalar_fields.end())
                    init_k = std::max(it_k->second, 1e-6);
                auto it_eps = case_setup.initial_condition.scalar_fields.find("epsilon");
                if (it_eps != case_setup.initial_condition.scalar_fields.end())
                    init_eps = std::max(it_eps->second, 1e-10);
                else {
                    // Initial epsilon: use rough k*0.1 estimate (not stiff).
                    // The correct value (beta* * k * omega) is applied via the
                    // inlet boundary condition and diffuses into the interior
                    // over outer iterations. Using beta* * k * omega directly
                    // as the initial field makes the destruction source term
                    // epsilon/k ~ 700 s^-1 too stiff for the scalar linear solver.
                    init_eps = std::max(init_k * 0.1, 1e-10);
                }
            }
            // Compute wall distance and strain rate from mesh/geometry if available,
            // otherwise default values that will be refreshed in the solver loop.
            for (std::size_t c = 0; c < mesh.n_cells(); ++c) {
                experimental_kepsilon_state->k(c) = init_k;
                experimental_kepsilon_state->epsilon(c) = init_eps;
                experimental_kepsilon_state->nu_t(c) = ke_controls.C_mu * init_k * init_k / init_eps;
                experimental_kepsilon_state->wall_distance(c) = 1e-3;
                experimental_kepsilon_state->strain_rate(c) = 0.0;
            }
            experimental_kepsilon_runtime.state = &*experimental_kepsilon_state;
            experimental_kepsilon_runtime.transport = ke_controls;
            controls.kepsilon_runtime = &experimental_kepsilon_runtime;
            std::cerr
                << "WARNING: experimental KEpsilon runtime explicitly enabled. "
                   "This path is not physically qualified and does not enable "
                   "the general RANS selector.\n";
        }

        if (!options.high_low_checkpoint_prefix.empty()) {
            if (!controls.pressure_high_low_production)
                throw std::invalid_argument(
                    "--high-low-checkpoint-prefix requires pressure_high_low_production=true");
            const std::filesystem::path prefix(options.high_low_checkpoint_prefix);
            if (!prefix.parent_path().empty())
                std::filesystem::create_directories(prefix.parent_path());
            controls.accepted_compensated_iteration_callback =
                [&options,&experimental_sst_state](
                    std::size_t iter, const Mesh& mesh,
                    const Field<double,Location::CELL>& u,
                    const Field<double,Location::CELL>& p,
                    const Field<double,Location::FACE>& flux,
                    const Vector& low) {
                    if (low.size()!=mesh.n_cells() || flux.size()!=mesh.n_faces())
                        throw std::logic_error("DAT6 checkpoint: incomplete accepted high/low state");
                    Field<double,Location::CELL> p_low(mesh.n_cells(),"p_low","Pa",1);
                    for (std::size_t c=0;c<mesh.n_cells();++c) p_low(c)=low(c);
                    // The writer's legacy field pointers are mutable, but
                    // these copies leave the committed solver state untouched.
                    auto flux_copy=flux;
                    DatRestartFields fields;
                    fields.pressure_low=&p_low;
                    fields.face_mass_flux=&flux_copy;
                    if (experimental_sst_state) {
                        fields.k=&experimental_sst_state->k;
                        fields.omega=&experimental_sst_state->omega;
                        fields.sst_strain_rate=&experimental_sst_state->strain_rate;
                        fields.sst_nu_t=&experimental_sst_state->nu_t;
                    }
                    const auto name=options.high_low_checkpoint_prefix +
                        "_iter" + std::to_string(iter) + ".dat";
                    write_dat_restart_fields(name,mesh,u,p,fields,iter,0.0);
                    std::cout << "HILO_DAT6_CHECKPOINT iteration=" << iter
                              << " file=" << name << " qualified=0\n";
                };
            std::cout << "V7 DAT6 accepted-state checkpoint enabled: "
                      << options.high_low_checkpoint_prefix << " (EXPERIMENTAL)\n";
        }

        std::cout << "Initialization strategy "
                  << cfdx::physics::to_string(controls.initialization.mode) << "\n";

        controls.initialized_state_callback =
            [&](const Mesh& initialized_mesh,
                const Field<double, Location::CELL>& initialized_u,
                const Field<double, Location::CELL>& initialized_p) {
                (void)initialized_p;
                std::ostringstream initialized_json;
                initialized_json << "{\n  \"field\": \"U\",\n"
                                << "  \"location\": \"cell\",\n"
                                << "  \"stage\": \"after_initialization_before_first_residual\",\n"
                                << "  \"cell_count\": " << initialized_mesh.n_cells() << ",\n"
                                << "  \"values\": [";
                for (std::size_t cell = 0; cell < initialized_u.size(); ++cell) {
                    if (cell != 0) initialized_json << ",";
                    initialized_json << "\n    ["
                                    << json_number(initialized_u(cell, 0)) << ", "
                                    << json_number(initialized_u(cell, 1)) << ", "
                                    << json_number(initialized_u(cell, 2)) << "]";
                }
                if (initialized_u.size() != 0) initialized_json << "\n  ";
                initialized_json << "]\n}\n";
                write_text_file_atomic(
                    options.output_dir / "initialized_velocity_field.json",
                    initialized_json.str());

                // Read-only SST snapshot immediately after the solver-owned
                // DAT transaction and before its derived-state refresh.
                if (experimental_sst_state) {
                    std::ostringstream sst_json;
                    sst_json << "{\"stage\":\"after_dat_before_derived_refresh\"";
                    const auto write_scalar = [&](const char* name, const auto& field) {
                        sst_json << ",\"" << name << "\":[";
                        for (std::size_t cell = 0; cell < initialized_mesh.n_cells(); ++cell) {
                            if (cell != 0) sst_json << ",";
                            sst_json << json_number(field(cell));
                        }
                        sst_json << "]";
                    };
                    sst_json << ",\"U\":[";
                    for (std::size_t cell = 0; cell < initialized_mesh.n_cells(); ++cell) {
                        if (cell != 0) sst_json << ",";
                        sst_json << "[" << json_number(initialized_u(cell, 0)) << ","
                                 << json_number(initialized_u(cell, 1)) << ","
                                 << json_number(initialized_u(cell, 2)) << "]";
                    }
                    sst_json << "]";
                    write_scalar("p", initialized_p);
                    write_scalar("k", experimental_sst_state->k);
                    write_scalar("omega", experimental_sst_state->omega);
                    write_scalar("nu_t", experimental_sst_state->nu_t);
                    write_scalar("strain_rate", experimental_sst_state->strain_rate);
                    write_scalar("wall_distance", experimental_sst_state->wall_distance);
                    sst_json << ",\"fixed_velocity_values\":{";
                    bool first_patch = true;
                    for (const auto& [patch, bc] : ubc) {
                        if (bc.type != VelocityBoundaryCondition::Type::FIXED_VALUE)
                            continue;
                        if (!first_patch) sst_json << ",";
                        first_patch = false;
                        sst_json << "\"" << json_escape(patch) << "\":["
                                 << json_number(bc.value.x) << ","
                                 << json_number(bc.value.y) << ","
                                 << json_number(bc.value.z) << "]";
                    }
                    sst_json << "}}";
                    write_text_file_atomic(
                        options.output_dir / "sst_pre_refresh_state.json",
                        sst_json.str());
                }
            };

        // Capture the exact state entering the first momentum predictors. For a
        // continuous 2-iteration run, predictor iteration 2 must receive the
        // same accepted U/p/phi and SST closure state as predictor iteration 1
        // after a 1-iteration DAT restart. This is read-only forensic evidence:
        // it does not alter assembly, relaxation, or convergence decisions.
        std::vector<std::string> sst_predictor_state_records;
        std::vector<std::size_t> sst_predictor_state_iterations;
        if (experimental_sst_state) {
            controls.momentum_predictor_callback =
                [&](std::size_t iteration,
                    const std::vector<double>& effective_mu,
                    const Field<double, Location::CELL>& predictor_u,
                    const Field<double, Location::FACE>& predictor_mdot) {
                    if (iteration > 2 ||
                        std::find(
                            sst_predictor_state_iterations.begin(),
                            sst_predictor_state_iterations.end(), iteration) !=
                            sst_predictor_state_iterations.end())
                        return;
                    sst_predictor_state_iterations.push_back(iteration);
                    std::ostringstream snapshot;
                    snapshot << "{\"iteration\":" << iteration;
                    const auto write_scalar = [&](const char* name, const auto& field) {
                        snapshot << ",\""<<name<<"\":[";
                        for (std::size_t cell = 0; cell < mesh.n_cells(); ++cell) {
                            if (cell != 0) snapshot << ",";
                            snapshot << json_number(field(cell));
                        }
                        snapshot << "]";
                    };
                    snapshot << ",\"U\":[";
                    for (std::size_t cell = 0; cell < mesh.n_cells(); ++cell) {
                        if (cell != 0) snapshot << ",";
                        snapshot << "[" << json_number(predictor_u(cell, 0)) << ","
                                 << json_number(predictor_u(cell, 1)) << ","
                                 << json_number(predictor_u(cell, 2)) << "]";
                    }
                    snapshot << "]";
                    write_scalar("p", p);
                    write_scalar("k", experimental_sst_state->k);
                    write_scalar("omega", experimental_sst_state->omega);
                    write_scalar("nu_t", experimental_sst_state->nu_t);
                    write_scalar("strain_rate", experimental_sst_state->strain_rate);
                    write_scalar("wall_distance", experimental_sst_state->wall_distance);
                    snapshot << ",\"mu_eff\":[";
                    for (std::size_t cell = 0; cell < effective_mu.size(); ++cell) {
                        if (cell != 0) snapshot << ",";
                        snapshot << json_number(effective_mu[cell]);
                    }
                    snapshot << "],\"mdot\":[";
                    for (std::size_t face = 0; face < predictor_mdot.size(); ++face) {
                        if (face != 0) snapshot << ",";
                        snapshot << json_number(predictor_mdot(face));
                    }
                    snapshot << "],\"fixed_velocity_values\":{";
                    bool first_patch = true;
                    for (const auto& [patch, bc] : ubc) {
                        if (bc.type != VelocityBoundaryCondition::Type::FIXED_VALUE)
                            continue;
                        if (!first_patch) snapshot << ",";
                        first_patch = false;
                        snapshot << "\"" << json_escape(patch) << "\":["
                                 << json_number(bc.value.x) << ","
                                 << json_number(bc.value.y) << ","
                                 << json_number(bc.value.z) << "]";
                    }
                    snapshot << "}}";
                    sst_predictor_state_records.push_back(snapshot.str());
                };
        }

        controls.iteration_output_callback =
            [&](std::size_t iteration, double time, const Mesh& state_mesh,
                const Field<double, Location::CELL>& state_u,
                const Field<double, Location::CELL>& state_p) {
                // This callback is invoked only after a committed outer FV
                // transaction. V86 makes the initial transient of the nonlinear
                // iteration auditable: snapshots 1..10, then 20,30,..100.
                // No rejected nonlinear candidate can reach this callback.
                if (controls.bounded_outer_progress_v85_experimental) {
                    std::size_t reverse_cells=0;
                    double ux_min=std::numeric_limits<double>::infinity();
                    double ux_max=-std::numeric_limits<double>::infinity();
                    std::size_t ux_min_cell=0;
                    double speed_max=0.0;
                    std::size_t speed_max_cell=0;
                    double p_min=std::numeric_limits<double>::infinity();
                    double p_max=-std::numeric_limits<double>::infinity();
                    for (std::size_t c=0;c<state_u.size();++c) {
                        const double ux=state_u(c,0),pr=state_p(c);
                        if (!std::isfinite(ux) || !std::isfinite(pr))
                            throw std::runtime_error("V85 nonfinite accepted U/p fields");
                        reverse_cells+=ux<0.0?1:0;
                        if (ux<ux_min) { ux_min=ux; ux_min_cell=c; }
                        ux_max=std::max(ux_max,ux);
                        const double speed=std::hypot(ux,std::hypot(state_u(c,1),state_u(c,2)));
                        if (!std::isfinite(speed))
                            throw std::runtime_error("V86 nonfinite accepted speed");
                        if (speed>speed_max) { speed_max=speed; speed_max_cell=c; }
                        p_min=std::min(p_min,pr);p_max=std::max(p_max,pr);
                    }
                    std::cerr << "BFS_FIELD_COMMITTED_V85 iteration=" << iteration
                              << " cells=" << state_u.size()
                              << " reverse_ux_cells=" << reverse_cells
                              << " ux_min=" << ux_min
                              << " ux_min_cell=" << ux_min_cell
                              << " speed_max=" << speed_max
                              << " speed_max_cell=" << speed_max_cell
                              << " ux_max=" << ux_max
                              << " pressure_min_pa=" << p_min
                              << " pressure_max_pa=" << p_max
                              << " pressure_span_pa=" << p_max-p_min
                              << " converged=0_or_pending\n";
                    if (iteration>10 && iteration%10!=0 &&
                        iteration!=controls.convergence.max_iterations)
                        return true;
                }
                ScalarCellField pressure(state_p);
                ScalarCellField ux(state_u.size(), "u_x", "m/s");
                ScalarCellField uy(state_u.size(), "u_y", "m/s");
                ScalarCellField uz(state_u.size(), "u_z", "m/s");
                for (std::size_t c = 0; c < state_u.size(); ++c) {
                    ux(c) = state_u(c, 0);
                    uy(c) = state_u(c, 1);
                    uz(c) = state_u(c, 2);
                }
                const auto path = options.output_dir /
                    ("result_" + std::to_string(iteration) + ".vtu");
                // V21: diagnostics for the actual accepted coupled SST state.
                // Omitting these cell fields made it impossible to assess
                // upstream boundary layers, nut, k and omega in the same
                // snapshot as the velocity. No extra arrays for laminar cases.
                std::map<std::string, ScalarCellField> cell_fields{
                    {"p", pressure}, {"u_x", ux}, {"u_y", uy}, {"u_z", uz}};
                if (experimental_sst_state) {
                    validate_sst_production_state(*experimental_sst_state,
                                                  state_mesh.n_cells());
                    cell_fields.emplace("k", ScalarCellField(experimental_sst_state->k));
                    cell_fields.emplace("omega", ScalarCellField(experimental_sst_state->omega));
                    cell_fields.emplace("nu_t", ScalarCellField(experimental_sst_state->nu_t));
                    cell_fields.emplace("wall_distance", ScalarCellField(experimental_sst_state->wall_distance));
                    cell_fields.emplace("sst_strain_rate", ScalarCellField(experimental_sst_state->strain_rate));
                }
                if (experimental_kepsilon_state) {
                    validate_kepsilon_production_state(*experimental_kepsilon_state,
                                                       state_mesh.n_cells());
                    cell_fields.emplace("ke_k", ScalarCellField(experimental_kepsilon_state->k));
                    cell_fields.emplace("ke_epsilon", ScalarCellField(experimental_kepsilon_state->epsilon));
                    cell_fields.emplace("ke_nu_t", ScalarCellField(experimental_kepsilon_state->nu_t));
                    cell_fields.emplace("ke_wall_distance", ScalarCellField(experimental_kepsilon_state->wall_distance));
                    cell_fields.emplace("ke_strain_rate", ScalarCellField(experimental_kepsilon_state->strain_rate));
                }
                VtuWriter writer;
                if (!writer.write(path.string(), state_mesh,
                                  cell_fields, {}, {}, time, iteration, true))
                    return false;
                std::cout << "Iteration " << iteration
                          << " Time = " << time << "\n";
                return g_stop_requested == 0;
            };

        const bool energy_requested = is_case_hdf5 &&
            production_energy_requested(case_setup);
        Field<double, Location::CELL> temperature(
            mesh.n_cells(), "temperature", "K", 1);
        const bool thermal_restart = energy_requested && !options.restart.empty();
        if (thermal_restart) {
            // Validate the complete thermal checkpoint before running the
            // carrier. The carrier's own initialization subsequently consumes
            // U/p and its iteration metadata; no live fields are changed here.
            auto candidate_velocity = U;
            auto candidate_pressure = p;
            DatRestartFields fields;
            fields.temperature = &temperature;
            read_dat_restart_fields(options.restart.string(), mesh,
                candidate_velocity, candidate_pressure, fields);
            for (std::size_t cell = 0; cell < mesh.n_cells(); ++cell)
                if (!std::isfinite(temperature(cell)) || !(temperature(cell) > 0.0))
                    throw std::invalid_argument(
                        "production solver: restarted temperature must be finite and positive (kelvin)");
        }

        IncompressibleSolveResult result;
        bool buoyancy_ran = false;
        ProductionBuoyancyOuterLoopResult buoyancy_result;
        if (is_case_hdf5 && production_buoyancy_requested(case_setup)) {
            // Coupled flow-energy buoyancy iteration (issue #885 step 4):
            // each outer pass rebuilds the cellwise Boussinesq buoyancy
            // source from the relaxed temperature, re-solves the carrier
            // (warm-started from the previous pass), then solves the
            // energy response - with the energy-S2S fixed point when
            // radiation is declared - on the new authoritative mass
            // flux. The blocking verdict is the coupled fixed point,
            // never an intermediate Picard pass.
            buoyancy_result = run_production_buoyant_outer_loop(
                mesh, ubc, pbc, controls, case_setup, U, p,
                options.restart.string(), thermal_restart ? &temperature : nullptr,
                options.experimental_sst ? &experimental_sst_runtime : nullptr);
            result = buoyancy_result.flow;
            buoyancy_ran = true;
            std::cout << "Buoyant flow-energy outer loop "
                      << (buoyancy_result.converged ? "converged"
                                                    : "NOT converged")
                      << " outer iterations "
                      << buoyancy_result.outer_iterations
                      << " fixed point temperature "
                      << buoyancy_result.max_temperature_change_normalized
                      << " velocity "
                      << buoyancy_result.max_velocity_change_normalized
                      << " pressure "
                      << buoyancy_result.max_pressure_change_normalized
                      << "\n";
        } else if (options.experimental_momentum_first_continuation) {
            if (!options.experimental_sst || controls.sst_runtime == nullptr)
                throw std::invalid_argument(
                    "--experimental-momentum-first-continuation requires --experimental-sst");
            if (!options.restart.empty())
                throw std::invalid_argument(
                    "--experimental-momentum-first-continuation does not accept a DAT restart");
            ContinuationControls schedule;
            schedule.enabled = true;
            schedule.momentum_only_before_final = true;
            schedule.upwind_before_final = true;
            schedule.initial_step = 0.5;
            schedule.maximum_step = 0.5;
            schedule.minimum_step = 0.0625;
            const auto staged = solve_steady_incompressible_continuation(
                mesh, U, p, ubc, pbc, controls, schedule);
            for (const auto& stage : staged.stages)
                std::cout << "V25_CONTINUATION_STAGE target=" << stage.parameter
                          << " attempts=" << stage.attempts
                          << " converged=" << (stage.converged ? 1 : 0)
                          << " full_physics=" <<
                              (continuation_final_physical_stage(stage.parameter) ? 1 : 0)
                          << "\n";
            result = staged.final_solver_result;
            // A converged intermediate momentum-only stage must never
            // masquerade as a converged final SST result.
            if (!staged.converged || staged.final_parameter != 1.0)
                result.converged = false;
        } else {
            // BFS convergence accelerator: PETSc/OpenFOAM-inspired settings.
            // --bfs-converged enables COUPLED with PCD, adaptive relaxation,
            // post-SST momentum reassembly and the V8 certificate.
            // --bfs-fieldsplit replaces PCD with NativeFieldSplit / Full Schur.
            // --bfs-pimple selects OpenFOAM-style PIMPLE with multiple pressure
            // correctors per outer iteration.
            if (options.bfs_converged) {
                if (!options.experimental_sst || controls.sst_runtime == nullptr)
                    throw std::invalid_argument(
                        "--bfs-converged requires --experimental-sst (post-SST momentum "
                        "reassembly and V8 certificate need an SST production runtime)");
                auto* sst_rt = controls.sst_runtime;
                const double saved_density = controls.density;
                const double saved_kinematic_viscosity = controls.kinematic_viscosity;
                const auto saved_convergence = controls.convergence;
                controls = bfs_converged_controls(
                    controls.coupling.alpha_u, controls.coupling.alpha_p,
                    saved_convergence.max_iterations, controls.linear_tolerance);
                controls.sst_runtime = sst_rt;
                controls.density = saved_density;
                controls.kinematic_viscosity = saved_kinematic_viscosity;
                // The accelerator changes the solver strategy, not the
                // caller's physical stopping criteria. Restore every
                // convergence tolerance after constructing its defaults.
                controls.convergence.absolute_tolerance =
                    saved_convergence.absolute_tolerance;
                controls.convergence.relative_tolerance =
                    saved_convergence.relative_tolerance;
                controls.convergence.continuity_tolerance =
                    saved_convergence.continuity_tolerance;
                controls.convergence.energy_tolerance =
                    saved_convergence.energy_tolerance;
                controls.convergence.stagnation_relative_improvement =
                    saved_convergence.stagnation_relative_improvement;
                std::cout << "BFS converged settings: COUPLED+PCD, "
                          << "alpha_u=" << controls.coupling.alpha_u
                          << " alpha_p=" << controls.coupling.alpha_p
                          << " post-SST-momentum=1 V8-certificate=1\n";
            }
            if (options.bfs_fieldsplit) {
                controls.coupled_linear_solver.krylov = KrylovModel::FGMRES;
                controls.coupled_linear_solver.preconditioner = PreconditionerModel::NativeFieldSplit;
                controls.coupled_linear_solver.gmres_restart = 512;
                std::cout << "BFS fieldsplit: PETSc PCFIELDSPLIT Full Schur\n";
            }
            if (options.bfs_pimple) {
                bfs_pimple_settings(controls);
                std::cout << "BFS PIMPLE: n_pressure_correctors="
                          << controls.coupling.n_pressure_correctors
                          << " alpha_u=" << controls.coupling.alpha_u
                          << " alpha_p=" << controls.coupling.alpha_p << "\n";
            }
        std::ofstream momentum_budget_output;
        if (!options.momentum_budget_csv.empty()) {
            const auto budget_path = options.output_dir / options.momentum_budget_csv;
            if (std::filesystem::is_symlink(
                    std::filesystem::symlink_status(budget_path)))
                throw std::invalid_argument(
                    "momentum budget output must not be a symbolic link");
            momentum_budget_output.open(budget_path, std::ios::out | std::ios::trunc);
            if (!momentum_budget_output)
                throw std::runtime_error("cannot open momentum budget CSV");
            momentum_budget_output << std::setprecision(17)
                << "iteration,component,rank,selection_reason,cell,x,y,z,convection,viscous,"
                   "transpose_viscous,pressure,body_force,bounded_divergence,"
                   "mass_divergence,collocated_difference,physical_residual,"
                   "bounded_operator_residual,worst_absolute_residual,"
                   "independent_face_residual_linf,independent_face_residual_difference,temporal,"
                   "algebraic_residual,matrix_face_difference,matrix_face_scale,"
                   "matrix_closure_linf,matrix_closure_relative_linf,"
                   "matrix_closure_checked,matrix_closure_consistent,"
                   "matrix_closure_worst_cell\n";
            if (!momentum_budget_output)
                throw std::runtime_error("cannot write momentum budget CSV header");
            controls.momentum_face_budget_every = options.momentum_budget_every;
            controls.momentum_face_budget_callback =
                [&momentum_budget_output, &options](
                    std::size_t iteration, std::size_t component,
                    const MomentumFaceBudget& budget, const FvGeometry& geometry) {
                    if (!budget.matrix_closure_checked)
                        throw std::runtime_error(
                            "production momentum budget requires the face/CSR comparison to be evaluated");
                    const bool matrix_closure_consistent =
                        momentum_matrix_face_closure_consistent(budget);
                    if (!matrix_closure_consistent)
                        std::cerr
                            << "MOMENTUM_FACE_BUDGET_CLOSURE_WARNING iteration="
                            << iteration << " component=" << component
                            << " linf=" << budget.matrix_closure_linf
                            << " relative_linf=" << budget.matrix_closure_relative_linf
                            << " worst_cell=" << budget.matrix_closure_worst_cell
                            << " (diagnostic exported; solver state unchanged)\n";
                    if (budget.cells.size() != geometry.cell_centres.size())
                        throw std::runtime_error(
                            "production momentum budget cell/geometry size mismatch");
                    std::vector<std::size_t> order(budget.cells.size());
                    for (std::size_t cell = 0; cell < order.size(); ++cell)
                        order[cell] = cell;
                    const std::size_t ranked_count = options.momentum_budget_all_cells
                        ? order.size()
                        : std::min<std::size_t>(12, order.size());
                    std::partial_sort(
                        order.begin(),
                        order.begin() + static_cast<std::ptrdiff_t>(ranked_count),
                        order.end(),
                        [&budget](std::size_t lhs, std::size_t rhs) {
                            const double a = std::abs(budget.cells[lhs].physical_residual);
                            const double b = std::abs(budget.cells[rhs].physical_residual);
                            return a == b ? lhs < rhs : a > b;
                        });
                    std::size_t count = ranked_count;
                    if (!options.momentum_budget_all_cells &&
                        budget.matrix_closure_worst_cell < order.size() &&
                        std::find(
                            order.begin(),
                            order.begin() + static_cast<std::ptrdiff_t>(ranked_count),
                            budget.matrix_closure_worst_cell) ==
                            order.begin() + static_cast<std::ptrdiff_t>(ranked_count))
                        order[count++] = budget.matrix_closure_worst_cell;
                    for (std::size_t rank = 0; rank < count; ++rank) {
                        const std::size_t cell = order[rank];
                        const auto& centre = geometry.cell_centres[cell];
                        const auto& term = budget.cells[cell];
                        const double values[] = {
                            centre.x, centre.y, centre.z, term.convection, term.viscous,
                            term.transpose_viscous, term.pressure, term.body_force,
                            term.bounded_divergence, term.mass_divergence,
                            term.collocated_difference, term.physical_residual,
                            term.bounded_operator_residual, budget.worst_absolute_residual,
                            budget.independent_face_residual_linf,
                            budget.independent_face_residual_difference,
                            term.temporal, term.algebraic_residual,
                            term.matrix_face_difference, term.matrix_face_scale,
                            budget.matrix_closure_linf,
                            budget.matrix_closure_relative_linf};
                        for (const double value : values)
                            if (!std::isfinite(value))
                                throw std::runtime_error(
                                    "production momentum budget contains a nonfinite value");
                        const char* selection_reason =
                            options.momentum_budget_all_cells ? "all_cells" :
                            (rank < ranked_count ? "physical_residual_top12" :
                                                   "matrix_closure_worst");
                        momentum_budget_output
                            << iteration << ',' << component << ',' << rank << ','
                            << selection_reason << ',' << cell;
                        for (const double value : values)
                            momentum_budget_output << ',' << value;
                        momentum_budget_output << ','
                            << (budget.matrix_closure_checked ? 1 : 0) << ','
                            << (matrix_closure_consistent ? 1 : 0) << ','
                            << budget.matrix_closure_worst_cell << '\n';
                    }
                    momentum_budget_output.flush();
                    if (!momentum_budget_output)
                        throw std::runtime_error("cannot write momentum budget CSV");
                };
            std::cout << "MOMENTUM_FACE_BUDGET enabled file="
                      << options.momentum_budget_csv.string()
                      << " every=" << options.momentum_budget_every
                      << " all_cells=" << (options.momentum_budget_all_cells ? 1 : 0)
                      << " accepted_state=1\n";
        }

            result = solve_steady_incompressible(
                mesh, U, p, ubc, pbc, controls, options.restart.string(),
                solver_restart_fields);
        }
        if (!sst_predictor_state_records.empty()) {
            std::ostringstream predictor_json;
            predictor_json << "[\n";
            for (std::size_t index = 0; index < sst_predictor_state_records.size(); ++index) {
                if (index != 0) predictor_json << ",\n";
                predictor_json << "  " << sst_predictor_state_records[index];
            }
            predictor_json << "\n]\n";
            write_text_file_atomic(
                options.output_dir / "sst_momentum_predictor_states.json",
                predictor_json.str());
        }
        execution_result = result;
        const auto execution = options.output_dir / "execution.json";
        const auto flow_exit_code = execution_exit_code_for_solver(result.converged);
        // Persist the solver outcome before any secondary artifact is written.
        // This guarantees that a restart/convergence/probe write failure still
        // leaves an execution artifact which the catch block can finalize with
        // the actual process error code (2).
        write_execution_summary(execution.string(), ExecutionSummary{
            flow_exit_code,
            result.converged,
            result.iterations,
            static_cast<int>(result.convergence_status),
            result.convergence_reason,
            false,
            false});
        if (options.wall_forces_quadratic) {
            if (!result.converged)
                throw std::runtime_error(
                    "--wall-forces-quadratic requires a converged flow solution");
            write_quadratic_wall_forces(
                mesh, U, p, ubc, pbc,
                controls.density * controls.kinematic_viscosity,
                options.output_dir);
        }
        if (!options.restart.empty())
            std::cout << "Restart checkpoint " << options.restart.string() << "\n";

        // T2 production energy stage (capability #885 stage 2, issues
        // #880 / #118): once the frozen flow has converged, couple it
        // one-way into the steady energy equation on the solver's
        // authoritative conservative face mass flux. The stage runs only
        // for a converged carrier flow: an energy field carried by a
        // diverged flow is not evidence, and the global exit code below
        // is flow AND energy. The energy model was already validated
        // fail-closed right after case load.
        bool energy_ran = false;
        ProductionEnergyStageResult energy_result;
        ProductionS2SOuterLoopResult s2s_outer_result;
        bool s2s_ran = false;
        if (buoyancy_ran) {
            // The buoyant outer loop already produced the coupled energy
            // response (and, when declared, the energy-S2S fixed point)
            // on the final carrier solve: no frozen-flow pass is run
            // again. The artifacts below reuse the loop's recorded
            // responses; they are gated on the loop having completed at
            // least one full outer pass, exactly like the frozen-flow
            // path.
            energy_ran = buoyancy_result.energy_ran;
            s2s_ran = buoyancy_result.s2s_ran;
            energy_result = buoyancy_result.energy;
            if (s2s_ran)
                s2s_outer_result = buoyancy_result.s2s;
            temperature = buoyancy_result.temperature;
        } else if (energy_requested && result.converged) {
            const auto energy_geometry = build_fv_geometry(mesh);
            // Initial temperature: the declared initial condition, else
            // the case reference temperature. Zero means "not declared"
            // (stage-1 convention) and falls back to ref_temperature.
            double initial_temperature = thermal_restart
                ? temperature(0) : case_setup.ref_temperature;
            if (!thermal_restart && case_setup.has_initial_condition &&
                case_setup.initial_condition.temperature != 0.0)
                initial_temperature =
                    case_setup.initial_condition.temperature;
            // Absolute temperature contract: a non-finite or non-positive
            // value cannot seed the energy stage (whose kernel also rejects
            // it), so fail the run here with the solver-level message.
            if (!std::isfinite(initial_temperature) ||
                !(initial_temperature > 0.0))
                throw std::invalid_argument(
                    "production solver: initial temperature must be finite "
                    "and positive (kelvin)");
            if (!thermal_restart)
                for (std::size_t cell = 0; cell < mesh.n_cells(); ++cell)
                    temperature(cell) = initial_temperature;
            if (production_s2s_radiation_requested(case_setup)) {
                // External energy-radiation iteration (issue #885 step
                // 3): energy pass on the frozen flow, S2S radiosity from
                // the resulting wall temperatures, net radiative fluxes
                // re-injected with controlled under-relaxation, iterated
                // until the unrelaxed radiative fixed point and the
                // wall-temperature stationarity both hold. The verdict
                // is the coupled fixed point on the frozen flow, never
                // an intermediate Picard pass.
                s2s_outer_result = run_production_s2s_energy_outer_loop(
                    mesh, energy_geometry, case_setup,
                    result.authoritative_mass_flux, temperature);
                energy_result = s2s_outer_result.energy;
                energy_ran = true;
                s2s_ran = true;
            } else {
                // Couple the final *accepted* SST viscosity to energy.
                // Keep this vector alive until the assembled energy solve
                // and its independent face-flux audit have finished.
                std::vector<double> lambda_eff;
                if (experimental_sst_state)
                    lambda_eff = build_production_sst_thermal_conductivity(
                        case_setup, *experimental_sst_state, mesh.n_cells(),
                        require_production_sst_turbulent_prandtl(case_setup));
                energy_result = run_production_energy_stage(
                    mesh, energy_geometry, case_setup,
                    result.authoritative_mass_flux, temperature, {},
                    lambda_eff.empty() ? nullptr : &lambda_eff);
                energy_ran = true;
            }
        } else if (energy_requested) {
            std::cout
                << "Energy stage skipped: carrier flow did not converge\n";
        }
        // Energy artifacts are written from the recorded responses of
        // whichever path ran (frozen-flow stage or buoyant outer loop),
        // gated on a completed energy response exactly like the
        // frozen-flow path.
        if (energy_ran && temperature.size() == mesh.n_cells()) {
            write_text_file_atomic(
                options.output_dir / "energy_convergence.json",
                energy_convergence_json(energy_result));
            write_text_file_atomic(
                options.output_dir / "energy_summary.json",
                energy_summary_json(energy_result));
            VtuWriter energy_writer;
            const auto energy_vtu =
                options.output_dir / "energy_result_0.vtu";
            // The VTU is written through a temporary sibling and renamed,
            // matching the JSON artifacts: a reader never observes a
            // half-written energy result, whatever the interruption.
            const auto energy_vtu_tmp =
                options.output_dir / "energy_result_0.vtu.tmp";
            if (!energy_writer.write(energy_vtu_tmp.string(), mesh,
                                     {{"temperature", temperature}},
                                     {}, {}, 0.0, 0, true))
                throw std::runtime_error(
                    "production solver: energy result VTU write failed");
            std::filesystem::rename(energy_vtu_tmp, energy_vtu);
            std::cout << "Energy stage "
                      << (energy_result.converged ? "converged"
                                                   : "NOT converged")
                      << " iterations " << energy_result.iterations
                      // Blocking-gate diagnostics, not the legacy
                      // normalized audit: global_balance_normalized and
                      // local_balance_normalized (gross-scale) plus
                      // max_cell_residual_normalized (per-cell scale) are
                      // the criteria converged actually requires.
                      << " conservation global="
                      << energy_result.global_balance_normalized
                      << " local=" << energy_result.local_balance_normalized
                      << " local_cell="
                      << energy_result.max_cell_residual_normalized
                      << "\n";
            std::cout << "Energy gates linear="
                      << (energy_result.linear_solver_converged ? 1 : 0)
                      << " global_balance="
                      << (energy_result.global_energy_balance_passed ? 1 : 0)
                      << " local_balance="
                      << (energy_result.local_energy_balance_passed ? 1 : 0)
                      << " temperature_admissibility="
                      << (energy_result.temperature_admissibility_passed ? 1 : 0)
                      << " nonpositive_temperature="
                      << energy_result.nonpositive_temperature
                      << " audit_scale=" << energy_result.audit_power_scale
                      << "\n";
            std::cout << "Energy temperatures ["
                      << energy_result.min_temperature << ", "
                      << energy_result.max_temperature << "] K\n";
            std::cout << "Energy convergence history "
                      << (options.output_dir / "energy_convergence.json")
                             .string()
                      << "\n";
            std::cout << "Energy summary "
                      << (options.output_dir / "energy_summary.json")
                             .string()
                      << "\n";
            std::cout << "Energy result " << energy_vtu.string() << "\n";
            if (s2s_ran) {
                write_text_file_atomic(
                    options.output_dir / "radiation_s2s.json",
                    radiation_s2s_json(s2s_outer_result));
                std::cout << "S2S radiation outer loop "
                          << (s2s_outer_result.converged
                                  ? "converged"
                                  : "NOT converged")
                          << " outer iterations "
                          << s2s_outer_result.outer_iterations
                          << " surfaces "
                          << s2s_outer_result.radiation.surface_count
                          << " flux fixed point "
                          << s2s_outer_result
                                 .max_flux_fixed_point_normalized
                          << " wall temperature stationarity "
                          << s2s_outer_result
                                 .max_wall_temperature_change_normalized
                          << " balance_normalized "
                          << s2s_outer_result.radiation.balance_normalized
                          << " surface_identity_normalized "
                          << s2s_outer_result.radiation
                                 .max_surface_identity_normalized
                          << "\n";
                std::cout << "S2S last wall temperature lag "
                          << s2s_outer_result.max_wall_temperature_lag
                          << " K\n";
                std::cout << "S2S radiation summary "
                          << (options.output_dir / "radiation_s2s.json")
                                 .string()
                          << "\n";
            }
        }
        // Native benchmark fields are emitted only from the accepted final
        // solver state, never from the intermediate p-only iteration VTU.
        // A failed flow remains marked unqualified in the manifest; the
        // exports are still useful for diagnosing why it failed.
        if (options.benchmark_export) {
            const auto evidence = write_thermohydraulic_observables(
                options.output_dir / "benchmark_observables",
                mesh, U, p, result.authoritative_mass_flux, ubc,
                controls.density, controls.kinematic_viscosity,
                experimental_sst_state ? &*experimental_sst_state : nullptr,
                energy_ran ? &temperature : nullptr);
            std::cout << "Benchmark raw evidence: " << evidence.cells
                      << " cells, global face-flux mass imbalance="
                      << evidence.global_mass_imbalance_relative << "\n";
        }
        const bool overall_converged =
            result.converged &&
            (!buoyancy_ran || buoyancy_result.converged) &&
            (!energy_requested ||
             (energy_ran && energy_result.converged &&
              (!s2s_ran || s2s_outer_result.converged)));
        const auto solver_exit_code =
            execution_exit_code_for_solver(overall_converged);
        auto overall_status = result.convergence_status;
        std::string overall_reason = result.convergence_reason;
        if (result.converged && !overall_converged) {
            overall_status = cfdx::core::ConvergenceStatus::DIVERGED;
            if (energy_ran && !energy_result.temperature_admissibility_passed)
                overall_reason = "energy temperature admissibility gate failed";
            else if (energy_ran && !energy_result.converged)
                overall_reason = "energy stage linear or conservation gate failed";
            else if (s2s_ran && !s2s_outer_result.converged)
                overall_reason = "energy-radiation fixed point did not converge";
            else if (buoyancy_ran && !buoyancy_result.converged)
                overall_reason = "flow-energy buoyancy fixed point did not converge";
            else
                overall_reason = "requested energy stage did not complete";
        }

        const auto dat = options.output_dir / "restart.dat";
        DatRestartFields checkpoint_fields;
        if (energy_ran)
            checkpoint_fields.temperature = &temperature;
        if (experimental_sst_state) {
            // The experimental opt-in owns k and omega for the whole run, so
            // the final checkpoint persists them under their stable DAT v4
            // named fields. Without this wiring a persisted SST case can
            // initialize but never restart: the staged DAT reader requires
            // the named k and omega fields whenever the active runtime
            // requests them.
            checkpoint_fields.k = &experimental_sst_state->k;
            checkpoint_fields.omega = &experimental_sst_state->omega;
            checkpoint_fields.sst_strain_rate = &experimental_sst_state->strain_rate;
            checkpoint_fields.sst_nu_t = &experimental_sst_state->nu_t;
        }
        // Persist the authoritative face mass flux so the next run replays
        // the same iteration sequence instead of re-deriving a different
        // initial flux from the restored U and p.
        if (result.authoritative_mass_flux.dimension() == 1 &&
            result.authoritative_mass_flux.size() == mesh.n_faces())
            checkpoint_fields.face_mass_flux = &result.authoritative_mass_flux;
        // The split pressure representation is an atomic DAT6 contract.
        // Persist the accepted low part with its authoritative face flux.
        // A failed solve without an accepted split state must not emit a
        // legacy DAT5 file that would be unusable for the requested restart.
        std::optional<Field<double, Location::CELL>> checkpoint_pressure_low;
        bool checkpoint_valid = true;
        if (controls.pressure_high_low_production) {
            checkpoint_valid = checkpoint_fields.face_mass_flux &&
                result.authoritative_pressure_low.size() == mesh.n_cells();
            if (checkpoint_valid) {
                checkpoint_pressure_low.emplace(mesh.n_cells(), "p_low", "Pa", 1);
                for (std::size_t c = 0; c < mesh.n_cells(); ++c)
                    (*checkpoint_pressure_low)(c) = result.authoritative_pressure_low(c);
                checkpoint_fields.pressure_low = &*checkpoint_pressure_low;
            } else {
                std::cerr << "DAT6 checkpoint unavailable: no accepted paired pressure/flux state\n";
            }
        }
        if (checkpoint_valid)
            write_dat_restart_fields(dat.string(), mesh, U, p, checkpoint_fields,
                                     result.iterations, 0.0);
        const auto convergence = options.output_dir / "convergence.json";
        write_convergence_history(convergence.string(), result);
        write_execution_summary(execution.string(), ExecutionSummary{
            solver_exit_code,
            overall_converged,
            result.iterations,
            static_cast<int>(overall_status),
            overall_reason,
            checkpoint_valid && std::filesystem::is_regular_file(dat),
            std::filesystem::is_regular_file(convergence)});
        if (checkpoint_valid)
            std::cout << "Checkpoint " << dat.string() << "\n";
        std::cout << "Convergence history " << convergence.string() << "\n";
        std::cout << "Execution summary " << execution.string() << "\n";

        if (!options.probe_csv.empty()) {
            write_probe_csv(options.probe_csv.string(), result.probe_samples, options.probes);
            std::cout << "Probe CSV " << options.probe_csv.string() << " ("
                      << result.probe_samples.size() << " samples)\n";
        }

        std::cout << "Converged " << (overall_converged ? "YES" : "NO")
                  << " Iterations " << result.iterations << "\n";
        return solver_exit_code;
    } catch (const std::exception& exc) {
        std::cerr << "CFDX production solver error: " << exc.what() << "\n";
        if (!execution_output_dir.empty()) {
            try {
                const auto execution = execution_output_dir / "execution.json";
                const bool has_restart =
                    std::filesystem::is_regular_file(execution_output_dir / "restart.dat");
                const bool has_convergence =
                    std::filesystem::is_regular_file(execution_output_dir / "convergence.json");
                write_execution_summary(execution.string(), ExecutionSummary{
                    kExecutionExitError,
                    false,
                    execution_result.has_value() ? execution_result->iterations : 0,
                    static_cast<int>(cfdx::core::ConvergenceStatus::DIVERGED),
                    exc.what(),
                    has_restart,
                    has_convergence});
            } catch (const std::exception& summary_exc) {
                std::cerr << "CFDX production solver: failed to persist execution summary: "
                          << summary_exc.what() << "\n";
            }
        }
        return kExecutionExitError;
    }
}

