#pragma once

#include "cfdx/io/restart/dat_restart.h"
#include "cfdx/physics/sst_solver.h"
#include "cfdx/physics/sst_case_contract.h"
#include "cfdx/physics/sst_strain_rate.h"
#include "cfdx/physics/mesh_wall_distance.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <chrono>
#include <cstdlib>
#include <iostream>
#include <cstddef>
#include <cstdint>
#include <iomanip>
#include <limits>
#include <locale>
#include <map>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace cfdx::physics {


struct SSTProductionState {
    cfdx::core::Field<double, cfdx::core::Location::CELL> k;
    cfdx::core::Field<double, cfdx::core::Location::CELL> omega;
    cfdx::core::Field<double, cfdx::core::Location::CELL> nu_t;
    cfdx::core::Field<double, cfdx::core::Location::CELL> wall_distance;
    cfdx::core::Field<double, cfdx::core::Location::CELL> strain_rate;

    explicit SSTProductionState(std::size_t n_cells)
        : k(n_cells, "k", "m2/s2", 1),
          omega(n_cells, "omega", "1/s", 1),
          nu_t(n_cells, "nu_t", "m2/s", 1),
          wall_distance(n_cells, "wall_distance", "m", 1),
          strain_rate(n_cells, "sst_strain_rate", "1/s", 1)
    {
        if (n_cells == 0)
            throw std::invalid_argument("SST production state requires at least one cell");
    }
};

// Build the face-wise modified-pressure trace from the accepted SST k field.
// Input pressure BCs remain physical static pressure and are never mutated.
// FIXED_VALUE k uses its prescribed trace; ZERO_GRADIENT k uses the owner value
// independently on each face. Publish only after every face validates.
inline void update_sst_static_pressure_face_values(
    const cfdx::core::Mesh& mesh,
    const SSTProductionState& state,
    double density,
    const ScalarBoundaryConditions& static_pressure_bcs,
    const ScalarBoundaryConditions& k_bcs,
    ScalarBoundaryFaceValues& output,
    std::uint64_t generation)
{
    if (!(density > 0.0) || !std::isfinite(density) ||
        state.k.dimension() != 1 || state.k.size() != mesh.n_cells() ||
        generation == 0)
        throw std::invalid_argument(
            "SST pressure face snapshot: invalid density, state, or generation");
    ScalarBoundaryFaceValues candidate;
    candidate.generation = generation;
    const double nan = std::numeric_limits<double>::quiet_NaN();
    for (const auto& [patch_name, pressure_bc] : static_pressure_bcs) {
        if (pressure_bc.type != ScalarBoundaryType::FIXED_VALUE) continue;
        if (!std::isfinite(pressure_bc.value))
            throw std::invalid_argument(
                "SST pressure face snapshot: non-finite static pressure on " + patch_name);
        const std::size_t patch_id = mesh.boundary().find(patch_name);
        if (patch_id >= mesh.boundary().n_patches())
            throw std::invalid_argument(
                "SST pressure face snapshot: unknown pressure patch " + patch_name);
        const auto& patch = mesh.boundary().patch(patch_id);
        if (patch.face_ids.empty())
            throw std::invalid_argument(
                "SST pressure face snapshot: empty pressure patch " + patch_name);
        const auto k_it = k_bcs.find(patch_name);
        if (k_it == k_bcs.end())
            throw std::invalid_argument(
                "SST pressure face snapshot: missing k boundary condition on " + patch_name);
        std::vector<double> face_values(mesh.n_faces(), nan);
        for (const std::size_t face : patch.face_ids) {
            if (face >= mesh.n_faces() || mesh.ownership().neighbour(face) >= 0)
                throw std::invalid_argument(
                    "SST pressure face snapshot: invalid boundary face on " + patch_name);
            const std::size_t owner = mesh.ownership().owner(face);
            if (owner >= mesh.n_cells())
                throw std::invalid_argument(
                    "SST pressure face snapshot: invalid owner on " + patch_name);
            double k_face = 0.0;
            if (k_it->second.type == ScalarBoundaryType::FIXED_VALUE)
                k_face = k_it->second.value;
            else if (k_it->second.type == ScalarBoundaryType::ZERO_GRADIENT)
                k_face = state.k(owner);
            else
                throw std::invalid_argument(
                    "SST pressure face snapshot: unsupported k boundary type on " + patch_name);
            if (!std::isfinite(k_face) || k_face < 0.0)
                throw std::invalid_argument(
                    "SST pressure face snapshot: invalid k trace on " + patch_name);
            const double p_star = pressure_bc.value + (2.0 / 3.0) * density * k_face;
            if (!std::isfinite(p_star))
                throw std::overflow_error(
                    "SST pressure face snapshot: non-finite modified pressure on " + patch_name);
            face_values[face] = p_star;
        }
        candidate.values.emplace(patch_name, std::move(face_values));
    }
    output = std::move(candidate);
}

// Rebuild the shared modified-pressure trace after the carrier/SST
// transaction restores its accepted k field. Build into a temporary object
// first, then publish in one assignment so a failed rebuild cannot expose a
// partially updated face map. A fresh generation invalidates consumers of the
// rejected candidate's snapshot.
inline void rebuild_sst_pressure_face_values_after_state_restore(
    const cfdx::core::Mesh& mesh,
    const SSTProductionState& restored_state,
    double density,
    const ScalarBoundaryConditions& static_pressure_bcs,
    const ScalarBoundaryConditions& k_bcs,
    ScalarBoundaryFaceValues& shared_snapshot)
{
    if (shared_snapshot.generation == std::numeric_limits<std::uint64_t>::max())
        throw std::overflow_error(
            "SST pressure face snapshot: generation counter exhausted on rollback");
    ScalarBoundaryFaceValues restored_snapshot;
    update_sst_static_pressure_face_values(
        mesh, restored_state, density, static_pressure_bcs, k_bcs,
        restored_snapshot, shared_snapshot.generation + 1);
    shared_snapshot = std::move(restored_snapshot);
}

// Case pressure values are static pressure. The incompressible SST
// momentum equation solves modified pressure p* = p_static + 2/3 rho k.
// The current pressure FV adapter stores one scalar value per patch. Only a
// fixed-value k condition gives a prescribed, iteration-invariant offset on
// that patch. Zero-gradient k is rejected because its owner-cell trace evolves
// during the SST iteration and cannot be frozen into one patch scalar.
inline void apply_sst_static_pressure_boundary_contract(
    const cfdx::core::Mesh& mesh,
    const cfdx::io::CaseSetup& setup,
    const SSTProductionState& state,
    double density,
    ScalarBoundaryConditions& pressure_bcs)
{
    if (!std::isfinite(density) || density <= 0.0 ||
        state.k.size() != mesh.n_cells() || state.k.dimension() != 1)
        throw std::invalid_argument(
            "SST pressure boundary conversion requires positive density and a valid k field");

    for (std::size_t patch_index = 0;
         patch_index < mesh.boundary().n_patches(); ++patch_index) {
        const auto& patch = mesh.boundary().patch(patch_index);
        const auto* boundary = setup.find_boundary(patch.name);
        if (boundary == nullptr || boundary->type != cfdx::io::BCType::PRESSURE_OUTLET)
            continue;

        const auto pressure_it = pressure_bcs.find(patch.name);
        if (pressure_it == pressure_bcs.end() ||
            pressure_it->second.type != ScalarBoundaryType::FIXED_VALUE ||
            !std::isfinite(pressure_it->second.value))
            throw std::invalid_argument(
                "SST pressure outlet '" + patch.name +
                "' requires a finite fixed static-pressure value");

        const cfdx::io::SSTScalarBoundarySpec* k_condition = nullptr;
        for (const auto& condition : boundary->sst_scalar_conditions) {
            if (condition.field != "k") continue;
            if (k_condition != nullptr)
                throw std::invalid_argument(
                    "SST pressure outlet '" + patch.name +
                    "' has duplicate k boundary conditions");
            k_condition = &condition;
        }
        if (k_condition == nullptr)
            throw std::invalid_argument(
                "SST pressure outlet '" + patch.name +
                "' has no explicit k boundary condition");

        if (patch.face_ids.empty())
            throw std::invalid_argument(
                "SST pressure outlet '" + patch.name + "' has no boundary faces");

        double k_trace = 0.0;
        bool first_face = true;
        double trace_scale = 0.0;
        std::vector<double> face_k;
        face_k.reserve(patch.face_ids.size());
        for (const auto face : patch.face_ids) {
            if (face >= mesh.n_faces())
                throw std::invalid_argument(
                    "SST pressure outlet '" + patch.name + "' contains an invalid face");
            double value = 0.0;
            if (k_condition->type != cfdx::io::SSTScalarBoundaryType::FIXED_VALUE)
                throw std::invalid_argument(
                    "SST pressure outlet '" + patch.name +
                    "' requires fixed-value k: zero-gradient k evolves with the owner "
                    "cell and cannot be represented by the patch-constant pressure adapter");
            value = k_condition->value;
            if (!std::isfinite(value) || value < 0.0)
                throw std::invalid_argument(
                    "SST pressure outlet '" + patch.name +
                    "' has a non-finite or negative k boundary trace");
            face_k.push_back(value);
            trace_scale = std::max(trace_scale, std::abs(value));
            if (first_face) {
                k_trace = value;
                first_face = false;
            }
        }

        const double uniformity_tolerance =
            64.0 * std::numeric_limits<double>::epsilon() *
            std::max(trace_scale, std::numeric_limits<double>::min());
        for (const double value : face_k) {
            if (std::abs(value - k_trace) > uniformity_tolerance)
                throw std::invalid_argument(
                    "SST pressure outlet '" + patch.name +
                    "' has nonuniform k; face-valued modified-pressure BC is required");
        }

        const double modified_pressure =
            pressure_it->second.value + (2.0 / 3.0) * density * k_trace;
        if (!std::isfinite(modified_pressure))
            throw std::overflow_error(
                "SST modified pressure boundary value is non-finite on patch '" +
                patch.name + "'");
        pressure_it->second.value = modified_pressure;
    }
}

// Case-file and imported initial pressure values are physical static pressure,
// while the SST momentum operator stores modified pressure p* = p_static +
// 2/3 rho k. Convert the cell field exactly once before the first solve. DAT
// restarts already store the solver's p* state and must not call this helper.
inline void convert_sst_static_pressure_initial_field(
    cfdx::core::Field<double, cfdx::core::Location::CELL>& pressure,
    const SSTProductionState& state,
    double density)
{
    if (!std::isfinite(density) || density <= 0.0 ||
        pressure.dimension() != 1 || pressure.size() == 0 ||
        pressure.size() != state.k.size() || state.k.dimension() != 1)
        throw std::invalid_argument(
            "SST initial pressure conversion requires positive density and matching scalar fields");

    std::vector<double> modified_pressure(pressure.size());
    for (std::size_t cell = 0; cell < pressure.size(); ++cell) {
        const double p_static = pressure(cell);
        const double k = state.k(cell);
        if (!std::isfinite(p_static) || !std::isfinite(k) || k < 0.0)
            throw std::invalid_argument(
                "SST initial pressure conversion received a non-finite pressure or invalid k");
        modified_pressure[cell] = p_static + (2.0 / 3.0) * density * k;
        if (!std::isfinite(modified_pressure[cell]))
            throw std::overflow_error(
                "SST initial modified pressure is non-finite");
    }
    for (std::size_t cell = 0; cell < pressure.size(); ++cell)
        pressure(cell) = modified_pressure[cell];
}

// Validate the production-owned fields before a state is used by transport or
// momentum assembly. Model conventions are governed by docs/audits/09-turbulence-rans.md.
// No flooring or automatic initialization is performed.
inline void validate_sst_production_state(const SSTProductionState& state,
                                          std::size_t expected_cells)
{
    const auto valid_shape = [expected_cells](const auto& field) {
        return field.size() == expected_cells && field.dimension() == 1;
    };
    if (expected_cells == 0 ||
        !valid_shape(state.k) || !valid_shape(state.omega) ||
        !valid_shape(state.nu_t) || !valid_shape(state.wall_distance) ||
        !valid_shape(state.strain_rate))
        throw std::invalid_argument("SST production state has an invalid field shape");

    for (std::size_t cell = 0; cell < expected_cells; ++cell) {
        if (!std::isfinite(state.k(cell)) || state.k(cell) < 0.0 ||
            !std::isfinite(state.omega(cell)) || state.omega(cell) <= 0.0 ||
            !std::isfinite(state.nu_t(cell)) || state.nu_t(cell) < 0.0 ||
            !std::isfinite(state.wall_distance(cell)) || state.wall_distance(cell) <= 0.0 ||
            !std::isfinite(state.strain_rate(cell)) || state.strain_rate(cell) < 0.0)
            throw std::invalid_argument(
                "SST production state contains a non-finite or physically invalid cell value");
    }
}

// A value snapshot is deliberately explicit: the production outer iteration
// must include this snapshot alongside U, p and face mass flux in its own
// accept/reject decision. This helper does not claim to provide that coupling.
inline SSTProductionState snapshot_sst_production_state(
    const SSTProductionState& state)
{
    return state;
}

inline void restore_sst_production_state(
    SSTProductionState& state,
    const SSTProductionState& snapshot)
{
    state = snapshot;
}

 // Dimensionless closure-change measure used to ensure the accepted carrier
 // momentum state corresponds to the SST eddy viscosity produced by the same
 // outer iteration. Molecular kinematic viscosity supplies a physical scale
 // when either eddy-viscosity value is near zero.
 inline double sst_relative_eddy_viscosity_change(
     const SSTProductionState& previous,
     const SSTProductionState& current,
     double molecular_kinematic_viscosity)
 {
     if (!std::isfinite(molecular_kinematic_viscosity) ||
         molecular_kinematic_viscosity <= 0.0 ||
         previous.nu_t.size() == 0 ||
         previous.nu_t.size() != current.nu_t.size() ||
         previous.nu_t.dimension() != 1 ||
         current.nu_t.dimension() != 1)
         throw std::invalid_argument(
             "sst_relative_eddy_viscosity_change: invalid viscosity scale or field shape");

     double maximum_relative_change = 0.0;
     for (std::size_t cell = 0; cell < previous.nu_t.size(); ++cell) {
         const double before = previous.nu_t(cell);
         const double after = current.nu_t(cell);
         if (!std::isfinite(before) || before < 0.0 ||
             !std::isfinite(after) || after < 0.0)
             throw std::invalid_argument(
                 "sst_relative_eddy_viscosity_change: invalid eddy-viscosity value");
         const double scale = std::max(
             {before, after, molecular_kinematic_viscosity});
         maximum_relative_change = std::max(
             maximum_relative_change, std::abs(after - before) / scale);
     }
     return maximum_relative_change;
 }

// A single accept/reject boundary for the carrier and SST state. This mirrors
// the production outer-iteration transaction contract: U, p, the authoritative
// face mass flux, and all SST-owned fields must either be accepted together or
// restored together. The production loop must explicitly call begin(), then
// commit() or rollback(); this class does not enable SST by itself.
class SSTCoupledStateTransaction {
public:
    SSTCoupledStateTransaction(
        cfdx::core::Field<double, cfdx::core::Location::CELL>& velocity,
        cfdx::core::Field<double, cfdx::core::Location::CELL>& pressure,
        cfdx::core::Field<double, cfdx::core::Location::FACE>& mass_flux,
        SSTProductionState& sst_state)
        : velocity_(velocity), pressure_(pressure),
          mass_flux_(mass_flux), sst_state_(sst_state)
    {
        if (velocity_.dimension() != 3 || pressure_.dimension() != 1 ||
            velocity_.size() == 0 || velocity_.size() != pressure_.size() ||
            mass_flux_.dimension() != 1)
            throw std::invalid_argument(
                "SST coupled transaction received incompatible carrier fields");
        validate_sst_production_state(sst_state_, velocity_.size());
    }

    void begin()
    {
        if (active_)
            throw std::logic_error("SST coupled transaction is already active");
        velocity_snapshot_ = velocity_;
        pressure_snapshot_ = pressure_;
        mass_flux_snapshot_ = mass_flux_;
        sst_snapshot_ = snapshot_sst_production_state(sst_state_);
        active_ = true;
    }

    void rollback()
    {
        if (!active_)
            throw std::logic_error(
                "cannot rollback SST coupled state without an active transaction");
        velocity_ = velocity_snapshot_;
        pressure_ = pressure_snapshot_;
        mass_flux_ = mass_flux_snapshot_;
        restore_sst_production_state(sst_state_, sst_snapshot_);
        active_ = false;
    }

    void commit()
    {
        if (!active_)
            throw std::logic_error(
                "cannot commit SST coupled state without an active transaction");
        active_ = false;
    }

    bool active() const noexcept { return active_; }

private:
    cfdx::core::Field<double, cfdx::core::Location::CELL>& velocity_;
    cfdx::core::Field<double, cfdx::core::Location::CELL>& pressure_;
    cfdx::core::Field<double, cfdx::core::Location::FACE>& mass_flux_;
    SSTProductionState& sst_state_;
    cfdx::core::Field<double, cfdx::core::Location::CELL> velocity_snapshot_;
    cfdx::core::Field<double, cfdx::core::Location::CELL> pressure_snapshot_;
    cfdx::core::Field<double, cfdx::core::Location::FACE> mass_flux_snapshot_;
    SSTProductionState sst_snapshot_{1};
    bool active_ = false;
};

struct SSTProductionStepResult {
    TurbulenceTransportResult transport;
    bool committed = false;
    // Provisional means an intermediate, bounded nonlinear predictor, not a
    // converged SST transport solve. Outer qualification MUST reject it.
    bool provisional = false;
    std::string reason;
};

// Refresh kinematic turbulent viscosity from one consistent SST iterate.
// Inputs are validated rather than floored here: positivity enforcement belongs
// to the transport solve, and invalid states must not be hidden by the closure.
inline void refresh_sst_production_eddy_viscosity(
    const cfdx::core::Field<double, cfdx::core::Location::CELL>& k,
    const cfdx::core::Field<double, cfdx::core::Location::CELL>& omega,
    const cfdx::core::Field<double, cfdx::core::Location::CELL>& strain_rate,
    const cfdx::core::Field<double, cfdx::core::Location::CELL>& F2,
    const TurbulenceTransportControls& controls,
    cfdx::core::Field<double, cfdx::core::Location::CELL>& nu_t)
{
    const std::size_t n = k.size();
    if (controls.model != TurbulenceModel::SST)
        throw std::invalid_argument("SST production closure requires the SST model");
    if (n == 0 || k.dimension() != 1 || omega.size() != n ||
        omega.dimension() != 1 || strain_rate.size() != n ||
        strain_rate.dimension() != 1 || F2.size() != n ||
        F2.dimension() != 1 || nu_t.size() != n || nu_t.dimension() != 1)
        throw std::invalid_argument("SST production closure field shape mismatch");
    if (!(controls.a1 > 0.0) || !std::isfinite(controls.a1))
        throw std::invalid_argument("SST production closure requires finite positive a1");

    std::vector<double> refreshed(n, 0.0);
    for (std::size_t i = 0; i < n; ++i) {
        const double ki = k(i), wi = omega(i), si = strain_rate(i), f2 = F2(i);
        if (!std::isfinite(ki) || ki < 0.0 ||
            !std::isfinite(wi) || wi <= 0.0 ||
            !std::isfinite(si) || si < 0.0 ||
            !std::isfinite(f2) || f2 < 0.0 || f2 > 1.0)
            throw std::invalid_argument("SST production closure received an invalid cell state");
        const double denominator = std::max(controls.a1 * wi, si * f2);
        const double value = controls.a1 * ki / denominator;
        if (!std::isfinite(value) || value < 0.0)
            throw std::domain_error("SST production closure produced invalid nu_t");
        refreshed[i] = value;
    }
    for (std::size_t i = 0; i < n; ++i)
        nu_t(i) = refreshed[i];
}

// Execute a dynamic-blending SST transport update transactionally. k, omega,
// and nu_t are committed together only after transport convergence and a valid
// post-update closure. Any non-converged result restores all three fields.
inline SSTProductionStepResult advance_sst_transport_transactionally(
    const cfdx::core::Mesh& mesh,
    const FvGeometry& geometry,
    const cfdx::core::Field<double, cfdx::core::Location::FACE>& mass_flux,
    cfdx::core::Field<double, cfdx::core::Location::CELL>& k,
    cfdx::core::Field<double, cfdx::core::Location::CELL>& omega,
    const cfdx::core::Field<double, cfdx::core::Location::CELL>& strain_rate,
    const cfdx::core::Field<double, cfdx::core::Location::CELL>& wall_distance,
    const TurbulenceTransportControls& controls,
    cfdx::core::Field<double, cfdx::core::Location::CELL>& nu_t,
    const ScalarBoundaryConditions& k_bcs = {},
    const ScalarBoundaryConditions& omega_bcs = {},
    std::size_t max_iterations = 100,
    double tolerance = 1e-8,
    const ScalarBoundaryFaceValues* omega_face_values = nullptr,
    bool allow_bounded_provisional = false,
    const SSTWallRefreshV17* wall_refresh = nullptr)
{
    const std::size_t n = mesh.n_cells();
    if (controls.model != TurbulenceModel::SST)
        throw std::invalid_argument("transactional SST step requires the SST model");
    if (n == 0 ||
        k.size() != n || k.dimension() != 1 ||
        omega.size() != n || omega.dimension() != 1 ||
        strain_rate.size() != n || strain_rate.dimension() != 1 ||
        wall_distance.size() != n || wall_distance.dimension() != 1 ||
        nu_t.size() != n || nu_t.dimension() != 1 ||
        mass_flux.size() != mesh.n_faces() || mass_flux.dimension() != 1)
        throw std::invalid_argument("transactional SST step field shape mismatch");
    if (max_iterations == 0 || !(tolerance > 0.0) || !std::isfinite(tolerance))
        throw std::invalid_argument("transactional SST step requires valid iteration controls");
    for (std::size_t i = 0; i < n; ++i) {
        if (!std::isfinite(wall_distance(i)) || wall_distance(i) <= 0.0 ||
            !std::isfinite(strain_rate(i)) || strain_rate(i) < 0.0 ||
            !std::isfinite(k(i)) || k(i) < 0.0 ||
            !std::isfinite(omega(i)) || omega(i) <= 0.0 ||
            !std::isfinite(nu_t(i)) || nu_t(i) < 0.0)
            throw std::invalid_argument("transactional SST step received an invalid initial field");
    }

    const auto old_k = k;
    const auto old_omega = omega;
    const auto old_nu_t = nu_t;
    SSTProductionStepResult step;
    const auto rollback = [&]() {
        k = old_k;
        omega = old_omega;
        nu_t = old_nu_t;
    };

    try {
        step.transport = solve_sst_transport_dynamic_blending(
            mesh, geometry, mass_flux, k, omega, strain_rate, wall_distance,
            controls, k_bcs, omega_bcs, max_iterations, tolerance,
            omega_face_values, wall_refresh);
        // A segregated outer fixed point may progress with a BOUNDED, finite
        // intermediate predictor even when its inner SST residual is not yet
        // converged. This does not certify that predictor: the external
        // carrier+SST convergence gate requires transport.converged==true.
        // Opt-in only. Never permit an iterate with clipping or nonfinite data.
        const bool finite_undistorted =
            step.transport.nonfinite_bound_events == 0 &&
            step.transport.k_floor_events <= controls.sst_max_k_floor_events &&
            step.transport.second_floor_events <= controls.sst_max_omega_floor_events &&
            std::isfinite(step.transport.k_residual) &&
            std::isfinite(step.transport.second_residual);
        step.provisional = allow_bounded_provisional &&
            !step.transport.converged && finite_undistorted;
        if ((!step.transport.converged && !step.provisional) ||
            !finite_undistorted) {
            rollback();
            // Preserve the exact failed transport metrics after rollback.
            // These distinguish a genuine k/omega fixed-point defect from a
            // bound violation without weakening the required acceptance gate.
            std::ostringstream reason;
            reason.imbue(std::locale::classic());
            reason << std::setprecision(std::numeric_limits<double>::max_digits10)
                   << "SST transport did not satisfy convergence and finite-state gates"
                   << " (iterations=" << step.transport.iterations
                   << ", converged=" << step.transport.converged
                   << ", k_residual=" << step.transport.k_residual
                   << ", omega_residual=" << step.transport.second_residual
                   << ", k_floor_events=" << step.transport.k_floor_events
                   << ", omega_floor_events=" << step.transport.second_floor_events
                   << ", nonfinite_bound_events=" << step.transport.nonfinite_bound_events
                   << ')';
            step.reason = reason.str();
            return step;
        }

        // F2 contains no cross diffusion; no scalar-boundary gradient is
        // needed to refresh nu_t. F1/transport use the true BCs in sst_solver.
        cfdx::core::Field<double, cfdx::core::Location::CELL> F2(
            n, "sst_F2", "1", 1);
        for (std::size_t i = 0; i < n; ++i) {
            const auto blend = compute_sst_blending(
                k(i), omega(i), wall_distance(i), controls.molecular_viscosity,
                controls.beta_star, 0.0, controls.density,
                controls.sst_sigma_w2);
            F2(i) = blend.second;
        }
        refresh_sst_production_eddy_viscosity(
            k, omega, strain_rate, F2, controls, nu_t);
        step.committed = true;
        step.reason = step.provisional
            ? "PROVISIONAL bounded SST predictor committed for outer iteration only; NOT CONVERGED"
            : "SST transport and eddy-viscosity refresh committed";
        return step;
    } catch (...) {
        rollback();
        throw;
    }
}


// Restore a DAT checkpoint into a candidate carrier + SST state. The
// checkpoint must contain explicitly named k and omega fields (DAT v4+).
// Wall distance is geometric state supplied by the caller for this mesh; it is
// validated. Legacy primary-field hydration recomputes strain and nu_t;
// exact production restart explicitly requires their accepted predictor history.
// All checkpoint reads and SST closure checks happen on temporaries; validation
// failures leave U, p, and the production-owned SST state unchanged.
//
// This is a reusable restart bridge. The production outer loop must still call
// it explicitly and remain fail-closed until the complete SST solve is qualified.
inline cfdx::io::DatRestartState restore_sst_production_state_from_dat(
    const std::string& path,
    const cfdx::core::Mesh& mesh,
    cfdx::core::Field<double, cfdx::core::Location::CELL>& velocity,
    cfdx::core::Field<double, cfdx::core::Location::CELL>& pressure,
    SSTProductionState& state,
    const std::vector<double>& current_wall_distance,
    const TurbulenceTransportControls& controls,
    const std::map<std::string, std::array<double, 3>>& fixed_velocity_boundary_values = {},
    bool require_predictor_history = false)
{
    using cfdx::core::Field;
    using cfdx::core::Location;
    if (controls.model != TurbulenceModel::SST)
        throw std::invalid_argument("SST restart requires the SST turbulence model");

    const std::size_t n = mesh.n_cells();
    if (n == 0 || velocity.size() != n || velocity.dimension() != 3 ||
        pressure.size() != n || pressure.dimension() != 1 ||
        state.k.size() != n || state.k.dimension() != 1 ||
        state.omega.size() != n || state.omega.dimension() != 1 ||
        state.nu_t.size() != n || state.nu_t.dimension() != 1 ||
        state.wall_distance.size() != n || state.wall_distance.dimension() != 1 ||
        state.strain_rate.size() != n || state.strain_rate.dimension() != 1 ||
        current_wall_distance.size() != n)
        throw std::invalid_argument("SST restart state or current wall-distance shape mismatch");

    Field<double, Location::CELL> candidate_velocity = velocity;
    Field<double, Location::CELL> candidate_pressure = pressure;
    Field<double, Location::CELL> candidate_k(n, "k", "m2/s2", 1);
    Field<double, Location::CELL> candidate_omega(n, "omega", "1/s", 1);
    cfdx::io::DatRestartFields restart_fields{};
    restart_fields.k = &candidate_k;
    restart_fields.omega = &candidate_omega;
    SSTProductionState candidate(n);
    if (require_predictor_history) {
        restart_fields.sst_strain_rate = &candidate.strain_rate;
        restart_fields.sst_nu_t = &candidate.nu_t;
    }
    const auto metadata = cfdx::io::read_dat_restart_fields(
        path, mesh, candidate_velocity, candidate_pressure, restart_fields);

    candidate.k = candidate_k;
    candidate.omega = candidate_omega;
    if (!require_predictor_history)
        candidate.strain_rate = compute_sst_strain_rate_with_boundary_values(
            candidate_velocity, mesh, fixed_velocity_boundary_values);
    for (std::size_t cell = 0; cell < n; ++cell)
        candidate.wall_distance(cell) = current_wall_distance[cell];

    for (std::size_t cell = 0; cell < n; ++cell) {
        if (!std::isfinite(candidate.wall_distance(cell)) ||
            candidate.wall_distance(cell) <= 0.0)
            throw std::invalid_argument(
                "SST restart requires finite positive current-mesh wall distance");
    }

    Field<double, Location::CELL> F2(n, "sst_F2", "1", 1);
    for (std::size_t cell = 0; cell < n; ++cell) {
        const auto blending = compute_sst_blending(
            candidate.k(cell), candidate.omega(cell), candidate.wall_distance(cell),
            controls.molecular_viscosity, controls.beta_star, 0.0,
            controls.density, controls.sst_sigma_w2);
        F2(cell) = blending.second;
    }
    if (!require_predictor_history)
        refresh_sst_production_eddy_viscosity(
            candidate.k, candidate.omega, candidate.strain_rate, F2, controls, candidate.nu_t);
    validate_sst_production_state(candidate, n);

    velocity = candidate_velocity;
    pressure = candidate_pressure;
    state = candidate;
    return metadata;
}

// ============================================================================
// K-epsilon production state and runtime (simpler alternative to SST)
// ============================================================================

struct KEpsilonProductionState {
    cfdx::core::Field<double, cfdx::core::Location::CELL> k;
    cfdx::core::Field<double, cfdx::core::Location::CELL> epsilon;
    cfdx::core::Field<double, cfdx::core::Location::CELL> nu_t;
    cfdx::core::Field<double, cfdx::core::Location::CELL> wall_distance;
    cfdx::core::Field<double, cfdx::core::Location::CELL> strain_rate;

    explicit KEpsilonProductionState(std::size_t n_cells)
        : k(n_cells, "k", "m2/s2", 1),
          epsilon(n_cells, "epsilon", "m2/s3", 1),
          nu_t(n_cells, "nu_t", "m2/s", 1),
          wall_distance(n_cells, "wall_distance", "m", 1),
          strain_rate(n_cells, "kepsilon_strain_rate", "1/s", 1)
    {
        if (n_cells == 0)
            throw std::invalid_argument("KEpsilon production state requires at least one cell");
    }
};

inline void validate_kepsilon_production_state(const KEpsilonProductionState& state,
                                               std::size_t expected_cells)
{
    const auto valid_shape = [expected_cells](const auto& field) {
        return field.size() == expected_cells && field.dimension() == 1;
    };
    if (expected_cells == 0 ||
        !valid_shape(state.k) || !valid_shape(state.epsilon) ||
        !valid_shape(state.nu_t) || !valid_shape(state.wall_distance) ||
        !valid_shape(state.strain_rate))
        throw std::invalid_argument("KEpsilon production state has an invalid field shape");

    for (std::size_t cell = 0; cell < expected_cells; ++cell) {
        if (!std::isfinite(state.k(cell)) || state.k(cell) < 0.0 ||
            !std::isfinite(state.epsilon(cell)) || state.epsilon(cell) <= 0.0 ||
            !std::isfinite(state.nu_t(cell)) || state.nu_t(cell) < 0.0 ||
            !std::isfinite(state.wall_distance(cell)) || state.wall_distance(cell) <= 0.0 ||
            !std::isfinite(state.strain_rate(cell)) || state.strain_rate(cell) < 0.0)
            throw std::invalid_argument(
                "KEpsilon production state contains a non-finite or physically invalid cell value");
    }
}

struct KEpsilonProductionRuntime {
    KEpsilonProductionState* state = nullptr;
    TurbulenceTransportControls transport;
    ScalarBoundaryConditions k_boundary_conditions;
    ScalarBoundaryConditions epsilon_boundary_conditions;
    std::vector<std::string> wall_patch_names;
    std::size_t max_transport_iterations = 100;
    double transport_tolerance = 1e-8;
    bool allow_bounded_provisional_transport = false;
};

struct KEpsilonProductionStepResult {
    bool committed = false;
    bool converged = false;
    bool provisional = false;
    std::string reason;
    TurbulenceTransportResult transport;
};

// Compute k-epsilon eddy viscosity: nu_t = C_mu * k^2 / epsilon
inline void refresh_kepsilon_production_eddy_viscosity(
    const cfdx::core::Field<double, cfdx::core::Location::CELL>& k,
    const cfdx::core::Field<double, cfdx::core::Location::CELL>& epsilon,
    const TurbulenceTransportControls& controls,
    cfdx::core::Field<double, cfdx::core::Location::CELL>& nu_t)
{
    const std::size_t n = k.size();
    for (std::size_t i = 0; i < n; ++i) {
        const double ki = std::max(k(i), controls.k_min);
        const double ei = std::max(epsilon(i), controls.epsilon_min);
        nu_t(i) = controls.C_mu * ki * ki / ei;
    }
}

// Standard k-epsilon wall function for epsilon at wall-adjacent cells.
// epsilon_wall = C_mu^(3/4) * sqrt(k) * C_mu^(1/4) ... -> C_mu^0.75 * k^1.5 / (kappa * y)
inline double kepsilon_wall_epsilon(double k, double y, double C_mu, double kappa)
{
    if (k <= 0.0 || y <= 0.0 || C_mu <= 0.0 || kappa <= 0.0)
        return 0.0;
    const double c_mu_075 = std::pow(C_mu, 0.75);
    return c_mu_075 * std::pow(k, 1.5) / (kappa * y);
}

// Construct the initial production-owned KEpsilon state from explicit case data.
inline KEpsilonProductionState initialize_kepsilon_production_state(
    const cfdx::core::Mesh& mesh,
    const TurbulenceTransportControls& controls,
    const std::vector<double>& wall_distance,
    const std::vector<double>& strain_rate,
    const double initial_k,
    const double initial_epsilon)
{
    const std::size_t n = mesh.n_cells();
    if (n == 0 || wall_distance.size() != n || strain_rate.size() != n)
        throw std::invalid_argument(
            "KEpsilon production initialization requires mesh-sized wall-distance and strain-rate fields");

    KEpsilonProductionState state(n);
    for (std::size_t i = 0; i < n; ++i) {
        state.k(i) = initial_k;
        state.epsilon(i) = initial_epsilon;
        state.wall_distance(i) = wall_distance[i];
        state.strain_rate(i) = strain_rate[i];
    }
    // Compute initial nu_t
    std::vector<double> F2(n, 1.0); // not used for k-epsilon
    refresh_kepsilon_production_eddy_viscosity(state.k, state.epsilon, controls, state.nu_t);
    validate_kepsilon_production_state(state, n);
    return state;
}

// ============================================================================

// Construct the initial production-owned SST state from explicit case data.
// Wall distance and strain rate are required inputs from the production mesh and
// current carrier field; this helper deliberately does not invent either field.
inline SSTProductionState initialize_sst_production_state(
    const cfdx::core::Mesh& mesh,
    const cfdx::io::CaseSetup& setup,
    const TurbulenceTransportControls& controls,
    const std::vector<double>& wall_distance,
    const std::vector<double>& strain_rate)
{
    const std::size_t n = mesh.n_cells();
    if (n == 0 || wall_distance.size() != n || strain_rate.size() != n)
        throw std::invalid_argument(
            "SST production initialization requires mesh-sized wall-distance and strain-rate fields");

    validate_sst_case_prerequisites(setup, controls);
    validate_sst_scalar_boundary_contract(setup);

    const double initial_k = setup.initial_condition.scalar_fields.at("k");
    const double initial_omega = setup.initial_condition.scalar_fields.at("omega");
    SSTProductionState state(n);
    for (std::size_t cell = 0; cell < n; ++cell) {
        if (!std::isfinite(wall_distance[cell]) || wall_distance[cell] <= 0.0 ||
            !std::isfinite(strain_rate[cell]) || strain_rate[cell] < 0.0)
            throw std::invalid_argument(
                "SST production initialization received invalid wall distance or strain rate");
        state.k(cell) = initial_k;
        state.omega(cell) = initial_omega;
        state.wall_distance(cell) = wall_distance[cell];
        state.strain_rate(cell) = strain_rate[cell];
    }

    cfdx::core::Field<double, cfdx::core::Location::CELL> F2(
        n, "sst_F2", "1", 1);
    for (std::size_t cell = 0; cell < n; ++cell) {
        const auto blending = compute_sst_blending(
            state.k(cell), state.omega(cell), state.wall_distance(cell),
            controls.molecular_viscosity, controls.beta_star, 0.0,
            controls.density, controls.sst_sigma_w2);
        F2(cell) = blending.second;
    }
    refresh_sst_production_eddy_viscosity(
        state.k, state.omega, state.strain_rate, F2, controls, state.nu_t);
    validate_sst_production_state(state, n);
    return state;
}


// Build the production-owned SST state from the actual carrier field and mesh.
// Wall distance and strain rate are derived here rather than supplied as
// disconnected caller-created arrays, so both use the current production
// mesh and explicit fixed-value velocity boundary data.
inline SSTProductionState initialize_sst_production_state_from_mesh(
    const cfdx::core::Mesh& mesh,
    const cfdx::io::CaseSetup& setup,
    const TurbulenceTransportControls& controls,
    const cfdx::core::Field<double, cfdx::core::Location::CELL>& velocity,
    const std::map<std::string, std::array<double, 3>>& fixed_velocity_boundary_values,
    const std::vector<std::string>& wall_patch_names = {})
{
    if (velocity.size() != mesh.n_cells() || velocity.dimension() != 3)
        throw std::invalid_argument(
            "initialize_sst_production_state_from_mesh: velocity field shape mismatch");

    const FvGeometry geometry = build_fv_geometry(mesh);
    const auto wall_distance =
        compute_mesh_cell_wall_distance(mesh, geometry, wall_patch_names);
    const auto strain_field =
        compute_sst_strain_rate_with_boundary_values(
            velocity, mesh, fixed_velocity_boundary_values);
    std::vector<double> strain_rate(mesh.n_cells());
    for (std::size_t cell = 0; cell < mesh.n_cells(); ++cell)
        strain_rate[cell] = strain_field(cell);

    return initialize_sst_production_state(
        mesh, setup, controls, wall_distance.distance, strain_rate);
}

// Immutable, solve-scoped geometry for the fixed-mesh SST path. The caller
// must keep mesh and geometry alive and unmodified for this object's lifetime.
// No process-global cache or reuse across solves/meshes is permitted.
class SSTFixedMeshGeometry {
public:
    SSTFixedMeshGeometry(const cfdx::core::Mesh& mesh, const FvGeometry& geometry,
                         const std::vector<std::string>& wall_patches)
        : mesh_(&mesh), geometry_(&geometry), wall_patches_(wall_patches),
          distance_(compute_mesh_cell_wall_distance(mesh, geometry, wall_patches).distance) {}

    void require_match(const cfdx::core::Mesh& mesh,
                       const std::vector<std::string>& wall_patches) const {
        if (&mesh != mesh_ || wall_patches != wall_patches_)
            throw std::invalid_argument("SST fixed-mesh cache used with different mesh or wall patches");
    }
    const FvGeometry& geometry() const { return *geometry_; }
    const std::vector<double>& distance() const { return distance_; }
private:
    const cfdx::core::Mesh* mesh_;
    const FvGeometry* geometry_;
    const std::vector<std::string> wall_patches_;
    const std::vector<double> distance_;
};

// Refresh mesh- and carrier-derived SST quantities atomically from an accepted iterate.
inline void refresh_sst_production_derived_state_from_mesh(
    SSTProductionState& state,
    const cfdx::core::Mesh& mesh,
    const TurbulenceTransportControls& controls,
    const cfdx::core::Field<double, cfdx::core::Location::CELL>& velocity,
    const std::map<std::string, std::array<double, 3>>& fixed_velocity_boundary_values,
    const std::vector<std::string>& wall_patch_names,
    const FvGeometry& geometry,
    const SSTFixedMeshGeometry* cache = nullptr)
{
    const std::size_t n = mesh.n_cells();
    if (n == 0 || velocity.size() != n || velocity.dimension() != 3)
        throw std::invalid_argument("refresh_sst_production_derived_state_from_mesh: velocity field shape mismatch");
    validate_sst_production_state(state, n);
    if (cache) {
        cache->require_match(mesh, wall_patch_names);
        if (&geometry != &cache->geometry())
            throw std::invalid_argument("SST fixed-mesh cache geometry mismatch");
    }
    const auto uncached_distance = cache ? std::vector<double>{} :
        compute_mesh_cell_wall_distance(mesh, geometry, wall_patch_names).distance;
    const auto& wall_distance = cache ? cache->distance() : uncached_distance;
    const auto strain_field = compute_sst_strain_rate_with_boundary_values(
        velocity, mesh, fixed_velocity_boundary_values, geometry);
    SSTProductionState candidate = state;
    for (std::size_t cell = 0; cell < n; ++cell) {
        candidate.wall_distance(cell) = wall_distance[cell];
        candidate.strain_rate(cell) = strain_field(cell);
    }
    cfdx::core::Field<double, cfdx::core::Location::CELL> F2(n, "sst_F2", "1", 1);
    for (std::size_t cell = 0; cell < n; ++cell) {
        const auto blending = compute_sst_blending(candidate.k(cell), candidate.omega(cell), candidate.wall_distance(cell), controls.molecular_viscosity, controls.beta_star, 0.0, controls.density, controls.sst_sigma_w2);
        F2(cell) = blending.second;
    }
    refresh_sst_production_eddy_viscosity(candidate.k, candidate.omega, candidate.strain_rate, F2, controls, candidate.nu_t);
    validate_sst_production_state(candidate, n);
    state = candidate;
}


// Standalone callers still build their own geometry.
inline void refresh_sst_production_derived_state_from_mesh(
    SSTProductionState& state,
    const cfdx::core::Mesh& mesh,
    const TurbulenceTransportControls& controls,
    const cfdx::core::Field<double, cfdx::core::Location::CELL>& velocity,
    const std::map<std::string, std::array<double, 3>>& fixed_velocity_boundary_values,
    const std::vector<std::string>& wall_patch_names = {})
{
    const FvGeometry geometry = build_fv_geometry(mesh);
    refresh_sst_production_derived_state_from_mesh(
        state, mesh, controls, velocity, fixed_velocity_boundary_values,
        wall_patch_names, geometry);
}

// Execute the production-side SST state update as one accept/reject unit.
// Derived wall distance and strain are refreshed from the current carrier
// iterate before transport; a rejected transport step restores U, p, phi and
// every SST field, including the derived fields refreshed above. This is a
// reusable orchestration seam only: the production outer loop must call it
// explicitly and retain the fail-closed turbulence selector until qualified.
inline SSTProductionStepResult advance_sst_production_iterate_transactionally(
    const cfdx::core::Mesh& mesh,
    cfdx::core::Field<double, cfdx::core::Location::CELL>& velocity,
    cfdx::core::Field<double, cfdx::core::Location::CELL>& pressure,
    cfdx::core::Field<double, cfdx::core::Location::FACE>& mass_flux,
    SSTProductionState& state,
    const TurbulenceTransportControls& controls,
    const std::map<std::string, std::array<double, 3>>& fixed_velocity_boundary_values,
    const std::vector<std::string>& wall_patch_names = {},
    const ScalarBoundaryConditions& k_bcs = {},
    const ScalarBoundaryConditions& omega_bcs = {},
    std::size_t max_iterations = 100,
    double tolerance = 1e-8,
    const ScalarBoundaryFaceValues* omega_face_values = nullptr,
    bool allow_bounded_provisional = false,
    const SSTWallRefreshV17* wall_refresh = nullptr,
    const SSTFixedMeshGeometry* cache = nullptr)
{
    if (velocity.size() != mesh.n_cells() || velocity.dimension() != 3 ||
        pressure.size() != mesh.n_cells() || pressure.dimension() != 1 ||
        mass_flux.size() != mesh.n_faces() || mass_flux.dimension() != 1)
        throw std::invalid_argument(
            "advance_sst_production_iterate_transactionally: carrier field shape mismatch");
    if (controls.model != TurbulenceModel::SST)
        throw std::invalid_argument(
            "advance_sst_production_iterate_transactionally requires SST controls");

    SSTCoupledStateTransaction transaction(velocity, pressure, mass_flux, state);
    transaction.begin();
    try {
        using Clock = std::chrono::steady_clock;
        const bool timing = std::getenv("CFDX_TIMING") != nullptr;
        const auto t0 = timing ? Clock::now() : Clock::time_point{};
        if (cache) cache->require_match(mesh, wall_patch_names);
        std::optional<FvGeometry> local_geometry;
        if (!cache) local_geometry.emplace(build_fv_geometry(mesh));
        const FvGeometry& geometry = cache ? cache->geometry() : *local_geometry;
        const auto t1 = timing ? Clock::now() : Clock::time_point{};
        refresh_sst_production_derived_state_from_mesh(
            state, mesh, controls, velocity, fixed_velocity_boundary_values,
            wall_patch_names, geometry, cache);
        const auto t2 = timing ? Clock::now() : Clock::time_point{};
        auto result = advance_sst_transport_transactionally(
            mesh, geometry, mass_flux, state.k, state.omega, state.strain_rate,
            state.wall_distance, controls, state.nu_t, k_bcs, omega_bcs,
            max_iterations, tolerance, omega_face_values,
            allow_bounded_provisional, wall_refresh);
        if (timing) {
            const auto t3 = Clock::now();
            const auto us = [](auto a, auto b) {
                return std::chrono::duration_cast<std::chrono::microseconds>(b-a).count();
            };
            std::cerr << "SST_TIMING geometry_us=" << us(t0,t1)
                      << " cached_geometry=" << (cache ? 1 : 0)
                      << " refresh_us=" << us(t1,t2)
                      << " transport_us=" << us(t2,t3)
                      << " inner_iterations=" << result.transport.iterations
                      << " committed=" << result.committed << '\n';
        }
        if (!result.committed) {
            transaction.rollback();
            result.reason =
                "coupled SST production iterate rejected and fully rolled back: " +
                result.reason;
            return result;
        }
        validate_sst_production_state(state, mesh.n_cells());
        transaction.commit();
        result.reason = result.provisional
            ? "coupled SST provisional predictor accepted; final SST qualification still REQUIRED"
            : "coupled SST production iterate committed: derived state and transport converged";
        return result;
    } catch (...) {
        if (transaction.active())
            transaction.rollback();
        throw;
    }
}

struct SSTRuntimeBoundaryContract {
    ScalarBoundaryConditions k;
    ScalarBoundaryConditions omega;
    // WALL_OMEGA_SST is retained as an explicit wall-treatment obligation.
    // It must not be coerced to fixed-value or zero-gradient: the current
    // scalar assembler has no SST-specific near-wall omega operator.
    std::vector<std::string> wall_omega_sst_patches;
};

// Translate persisted case metadata only where the runtime scalar assembler
// has an equivalent operator. Wall omega remains explicit and unconsumed until
// a qualified SST wall treatment is implemented.
inline SSTRuntimeBoundaryContract make_sst_runtime_boundary_contract(
    const cfdx::io::CaseSetup& setup)
{
    cfdx::physics::validate_sst_scalar_boundary_contract(setup);
    SSTRuntimeBoundaryContract runtime;
    for (const auto& patch : setup.boundary_conditions) {
        for (const auto& condition : patch.sst_scalar_conditions) {
            auto& target = condition.field == "k" ? runtime.k : runtime.omega;
            switch (condition.type) {
                case cfdx::io::SSTScalarBoundaryType::FIXED_VALUE:
                    target.emplace(patch.patch_name, ScalarBoundaryCondition{
                        ScalarBoundaryType::FIXED_VALUE, condition.value, 0.0});
                    break;
                case cfdx::io::SSTScalarBoundaryType::ZERO_GRADIENT:
                    target.emplace(patch.patch_name, ScalarBoundaryCondition{
                        ScalarBoundaryType::ZERO_GRADIENT, 0.0, 0.0});
                    break;
                case cfdx::io::SSTScalarBoundaryType::WALL_KQ_R:
                    if (condition.field != "k")
                        throw std::invalid_argument(
                            "WALL_KQ_R is only valid for the SST k field");
                    target.emplace(patch.patch_name, ScalarBoundaryCondition{
                        ScalarBoundaryType::ZERO_GRADIENT, 0.0, 0.0});
                    break;
                case cfdx::io::SSTScalarBoundaryType::WALL_K_ZERO:
                    if (condition.field != "k")
                        throw std::invalid_argument(
                            "WALL_K_ZERO is only valid for the SST k field");
                    target.emplace(patch.patch_name, ScalarBoundaryCondition{
                        ScalarBoundaryType::FIXED_VALUE, 0.0, 0.0});
                    break;
                case cfdx::io::SSTScalarBoundaryType::WALL_OMEGA_SST:
                    if (condition.field != "omega")
                        throw std::invalid_argument(
                            "WALL_OMEGA_SST is only valid for the SST omega field");
                    runtime.wall_omega_sst_patches.push_back(patch.patch_name);
                    break;
                case cfdx::io::SSTScalarBoundaryType::UNKNOWN:
                    throw std::invalid_argument(
                        "unknown SST scalar boundary type reached runtime adapter");
            }
        }
    }
    return runtime;
}


inline double sst_wall_omega_value(
    double molecular_kinematic_viscosity, double beta1, double wall_normal_distance)
{
    if (!std::isfinite(molecular_kinematic_viscosity) ||
        molecular_kinematic_viscosity <= 0.0 ||
        !std::isfinite(beta1) || beta1 <= 0.0 ||
        !std::isfinite(wall_normal_distance) || wall_normal_distance <= 0.0)
        throw std::invalid_argument(
            "SST wall omega requires finite positive viscosity, beta1, and wall distance");
    const double value = 6.0 * molecular_kinematic_viscosity /
        (beta1 * wall_normal_distance * wall_normal_distance);
    if (!std::isfinite(value) || value <= 0.0)
        throw std::domain_error("SST wall omega value is non-finite or non-positive");
    return value;
}

// Construct per-face omega boundary values for resolved-wall SST treatment.
// The wall distance is the geometric normal distance from the boundary face
// to its owner-cell centre. No characteristic-length fallback is allowed here:
// a bad wall geometry must fail closed instead of silently changing the model.
inline ScalarBoundaryFaceValues make_sst_wall_omega_face_values(
    const cfdx::core::Mesh& mesh,
    const FvGeometry& geometry,
    const std::vector<std::string>& wall_omega_sst_patches,
    const TurbulenceTransportControls& controls)
{
    if (controls.model != TurbulenceModel::SST)
        throw std::invalid_argument("SST wall omega operator requires the SST model");
    if (!std::isfinite(controls.molecular_viscosity) ||
        controls.molecular_viscosity <= 0.0 ||
        !std::isfinite(controls.beta1) || controls.beta1 <= 0.0)
        throw std::invalid_argument("SST wall omega operator requires positive viscosity and beta1");
    const std::size_t nf = mesh.n_faces();
    if (geometry.face_centres.size() != nf ||
        geometry.face_area_vectors.size() != nf ||
        geometry.cell_centres.size() != mesh.n_cells() ||
        geometry.face_patch.size() != nf)
        throw std::invalid_argument("SST wall omega geometry shape mismatch");

    ScalarBoundaryFaceValues values;
    const double unset = std::numeric_limits<double>::quiet_NaN();
    std::map<std::string, bool> requested;
    for (const auto& name : wall_omega_sst_patches) {
        if (name.empty() || !requested.emplace(name, true).second)
            throw std::invalid_argument("SST wall omega patch names must be non-empty and unique");
        bool found_patch = false;
        for (std::size_t patch = 0; patch < mesh.boundary().n_patches(); ++patch) {
            if (mesh.boundary().patch(patch).name == name) {
                if (mesh.boundary().patch(patch).type != cfdx::core::PatchType::WALL)
                    throw std::invalid_argument(
                        "SST wall omega operator requires a WALL patch: " + name);
                found_patch = true;
                values.values.emplace(name, std::vector<double>(nf, unset));
                break;
            }
        }
        if (!found_patch)
            throw std::invalid_argument("SST wall omega patch is absent from mesh: " + name);
    }

    std::map<std::string, std::size_t> face_counts;
    for (std::size_t face = 0; face < nf; ++face) {
        const std::size_t patch_index = geometry.face_patch[face];
        if (patch_index >= mesh.boundary().n_patches())
            continue;
        const auto& patch_name = mesh.boundary().patch(patch_index).name;
        const auto it = values.values.find(patch_name);
        if (it == values.values.end())
            continue;
        if (mesh.ownership().neighbour(face) >= 0)
            throw std::invalid_argument("SST wall omega patch contains an internal face: " + patch_name);
        const std::size_t owner = mesh.ownership().owner(face);
        if (owner >= mesh.n_cells())
            throw std::invalid_argument("SST wall omega face has invalid owner cell");
        const auto& sf = geometry.face_area_vectors[face];
        const double area = sf.mag();
        if (!(area > 0.0) || !std::isfinite(area))
            throw std::invalid_argument("SST wall omega face has invalid area");
        const auto delta = geometry.face_centres[face] - geometry.cell_centres[owner];
        // Face normals must point OUT of the owner cell. abs(dot) masked
        // inverted normals and created a positive omega boundary value on
        // a geometrically invalid face, corrupting other FV face fluxes.
        const double distance = delta.dot(sf) / area;
        if (!(distance > 0.0) || !std::isfinite(distance))
            throw std::invalid_argument(
                "SST wall omega requires an outward face normal and positive normal distance");
        // The legacy value 6*nu/(beta1*d1^2) and the Menter/NASA
        // first-point estimate 60*nu/(beta1*d1^2) are separate policies.
        // Neither is equivalent to OpenFOAM's omegaWallFunction, which also
        // blends with a logarithmic branch and constrains owner cells.
        it->second[face] = sst_wall_omega_value(
            controls.molecular_viscosity, controls.beta1, distance) *
            (controls.sst_wall_omega_factor / 6.0);
        if (!std::isfinite(it->second[face]) || !(it->second[face] > 0.0))
            throw std::domain_error("SST wall omega factor overflow");
        ++face_counts[patch_name];
    }
    for (const auto& [name, _] : requested) {
        if (face_counts[name] == 0)
            throw std::invalid_argument("SST wall omega patch has no boundary faces in mesh: " + name);
    }
    validate_transport_boundary_face_values(mesh, geometry, values, true);
    return values;
}

// Geometry/first-cell audit for the V13 FACE Dirichlet omega prescription.
// NASA's 60*nu/(beta1*y1^2) is defined at the FIRST CELL CENTRE, whereas
// the existing CFDX 6/60 choice is a face value. Even if both numbers agree,
// applying them at different locations creates different discrete operators.
// The optional viscous y+ proxy is valid only for a no-slip wall at the
// sampled velocity state; it is NOT a wall-function y+ qualification.
struct SSTWallOmegaDiscreteAudit {
    std::size_t faces = 0;
    std::size_t velocity_proxy_faces = 0;
    double min_distance = std::numeric_limits<double>::infinity();
    double max_distance = 0.0;
    double max_tangential_geometry_ratio = 0.0;
    double min_face_value = std::numeric_limits<double>::infinity();
    double max_face_value = 0.0;
    double min_nasa_first_cell_value = std::numeric_limits<double>::infinity();
    double max_nasa_first_cell_value = 0.0;
    double min_owner_to_first_cell_ratio = std::numeric_limits<double>::infinity();
    double max_owner_to_first_cell_ratio = 0.0;
    double min_viscous_yplus_proxy = std::numeric_limits<double>::infinity();
    double max_viscous_yplus_proxy = 0.0;
};

inline SSTWallOmegaDiscreteAudit audit_sst_wall_omega_discretization(
    const cfdx::core::Mesh& mesh, const FvGeometry& geometry,
    const std::vector<std::string>& wall_patches,
    const ScalarBoundaryFaceValues& face_values,
    const cfdx::core::Field<double,cfdx::core::Location::CELL>& velocity,
    const cfdx::core::Field<double,cfdx::core::Location::CELL>& omega,
    const std::map<std::string,std::array<double,3>>& fixed_wall_velocity,
    const TurbulenceTransportControls& controls)
{
    if (velocity.size()!=mesh.n_cells() || velocity.dimension()!=3 ||
        omega.size()!=mesh.n_cells() || omega.dimension()!=1 ||
        !(controls.molecular_viscosity>0.0) || !(controls.beta1>0.0))
        throw std::invalid_argument("SST wall audit: invalid fields or viscosity");
    SSTWallOmegaDiscreteAudit result;
    std::map<std::string,bool> patch_names;
    for (const auto& name : wall_patches) {
        if (!patch_names.emplace(name,true).second)
            throw std::invalid_argument("SST wall audit: duplicate wall patch");
        if (face_values.values.find(name)==face_values.values.end())
            throw std::invalid_argument("SST wall audit: missing Dirichlet face values");
    }
    for (std::size_t face=0; face<mesh.n_faces(); ++face) {
        const auto patch=geometry.face_patch.at(face);
        if (patch>=mesh.boundary().n_patches()) continue;
        const auto& name=mesh.boundary().patch(patch).name;
        if (patch_names.find(name)==patch_names.end()) continue;
        const std::size_t owner=mesh.ownership().owner(face);
        if (owner>=mesh.n_cells() || mesh.ownership().neighbour(face)>=0)
            throw std::invalid_argument("SST wall audit: invalid boundary owner");
        const auto area=geometry.face_area_vectors[face].mag();
        const auto delta=geometry.face_centres[face]-geometry.cell_centres[owner];
        const double d=delta.dot(geometry.face_area_vectors[face])/area;
        if (!(d>0.0) || !std::isfinite(d))
            throw std::invalid_argument("SST wall audit: nonpositive wall-normal spacing");
        const auto& patch_values=face_values.values.at(name);
        if (face>=patch_values.size() || !(patch_values[face]>0.0) ||
            !std::isfinite(patch_values[face]) ||
            !(omega(owner)>0.0) || !std::isfinite(omega(owner)))
            throw std::invalid_argument("SST wall audit: invalid omega value");
        const double first_cell_target=60.0*controls.molecular_viscosity/
            (controls.beta1*d*d);
        if (!std::isfinite(first_cell_target) || !(first_cell_target>0.0))
            throw std::domain_error("SST wall audit: first-cell target overflow");
        const double ratio=omega(owner)/first_cell_target;
        result.faces++;
        result.min_distance=std::min(result.min_distance,d);
        result.max_distance=std::max(result.max_distance,d);
        const double lateral=std::sqrt(std::max(0.0,delta.dot(delta)-d*d));
        result.max_tangential_geometry_ratio=std::max(
            result.max_tangential_geometry_ratio,lateral/d);
        result.min_face_value=std::min(result.min_face_value,patch_values[face]);
        result.max_face_value=std::max(result.max_face_value,patch_values[face]);
        result.min_nasa_first_cell_value=std::min(result.min_nasa_first_cell_value,first_cell_target);
        result.max_nasa_first_cell_value=std::max(result.max_nasa_first_cell_value,first_cell_target);
        result.min_owner_to_first_cell_ratio=std::min(result.min_owner_to_first_cell_ratio,ratio);
        result.max_owner_to_first_cell_ratio=std::max(result.max_owner_to_first_cell_ratio,ratio);
        if (const auto fixed=fixed_wall_velocity.find(name); fixed!=fixed_wall_velocity.end()) {
            const double nx=geometry.face_area_vectors[face].x/area;
            const double ny=geometry.face_area_vectors[face].y/area;
            const double nz=geometry.face_area_vectors[face].z/area;
            const double dx=velocity(owner,0)-fixed->second[0];
            const double dy=velocity(owner,1)-fixed->second[1];
            const double dz=velocity(owner,2)-fixed->second[2];
            const double normal=dx*nx+dy*ny+dz*nz;
            const double tangential=std::sqrt(std::max(0.0,
                dx*dx+dy*dy+dz*dz-normal*normal));
            // viscous estimate: tau_w ~ mu * |Ut|/y ; y+=y*sqrt(tau_w/rho)/nu.
            const double yplus=std::sqrt(tangential*d/controls.molecular_viscosity);
            if (!std::isfinite(yplus))
                throw std::domain_error("SST wall audit: yplus proxy overflow");
            result.velocity_proxy_faces++;
            result.min_viscous_yplus_proxy=std::min(result.min_viscous_yplus_proxy,yplus);
            result.max_viscous_yplus_proxy=std::max(result.max_viscous_yplus_proxy,yplus);
        }
    }
    if (!result.faces)
        throw std::invalid_argument("SST wall audit: no boundary wall faces");
    return result;
}

// A geometry-free call cannot certify global-face coverage. Retain the old
// overload for contracts without wall omega, but require the mesh-aware API
// whenever WALL_OMEGA_SST is declared.
inline void require_supported_sst_runtime_boundaries(
    const SSTRuntimeBoundaryContract& runtime,
    const ScalarBoundaryFaceValues* omega_face_values = nullptr)
{
    (void)omega_face_values;
    if (runtime.wall_omega_sst_patches.empty())
        return;
    throw std::invalid_argument(
        "SST production transport is blocked: WALL_OMEGA_SST requires mesh-aware "
        "validation of every boundary face");
}

// Fail closed before carrier initialization or any SST mutation. Every mesh
// face on every declared wall must have its own finite positive omega value.
inline void require_supported_sst_runtime_boundaries(
    const SSTRuntimeBoundaryContract& runtime,
    const cfdx::core::Mesh& mesh,
    const FvGeometry& geometry,
    const ScalarBoundaryFaceValues* omega_face_values = nullptr)
{
    if (omega_face_values)
        validate_transport_boundary_face_values(mesh, geometry, *omega_face_values, true);
    if (runtime.wall_omega_sst_patches.empty())
        return;
    if (geometry.face_centres.size() != mesh.n_faces() ||
        geometry.face_area_vectors.size() != mesh.n_faces() ||
        geometry.cell_centres.size() != mesh.n_cells())
        throw std::invalid_argument("SST wall omega geometry shape mismatch");
    if (omega_face_values == nullptr)
        throw std::invalid_argument(
            "SST production transport is blocked: WALL_OMEGA_SST requires explicit "
            "per-face wall values");
    std::map<std::string, bool> seen;
    for (const auto& patch : runtime.wall_omega_sst_patches) {
        const auto index = mesh.boundary().find(patch);
        if (patch.empty() || !seen.emplace(patch, true).second ||
            index == mesh.boundary().n_patches() ||
            mesh.boundary().patch(index).type != cfdx::core::PatchType::WALL)
            throw std::invalid_argument("SST wall omega requires a unique mesh WALL patch: " + patch);
        if (omega_face_values->values.find(patch) == omega_face_values->values.end())
            throw std::invalid_argument(
                "SST production transport is blocked: wall omega values are missing "
                "for patch '" + patch + "'");
        for (const auto face : mesh.boundary().patch(index).face_ids) {
            const auto& area_vector = geometry.face_area_vectors[face];
            const double area = area_vector.mag();
            const auto owner = mesh.ownership().owner(face);
            const double distance = area > 0.0
                ? (geometry.face_centres[face] - geometry.cell_centres[owner]).dot(area_vector) / area
                : 0.0;
            // WALL_OMEGA_SST has a resolved-wall geometric contract: never
            // accept a characteristic-length fallback for a degenerate face.
            if (!(area > 0.0) || !std::isfinite(area) ||
                !(distance > 0.0) || !std::isfinite(distance))
                throw std::invalid_argument(
                    "SST wall omega requires an outward face normal and positive geometric normal distance: " + patch);
        }
    }
}

}  // namespace cfdx::physics
