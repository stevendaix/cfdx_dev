#pragma once

#include "cfdx/core/field/field.h"
#include "cfdx/physics/finite_volume_transport.h"
#include "cfdx/core/numerics/conservation.h"
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <map>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace cfdx::physics {

struct EnergySolverControls {
    double density = 1.0;
    double cp = 1000.0;
    double conductivity = 1.0;       // fallback if no cell conductivity is supplied
    double dt = 0.0;                 // <=0 => steady
    double relaxation = 0.9;
    std::size_t max_iterations = 500;
    // Legacy common tolerance. Dedicated values override it when > 0.
    double tolerance = 1e-10;
    double linear_tolerance = -1.0;
    double temperature_tolerance = -1.0;
    double energy_balance_tolerance = -1.0;
};

struct EnergyIteration {
    std::size_t iteration = 0;
    double residual = 0.0;
    double backward_error = 0.0;
    double linear_residual_relative = std::numeric_limits<double>::infinity();
    int linear_solver_status = -1;
    bool linear_solver_converged = false;
    double energy_imbalance = 0.0;
    double independent_conservation_residual = 0.0;
    double independent_conservation_normalized = 0.0;
    // An individually violated cell must never be hidden by signed cancellation
    // in the global balance. This uses that cell's own gross power scale.
    double independent_conservation_local_normalized = 0.0;
    // Retain the absolute-residual worst-cell meaning for existing consumers.
    std::size_t independent_conservation_worst_cell = 0;
    std::size_t independent_conservation_worst_cell_normalized = 0;
    std::size_t independent_nonfinite_faces = 0;
    std::size_t independent_nonfinite_cells = 0;
    bool independent_conservation_accepted = false;
    double minimum_temperature = std::numeric_limits<double>::infinity();
    double maximum_temperature = -std::numeric_limits<double>::infinity();
    std::size_t nonfinite_temperature = 0;
};

struct EnergySolveResult {
    bool converged = false;
    // Raw linear solve status is separate from the complete energy-stage verdict.
    bool linear_solver_converged = false;
    int linear_solver_status = -1;
    double linear_residual_relative = std::numeric_limits<double>::infinity();
    std::size_t iterations = 0;
    std::vector<EnergyIteration> history;
};

inline void validate_energy_controls(const EnergySolverControls& c)
{
    if (!std::isfinite(c.density) || !std::isfinite(c.cp) ||
        !std::isfinite(c.conductivity) || !std::isfinite(c.dt) ||
        !std::isfinite(c.relaxation) || !std::isfinite(c.tolerance) ||
        !std::isfinite(c.linear_tolerance) ||
        !std::isfinite(c.temperature_tolerance) ||
        !std::isfinite(c.energy_balance_tolerance) ||
        c.density <= 0.0 || c.cp <= 0.0 || c.conductivity < 0.0 ||
        !(c.relaxation > 0.0 && c.relaxation <= 1.0) ||
        c.max_iterations == 0 || c.tolerance <= 0.0 ||
        (c.linear_tolerance <= 0.0 && c.linear_tolerance != -1.0) ||
        (c.temperature_tolerance <= 0.0 && c.temperature_tolerance != -1.0) ||
        (c.energy_balance_tolerance <= 0.0 && c.energy_balance_tolerance != -1.0))
        throw std::invalid_argument("invalid energy solver controls");
    if (c.dt < 0.0) throw std::invalid_argument("energy time step must be >= 0");
}

inline cfdx::core::Field<double,cfdx::core::Location::FACE> enthalpy_face_flux(
    const cfdx::core::Field<double,cfdx::core::Location::FACE>& mass_flux,
    double cp)
{
    if (!(cp > 0.0) || !std::isfinite(cp))
        throw std::invalid_argument("enthalpy_face_flux: cp must be positive");
    auto flux=mass_flux;
    for(std::size_t f=0;f<flux.size();++f) flux(f)=mass_flux(f)*cp;
    return flux;
}

inline void validate_energy_implicit_source(
    const cfdx::core::Field<double,cfdx::core::Location::CELL>* source_implicit,
    std::size_t n_cells)
{
    if (!source_implicit) return;
    if (source_implicit->size()!=n_cells || source_implicit->dimension()!=1)
        throw std::invalid_argument("energy implicit source field size mismatch");
    for(std::size_t i=0;i<n_cells;++i)
        if (!std::isfinite((*source_implicit)(i)) || (*source_implicit)(i)>0.0)
            throw std::invalid_argument(
                "energy implicit source must be finite and non-positive");
}

// Conductivity is in W/(m.K), including any frozen turbulent contribution.
// Density and cp remain constant in this temperature-based energy equation.
inline void validate_energy_conductivity(
    const std::vector<double>* conductivity_values, std::size_t n_cells)
{
    if (!conductivity_values) return;
    if (conductivity_values->size()!=n_cells)
        throw std::invalid_argument("energy conductivity field size mismatch");
    for (const double k : *conductivity_values)
        if (!(k>=0.0) || !std::isfinite(k))
            throw std::invalid_argument(
                "energy conductivity must be finite and non-negative");
}

inline ScalarEquation assemble_energy_equation(
    const cfdx::core::Mesh& mesh,
    const FvGeometry& geometry,
    const cfdx::core::Field<double,cfdx::core::Location::FACE>& mass_flux,
    const cfdx::core::Field<double,cfdx::core::Location::CELL>& source,
    const cfdx::core::Field<double,cfdx::core::Location::CELL>& old_temperature,
    const EnergySolverControls& c,
    const ScalarBoundaryConditions& bcs = {},
    const ScalarBoundaryFaceValues* face_values = nullptr,
    const cfdx::core::Field<double,cfdx::core::Location::CELL>* source_implicit = nullptr,
    const std::vector<double>* conductivity_values = nullptr,
    const ScalarBoundaryFaceConditions* face_conditions = nullptr,
    const cfdx::core::Field<double,cfdx::core::Location::CELL>* current_temperature = nullptr)
{
    validate_energy_controls(c);
    if (source.size()!=mesh.n_cells() || source.dimension()!=1 ||
        old_temperature.size()!=mesh.n_cells() || old_temperature.dimension()!=1)
        throw std::invalid_argument("energy field size mismatch");
    validate_energy_implicit_source(source_implicit,mesh.n_cells());
    validate_energy_conductivity(conductivity_values,mesh.n_cells());
    if (current_temperature &&
        (current_temperature->size() != mesh.n_cells() || current_temperature->dimension() != 1))
        throw std::invalid_argument("energy current temperature field size mismatch");

    cfdx::core::Field<double,cfdx::core::Location::CELL> su(
        mesh.n_cells(),"energy_source","W/m3",1);
    cfdx::core::Field<double,cfdx::core::Location::CELL> sp(
        mesh.n_cells(),"energy_sp","W/m3/K",1);
    std::vector<double> transient_diag(mesh.n_cells(),0.0);
    std::vector<double> transient_rhs(mesh.n_cells(),0.0);

    for(std::size_t i=0;i<mesh.n_cells();++i) {
        su(i)=source(i);
        sp(i)=source_implicit ? (*source_implicit)(i) : 0.0;
        if(c.dt>0.0) {
            transient_diag[i]=c.density*c.cp*geometry.cell_volumes[i]/c.dt;
            transient_rhs[i]=transient_diag[i]*old_temperature(i);
        }
    }

    const auto enthalpy_flux=enthalpy_face_flux(mass_flux,c.cp);
    return assemble_scalar_equation(
        mesh,geometry,enthalpy_flux,c.conductivity,su,sp,bcs,true,
        face_values,&transient_diag,&transient_rhs,conductivity_values,
        ConvectionScheme::UPWIND,current_temperature,face_conditions);
}

// Rebuild physical watts directly from the final state, independently of the
// matrix: m_dot*cp*T_upwind - lambda_eff*grad(T). The same cell conductivities
// and resolved face conditions must be supplied to assembly and all audits.
inline cfdx::core::Field<double,cfdx::core::Location::FACE>
reconstruct_energy_face_flux(
    const cfdx::core::Mesh& mesh,
    const FvGeometry& geometry,
    const cfdx::core::Field<double,cfdx::core::Location::FACE>& mass_flux,
    const cfdx::core::Field<double,cfdx::core::Location::CELL>& temperature,
    const EnergySolverControls& controls,
    const ScalarBoundaryConditions& bcs = {},
    const ScalarBoundaryFaceValues* face_values = nullptr,
    const std::vector<double>* conductivity_values = nullptr,
    const ScalarBoundaryFaceConditions* face_conditions = nullptr)
{
    validate_energy_controls(controls);
    validate_energy_conductivity(conductivity_values,mesh.n_cells());
    if (mass_flux.size()!=mesh.n_faces() || mass_flux.dimension()!=1 ||
        temperature.size()!=mesh.n_cells() || temperature.dimension()!=1)
        throw std::invalid_argument("energy flux reconstruction field size mismatch");
    if (face_conditions &&
        (face_conditions->conditions.size()!=mesh.n_faces() ||
         face_conditions->specified.size()!=mesh.n_faces()))
        throw std::invalid_argument("energy boundary face conditions size mismatch");
    const auto enthalpy_flux=enthalpy_face_flux(mass_flux,controls.cp);
    return reconstruct_scalar_transport_flux(
        mesh,geometry,enthalpy_flux,temperature,controls.conductivity,bcs,true,
        ConvectionScheme::UPWIND,face_conditions,conductivity_values,face_values);
}

inline double energy_balance_relative_from_equation(
    const ScalarEquation& equation,
    const cfdx::core::Vector& temperature)
{
    if (temperature.size() != equation.rhs.size())
        throw std::invalid_argument("energy balance field size mismatch");
    double imbalance = 0.0;
    double scale = 1.0;
    const auto* row = equation.matrix.row_offsets_data();
    const auto* col = equation.matrix.columns_data();
    const auto* val = equation.matrix.values_data();
    for (std::size_t i = 0; i < temperature.size(); ++i) {
        double ri = -equation.rhs(i);
        double row_scale = std::abs(equation.rhs(i));
        for (std::uint32_t k = row[i]; k < row[i + 1]; ++k) {
            const double term = val[k] * temperature(col[k]);
            ri += term;
            row_scale += std::abs(term);
        }
        imbalance += ri;
        scale = std::max(scale, row_scale);
    }
    return std::abs(imbalance) / scale;
}

inline double energy_balance_relative(
    const cfdx::core::Mesh& mesh,
    const FvGeometry& geometry,
    const cfdx::core::Field<double,cfdx::core::Location::FACE>& mass_flux,
    const cfdx::core::Field<double,cfdx::core::Location::CELL>& temperature,
    const cfdx::core::Field<double,cfdx::core::Location::CELL>& old_temperature,
    const cfdx::core::Field<double,cfdx::core::Location::CELL>& source,
    const EnergySolverControls& controls,
    const ScalarBoundaryConditions& bcs,
    const ScalarBoundaryFaceValues* face_values = nullptr,
    const std::vector<double>* conductivity_values = nullptr,
    const cfdx::core::Field<double,cfdx::core::Location::CELL>* source_implicit = nullptr,
    const ScalarBoundaryFaceConditions* face_conditions = nullptr)
{
    if (temperature.size()!=mesh.n_cells() || temperature.dimension()!=1 ||
        old_temperature.size()!=mesh.n_cells() || old_temperature.dimension()!=1 ||
        source.size()!=mesh.n_cells() || source.dimension()!=1)
        throw std::invalid_argument("energy balance field size mismatch");
    validate_energy_implicit_source(source_implicit,mesh.n_cells());
    const auto flux=reconstruct_energy_face_flux(
        mesh,geometry,mass_flux,temperature,controls,bcs,face_values,
        conductivity_values,face_conditions);
    double net_flux=0.0, source_total=0.0, accumulation=0.0;
    for (std::size_t c=0;c<mesh.n_cells();++c) {
        const double physical_source=source(c)+
            (source_implicit ? (*source_implicit)(c)*temperature(c) : 0.0);
        source_total+=physical_source*geometry.cell_volumes[c];
        if (controls.dt>0.0)
            accumulation+=controls.density*controls.cp*geometry.cell_volumes[c]*
                (temperature(c)-old_temperature(c))/controls.dt;
    }
    for (std::size_t f=0;f<mesh.n_faces();++f)
        if (mesh.ownership().neighbour(f)<0) net_flux+=flux(f);
    const double imbalance=accumulation+net_flux-source_total;
    const double scale=std::max({1.0,std::abs(accumulation),
                                std::abs(net_flux),std::abs(source_total)});
    return std::abs(imbalance)/scale;
}


struct IndependentEnergyBalance {
    double residual = 0.0;
    double normalized_residual = 0.0;
    double max_cell_residual = 0.0;
    std::size_t worst_cell = 0;
    // Per-cell residual normalized by that cell's own gross power scale
    // (sum of |q_f| over its faces + |source_c * V_c| + |accumulation_c|,
    // floor 1 W). A globally normalized local criterion can hide a
    // locally significant defect behind a large domain scale; this one
    // measures every cell against the fluxes and sources it actually
    // carries. The floor keeps quiescent cells well-posed.
    double max_cell_residual_normalized = 0.0;
    std::size_t worst_cell_normalized = 0;
    double boundary_flux = 0.0;
    // Gross boundary throughput is the correct global normalization when
    // large equal-and-opposite boundary/interface fluxes nearly cancel.
    // Keep the signed integral above for conservation diagnostics.
    double boundary_flux_magnitude = 0.0;
    double source_integral = 0.0;
    double accumulation = 0.0;
    std::size_t nonfinite_faces = 0;
    std::size_t nonfinite_cells = 0;
};

inline IndependentEnergyBalance reconstruct_energy_balance(
    const cfdx::core::Mesh& mesh,
    const FvGeometry& geometry,
    const cfdx::core::Field<double,cfdx::core::Location::FACE>& mass_flux,
    const cfdx::core::Field<double,cfdx::core::Location::CELL>& temperature,
    const cfdx::core::Field<double,cfdx::core::Location::CELL>& old_temperature,
    const cfdx::core::Field<double,cfdx::core::Location::CELL>& source,
    const EnergySolverControls& controls,
    const ScalarBoundaryConditions& bcs = {},
    const ScalarBoundaryFaceValues* face_values = nullptr,
    const cfdx::core::Field<double,cfdx::core::Location::CELL>* source_implicit = nullptr,
    const std::vector<double>* conductivity_values = nullptr,
    const ScalarBoundaryFaceConditions* face_conditions = nullptr)
{
    if (temperature.size()!=mesh.n_cells() || temperature.dimension()!=1 ||
        old_temperature.size()!=mesh.n_cells() || old_temperature.dimension()!=1 ||
        source.size()!=mesh.n_cells() || source.dimension()!=1)
        throw std::invalid_argument("reconstruct_energy_balance: field size mismatch");

    validate_energy_implicit_source(source_implicit,mesh.n_cells());
    const auto flux=reconstruct_energy_face_flux(
        mesh,geometry,mass_flux,temperature,controls,bcs,face_values,
        conductivity_values,face_conditions);

    IndependentEnergyBalance r;
    const auto& own=mesh.ownership();
    std::vector<double> cell(mesh.n_cells(),0.0);
    std::vector<double> cell_gross_flux(mesh.n_cells(),0.0);
    for(std::size_t f=0; f<mesh.n_faces(); ++f) {
        const double q=flux(f);
        if(!std::isfinite(q)) { ++r.nonfinite_faces; continue; }
        const std::size_t o=own.owner(f);
        cell[o]+=q;
        cell_gross_flux[o]+=std::abs(q);
        const auto n=own.neighbour(f);
        if(n>=0) {
            cell[static_cast<std::size_t>(n)]-=q;
            cell_gross_flux[static_cast<std::size_t>(n)]+=std::abs(q);
        } else {
            r.boundary_flux+=q;
            r.boundary_flux_magnitude+=std::abs(q);
        }
    }

    double sum2=0.0;
    for(std::size_t c=0;c<mesh.n_cells();++c) {
        // The implicit coefficient belongs to the physical volumetric
        // source Su+Sp*T_final, not just the matrix diagonal. Using Su alone
        // reports a spurious source even at exact radiative equilibrium.
        const double s=source(c)+
            (source_implicit ? (*source_implicit)(c)*temperature(c) : 0.0);
        const double accumulation=controls.dt>0.0
            ? controls.density*controls.cp*geometry.cell_volumes[c]*
              (temperature(c)-old_temperature(c))/controls.dt : 0.0;
        if(!std::isfinite(s) || !std::isfinite(accumulation)) {
            ++r.nonfinite_cells; continue;
        }
        r.source_integral += s*geometry.cell_volumes[c];
        r.accumulation += accumulation;
        // Sign follows the assembled equation:
        // div(q) + d(rho cp T)/dt = source.
        const double rc=cell[c]+accumulation-s*geometry.cell_volumes[c];
        r.residual+=rc;
        if(std::abs(rc) >= r.max_cell_residual) {
            r.max_cell_residual=std::abs(rc);
            r.worst_cell=c;
        }
        // Local gross power scale of THIS cell: its own face throughputs,
        // its own source and its own accumulation, floored at 1 W.
        const double cell_scale=std::max(1.0,
            cell_gross_flux[c]+std::abs(s)*geometry.cell_volumes[c]+
            std::abs(accumulation));
        const double rc_normalized=std::abs(rc)/cell_scale;
        if(rc_normalized >= r.max_cell_residual_normalized) {
            r.max_cell_residual_normalized=rc_normalized;
            r.worst_cell_normalized=c;
        }
        sum2+=rc*rc;
    }
    // Normalize the global closure by gross physical throughput, not the
    // signed boundary sum: balanced inlet/outlet (or conjugate-interface)
    // fluxes otherwise collapse the scale to 1 W and amplify round-off.
    // The per-cell normalized gate remains in place to prevent cancellation
    // from hiding a local conservation defect.
    const double scale=std::max({1.0,r.boundary_flux_magnitude,
                                 std::abs(r.source_integral),std::abs(r.accumulation)});
    r.normalized_residual=std::abs(r.residual)/scale;
    return r;
}

inline EnergySolveResult solve_energy(
    const cfdx::core::Mesh& mesh,
    const FvGeometry& geometry,
    const cfdx::core::Field<double,cfdx::core::Location::FACE>& mass_flux,
    cfdx::core::Field<double,cfdx::core::Location::CELL>& temperature,
    const cfdx::core::Field<double,cfdx::core::Location::CELL>& source,
    const EnergySolverControls& controls = {},
    const ScalarBoundaryConditions& bcs = {},
    const ScalarBoundaryFaceValues* face_values = nullptr,
    const cfdx::core::Field<double,cfdx::core::Location::CELL>* source_implicit = nullptr,
    const cfdx::core::Field<double,cfdx::core::Location::CELL>* previous_time_temperature = nullptr,
    const std::vector<double>* conductivity_values = nullptr,
    const ScalarBoundaryFaceConditions* face_conditions = nullptr)
{
    validate_energy_controls(controls);
    if(temperature.size()!=mesh.n_cells() || temperature.dimension()!=1 ||
       source.size()!=mesh.n_cells() || source.dimension()!=1)
        throw std::invalid_argument("energy field size mismatch");

    validate_energy_implicit_source(source_implicit,mesh.n_cells());
    validate_energy_conductivity(conductivity_values,mesh.n_cells());
    if (previous_time_temperature &&
        (previous_time_temperature->size()!=mesh.n_cells() ||
         previous_time_temperature->dimension()!=1))
        throw std::invalid_argument("energy previous-time field size mismatch");

    EnergySolveResult result;
    // Previous physical time level stays fixed; T_iterate is the accepted
    // nonlinear/Picard state. For a coupled outer iteration, the caller can
    // explicitly provide the physical T^n state.
    auto T_previous_time = previous_time_temperature
        ? *previous_time_temperature : temperature;
    auto T_iterate=temperature;
    const double linear_tolerance =
        controls.linear_tolerance > 0.0 ? controls.linear_tolerance : controls.tolerance;
    const double temperature_tolerance =
        controls.temperature_tolerance > 0.0 ? controls.temperature_tolerance : controls.tolerance;
    const double energy_balance_tolerance =
        controls.energy_balance_tolerance > 0.0 ? controls.energy_balance_tolerance : controls.tolerance;
    // Start with the requested Krylov tolerance. Only refine it when the
    // independently reconstructed physical balance proves that the accepted
    // state needs greater accuracy; never relax the configured gates.
    double requested_linear_tolerance = linear_tolerance;
    for(std::size_t iter=1;iter<=controls.max_iterations;++iter) {
        auto eq=assemble_energy_equation(
            mesh,geometry,mass_flux,source,T_previous_time,controls,bcs,face_values,
            source_implicit,conductivity_values,face_conditions,&temperature);
        cfdx::core::Vector candidate(temperature.size(),0.0);
        for(std::size_t i=0;i<temperature.size();++i)
            candidate(i)=temperature(i);
        ScalarSolveControls sc;
        sc.max_iterations=2000;
        // Scalar Krylov solvers interpret this as a RELATIVE L2 residual
        // tolerance (they scale it by ||rhs|| internally). The previous
        // 0.001*linear_tolerance multiplier demanded a tolerance three orders
        // tighter than the independent backward-error gate and could make
        // the solve numerically unattainable. Use the configured tolerance
        // consistently with the post-solve relative-residual check below.
        sc.tolerance = requested_linear_tolerance;
        // solve_scalar_equation returns the fully solved linear predictor;
        // nonlinear temperature relaxation is applied exactly once below.
        sc.relaxation=1.0;
        const auto linear=solve_scalar_equation(eq,candidate,sc);
        cfdx::core::Vector accepted(candidate.size(),0.0);
        for(std::size_t i=0;i<temperature.size();++i)
            accepted(i)=T_iterate(i)+controls.relaxation*(candidate(i)-T_iterate(i));

        const double res=scalar_equation_residual_inf(eq,accepted);

        double temperature_change=0.0;
        double temperature_scale=1.0;
        for(std::size_t i=0;i<temperature.size();++i) {
            temperature_change=std::max(
                temperature_change,
                std::abs(accepted(i)-T_iterate(i)));
            temperature_scale=std::max(
                temperature_scale,
                std::abs(accepted(i)));
        }
        const double relative_temperature_change=
            temperature_change/temperature_scale;

        for(std::size_t i=0;i<temperature.size();++i) {
            temperature(i)=accepted(i);
            T_iterate(i)=accepted(i);
        }

        const double imbalance=energy_balance_relative_from_equation(eq,accepted);
        result.iterations=iter;

        // Validate the *accepted* state, not the unrelaxed predictor.
        // The backward error is ||Ax-b||_inf divided by a componentwise
        // row scale ||A_i,: x||_1 + |b_i|. This must use the same state as
        // the absolute residual; otherwise under-relaxation can report
        // convergence for a state that does not actually solve the equation.
        double linear_backward_error = 0.0;
        const auto* row = eq.matrix.row_offsets_data();
        const auto* col = eq.matrix.columns_data();
        const auto* val = eq.matrix.values_data();
        for (std::size_t i = 0; i < accepted.size(); ++i) {
            double row_residual = -eq.rhs(i);
            double row_scale = std::abs(eq.rhs(i));
            for (std::uint32_t k = row[i]; k < row[i + 1]; ++k) {
                const double term = val[k] * accepted(col[k]);
                row_residual += term;
                row_scale += std::abs(term);
            }
            linear_backward_error = std::max(
                linear_backward_error,
                std::abs(row_residual) / std::max(1.0, row_scale));
        }
        result.linear_solver_status = static_cast<int>(linear.status);
        result.linear_solver_converged =
            linear.status == cfdx::core::SolverStatus::CONVERGED;
        result.linear_residual_relative = linear.residual_relative;
        const bool linear_converged =
            result.linear_solver_converged &&
            std::isfinite(res) && std::isfinite(linear_backward_error) &&
            std::isfinite(linear.residual_relative) &&
            linear.residual_relative<=linear_tolerance &&
            linear_backward_error<=linear_tolerance;

        // A unit-relaxation solve resolves the frozen matrix, not necessarily
        // its lagged non-orthogonal correction. The independent physical gate
        // below must still pass on the returned field.
        const bool accepted_state_converged =
            controls.relaxation >= 1.0 - 10.0*std::numeric_limits<double>::epsilon() ||
            relative_temperature_change <= temperature_tolerance;
        const auto independent_energy = reconstruct_energy_balance(
            mesh, geometry, mass_flux, temperature, T_previous_time,
            source, controls, bcs, face_values,source_implicit,
            conductivity_values,face_conditions);
        EnergyIteration iteration_report;
        iteration_report.iteration = iter;
        iteration_report.residual = res;
        iteration_report.backward_error = linear_backward_error;
        iteration_report.linear_residual_relative = linear.residual_relative;
        iteration_report.linear_solver_status = static_cast<int>(linear.status);
        iteration_report.linear_solver_converged =
            linear.status == cfdx::core::SolverStatus::CONVERGED;
        iteration_report.energy_imbalance = imbalance;
        iteration_report.independent_conservation_residual = independent_energy.residual;
        iteration_report.independent_conservation_normalized = independent_energy.normalized_residual;
        iteration_report.independent_conservation_local_normalized =
            independent_energy.max_cell_residual_normalized;
        iteration_report.independent_conservation_worst_cell =
            independent_energy.worst_cell;
        iteration_report.independent_conservation_worst_cell_normalized =
            independent_energy.worst_cell_normalized;
        iteration_report.independent_nonfinite_faces = independent_energy.nonfinite_faces;
        iteration_report.independent_nonfinite_cells = independent_energy.nonfinite_cells;
        // The assembled matrix uses bounded convection (which subtracts
        // div(m_dot)*T). A small Ax-b therefore does not prove that the
        // conservative physical face flux closes if the carrier mass flux
        // has nonzero divergence. Check both global and per-cell physical
        // balances, independently of the assembled operator.
        iteration_report.independent_conservation_accepted =
            independent_energy.nonfinite_faces == 0 &&
            independent_energy.nonfinite_cells == 0 &&
            std::isfinite(independent_energy.normalized_residual) &&
            std::isfinite(independent_energy.max_cell_residual_normalized) &&
            independent_energy.normalized_residual <= energy_balance_tolerance &&
            independent_energy.max_cell_residual_normalized <= energy_balance_tolerance;
        for (std::size_t i=0; i<temperature.size(); ++i) {
            const double t=temperature(i);
            if (!std::isfinite(t)) ++iteration_report.nonfinite_temperature;
            else {
                iteration_report.minimum_temperature =
                    std::min(iteration_report.minimum_temperature,t);
                iteration_report.maximum_temperature =
                    std::max(iteration_report.maximum_temperature,t);
            }
        }
        result.history.push_back(iteration_report);
        if (mesh.n_cells() <= 64) {
            std::cerr << "THERMAL_RESIDUAL: iteration=" << iter
                      << " linear_status=" << static_cast<int>(linear.status)
                      << " residual=" << res
                      << " backward_error=" << linear_backward_error
                      << " linear_relative=" << linear.residual_relative
                      << " dT_relative=" << relative_temperature_change
                      << " energy_balance=" << imbalance
                      << " independent_global=" << independent_energy.normalized_residual
                      << " independent_local=" << independent_energy.max_cell_residual_normalized
                      << " independent_accepted=" << iteration_report.independent_conservation_accepted
                      << " accepted_state=" << accepted_state_converged
                      << '\n';
        }
        if(linear_converged &&
           accepted_state_converged &&
           std::isfinite(imbalance) &&
           imbalance<=energy_balance_tolerance &&
           iteration_report.independent_conservation_accepted) {
            result.converged=true;
            break;
        }
        // A failed predictor preserves the prior state. Retry only when an
        // accurate predictor was returned and the physical gate can still
        // improve through a new Picard state or a tighter linear solve.
        if (linear.status != cfdx::core::SolverStatus::CONVERGED)
            break;
        // The independent physical audit can pass while the accepted
        // temperature is immobile and its matrix backward error is still
        // above tolerance. Tighten Krylov in that case as well; do not
        // mistake an unchanged, insufficient predictor for convergence.
        const bool stalled_backward_error =
            temperature_change == 0.0 && std::isfinite(linear_backward_error) &&
            linear_backward_error > linear_tolerance;
        if (!iteration_report.independent_conservation_accepted || stalled_backward_error) {
            const bool moving_predictor_state =
                temperature_change > 0.0 &&
                (eq.has_deferred_nonorthogonal_diffusion ||
                 controls.relaxation < 1.0 - 10.0*std::numeric_limits<double>::epsilon());
            if (independent_energy.nonfinite_faces != 0 ||
                independent_energy.nonfinite_cells != 0 ||
                !std::isfinite(independent_energy.normalized_residual) ||
                !std::isfinite(independent_energy.max_cell_residual_normalized))
                break;
            // Keep the normal refinement floor unless Krylov has ceased to
            // move an unconserved finite state. In that case give the
            // independent physical gate one last round of linear accuracy.
            const double refinement_floor =
                (temperature_change == 0.0 ? 8.0 : 64.0) *
                std::numeric_limits<double>::epsilon();
            const bool refine =
                requested_linear_tolerance > refinement_floor &&
                (linear.residual_relative != 0.0 || linear_backward_error != 0.0);
            if (accepted_state_converged || temperature_change == 0.0) {
                if (refine) {
                    requested_linear_tolerance = std::max(
                        refinement_floor, requested_linear_tolerance * 0.1);
                } else if (!moving_predictor_state) {
                    // Exact or at the floor on an unchanged operator; do not
                    // spend the remaining budget repeating that solve.
                    break;
                }
            }
        }
        // T_previous_time remains fixed for transient physics. T_iterate is
        // updated above and is the state used for nonlinear/Picard relaxation.
    }
    return result;
}

} // namespace cfdx::physics
