#pragma once
#include "cfdx/physics/sst_coupled_pseudo_time_v30.h"

#include "cfdx/core/field/field.h"
#include "cfdx/physics/finite_volume_transport.h"
#include "cfdx/physics/turbulence.h"
#include "cfdx/physics/turbulence_models.h"
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <map>
#include <stdexcept>

namespace cfdx::physics {

using TurbulenceModel = AdvancedTurbulenceModel;

struct TurbulenceTransportControls {
    TurbulenceModel model = TurbulenceModel::LAMINAR;
    double density = 1.0;
    double molecular_viscosity = 1e-3;
    double turbulent_prandtl = 0.9;
    double k_min = 1e-12;
    double epsilon_min = 1e-12;
    double omega_min = 1e-12;
    double sigma_k = 1.0;
    double sigma_epsilon = 1.3;
    double C_mu = 0.09;
    double C1 = 1.44;
    double C2 = 1.92;
    double beta_star = 0.09;
    double beta1 = 0.075;
    double beta2 = 0.0828;
    double gamma1 = 5.0/9.0;
    double gamma2 = 0.44;
    double a1 = 0.31;
    // RNG k-epsilon constants (Yakhot et al.; OpenFOAM v13 defaults).
    double rng_C_mu = 0.0845;
    double rng_C1 = 1.42;
    double rng_C2 = 1.68;
    double rng_sigma_k = 0.71942;
    double rng_sigma_epsilon = 0.71942;
    double rng_eta0 = 4.38;
    double rng_beta = 0.012;
    // Realizable k-epsilon defaults used by OpenFOAM's realizableKE model.
    double realizable_A0 = 4.0;
    double realizable_C2 = 1.9;
    double realizable_sigma_k = 1.0;
    double realizable_sigma_epsilon = 1.2;
    // Spalart-Allmaras constants, using kinematic nu-tilde.
    double sa_cb1 = 0.1355, sa_cb2 = 0.622, sa_sigma = 2.0/3.0;
    double sa_kappa = 0.41, sa_cw2 = 0.3, sa_cw3 = 2.0, sa_cv1 = 7.1;
    double sa_ct3 = 1.2, sa_ct4 = 0.5;
    double komega_alpha = 13.0/25.0, komega_beta0 = 0.0708;
    double komega_sigma_k = 0.6, komega_sigma_w = 0.5;
    double komega_sigma_d0 = 1.0/8.0, komega_clim = 7.0/8.0;
    double sst_sigma_k1 = 0.85, sst_sigma_k2 = 1.0;
    double sst_sigma_w1 = 0.5, sst_sigma_w2 = 0.856;
    double sst_production_limiter = 10.0;
    // Wall-local production limiter: caps P_k tighter for cells with
    // wall_distance < sst_wall_limiter_distance. Default 0 disables.
    double sst_wall_production_limiter = 0.0;
    double sst_wall_limiter_distance = 0.01;
    // Opt-in Newton linearization of the omega destruction sink. It preserves
    // -rho*beta*omega^2 at the frozen state, but supplies the exact local
    // derivative -2*rho*beta*omega to the implicit scalar solve. Does NOT
    // change the turbulence model or the final nonlinear residual gate.
    bool sst_omega_newton_sink = false;
    // Opt-in block Gauss-Seidel coupling: omega is solved before k, and the
    // k equation is reassembled with the updated omega (F1/F2 remain frozen
    // for the current inner iteration, as in the existing Picard scheme).
    // Default true: Gauss-Seidel omega-first ordering matches OpenFOAM
    // kOmegaSST::correct() which solves omega before k.
    bool sst_sequential_omega_first = true;
    // Explicit wall-value policy; this is NOT a complete OpenFOAM wall function.
    // 6: original face Dirichlet approximation; 60: Menter first-cell
    // spacing estimate applied as a face Dirichlet (requires qualification).
    double sst_wall_omega_factor = 6.0;
    // Use the owner cell's effective dynamic viscosity (mu + nut) at wall
    // faces in the momentum equation, instead of molecular viscosity only.
    // Essential at y+ >> 30 where turbulent drag dominates wall shear.
    bool wall_nut_momentum = false;
    double wall_nut_momentum_relaxation = 1.0;
    // Opt-in damping for the OUTER nonlinear k/omega/F1/F2 Picard iteration.
    // One means the historical algorithm; this never changes equation gates.
    double sst_picard_damping = 1.0;
    // V41 experimental: after a confirmed two-step Picard orbit, reduce
    // the NEXT SST Picard update to 0.5. No change to FV equations, model,
    // linear tolerance, acceptance gates or default damping.
    bool sst_two_cycle_rescue_v41_experimental = false;
    // Explicit opt-in: dimensionless Picard and row-scaled equation gates for
    // k [m2/s2] and omega [1/s]. Legacy absolute gates remain the default.
    // The independent linear status, positivity and final carrier gates still
    // apply; this option is NOT a physical qualification flag.
    bool sst_scale_aware_convergence = false;
    // Experimental, opt-in: Neumaier/extended precision residual for the
    // per-cell SST local certificate. Trace always compares with FP64.
    bool sst_compensated_residual_gate = false;
    // Experimental, opt-in: backtracking that MUST reduce the fully
    // reassembled SST local equation defect; never relaxes final gates.
    bool sst_nonlinear_line_search = false;
    bool sst_anderson_m2_v20 = false; // experimental, unchanged convergence criteria
    // V21 experimental: synchronize owner omega constraint with CURRENT k
    // and refresh wall omega/nu_t/G atomically on every nonlinear candidate.
    bool sst_owner_consistent_projection_v21 = false;
    // V22 experimental: a joint SST [k,omega] matrix-free Newton candidate
    // with full FV reassembly and positivity/physical-residual globalization.
    bool sst_jfnk_v22_experimental = false;
    // V82 opt-in: frozen FV spatial k-omega 2x2 implicit predictor, whose
    // candidates are accepted only after full wall-projected SST reassembly.
    // The outer U/p/Rhie-Chow global transaction remains mandatory.
    bool sst_implicit_spatial_rescue_v82_experimental = false;
    // Refresh blending and V17 face wall operator on each physical SST iterate.
    bool sst_consistent_inner_picard_experimental = false;
    // V23: local 2x2 source-coupled RIGHT preconditioner for V22 JFNK.
    // Never changes SST equations or linear/nonlinear acceptance gates.
    bool sst_block_preconditioner_v23_experimental = false;
    // V24: two frozen spatial block Gauss-Seidel sweeps using the SAME FV
    // convection/diffusion CSR plus V23 local source coupling. Opt-in only.
    bool sst_spatial_block_preconditioner_v24_experimental = false;
    // V34: bounded, switch-aware full-FV Jacobian correction at the worst
    // k and omega cells, ONLY inside the V24 right preconditioner.
    bool sst_branch_preconditioner_v34_experimental = false;
    // V25: opt-in wall-aware diagonal J corrections and true-physical
    // logarithmic globalization; requires V24 and V22. No physics gate change.
    bool sst_log_globalization_v25_experimental = false;
    // V26: log Jv multiscale audit + balanced RMS proposal. Only the original
    // Linf physical FV gate may accept a final SST step (opt-in V25 required).
    bool sst_smooth_globalization_v26_experimental = false;
    // V27: physically projected sampled Cauchy/trust subspace on Newton,
    // Picard and the dominant FV row coordinates; retains V26 final gates.
    bool sst_subspace_trust_v27_experimental = false;
    // V28: opt-in persistent trust radius and log blends of the separately
    // certified Newton-Jacobi/Cauchy proposals. No SST gate change.
    bool sst_adaptive_trust_v28_experimental = false;
    // V29: diagonal local pseudo-time candidate. Physical SST residual unchanged.
    bool sst_pseudo_transient_v29_experimental = false;
    // V30: single adaptive pseudo-CFL for the joint JFNK direction. An external
    // state pointer permits strictly transactional use across outer iterations.
    bool sst_coupled_ptc_v30_experimental = false;
    SSTV30ContinuationState* sst_continuation_state_v30 = nullptr;
    // V29: separately gated OpenFOAM-style owner matrix manipulation.
    bool sst_weighted_wall_matrix_v29_experimental = false;
    // Maximum number of k-floor (positivity bound) activations tolerated in a
    // single SST transport before the bounded-provisional gate rejects the
    // iterate. Default 0 preserves the strict "no clipping" contract. A small
    // positive bound permits physically-correct k->0 in separated/recirculation
    // regions (OpenFOAM-style bounded k) without failing the outer SIMPLE step.
    std::size_t sst_max_k_floor_events = 0;
    std::size_t sst_max_omega_floor_events = 0;
    // OpenFOAM-style SIMPLE outer under-relaxation for k and omega. After the
    // SST transport returns a new (k, omega), the caller blends:
    //   k_new = k_old + alpha * (k_sst - k_old)
    //   omega_new = omega_old + alpha * (omega_sst - omega_old)
    // and recomputes nu_t from the relaxed fields. This is the standard
    // segregated-cavitation stabilization: it lets inner=1 (one linear solve
    // per outer SIMPLE step) converge without the SST nonlinear residual
    // exploding. Default 1.0 preserves the historical no-relaxation path.
    double sst_simple_relaxation = 1.0;
    // Opt-in (OpenFOAM/PETSc-inspired): treat the turbulence production terms
    // point-implicitly (linearized on the diagonal) instead of fully explicit
    // sources. The production P_k ~ k and P_omega ~ omega^2 are moved to the
    // diagonal via their local derivatives, which strengthens the M-matrix
    // diagonal and accelerates the segregated Picard fixed-point (the dominant
    // cost in separated/recirculation flows). Default false preserves the
    // historical explicit-production path; the final FV gates are unchanged.
    bool sst_implicit_production_experimental = false;
    // Existing scalar solve blends candidate and old state with 0.7.
    // Expose the same parameter (default preserved) for a controlled
    // 0.7 / 0.9 / 1.0 contract study; 1.0 performs no post-solve damping.
    double sst_linear_relaxation = 0.7;
    // V16 opt-in: at resolved no-slip Dirichlet walls use rho*nu for
    // k and omega boundary diffusion; never use owner-cell eddy viscosity
    // as the face viscosity. Does NOT implement an omega wall function.
    bool sst_molecular_wall_diffusion = false;
    // V19 opt-in: solve the exact frozen SST equation as an equilibrated
    // CORRECTION when the ordinary scalar solve stalls near its strict gate.
    // The candidate is retained only if the original unscaled row defect
    // contracts; no model equation, nonlinear tolerance or gate is changed.
    bool sst_equilibrated_defect_correction_v19 = false;

    // Opt-in affine-exact near-wall cross-diffusion gradients on skewed meshes,
    // selecting the dimension-aware transport-boundaries WLS variant. The
    // merged default keeps the boundary-aware certified WLS contraction;
    // this opt-in stays pending production V&V.
    // For 2-D extruded meshes with EMPTY front/back faces, set dimension=2.
    bool sst_use_wls_boundary_gradients = false;
    int sst_gradient_dimension = 3;
    double smagorinsky_Cs = 0.17, wale_Cw = 0.325, des_Cdes = 0.65;
    TurbulenceCorrectionControls corrections{};
    // N11 F1 (#480): route the Spalart-Allmaras negative nu-tilde policy
    // through the transport path. CLAMP_ZERO preserves the historical
    // behaviour exactly; REJECT is the fail-closed qualification mode.
    NegativeNuTildePolicy negative_nu_tilde_policy = NegativeNuTildePolicy::CLAMP_ZERO;
    // Opt-in adaptive linear relaxation for the segregated k/omega Picard
    // fixed-point. Relaxes when the update norm grows (divergence risk),
    // tightens when it contracts (convergence). Same physical fixed-point,
    // different path.
    bool sst_adaptive_relaxation = false;
    double sst_relaxation_min = 0.3;
    double sst_relaxation_max = 0.9;
    double sst_relaxation_reduce_factor = 0.7;
    double sst_relaxation_increase_factor = 1.05;
    // Opt-in coupled 2x2 k/omega correction using SSTBlockPreconditionerV23.
    // After each segregated Picard iteration, applies a local Newton-like
    // correction to (log k, log omega) using the block preconditioner, which
    // accounts for the strong local coupling between k and omega production
    // terms. Accelerates convergence on stiff/wall-resolved meshes without
    // changing the physical fixed-point.
    bool sst_coupled_2x2_komega = false;
    double sst_coupled_2x2_damping = 0.1;
    // Pseudo-time stepping for k/omega transport. Adds an artificial mass term
    // (k - k_prev)/dt to the k equation and (omega - omega_prev)/dt to the
    // omega equation, acting as implicit under-relaxation that damps the
    // stiff k<->omega source coupling on wall-resolved meshes. Smaller dt =
    // stronger damping (safer but slower); larger dt = weaker damping.
    // Set to 0.0 to disable. Typical values: 1e-3 to 1e-1 (non-dimensional).
    double sst_pseudo_transient_dt = 0.0;
    // Relaxed transport tolerance for k/omega. Instead of converging to 1e-8
    // at every outer iteration (too strict while U/p are still far from their
    // fixed point), use this looser tolerance during the outer loop and only
    // tighten at the final certification step. Default 1e-4.
    double sst_transport_tolerance_relaxed = 1e-4;
    // When true, transport runs with sst_transport_tolerance_relaxed and does
    // not require full convergence at every outer iteration. Full convergence
    // is deferred to the certification step when the carrier is approaching.
    bool sst_pseudo_transient_experimental = false;
    // OpenFOAM-style SIMPLE outer under-relaxation for k-epsilon. After the
    // k-epsilon transport returns new (k, epsilon), the caller blends:
    //   k_new = k_old + alpha * (k_solved - k_old)
    //   epsilon_new = epsilon_old + alpha * (epsilon_solved - epsilon_old)
    // and recomputes nu_t from the relaxed fields. Default 1.0 preserves the
    // historical no-relaxation path.
    double ke_simple_relaxation = 1.0;
    // Production limiter for k-epsilon: caps nu_t to C_limit * k / S in
    // high-shear zones to prevent excessive turbulence production and
    // premature reattachment in separated flows (analogous to SST's
    // 10*beta* production limiter). Default 0.0 disables the limiter.
    double ke_nu_t_limit_factor = 0.0;
    // Convection scheme for k-epsilon transport. UPWIND (first-order) is the
    // historical default but causes excessive numerical diffusion in separated
    // shear layers, leading to premature reattachment on cases like BFS.
    // SECOND_ORDER_UPWIND or TVD_VANLEER reduce numerical diffusion and improve
    // reattachment-length prediction. Default UPWIND preserves existing behaviour.
    ConvectionScheme ke_convection_scheme = ConvectionScheme::UPWIND;
    // OpenFOAM-style under-relaxation of the eddy viscosity nu_t. After the
    // SST transport computes a new nu_t from (k, omega), the caller blends:
    //   nu_t_new = URF * nu_t_computed + (1 - URF) * nu_t_old
    // This directly damps the k/omega -> nu_t -> momentum -> U -> strain ->
    // k/omega feedback loop, which is the dominant instability on
    // wall-resolved meshes. Default 0.4 follows RANS best practice (nu_t is
    // under-relaxed more aggressively than k/omega). Set to 1.0 to disable.
    double sst_nu_t_relaxation = 0.4;
    // Picard sweeps at fixed F1/F2 before recomputing SST blending.
    std::size_t sst_frozen_blending_sweeps = 200;
};

struct TurbulenceBoundDiagnostics {
    std::size_t first_floor_activations = 0;
    std::size_t second_floor_activations = 0;
    std::size_t first_nonfinite = 0;
    std::size_t second_nonfinite = 0;
    double first_total_correction = 0.0;
    double second_total_correction = 0.0;
    double first_max_correction = 0.0;
    double second_max_correction = 0.0;

    std::size_t nonfinite_values() const noexcept {
        return first_nonfinite + second_nonfinite;
    }
};

// Preserve non-finite values so invalid states remain visible to acceptance.
inline TurbulenceBoundDiagnostics enforce_turbulence_bounds(
    cfdx::core::Field<double,cfdx::core::Location::CELL>& k,
    cfdx::core::Field<double,cfdx::core::Location::CELL>& second,
    const TurbulenceTransportControls& c)
{
    if (k.size()!=second.size())
        throw std::invalid_argument("turbulence field size mismatch");
    TurbulenceBoundDiagnostics out;
    const double second_floor =
        (c.model==TurbulenceModel::SST || c.model==TurbulenceModel::KOMEGA)
            ? c.omega_min
            : (c.model==TurbulenceModel::SPALART_ALLMARAS ? 0.0 : c.epsilon_min);
    for (std::size_t i=0;i<k.size();++i) {
        const double ki = k(i);
        if (!std::isfinite(ki)) {
            ++out.first_nonfinite;
        } else if (ki < c.k_min) {
            const double correction = c.k_min - ki;
            k(i) = c.k_min;
            ++out.first_floor_activations;
            out.first_total_correction += correction;
            out.first_max_correction = std::max(out.first_max_correction, correction);
        }
        const double si = second(i);
        if (!std::isfinite(si)) {
            ++out.second_nonfinite;
        } else if (si < second_floor) {
            const double correction = second_floor - si;
            second(i) = second_floor;
            ++out.second_floor_activations;
            out.second_total_correction += correction;
            out.second_max_correction = std::max(out.second_max_correction, correction);
        }
    }
    return out;
}

inline double turbulence_nu_t(
    double k, double second, double strain, double wall_distance,
    const TurbulenceTransportControls& c, double cell_volume = -1.0, double F2 = 1.0,
    double rotation = 0.0, double third_invariant = 0.0, double ddes_r = 0.0,
    double iddes_stress_blend = 1.0, double wale_S2 = -1.0, double wale_Sd2 = -1.0,
    TurbulenceBoundDiagnostics* bound_report = nullptr)
{
    // N11 F2 (#480): the read-level floors below were historically silent;
    // they now report through the P1 TurbulenceBoundDiagnostics contract
    // (same channel as enforce_turbulence_bounds) when the caller provides
    // a report sink. Reporting never changes the clamped values.
    if(bound_report) {
        if(!std::isfinite(k))
            ++bound_report->first_nonfinite;
        else if(k<c.k_min) {
            ++bound_report->first_floor_activations;
            const double correction=c.k_min-k;
            bound_report->first_total_correction+=correction;
            bound_report->first_max_correction=std::max(
                bound_report->first_max_correction,correction);
        }
    }
    k=std::max(k,c.k_min);
    const bool omega_based =
        c.model==TurbulenceModel::SST || c.model==TurbulenceModel::KOMEGA;
    if(c.model!=TurbulenceModel::SPALART_ALLMARAS) {
        if(bound_report) {
            const double second_floor=omega_based ? c.omega_min : c.epsilon_min;
            if(!std::isfinite(second))
                ++bound_report->second_nonfinite;
            else if(second<second_floor) {
                ++bound_report->second_floor_activations;
                const double correction=second_floor-second;
                bound_report->second_total_correction+=correction;
                bound_report->second_max_correction=std::max(
                    bound_report->second_max_correction,correction);
            }
        }
        second=std::max(second, omega_based ? c.omega_min : c.epsilon_min);
    }
    switch(c.model) {
    case TurbulenceModel::LAMINAR: return 0.0;
    case TurbulenceModel::KEPSILON: return c.C_mu*k*k/second;
    case TurbulenceModel::RNG_KEPSILON: return c.rng_C_mu*k*k/second;
    case TurbulenceModel::REALIZABLE_KEPSILON: {
        const RealizableKEpsilonInvariants invariants{
            std::max(strain, 0.0), std::max(rotation, 0.0), third_invariant};
        const double cmu = realizable_kepsilon_cmu_from_invariants(
            invariants, k, second, c.realizable_A0);
        return cmu*k*k/second;
    }
    case TurbulenceModel::KOMEGA: {
        return k/second;
    }
    case TurbulenceModel::SPALART_ALLMARAS: {
        if(c.negative_nu_tilde_policy==NegativeNuTildePolicy::REJECT) {
            if(!std::isfinite(second))
                throw std::invalid_argument("Spalart-Allmaras invalid inputs");
            if(second<0.0)
                throw std::domain_error("Spalart-Allmaras negative nu_tilde");
        }
        const double nt=std::max(second,0.0);
        if(!(c.molecular_viscosity>0.0))
            throw std::invalid_argument("SA eddy viscosity requires molecular viscosity");
        const double chi3=std::pow(nt/c.molecular_viscosity,3.0);
        return nt*chi3/(chi3+std::pow(c.sa_cv1,3.0));
    }
    case TurbulenceModel::SST: {
        if (!std::isfinite(F2) || F2 < 0.0 || F2 > 1.0 ||
            !std::isfinite(strain) || strain < 0.0 || !std::isfinite(k) ||
            !std::isfinite(second) || !std::isfinite(c.a1) || c.a1 <= 0.0)
            throw std::invalid_argument("SST invalid strain, state or F2 blending factor");
        const double nu_t = c.a1*k/std::max(c.a1*second,strain*F2);
        if (!std::isfinite(nu_t) || nu_t < 0.0)
            throw std::domain_error("SST non-finite eddy viscosity");
        return nu_t;
    }
    case TurbulenceModel::SMAGORINSKY:
        if(!(cell_volume>0.0) || !std::isfinite(cell_volume))
            throw std::invalid_argument("Smagorinsky requires positive cell volume");
        return smagorinsky_eddy_viscosity(std::cbrt(cell_volume),strain,c.smagorinsky_Cs);
    case TurbulenceModel::WALE:
        if(!(cell_volume>0.0) || !std::isfinite(cell_volume))
            throw std::invalid_argument("WALE requires positive cell volume");
        if(!(wale_S2>=0.0) || !(wale_Sd2>=0.0))
            throw std::invalid_argument("WALE requires tensor invariants S2 and Sd2");
        return wale_eddy_viscosity({wale_S2,wale_Sd2,std::cbrt(cell_volume)},c.wale_Cw);
    case TurbulenceModel::DES:
    case TurbulenceModel::DDES:
    case TurbulenceModel::IDDES: {
        if(!(cell_volume>0.0) || !std::isfinite(cell_volume) || !(wall_distance>0.0))
            throw std::invalid_argument("DES family requires positive cell volume and wall distance");
        const double delta=std::cbrt(cell_volume);
        if(c.model==TurbulenceModel::DES)
            return des_hybrid_eddy_viscosity(wall_distance,delta,strain,c.smagorinsky_Cs,c.des_Cdes);
        if(c.model==TurbulenceModel::DDES)
            return ddes_hybrid_eddy_viscosity(wall_distance,delta,strain,ddes_r,c.smagorinsky_Cs,c.des_Cdes);
        return iddes_hybrid_eddy_viscosity(wall_distance,delta,strain,ddes_r,iddes_stress_blend,
                                    c.smagorinsky_Cs,c.des_Cdes);
    }
    case TurbulenceModel::DYNAMIC_KEQN:
        if(!(cell_volume>0.0) || !std::isfinite(cell_volume))
            throw std::invalid_argument("dynamic LES requires positive cell volume");
        return dynamic_one_equation_eddy_viscosity(second,std::cbrt(cell_volume),0.1);
    }
    throw std::invalid_argument("unknown turbulence model");
}

// N11 F2 (#480): reporting overload. Historical five-argument call sites are
// untouched, while qualification paths gain direct access to the read-level
// floor report without repeating the default transport arguments.
inline double turbulence_nu_t(
    double k, double second, double strain, double wall_distance,
    const TurbulenceTransportControls& c,
    TurbulenceBoundDiagnostics* bound_report)
{
    return turbulence_nu_t(k, second, strain, wall_distance, c,
                           -1.0, 1.0, 0.0, 0.0, 0.0, 1.0, -1.0, -1.0,
                           bound_report);
}

inline void validate_turbulence_controls(const TurbulenceTransportControls& c)
{
    if (c.sst_frozen_blending_sweeps == 0 || c.sst_frozen_blending_sweeps > 200)
        throw std::invalid_argument("SST frozen blending sweeps must be in [1, 200]");
    if (c.sst_gradient_dimension != 2 && c.sst_gradient_dimension != 3)
        throw std::invalid_argument("SST gradient dimension must be 2 or 3");
    if(!std::isfinite(c.density) || !std::isfinite(c.molecular_viscosity) ||
       !std::isfinite(c.turbulent_prandtl) || !std::isfinite(c.k_min) ||
       !std::isfinite(c.epsilon_min) || !std::isfinite(c.omega_min) ||
       c.density<=0.0 || c.molecular_viscosity<0.0 ||
       c.turbulent_prandtl<=0.0 || !std::isfinite(c.sst_picard_damping) ||
       !std::isfinite(c.sst_wall_omega_factor) ||
       !std::isfinite(c.sst_linear_relaxation) ||
       !(c.sst_linear_relaxation > 0.0 && c.sst_linear_relaxation <= 1.0) ||
       !std::isfinite(c.sst_simple_relaxation) ||
       !(c.sst_simple_relaxation > 0.0 && c.sst_simple_relaxation <= 1.0) ||
       !std::isfinite(c.ke_simple_relaxation) ||
       !(c.ke_simple_relaxation > 0.0 && c.ke_simple_relaxation <= 1.0) ||
       !std::isfinite(c.sst_nu_t_relaxation) ||
       !(c.sst_nu_t_relaxation > 0.0 && c.sst_nu_t_relaxation <= 1.0) ||
       !std::isfinite(c.sst_coupled_2x2_damping) ||
       !(c.sst_coupled_2x2_damping > 0.0 && c.sst_coupled_2x2_damping <= 1.0) ||
       !std::isfinite(c.sst_transport_tolerance_relaxed) ||
       !(c.sst_transport_tolerance_relaxed > 0.0 && c.sst_transport_tolerance_relaxed <= 1e-2) ||
       (c.sst_pseudo_transient_dt < 0.0) ||
       !std::isfinite(c.ke_nu_t_limit_factor) ||
       !(c.ke_nu_t_limit_factor >= 0.0 && c.ke_nu_t_limit_factor <= 10.0) ||
       (c.sst_wall_omega_factor != 6.0 && c.sst_wall_omega_factor != 60.0) ||
       !(c.sst_picard_damping>0.0 && c.sst_picard_damping<=1.0) ||
       (c.sst_nonlinear_line_search && c.sst_picard_damping != 1.0) ||
       (c.sst_two_cycle_rescue_v41_experimental &&
        (c.sst_nonlinear_line_search || c.sst_anderson_m2_v20 ||
         c.sst_jfnk_v22_experimental || c.sst_coupled_ptc_v30_experimental ||
         c.sst_pseudo_transient_v29_experimental)) ||
       (c.sst_anderson_m2_v20 && (c.sst_picard_damping != 1.0 || c.sst_nonlinear_line_search)) ||
       (c.sst_consistent_inner_picard_experimental &&
        (c.model != TurbulenceModel::SST || !c.sst_scale_aware_convergence ||
         !c.sst_sequential_omega_first || c.sst_coupled_2x2_komega ||
         c.sst_owner_consistent_projection_v21 || c.sst_weighted_wall_matrix_v29_experimental)) ||
       (c.sst_implicit_spatial_rescue_v82_experimental &&
        (c.sst_jfnk_v22_experimental || c.sst_anderson_m2_v20 ||
         c.sst_nonlinear_line_search || c.sst_picard_damping != 1.0 ||
         c.sst_two_cycle_rescue_v41_experimental)) ||
       (c.sst_block_preconditioner_v23_experimental &&
        !c.sst_jfnk_v22_experimental) ||
       (c.sst_spatial_block_preconditioner_v24_experimental &&
        !c.sst_jfnk_v22_experimental) ||
       (c.sst_branch_preconditioner_v34_experimental &&
        (!c.sst_spatial_block_preconditioner_v24_experimental ||
         !c.sst_jfnk_v22_experimental)) ||
       (c.sst_adaptive_trust_v28_experimental &&
        !c.sst_subspace_trust_v27_experimental) ||
       (c.sst_pseudo_transient_v29_experimental &&
        !c.sst_jfnk_v22_experimental) ||
       (c.sst_coupled_ptc_v30_experimental &&
        !c.sst_jfnk_v22_experimental) ||
       (c.sst_weighted_wall_matrix_v29_experimental &&
        !c.sst_owner_consistent_projection_v21) ||
       (c.sst_subspace_trust_v27_experimental &&
        !c.sst_smooth_globalization_v26_experimental) ||
       (c.sst_smooth_globalization_v26_experimental &&
        !c.sst_log_globalization_v25_experimental) ||
       (c.sst_log_globalization_v25_experimental &&
        (!c.sst_spatial_block_preconditioner_v24_experimental ||
         !c.sst_jfnk_v22_experimental)) ||
       (c.sst_jfnk_v22_experimental &&
           (c.sst_anderson_m2_v20 || c.sst_nonlinear_line_search ||
            c.sst_picard_damping != 1.0)) ||
         c.k_min<=0.0 ||
         c.epsilon_min<=0.0 || c.omega_min<=0.0)
         throw std::invalid_argument("invalid turbulence controls");
     if (c.sst_adaptive_relaxation &&
         (!std::isfinite(c.sst_relaxation_min) ||
          !std::isfinite(c.sst_relaxation_max) ||
          !std::isfinite(c.sst_relaxation_reduce_factor) ||
          !std::isfinite(c.sst_relaxation_increase_factor) ||
          !(c.sst_relaxation_min > 0.0 && c.sst_relaxation_min < 1.0) ||
          !(c.sst_relaxation_max > c.sst_relaxation_min && c.sst_relaxation_max <= 1.0) ||
          !(c.sst_relaxation_reduce_factor > 0.0 && c.sst_relaxation_reduce_factor < 1.0) ||
          !(c.sst_relaxation_increase_factor > 1.0)))
         throw std::invalid_argument("invalid turbulence controls");
     const double values[] = {c.C_mu,c.C1,c.C2,c.beta_star,c.beta1,c.beta2,
        c.gamma1,c.gamma2,c.a1,c.rng_C_mu,c.rng_C1,c.rng_C2,c.rng_sigma_k,
        c.rng_sigma_epsilon,c.rng_eta0,c.rng_beta,c.realizable_A0,
        c.realizable_C2,c.realizable_sigma_k,c.realizable_sigma_epsilon,
        c.sa_cb1,c.sa_cb2,c.sa_sigma,
        c.sa_kappa,c.sa_cw2,c.sa_cw3,c.sa_cv1,c.sa_ct3,c.sa_ct4,
        c.komega_alpha,c.komega_beta0,c.komega_sigma_k,c.komega_sigma_w,
        c.komega_sigma_d0,c.komega_clim,c.sst_sigma_k1,c.sst_sigma_k2,c.sst_sigma_w1,c.sst_sigma_w2,
        c.sst_production_limiter,c.sst_wall_production_limiter,
        c.sst_wall_limiter_distance,c.smagorinsky_Cs,c.wale_Cw,c.des_Cdes};
    for (double v : values)
        if (!std::isfinite(v)) throw std::invalid_argument("non-finite turbulence coefficient");
    if(c.C_mu<=0.0 || c.C1<0.0 || c.C2<0.0 || c.beta_star<=0.0 ||
       c.beta1<=0.0 || c.beta2<=0.0 || c.gamma1<=0.0 || c.gamma2<=0.0 || c.a1<=0.0 ||
       c.sigma_k<=0.0 || c.sigma_epsilon<=0.0 || c.rng_C_mu<=0.0 || c.rng_C1<=0.0 ||
       c.rng_C2<=0.0 || c.rng_sigma_k<=0.0 || c.rng_sigma_epsilon<=0.0 ||
       c.rng_eta0<=0.0 || c.rng_beta<=0.0 || c.realizable_A0<=0.0 ||
       c.realizable_C2<=0.0 || c.realizable_sigma_k<=0.0 ||
       c.realizable_sigma_epsilon<=0.0 || c.sa_cb1<=0.0 || c.sa_cb2<0.0 ||
       c.sa_sigma<=0.0 || c.sa_kappa<=0.0 || c.sa_cw2<0.0 || c.sa_cw3<=0.0 ||
       c.sa_cv1<=0.0 || c.sa_ct3<0.0 || c.sa_ct4<0.0 || c.komega_alpha<=0.0 ||
       c.komega_beta0<=0.0 || c.komega_sigma_k<=0.0 || c.komega_sigma_w<=0.0 ||
       c.komega_sigma_d0<0.0 || c.komega_clim<0.0 || c.sst_sigma_k1<=0.0 ||
       c.sst_sigma_k2<=0.0 || c.sst_sigma_w1<=0.0 || c.sst_sigma_w2<=0.0 ||
       c.sst_production_limiter<=0.0 || c.sst_wall_production_limiter<0.0 ||
       c.sst_wall_limiter_distance<=0.0 || c.smagorinsky_Cs<0.0 || c.des_Cdes<=0.0)
        throw std::invalid_argument("invalid turbulence coefficients");
    validate_turbulence_correction_controls(c.corrections);
}

} // namespace cfdx::physics
