#pragma once
#include "cfdx/core/linalg/sa_options.h"

#include "cfdx/core/linalg/amg_setup_footprint.h"
#include "cfdx/core/linalg/preconditioner.h"

#include <cstddef>
#include <memory>
#include <string>
#include <vector>

namespace cfdx::core {

enum class AMGMemoryPolicy {
    Low,
    Balanced,
    Fast
};

enum class NativeAMGMethod {
    BoomerStyle,
    SmoothedAggregation
};

// Shared dependency-free AMG lifecycle for CFDX's Boomer-style and smoothed-
// aggregation recipes. Neither method wraps or copies a third-party runtime.
class NativeAMGPreconditioner : public Preconditioner {
public:
    // require_smoother_certificate keeps the SPD/CG fail-closed Jacobi
    // stability certificate (positive diagonals + normalized Gershgorin
    // bound). The general nonsymmetric GMRES-preconditioner path passes
    // false: structural setup checks stay fail-closed there, but an
    // uncertifiable smoother damping falls back to the configured value
    // instead of rejecting the hierarchy.
    explicit NativeAMGPreconditioner(NativeAMGMethod method,
                                     bool constant_null_space = false,
                                     bool require_smoother_certificate = true,
                                     bool algebraic_line_smoother = false,
                                     double prolongator_filter = 0.0,
                                     bool directional_semicoarsening = false,
        bool energy_minimizing = false);
    ~NativeAMGPreconditioner() override;

    NativeAMGPreconditioner(const NativeAMGPreconditioner&) = delete;
    NativeAMGPreconditioner& operator=(const NativeAMGPreconditioner&) = delete;
    NativeAMGPreconditioner(NativeAMGPreconditioner&&) noexcept;
    NativeAMGPreconditioner& operator=(NativeAMGPreconditioner&&) noexcept;

    void configure(AMGMemoryPolicy policy);
    void configure_sa(SAOptions options);
    // Native SA only. Values in [0,1); the last is reused on subsequent levels.
    // Empty restores the historical threshold. Explicit profiles require a
    // fresh setup after value changes as strength depends on coefficients.
    void configure_aggregation_strength_profile(std::vector<double> thresholds);
    // True when the tested dense terminal matrix had unsafe pivots and the
    // preceding level was kept for the existing sparse terminal smoother.
    bool terminal_pivot_backoff() const noexcept;
    // Opt-in HYPRE-style cap for direct C/F interpolation (0 means legacy).
    // Changing the cap invalidates the current hierarchy; call setup() again.
    void configure_cf_interpolation_limit(std::size_t max_entries);
    std::size_t cf_interpolation_limit() const noexcept;
    // Nonsymmetric FGMRES-only stability control; 1.0 preserves legacy AMG.
    // Stop coarsening once a proposed level reduces unknowns too slowly.
    // Changing this setup option invalidates the previous hierarchy.
    void configure_max_coarsening_fraction(double fraction);
    // FGMRES-only safety policy for pinned, nonsymmetric Fp matrices.
    // An unstable V-cycle falls back to a bounded damped-Jacobi action; the
    // Krylov true residual is still evaluated on the original matrix.
    // 0 disables this experimental path. Never enable for CG.
    void configure_bounded_nonsymmetric_action(double max_image_ratio);
    std::size_t bounded_action_fallbacks() const noexcept;
    bool setup(const SparseMatrix& matrix) override;
    bool update_values(const SparseMatrix& matrix) override;
    bool apply(const Vector& residual, Vector& correction) const override;
    const char* name() const override;

    bool is_ready() const noexcept;
    bool requires_setup() const noexcept override { return !is_ready(); }
    NativeAMGMethod method() const noexcept;
    bool uses_constant_null_space() const noexcept;
    AMGMemoryPolicy memory_policy() const noexcept;
    std::size_t coarse_size() const noexcept;
    std::vector<std::size_t> hierarchy_level_sizes() const;
    std::vector<std::size_t> hierarchy_level_nnz() const;
    double operator_complexity() const;
    double grid_complexity() const;
    std::size_t first_prolongation_nnz() const;
    std::size_t finest_line_coverage() const;
    std::size_t finest_directional_pairs() const;
    double finest_line_coupling_share() const;
    std::size_t line_factor_fallback_levels() const;
    std::size_t numeric_line_fallbacks() const;
    std::size_t finest_longest_line() const;
    double prolongation_row_sum_min() const;
    double prolongation_row_sum_max() const;
    std::size_t hierarchy_builds() const noexcept;
    std::size_t numeric_updates() const noexcept;

    // Status of the most recent lifecycle operation. Every configure(),
    // setup(), update_values() and apply() stores its failure reason here
    // and clears the message on success: the string is empty after
    // construction and after the latest operation succeeded. apply() is
    // const yet still mutates this state through the pimpl, so last_error()
    // reflects apply() outcomes as well. The message is not synchronized;
    // concurrent use of a single instance is the caller's responsibility.
    const std::string& last_error() const noexcept;

private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
};

class NativeBoomerAMGPreconditioner final : public NativeAMGPreconditioner {
public:
    explicit NativeBoomerAMGPreconditioner(
        bool constant_null_space = false,
        bool require_smoother_certificate = true)
        : NativeAMGPreconditioner(
              NativeAMGMethod::BoomerStyle, constant_null_space,
              require_smoother_certificate) {}
};

// Dependency-free smoothed-aggregation AMG following the transferable setup
// concepts of PETSc GAMG. This is not PETSc and does not copy PETSc source.
class NativeSmoothedAggregationAMGPreconditioner final
    : public NativeAMGPreconditioner {
public:
    explicit NativeSmoothedAggregationAMGPreconditioner(
        bool constant_null_space = false,
        bool require_smoother_certificate = true)
        : NativeAMGPreconditioner(
              NativeAMGMethod::SmoothedAggregation, constant_null_space,
              require_smoother_certificate) {}
};

// HYPRE/PETSc-inspired algorithms reimplemented in CFDX. These are NOT
// upstream HYPRE_BoomerAMG or PETSc_PCGAMG and require no external install.
class NativeAnisotropicBoomerAMGPreconditioner final : public NativeAMGPreconditioner {
public:
    explicit NativeAnisotropicBoomerAMGPreconditioner(bool constant_null_space = false)
        : NativeAMGPreconditioner(NativeAMGMethod::BoomerStyle,
                                  constant_null_space, false, true) {}
};

class NativeAnisotropicSmoothedAggregationAMGPreconditioner final
    : public NativeAMGPreconditioner {
public:
    explicit NativeAnisotropicSmoothedAggregationAMGPreconditioner(
        bool constant_null_space = false)
        : NativeAMGPreconditioner(NativeAMGMethod::SmoothedAggregation,
                                  constant_null_space, false, true, 0.05) {}
};

// Explicit opt-in for directional weak-edge semi-coarsening combined with
// multiplicative forward/backward line-Gauss-Seidel. Use with FGMRES only.
class NativeDirectionalSemiCoarseningAMGPreconditioner final
    : public NativeAMGPreconditioner {
public:
    explicit NativeDirectionalSemiCoarseningAMGPreconditioner(
        bool constant_null_space = false)
        : NativeAMGPreconditioner(NativeAMGMethod::SmoothedAggregation,
            constant_null_space, false, true, 0.02, true) {}
};

// Experimental long-distance, row-sum-constrained energy interpolation.
// FGMRES only until all coarse-level symmetry/positivity gates are certified.
class NativeEnergyMinimizingAMGPreconditioner final : public NativeAMGPreconditioner {
public:
    explicit NativeEnergyMinimizingAMGPreconditioner(bool constant_null_space = false)
        : NativeAMGPreconditioner(NativeAMGMethod::SmoothedAggregation,
            constant_null_space, false, false, 0.0, false, true) {}
};

} // namespace cfdx::core

namespace cfdx::core::linalg {
using AMGMemoryPolicy = cfdx::core::AMGMemoryPolicy;
using AMGSetupFootprint = cfdx::core::AMGSetupFootprint;
using HypreAMG [[deprecated("Use NativeBoomerAMGPreconditioner; this is not HYPRE")]] =
    cfdx::core::NativeBoomerAMGPreconditioner;
}
