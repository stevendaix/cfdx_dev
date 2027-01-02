cmake_minimum_required(VERSION 3.16)

project(CFDX
    VERSION 0.7
    LANGUAGES CXX C
    DESCRIPTION "CFDX - High-Performance General-Purpose CFD Framework"
)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

# ---------------------------------------------------------------------------
# Build options
# ---------------------------------------------------------------------------
option(CFDX_BUILD_TESTS "Build CFDX tests" ON)
option(CFDX_BUILD_PYTHON "Build CFDX Python bindings" OFF)
option(CFDX_ENABLE_GPU "Enable CUDA backend (requires full CUDA toolkit)" OFF)
option(CFDX_ENABLE_MPI "Enable MPI support" ON)
option(CFDX_USE_HDF5_SERIAL "Use locally-built HDF5 serial" ON)
option(CFDX_ENABLE_PARALLEL_HDF5 "Enable MPI-enabled HDF5 distributed checkpoints" OFF)
option(CFDX_BUILD_RUNTIME_TESTS "Build execution/GPU-OOC foundation tests" ON)
option(CFDX_ENABLE_LONG_VALIDATION "Register full long-running validation campaigns" OFF)
option(CFDX_ENABLE_EXPERIMENTAL_RAYLEIGH_10000 "Register unqualified Ra=10000 numerical campaign" OFF)

if(CFDX_ENABLE_GPU)
    enable_language(CUDA)
    set(CMAKE_CUDA_STANDARD 14)
    set(CMAKE_CUDA_STANDARD_REQUIRED ON)
endif()

find_package(Python3 COMPONENTS Interpreter QUIET)

# ---------------------------------------------------------------------------
# Sanitizer build type
# ---------------------------------------------------------------------------
set(CMAKE_CXX_FLAGS_DEBUG "${CMAKE_CXX_FLAGS_DEBUG} -g -O0")
set(CMAKE_CXX_FLAGS_RELEASE "${CMAKE_CXX_FLAGS_RELEASE} -O2 -DNDEBUG")

# Sanitizer build type (DebugSanitizers)
if(CMAKE_BUILD_TYPE STREQUAL "DebugSanitizers")
    set(CMAKE_CXX_FLAGS_DEBUGSANITIZERS "-g -O1 -fsanitize=address,undefined -fno-omit-frame-pointer")
    set(CMAKE_C_FLAGS_DEBUGSANITIZERS "-g -O1 -fsanitize=address,undefined -fno-omit-frame-pointer")
    set(CMAKE_EXE_LINKER_FLAGS_DEBUGSANITIZERS "-fsanitize=address,undefined")
    set(CMAKE_SHARED_LINKER_FLAGS_DEBUGSANITIZERS "-fsanitize=address,undefined")
    set(CMAKE_MODULE_LINKER_FLAGS_DEBUGSANITIZERS "-fsanitize=address,undefined")
endif()

# ---------------------------------------------------------------------------
# Compiler flags
# ---------------------------------------------------------------------------
if(CMAKE_CXX_COMPILER_ID STREQUAL "GNU" OR CMAKE_CXX_COMPILER_ID STREQUAL "Clang")
    add_compile_options(-Wall -Wextra -Wpedantic -Wconversion -Wsign-conversion)
    if(NOT CMAKE_BUILD_TYPE STREQUAL "Debug" AND NOT CMAKE_BUILD_TYPE STREQUAL "DebugSanitizers")
        add_compile_options(-O2 -DNDEBUG)
    endif()
endif()

# ---------------------------------------------------------------------------
# HDF5 detection (before any target uses it)
# ---------------------------------------------------------------------------
if(CFDX_USE_HDF5_SERIAL)
    set(CFDX_HDF5_DIR "${CMAKE_CURRENT_SOURCE_DIR}/third_party/hdf5")
endif()

find_package(HDF5 QUIET)
if(HDF5_FOUND)
    set(CFDX_HAS_HDF5 ON)
    message(STATUS "Using system HDF5 ${HDF5_VERSION}")
    if(CFDX_ENABLE_PARALLEL_HDF5 AND NOT HDF5_IS_PARALLEL)
        message(FATAL_ERROR "CFDX_ENABLE_PARALLEL_HDF5=ON but detected HDF5 is not parallel-enabled")
    endif()
    # System HDF5 provides HDF5_INCLUDE_DIRS / HDF5_C_LIBRARIES /
    # HDF5_HL_LIBRARIES via find_package; nothing to fill in here.
elseif(EXISTS "${CFDX_HDF5_DIR}/include/H5public.h")
    set(CFDX_HAS_HDF5 ON)
    message(STATUS "Using locally-built HDF5 (static) at ${CFDX_HDF5_DIR}")
    set(HDF5_INCLUDE_DIRS "${CFDX_HDF5_DIR}/include")
    set(HDF5_C_LIBRARIES "${CFDX_HDF5_DIR}/lib/libhdf5.a")
    set(HDF5_HL_LIBRARIES "${CFDX_HDF5_DIR}/lib/libhdf5_hl.a")
else()
    set(CFDX_HAS_HDF5 OFF)
    message(WARNING "HDF5 not found. HDF5-dependent features disabled.")
endif()

if(CFDX_ENABLE_PARALLEL_HDF5 AND NOT HDF5_FOUND)
    message(FATAL_ERROR "CFDX_ENABLE_PARALLEL_HDF5=ON requires a parallel HDF5 installation")
endif()

# ---------------------------------------------------------------------------
# CFDX core library - Sources organized by module
# ---------------------------------------------------------------------------

# Mesh module
set(CFDX_MESH_SOURCES
    src/cfdx/core/mesh/point.cpp
    src/cfdx/core/mesh/face.cpp
    src/cfdx/core/mesh/ownership.cpp
    src/cfdx/core/mesh/cell.cpp
    src/cfdx/core/mesh/mesh.cpp
    src/cfdx/core/mesh/boundary.cpp
)

# Importers module
set(CFDX_LINALG_SOURCES
    src/cfdx/core/linalg/hypre_amg.cpp
)

# Memory sources
set(CFDX_MEMORY_SOURCES
    src/cfdx/core/memory/memory_planner.cpp
    src/cfdx/runtime/gpu/gpu_kernels.cpp
)

# Geometry module
set(CFDX_GEOMETRY_SOURCES
    src/cfdx/core/geometry/face_geometry.cpp
    src/cfdx/core/geometry/cell_geometry.cpp
    src/cfdx/core/geometry/mesh_quality.cpp
    src/cfdx/core/geometry/mesh_validator.cpp
)

# Field module
set(CFDX_FIELD_SOURCES
    src/cfdx/core/field/field.cpp
    src/cfdx/core/field/storage.cpp
)

# IO module
set(CFDX_IO_SOURCES
    src/cfdx/io/vtu/vtu_writer.cpp
    src/cfdx/io/openfoam/openfoam_importer.cpp
    src/cfdx/io/gmsh/gmsh_importer.cpp
    src/cfdx/io/mesh/mesh_importer.cpp
    src/cfdx/io/cfdx_io/gap_analysis.cpp
    src/cfdx/io/cfdx_io/mapping_rules.cpp
)
if(CFDX_HAS_HDF5)
    list(APPEND CFDX_IO_SOURCES
        src/cfdx/io/hdf5/hdf5_writer.cpp
        src/cfdx/io/hdf5/hdf5_reader.cpp
    )
    list(APPEND CFDX_IO_SOURCES
        src/cfdx/io/hdf5/case_hdf5_io.cpp
    )
else()
    list(APPEND CFDX_IO_SOURCES src/cfdx/io/hdf5/hdf5_unavailable.cpp)
endif()

# Physics sources
set(CFDX_PHYSICS_SOURCES
    src/cfdx/physics/equation_of_state.h
    src/cfdx/physics/multi_component.h
    src/cfdx/physics/source_term_linearization.h
    src/cfdx/physics/transport_models.h
    src/cfdx/physics/temporal.h
    src/cfdx/physics/low_storage_time_integration.h
    src/cfdx/physics/adaptive_cfl.h
    src/cfdx/physics/timestep_control.h
    src/cfdx/physics/dual_time_physical_lifecycle.h
    src/cfdx/physics/dual_time_navier_stokes.h
    src/cfdx/physics/advanced_convergence.h
    src/cfdx/physics/continuation.h
    src/cfdx/physics/forces.h
    src/cfdx/physics/local_time_stepping.h
    src/cfdx/physics/low_mach.h
    src/cfdx/physics/compressible_flux.h
    src/cfdx/physics/radiation_models.h
    src/cfdx/physics/radiation_s2s.h
    src/cfdx/physics/boussinesq.h
    src/cfdx/physics/spalart_allmaras.h
    src/cfdx/physics/wall_distance.h
    src/cfdx/physics/wall_distance_turbulence.h
    src/cfdx/physics/radiation_streaming.h
    src/cfdx/thermodynamics/thermo_state.h
    src/cfdx/thermodynamics/thermo_cache.h
)

# Thermodynamics sources (P2 reorganization)
set(CFDX_THERMODYNAMICS_SOURCES
    src/cfdx/thermodynamics/equation_of_state.h
)

# Chemistry sources (P2 reorganization)
set(CFDX_CHEMISTRY_SOURCES
    src/cfdx/chemistry/source_terms.h
)

# Transport sources (P2 reorganizization)
set(CFDX_TRANSPORT_SOURCES
    src/cfdx/transport/viscosity/viscosity.h
    src/cfdx/transport/conductivity/conductivity.h
    src/cfdx/transport/diffusivity/diffusivity.h
)

set(CFDX_CORE_SOURCES
    src/cfdx/application/simulation_controller.cpp
    ${CFDX_MESH_SOURCES}
    ${CFDX_GEOMETRY_SOURCES}
    ${CFDX_FIELD_SOURCES}
    ${CFDX_IO_SOURCES}
    ${CFDX_PHYSICS_SOURCES}
    ${CFDX_THERMODYNAMICS_SOURCES}
    ${CFDX_CHEMISTRY_SOURCES}
    ${CFDX_TRANSPORT_SOURCES}
    ${CFDX_LINALG_SOURCES}
    ${CFDX_MEMORY_SOURCES}
)

# Headers (for IDE visibility, not compiled)
set(CFDX_CORE_HEADERS
    src/cfdx/core/mesh/point.h
    src/cfdx/core/mesh/face.h
    src/cfdx/core/mesh/ownership.h
    src/cfdx/core/mesh/cell.h
    src/cfdx/core/mesh/boundary.h
    src/cfdx/core/mesh/mesh.h
    src/cfdx/core/geometry/face_geometry.h
    src/cfdx/core/geometry/cell_geometry.h
    src/cfdx/core/geometry/mesh_quality.h
    src/cfdx/core/geometry/mesh_validator.h
    src/cfdx/core/field/field.h
    src/cfdx/core/field/storage.h
    src/cfdx/core/boundary/boundary_field.h
    src/cfdx/core/boundary/boundary.h
    src/cfdx/core/boundary/boundary_role.h
    src/cfdx/core/boundary/boundary_condition.h
    src/cfdx/core/boundary/boundary_constraint.h
    src/cfdx/core/boundary/boundary_validator.h
    src/cfdx/core/boundary/mathematical_condition.h
    src/cfdx/core/boundary/value_provider.h
    src/cfdx/core/boundary/legacy_patch_field_adapter.h
    src/cfdx/core/boundary/flow_boundary_conditions.h
    src/cfdx/core/numerics/interpolation.h
    src/cfdx/core/numerics/gradient.h
    src/cfdx/core/numerics/gradient_stencil.h
    src/cfdx/core/numerics/divergence.h
    src/cfdx/core/numerics/laplacian.h
    src/cfdx/core/numerics/flux.h
    src/cfdx/core/numerics/integrate.h
    src/cfdx/core/numerics/source_term.h
    src/cfdx/core/numerics/temporal.h
    src/cfdx/core/numerics/convection.h
    src/cfdx/core/numerics/backend_equivalence.h
    src/cfdx/physics/incompressible.h
    src/cfdx/physics/pressure_velocity.h
    src/cfdx/physics/pressure_velocity_algorithms.h
    src/cfdx/physics/turbulence.h
    src/cfdx/physics/thermal.h
    src/cfdx/physics/thermophysical_models.h
    src/cfdx/physics/turbulence_models.h
    src/cfdx/physics/radiation.h
    src/cfdx/physics/m1_m4_models.h
    src/cfdx/physics/solver_control.h
    src/cfdx/physics/finite_volume_transport.h
    src/cfdx/physics/boundary_constraint_fvm.h
    src/cfdx/physics/steady_incompressible_solver.h
    src/cfdx/physics/dual_time_driver.h
    src/cfdx/physics/dual_time_adaptive.h
    src/cfdx/physics/dual_time_field_driver.h
    src/cfdx/physics/dual_time_field_integrator.h
    src/cfdx/physics/dual_time_navier_stokes.h
    src/cfdx/physics/turbulence_transport.h
    src/cfdx/physics/turbulence_solver.h
    src/cfdx/physics/sst_solver.h
    src/cfdx/physics/energy_solver.h
    src/cfdx/physics/thermal_zones.h
    src/cfdx/physics/production_energy_stage.h
    src/cfdx/physics/cht_solver.h
    src/cfdx/physics/radiation_solver.h
    src/cfdx/physics/radiation_s2s.h
    src/cfdx/physics/equation_of_state.h
    src/cfdx/physics/transport_models.h
    src/cfdx/physics/multi_component.h
    src/cfdx/core/linalg/sparse_matrix.h
    src/cfdx/core/linalg/vector.h
    src/cfdx/core/linalg/linear_system.h
    src/cfdx/core/linalg/cg_solver.h
    src/cfdx/core/linalg/bicgstab_solver.h
    src/cfdx/core/linalg/gmres_solver.h
    src/cfdx/core/linalg/linear_operator.h
    src/cfdx/core/linalg/solver_workspace.h
    src/cfdx/core/linalg/linear_solver_context.h
    src/cfdx/core/linalg/linear_solver_models.h
    src/cfdx/core/linalg/linear_solver_dispatch.h
    src/cfdx/core/linalg/null_space.h
    src/cfdx/core/linalg/projected_gmres.h
    src/cfdx/core/linalg/matrix_free_fv_operator.h
    src/cfdx/core/linalg/amg_setup_footprint.h
    src/cfdx/core/linalg/amg_preconditioner.h
    src/cfdx/core/linalg/algebraic_line_preconditioner.h
    src/cfdx/core/linalg/hypre_amg.h
    src/cfdx/core/linalg/coupled_amg_schur.h
    src/cfdx/core/linalg/native_fieldsplit.h
    src/cfdx/core/linalg/mixed_precision.h
    src/cfdx/core/linalg/chebyshev_smoother.h
    src/cfdx/core/linalg/fv_operator.h
    src/cfdx/core/linalg/krylov_controls.h
    src/cfdx/core/linalg/communication_avoiding.h
    src/cfdx/core/parallel/distributed_execution.h
    src/cfdx/core/parallel/distributed_poisson.h
    src/cfdx/runtime/gpu/cuda_poisson.h
    src/cfdx/core/memory/reuse_pool.h
    src/cfdx/core/memory/field_lifetime.h
    src/cfdx/core/linalg/mpi_overlap.h
    src/cfdx/core/linalg/block_schur.h
    src/cfdx/core/mesh/solver_mesh.h
    src/cfdx/core/mesh/sfc_ordering.h
    src/cfdx/core/parallel/restart_mapping.h
    src/cfdx/thermodynamics/equation_of_state.h
    src/cfdx/chemistry/source_terms.h
    src/cfdx/transport/viscosity/viscosity.h
    src/cfdx/transport/conductivity/conductivity.h
    src/cfdx/transport/diffusivity/diffusivity.h
    src/cfdx/io/hdf5/hdf5_writer.h
    src/cfdx/io/hdf5/hdf5_reader.h
    src/cfdx/io/hdf5/case_hdf5_io.h
    src/cfdx/io/hdf5/mini_json.h
    src/cfdx/io/vtu/vtu_writer.h
)

# Compile only the very large production entry translation unit at -O0
# when explicitly requested for bounded diagnostic campaigns. This is a
# compile-time convenience, not a qualification/performance build; normal
# Release retains the original optimization flags unchanged.
option(CFDX_DIAGNOSTIC_FAST_PRODUCTION_COMPILE
    "Compile production main at -O0 for non-performance diagnostic runs" OFF)
add_executable(cfdx_production_solver apps/production_solver/main.cpp)
target_link_libraries(cfdx_production_solver PRIVATE cfdx_core)
if(CFDX_DIAGNOSTIC_FAST_PRODUCTION_COMPILE AND
   CMAKE_CXX_COMPILER_ID MATCHES "^(GNU|Clang)$")
    target_compile_options(cfdx_production_solver PRIVATE -O0 -g0)
    message(STATUS "Diagnostic-only: production main compiled with -O0 (NOT performance-certified)")
endif()

add_executable(cfdx_thermal_solver apps/thermal_solver/main.cpp)
target_link_libraries(cfdx_thermal_solver PRIVATE cfdx_core)

add_executable(cfdx_convert
    apps/cfdx_convert/main.cpp
    apps/cfdx_convert/PythonBridge.cpp
)
target_link_libraries(cfdx_convert PRIVATE cfdx_core)
if(CFDX_HAS_HDF5)
    target_include_directories(cfdx_convert PRIVATE ${HDF5_INCLUDE_DIRS})
    target_link_libraries(cfdx_convert PRIVATE ${HDF5_C_LIBRARIES} ${HDF5_HL_LIBRARIES} z)
    target_compile_definitions(cfdx_convert PRIVATE CFDX_HAS_HDF5=1)
else()
    target_compile_definitions(cfdx_convert PRIVATE CFDX_HAS_HDF5=0)
endif()

add_executable(cfdx_wall_distance_complex_benchmark apps/verification/wall_distance_complex_benchmark.cpp)
target_link_libraries(cfdx_wall_distance_complex_benchmark PRIVATE cfdx_core)

add_executable(cfdx_naca0012_wall_distance_comparison
    apps/verification/naca0012_wall_distance_comparison.cpp)
target_link_libraries(cfdx_naca0012_wall_distance_comparison PRIVATE cfdx_core)

add_executable(cfdx_wall_distance_controlled_benchmark apps/verification/wall_distance_controlled_benchmark.cpp)
target_link_libraries(cfdx_wall_distance_controlled_benchmark PRIVATE cfdx_core)

add_executable(cfdx_wall_distance_poisson_manufactured apps/verification/wall_distance_poisson_manufactured.cpp)
target_link_libraries(cfdx_wall_distance_poisson_manufactured PRIVATE cfdx_core)

add_executable(cfdx_wall_distance_poisson_decomposition apps/verification/wall_distance_poisson_decomposition.cpp)
target_link_libraries(cfdx_wall_distance_poisson_decomposition PRIVATE cfdx_core)
if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    target_compile_options(cfdx_wall_distance_poisson_manufactured PRIVATE
        -Werror=multichar -Werror=unused-parameter)
endif()

add_library(cfdx_core STATIC ${CFDX_CORE_SOURCES})
target_include_directories(cfdx_core PUBLIC
    ${CMAKE_CURRENT_SOURCE_DIR}/src
)
target_compile_definitions(cfdx_core PRIVATE CFDX_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}")
if(Python3_Interpreter_FOUND)
    target_compile_definitions(cfdx_core PRIVATE CFDX_PYTHON_EXECUTABLE="${Python3_EXECUTABLE}")
endif()

if(CFDX_HAS_HDF5)
    target_include_directories(cfdx_core PUBLIC ${HDF5_INCLUDE_DIRS})
    target_link_libraries(cfdx_core PUBLIC ${HDF5_C_LIBRARIES} ${HDF5_HL_LIBRARIES} z)
    target_compile_definitions(cfdx_core PUBLIC CFDX_HAS_HDF5=1)
else()
    target_compile_definitions(cfdx_core PUBLIC CFDX_HAS_HDF5=0)
endif()

if(CFDX_ENABLE_GPU)
    target_sources(cfdx_core PRIVATE
        src/cfdx/runtime/gpu/cuda_kernels.cu
        src/cfdx/runtime/gpu/cuda_poisson.cu
    )
    target_compile_definitions(cfdx_core PUBLIC CFDX_ENABLE_GPU=1)
endif()

if(CFDX_ENABLE_MPI)
    find_package(MPI QUIET)
    if(MPI_FOUND)
        target_link_libraries(cfdx_core PUBLIC MPI::MPI_CXX)
        target_compile_definitions(cfdx_core PUBLIC CFDX_HAS_MPI=1)
    else()
        message(WARNING
            "CFDX_ENABLE_MPI=ON but MPI was not found. "
            "MPI support disabled (CFDX_HAS_MPI=0).")
        target_compile_definitions(cfdx_core PUBLIC CFDX_HAS_MPI=0)
    endif()
else()
    target_compile_definitions(cfdx_core PUBLIC CFDX_HAS_MPI=0)
endif()

if(CFDX_ENABLE_PARALLEL_HDF5)
    target_compile_definitions(cfdx_core PUBLIC CFDX_ENABLE_PARALLEL_HDF5=1)
endif()

# ---------------------------------------------------------------------------
# Tests
# ---------------------------------------------------------------------------
# V38 dense true-Schur audit is optional. It requires SciPy, and must never
# silently become a CI dependency on the ordinary production build.
option(CFDX_ENABLE_PCD_V38_DENSE_AUDIT_TESTS
    "Register the bounded-size SciPy PCD Schur forensic audit" OFF)

if(CFDX_BUILD_TESTS)
    enable_testing()

    # Helper function for tests
    macro(add_cfdx_test test_name source_file)
        add_executable(${test_name} ${source_file})
        target_link_libraries(${test_name} PRIVATE cfdx_core)
        target_include_directories(${test_name} PRIVATE ${CMAKE_SOURCE_DIR}/tests)
        add_test(NAME ${test_name} COMMAND ${test_name})
    endmacro()

    # Opt-in per-cell nonlinear residual diagnosis: same-cell persistence,
    # bounded streaming and stable cell IDs. Does not modify solver gates.
    add_cfdx_test(test_cell_convergence_tracker tests/unit/test_cell_convergence_tracker.cpp)
    set_tests_properties(test_cell_convergence_tracker PROPERTIES
        LABELS "unit;diagnostics;mesh;convergence" TIMEOUT 20)

    add_cfdx_test(test_cell_field_map_writer tests/unit/test_cell_field_map_writer.cpp)
    set_tests_properties(test_cell_field_map_writer PROPERTIES
        LABELS "unit;diagnostics;mesh;convergence" TIMEOUT 20)

    # Focused thermal audit regressions, extracted from PR #1096 without its
    # unrelated changes or truncated build configuration.
    add_cfdx_test(test_audit_cht_time tests/audit/test_audit_cht_time.cpp)
    add_cfdx_test(test_audit_energy_boundary_metric tests/audit/test_audit_energy_boundary_metric.cpp)
    set_tests_properties(test_audit_cht_time test_audit_energy_boundary_metric
        PROPERTIES LABELS "audit;regression;thermal" TIMEOUT 60)

    # Recovered standalone regressions: these sources previously had no CTest
    # target, so API drift in them was invisible to normal builds.
    add_cfdx_test(test_temporal tests/numerical/test_temporal.cpp)
    add_cfdx_test(test_discretization_verification tests/validation/test_discretization_verification.cpp)
    add_cfdx_test(test_matrix_diagnostics tests/unit/test_matrix_diagnostics.cpp)
    add_cfdx_test(test_application_layer tests/unit/test_application_layer.cpp)
    add_cfdx_test(test_memory_budget tests/unit/test_memory_budget.cpp)
    add_cfdx_test(test_memory_planner tests/unit/test_memory_planner.cpp)
    set_tests_properties(test_temporal test_discretization_verification PROPERTIES
        LABELS "numerical;verification;recovered")
    set_tests_properties(test_matrix_diagnostics test_application_layer
        test_memory_budget test_memory_planner PROPERTIES LABELS "unit;recovered")

    if(CFDX_ENABLE_MPI AND MPI_FOUND)
        set(CFDX_RECOVERED_MPIEXEC_NUMPROCS_FLAG "${MPIEXEC_NUMPROCS_FLAG}")
        if(CFDX_RECOVERED_MPIEXEC_NUMPROCS_FLAG STREQUAL "")
            set(CFDX_RECOVERED_MPIEXEC_NUMPROCS_FLAG "-n")
        endif()
        add_executable(test_mpi_deterministic_fused tests/unit/test_mpi_deterministic_fused.cpp)
        target_link_libraries(test_mpi_deterministic_fused PRIVATE cfdx_core MPI::MPI_CXX)
        add_test(NAME test_mpi_deterministic_fused
            COMMAND ${MPIEXEC_EXECUTABLE} ${CFDX_RECOVERED_MPIEXEC_NUMPROCS_FLAG} 2
                ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test_mpi_deterministic_fused> ${MPIEXEC_POSTFLAGS})
        set_tests_properties(test_mpi_deterministic_fused PROPERTIES
            LABELS "unit;mpi;recovered" PROCESSORS 2)

        if(CMAKE_BUILD_TYPE STREQUAL "DebugSanitizers")
            # Keep a standalone MPI startup/finalization control. Comparing its
            # LeakSanitizer result with the reduction test separates MPI runtime
            # allocations from leaks triggered by the reduction collectives.
            add_executable(test_mpi_runtime_control
                tests/unit/test_mpi_runtime_control.cpp)
            target_link_libraries(test_mpi_runtime_control PRIVATE cfdx_core MPI::MPI_CXX)
            add_test(NAME test_mpi_runtime_control
                COMMAND ${MPIEXEC_EXECUTABLE} ${CFDX_RECOVERED_MPIEXEC_NUMPROCS_FLAG} 2
                    ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test_mpi_runtime_control>
                    ${MPIEXEC_POSTFLAGS})
            set_tests_properties(test_mpi_runtime_control PROPERTIES
                LABELS "unit;mpi;recovered" PROCESSORS 2)

            # Preserve the CI leak-detection settings while requesting the
            # slower unwinder for third-party MPI stack diagnostics.
            set_tests_properties(
                test_mpi_deterministic_fused
                test_mpi_runtime_control
                PROPERTIES
                    ENVIRONMENT
                        "LSAN_OPTIONS=suppressions=${CMAKE_SOURCE_DIR}/tests/sanitizers/lsan_mpi.supp;ASAN_OPTIONS=detect_leaks=1:halt_on_error=1:fast_unwind_on_malloc=0")
        endif()

        # This source calls MPI-IO entry points directly and requires two ranks.
        # Do not substitute a serial HDF5 build or a one-rank smoke test.
        if(CFDX_ENABLE_PARALLEL_HDF5 AND HDF5_FOUND AND HDF5_IS_PARALLEL)
            add_executable(test_parallel_hdf5 tests/unit/test_parallel_hdf5.cpp)
            target_link_libraries(test_parallel_hdf5 PRIVATE cfdx_core MPI::MPI_CXX)
            target_include_directories(test_parallel_hdf5 PRIVATE ${CMAKE_SOURCE_DIR}/tests)
            add_test(NAME test_parallel_hdf5
                COMMAND ${MPIEXEC_EXECUTABLE} ${CFDX_RECOVERED_MPIEXEC_NUMPROCS_FLAG} 2
                    ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test_parallel_hdf5> ${MPIEXEC_POSTFLAGS})
            set_tests_properties(test_parallel_hdf5 PROPERTIES
                LABELS "unit;mpi;hdf5;recovered" PROCESSORS 2)
        endif()
    endif()

    # N8 physical/production qualification reuses the existing validation
    # executables and records a machine-readable campaign report. It is
    # intentionally a separate CTest entry so the individual physical or
    # algebraic tests remain independently visible in CI.
    if(Python3_Interpreter_FOUND)
        add_test(NAME test_n8_physical_qualification
                 COMMAND ${Python3_EXECUTABLE}
                         ${CMAKE_SOURCE_DIR}/scripts/n8_physical_qualification.py
                         --build-dir ${CMAKE_BINARY_DIR})
        set_tests_properties(test_n8_physical_qualification PROPERTIES
            LABELS "n8;qualification;validation;sanitizer-slow"
            RUN_SERIAL TRUE)
    endif()

    # N11 conservation/boundedness qualification reuses the existing
    # executable evidence and writes a machine-readable campaign report.
    # It is intentionally separate from the individual tests so their
    # independent evidence remains visible in CI.
    if(Python3_Interpreter_FOUND)
        add_test(NAME test_n11_conservation_boundedness
                 COMMAND ${Python3_EXECUTABLE}
                         ${CMAKE_SOURCE_DIR}/scripts/n11_conservation_boundedness.py
                         --build-dir ${CMAKE_BINARY_DIR})
        set_tests_properties(test_n11_conservation_boundedness PROPERTIES
            LABELS "n11;qualification;validation;long"
            RUN_SERIAL TRUE)

        add_test(NAME test_n11_campaign_integrity
                 COMMAND ${Python3_EXECUTABLE}
                         ${CMAKE_SOURCE_DIR}/tests/python/test_n11_campaign_integrity.py)
        set_tests_properties(test_n11_campaign_integrity PROPERTIES
            LABELS "n11;unit;validation")
    endif()

    # Audit counterexamples: active checks in Release as well as Debug.
    # test_audit_numerics is deliberately not registered yet: its Krylov/QUICK/WLS
    # sections exercise the G01-G09 fixes carried by PR #1092; register it when
    # that work lands (file already present in tests/audit/).
    add_cfdx_test(test_audit_flux_contract tests/audit/test_audit_flux_contract.cpp)
    # H05: the boundary energy diagnostic must use the same normal-distance
    # metric as the assembler; shear {0,1,3} x face-value override must keep
    # matrix balance and independent diagnostic within 1e-12 of each other.
    # test_audit_cht_contract is deliberately not registered yet: its
    # fail-closed interface-contract rejections depend on the CHT conductance
    # coherence work carried by PR #1095; register it when that work lands.
    # F12/F13: evaluate_momentum_terms / evaluate_energy_terms must return
    # homogeneous per-unit-volume terms (m/s^2, K/s); the rescaling checks
    # catch an integrated flux-sum convection term (scales s^2, not 1/s).
    add_cfdx_test(test_audit_helper_terms tests/audit/test_audit_helper_terms.cpp)
    set_tests_properties(test_audit_flux_contract PROPERTIES
        LABELS "audit;regression" TIMEOUT 60)
    set_tests_properties(test_audit_helper_terms PROPERTIES
        LABELS "audit;regression" TIMEOUT 60)

    # Unit tests - Core
    add_cfdx_test(test_point tests/unit/test_point.cpp)
    add_cfdx_test(test_face tests/unit/test_face.cpp)
    add_cfdx_test(test_ownership tests/unit/test_ownership.cpp)
    add_cfdx_test(test_cell tests/unit/test_cell.cpp)
    add_cfdx_test(test_boundary tests/unit/test_boundary.cpp)
    add_cfdx_test(test_mesh tests/unit/test_mesh.cpp)
    add_cfdx_test(test_field tests/unit/test_field.cpp)
    add_cfdx_test(test_field_storage tests/unit/test_field_storage.cpp)
    add_cfdx_test(test_field_wall_hardening tests/unit/test_field_wall_hardening.cpp)
    add_cfdx_test(test_boundary_field tests/unit/test_boundary_field.cpp)
    add_cfdx_test(test_boundary_contract tests/unit/test_boundary_contract.cpp)
    add_cfdx_test(test_production_boundary_contract tests/unit/test_production_boundary_contract.cpp)
    set_tests_properties(test_production_boundary_contract PROPERTIES LABELS "boundary;regression;production" TIMEOUT 20)
    add_cfdx_test(test_boundary_fvm_constraints tests/unit/test_boundary_fvm_constraints.cpp)
    add_cfdx_test(test_boundary_validator tests/unit/test_boundary_validator.cpp)
    add_cfdx_test(test_interpolation tests/unit/test_interpolation.cpp)
    add_cfdx_test(test_gradient tests/unit/test_gradient.cpp)
    add_executable(test_energy_lsq_gram tests/unit/test_energy_lsq_gram.cpp)
    target_compile_features(test_energy_lsq_gram PRIVATE cxx_std_17)
    add_test(NAME test_energy_lsq_gram COMMAND test_energy_lsq_gram)
    set_tests_properties(test_energy_lsq_gram PROPERTIES
        LABELS "lean;energy;gram;research;fail_closed" TIMEOUT 20)

    add_executable(test_energy_lsq_production_bridge
        tests/unit/test_energy_lsq_production_bridge.cpp)
    target_include_directories(test_energy_lsq_production_bridge PRIVATE
        ${CMAKE_SOURCE_DIR}/src)
    target_compile_features(test_energy_lsq_production_bridge PRIVATE cxx_std_17)
    add_test(NAME test_energy_lsq_production_bridge
        COMMAND test_energy_lsq_production_bridge)
    set_tests_properties(test_energy_lsq_production_bridge PROPERTIES
        LABELS "lean;energy;lsq;production-bridge;fail_closed" TIMEOUT 20)
    add_executable(test_energy_lsq_stencil_sensitivity
        tests/unit/test_energy_lsq_stencil_sensitivity.cpp)
    target_include_directories(test_energy_lsq_stencil_sensitivity PRIVATE
        ${CMAKE_SOURCE_DIR}/src)
    target_compile_features(test_energy_lsq_stencil_sensitivity PRIVATE cxx_std_17)
    add_test(NAME test_energy_lsq_stencil_sensitivity
        COMMAND test_energy_lsq_stencil_sensitivity)
    set_tests_properties(test_energy_lsq_stencil_sensitivity PROPERTIES
        LABELS "lean;energy;lsq;stencil;research;fail_closed" TIMEOUT 20)
    add_cfdx_test(test_scalar_transport_gradient_skew tests/unit/test_scalar_transport_gradient_skew.cpp)
    add_cfdx_test(test_pressure_velocity_system tests/unit/test_pressure_velocity_system.cpp)
    add_cfdx_test(test_oriented_numerics tests/unit/test_oriented_numerics.cpp)
    add_cfdx_test(test_divergence tests/unit/test_divergence.cpp)
    add_cfdx_test(test_flux tests/unit/test_flux.cpp)
    add_cfdx_test(test_spatial_scheme_contract tests/unit/test_spatial_scheme_contract.cpp)
    add_cfdx_test(test_conservation_boundedness tests/unit/test_conservation_boundedness.cpp)
    add_cfdx_test(test_transport_conservation tests/unit/test_transport_conservation.cpp)
    add_cfdx_test(test_conservation_assembly tests/unit/test_conservation_assembly.cpp)
    add_cfdx_test(test_integrate tests/unit/test_integrate.cpp)
    add_cfdx_test(test_forces tests/unit/test_forces.cpp)
    add_cfdx_test(test_force_finite_contract tests/unit/test_force_finite_contract.cpp)
    set_tests_properties(test_force_finite_contract PROPERTIES
        LABELS "validation;forces;regression")
    add_cfdx_test(test_probe_csv tests/unit/test_probe_csv.cpp)

    # Unit tests - Linear Algebra
    add_cfdx_test(test_sparse_matrix tests/unit/test_sparse_matrix.cpp)
    add_cfdx_test(test_vector tests/unit/test_vector.cpp)
    add_cfdx_test(test_linear_system tests/unit/test_linear_system.cpp)
    add_cfdx_test(test_cg_solver tests/unit/test_cg_solver.cpp)
    add_cfdx_test(test_amg_dispatch_certificate tests/unit/test_amg_dispatch_certificate.cpp)
    add_cfdx_test(test_v24_anisotropic_line_amg tests/unit/test_v24_anisotropic_line_amg.cpp)
    add_cfdx_test(test_anisotropic_line_integrity tests/unit/test_anisotropic_line_integrity.cpp)
    add_cfdx_test(test_directional_semicoarsening tests/unit/test_directional_semicoarsening.cpp)
    add_cfdx_test(test_mgr_transactional tests/unit/test_mgr_transactional.cpp)
    set_tests_properties(test_mgr_transactional PROPERTIES LABELS "linalg;coupled;regression" TIMEOUT 120)
    add_cfdx_test(test_braess_sarazin tests/unit/test_braess_sarazin.cpp)
    set_tests_properties(test_braess_sarazin PROPERTIES LABELS "linalg;coupled;qualification" TIMEOUT 120)
    add_cfdx_test(test_vanka_pressure_patch tests/unit/test_vanka_pressure_patch.cpp)
    set_tests_properties(test_vanka_pressure_patch PROPERTIES LABELS "linalg;coupled;qualification" TIMEOUT 120)
    add_executable(cfdx_benchmark_energy_vanka EXCLUDE_FROM_ALL
        tools/benchmarks/benchmark_energy_vanka.cpp)
    target_link_libraries(cfdx_benchmark_energy_vanka PRIVATE cfdx_core)
    add_executable(cfdx_benchmark_gmres_arnoldi EXCLUDE_FROM_ALL
        tools/benchmarks/benchmark_gmres_arnoldi.cpp)
    target_link_libraries(cfdx_benchmark_gmres_arnoldi PRIVATE cfdx_core)
    add_executable(cfdx_anisotropy_report EXCLUDE_FROM_ALL
        tools/diagnostics/cfdx_anisotropy_report.cpp)
    target_link_libraries(cfdx_anisotropy_report PRIVATE cfdx_core)
    add_executable(cfdx_linear_replay EXCLUDE_FROM_ALL
        tools/diagnostics/cfdx_linear_replay.cpp)
    target_link_libraries(cfdx_linear_replay PRIVATE cfdx_core)
    add_executable(cfdx_compensated_pressure_replay EXCLUDE_FROM_ALL
        tools/diagnostics/cfdx_compensated_pressure_replay.cpp)
    target_link_libraries(cfdx_compensated_pressure_replay PRIVATE cfdx_core)
    add_cfdx_test(test_linear_system_capture tests/unit/test_linear_system_capture.cpp)
    set_tests_properties(test_linear_system_capture PROPERTIES
        LABELS "linalg;diagnostic;replay;regression" TIMEOUT 60)
    add_cfdx_test(test_anisotropy_energy tests/unit/test_anisotropy_energy.cpp)
    set_tests_properties(test_anisotropy_energy PROPERTIES LABELS "linalg;anisotropy;qualification" TIMEOUT 120)
    set_tests_properties(test_directional_semicoarsening PROPERTIES LABELS "linalg;anisotropy;regression" TIMEOUT 120)
    set_tests_properties(test_anisotropic_line_integrity PROPERTIES LABELS "linalg;anisotropy;regression" TIMEOUT 60)
    add_cfdx_test(test_v26_pressure_refinement tests/unit/test_v26_pressure_refinement.cpp)
    # Explicit opt-in: the Line-AMG benchmark is not a CI pass/fail oracle.
    add_executable(cfdx_benchmark_directional_semicoarsening EXCLUDE_FROM_ALL
        tools/benchmarks/benchmark_directional_semicoarsening.cpp)
    target_link_libraries(cfdx_benchmark_directional_semicoarsening PRIVATE cfdx_core)
    add_executable(cfdx_benchmark_anisotropic_line_apply EXCLUDE_FROM_ALL
        tools/benchmarks/benchmark_anisotropic_line_apply.cpp)
    target_link_libraries(cfdx_benchmark_anisotropic_line_apply PRIVATE cfdx_core)
    add_executable(cfdx_benchmark_galerkin_workspace
        tools/benchmarks/benchmark_galerkin_workspace.cpp)
    target_link_libraries(cfdx_benchmark_galerkin_workspace PRIVATE cfdx_core)
    add_test(NAME test_galerkin_numeric_workspace_smoke
        COMMAND cfdx_benchmark_galerkin_workspace 16 3)
    set_tests_properties(test_galerkin_numeric_workspace_smoke PROPERTIES
        LABELS "amg;linalg;benchmark;regression" TIMEOUT 15)
    add_cfdx_test(test_galerkin_csr_symbolic_numeric tests/unit/test_galerkin_csr_symbolic_numeric.cpp)
    set_tests_properties(test_galerkin_csr_symbolic_numeric PROPERTIES
        LABELS "amg;linalg;anisotropy;regression" TIMEOUT 30)
    if(Python3_EXECUTABLE)
        add_test(NAME test_naca_amg_csr_benchmark_fail_closed
            COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/tests/python/test_naca_amg_csr_benchmark_fail_closed.py)
        set_tests_properties(test_naca_amg_csr_benchmark_fail_closed PROPERTIES
            LABELS "amg;qualification;regression" TIMEOUT 15)
        add_test(NAME test_amg_cap_sweep_fail_closed
            COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/tests/python/test_amg_cap_sweep_fail_closed.py)
        set_tests_properties(test_amg_cap_sweep_fail_closed PROPERTIES
            LABELS "amg;anisotropy;qualification;regression" TIMEOUT 15)
        add_test(NAME test_naca_v5_benchmark_gates
            COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/tests/python/test_naca_v5_benchmark_gates.py)
        set_tests_properties(test_naca_v5_benchmark_gates PROPERTIES
            LABELS "amg;anisotropy;qualification;regression" TIMEOUT 15)
    endif()
    add_cfdx_test(test_null_space tests/unit/test_null_space.cpp)
    add_cfdx_test(test_n8_pinned_pressure_gauge tests/unit/test_n8_pinned_pressure_gauge.cpp)
    add_cfdx_test(test_bicgstab_solver tests/unit/test_bicgstab_solver.cpp)
    add_cfdx_test(test_gmres_solver tests/unit/test_gmres_solver.cpp)
    add_cfdx_test(test_fgmres_solver tests/unit/test_fgmres_solver.cpp)
    add_cfdx_test(test_gmres_reliable_replay tests/unit/test_gmres_reliable_replay.cpp)
    add_cfdx_test(test_compensated_pressure_balance tests/unit/test_compensated_pressure_balance.cpp)
    add_cfdx_test(test_pressure_compensated_refinement tests/unit/test_pressure_compensated_refinement.cpp)
    add_cfdx_test(test_pressure_conservative_face_operator tests/unit/test_pressure_conservative_face_operator.cpp)
    add_cfdx_test(test_pressure_rhie_chow_compensated tests/unit/test_pressure_rhie_chow_compensated.cpp)
    set_tests_properties(test_pressure_rhie_chow_compensated PROPERTIES
        LABELS "pressure;rhie_chow;precision;regression" TIMEOUT 20)
    add_cfdx_test(test_pressure_roundoff_leakage tests/unit/test_pressure_roundoff_leakage.cpp)
    add_cfdx_test(test_pressure_compensated_assembly tests/unit/test_pressure_compensated_assembly.cpp)
    set_tests_properties(test_pressure_compensated_assembly PROPERTIES LABELS "pressure;production;precision;regression" TIMEOUT 20)
    add_cfdx_test(test_krylov_preconditioning tests/unit/test_krylov_preconditioning.cpp)
    add_cfdx_test(test_krylov_diagnostics tests/unit/test_krylov_diagnostics.cpp)
    add_cfdx_test(test_stationary_solvers tests/unit/test_stationary_solvers.cpp)
    add_cfdx_test(test_performance_foundations tests/unit/test_performance_foundations.cpp)
    add_cfdx_test(test_performance_runtime tests/unit/test_performance_runtime.cpp)
    add_cfdx_test(test_phase6_memory_benchmark tests/benchmark/benchmark_phase6_memory.cpp)
    add_cfdx_test(test_amg_chebyshev tests/unit/test_amg_chebyshev.cpp)
    add_cfdx_test(test_naca_relaxation_controls tests/unit/test_naca_relaxation_controls.cpp)
    add_cfdx_test(test_naca_coupled_selection tests/unit/test_naca_coupled_selection.cpp)
    set_tests_properties(test_naca_coupled_selection PROPERTIES LABELS "naca;coupled;regression" TIMEOUT 20)
    add_cfdx_test(test_picard_physical_globalization tests/unit/test_picard_physical_globalization.cpp)
    add_cfdx_test(test_tvd_deferred_defect_memory tests/unit/test_tvd_deferred_defect_memory.cpp)
    add_cfdx_test(test_tvd_memory_solver_integration tests/validation/test_tvd_memory_solver_integration.cpp)
    if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
        target_compile_options(test_tvd_memory_solver_integration PRIVATE -O0)
    endif()
    add_cfdx_test(test_tvd_secant_implicit tests/unit/test_tvd_secant_implicit.cpp)
    add_cfdx_test(test_nonlinear_multisecant tests/unit/test_nonlinear_multisecant.cpp)
    add_cfdx_test(test_multisecant_picard_fallback tests/unit/test_multisecant_picard_fallback.cpp)
    set_tests_properties(test_multisecant_picard_fallback PROPERTIES LABELS "momentum;anderson;transactional;regression" TIMEOUT 30)
    add_cfdx_test(test_coupled_linear_retry_v37 tests/unit/test_coupled_linear_retry_v37.cpp)
    set_tests_properties(test_coupled_linear_retry_v37 PROPERTIES
        LABELS "coupled;schur;regression;quick" TIMEOUT 15)
    if(Python3_Interpreter_FOUND)
        add_test(NAME test_bfs_six_schur_common_input_v37
            COMMAND ${Python3_EXECUTABLE}
                ${CMAKE_SOURCE_DIR}/tests/python/test_bfs_six_schur_v37.py)
        set_tests_properties(test_bfs_six_schur_common_input_v37 PROPERTIES
            LABELS "bfs;coupled;schur;regression;quick" TIMEOUT 25)
    endif()
    add_cfdx_test(test_coupled_newton_krylov tests/validation/test_coupled_newton_krylov.cpp)
    set_tests_properties(test_coupled_newton_krylov PROPERTIES LABELS "momentum;jfnk;coupled;experimental;regression" TIMEOUT 90)
    add_cfdx_test(test_native_external_methods tests/unit/test_native_external_methods.cpp)
    add_cfdx_test(test_matrix_characteristics tests/unit/test_matrix_characteristics.cpp)
    add_cfdx_test(test_amg_preconditioner_qualification tests/validation/test_amg_preconditioner_qualification.cpp)
    add_cfdx_test(test_matrix_free_fv_operator tests/unit/test_matrix_free_fv_operator.cpp)
    add_cfdx_test(test_n11_scaling_equivalence tests/validation/test_n11_scaling_equivalence.cpp)
    add_cfdx_test(test_n11_production_scaling tests/validation/test_n11_production_scaling.cpp)
    add_cfdx_test(test_n11_unit_invariance_robustness tests/validation/test_n11_unit_invariance_robustness.cpp)
    set_tests_properties(test_n11_unit_invariance_robustness PROPERTIES LABELS "n11;qualification;validation")
    add_cfdx_test(test_backend_equivalence tests/unit/test_backend_equivalence.cpp)
    add_cfdx_test(test_n13_restart_equivalence tests/validation/test_n13_restart_equivalence.cpp)

    # Unit tests - Numerical
    add_cfdx_test(test_laplacian tests/unit/test_laplacian.cpp)
    add_cfdx_test(test_diffusion_diagnostics tests/unit/test_diffusion_diagnostics.cpp)
    add_cfdx_test(test_phase123_regression tests/unit/test_phase123_regression.cpp)
add_cfdx_test(test_phase12_radiation_vv tests/validation/test_phase12_radiation_vv.cpp)
set_tests_properties(test_phase12_radiation_vv PROPERTIES LABELS "phase12;validation")
    add_cfdx_test(test_scalar_diffusion tests/unit/test_scalar_diffusion.cpp)
    add_cfdx_test(test_advanced_preconditioners tests/unit/test_advanced_preconditioners.cpp)
    add_cfdx_test(test_schur_preconditioner tests/unit/test_schur_preconditioner.cpp)

    # Numerical tests - Geometry
    add_cfdx_test(test_face_geometry tests/numerical/test_face_geometry.cpp)
    add_cfdx_test(test_cell_geometry tests/numerical/test_cell_geometry.cpp)
    add_cfdx_test(test_mesh_quality tests/numerical/test_mesh_quality.cpp)
    add_cfdx_test(test_geometry_invariants tests/unit/test_geometry_invariants.cpp)
    add_cfdx_test(test_dat_restart_identity tests/unit/test_dat_restart_identity.cpp)
    add_cfdx_test(test_sst_openfoam_wall_reference_v7 tests/unit/test_sst_openfoam_wall_reference_v7.cpp)
    add_cfdx_test(test_sst_openfoam_wall_audit_v7 tests/unit/test_sst_openfoam_wall_audit_v7.cpp)
    add_cfdx_test(test_v7_post_sst_momentum tests/unit/test_v7_post_sst_momentum.cpp)
    add_cfdx_test(test_v8_global_nonlinear_certificate tests/unit/test_v8_global_nonlinear_certificate.cpp)
    add_cfdx_test(test_v8_globalized_jfnk tests/unit/test_v8_globalized_jfnk.cpp)
    add_cfdx_test(test_v8_six_field_preconditioner tests/unit/test_v8_six_field_preconditioner.cpp)
    add_cfdx_test(test_v8_all_coupled_schur_production tests/unit/test_v8_all_coupled_schur_production.cpp)
    add_cfdx_test(test_v8_wall_coupling_audit tests/unit/test_v8_wall_coupling_audit.cpp)
    add_cfdx_test(test_v7_hilo_solver_restart tests/unit/test_v7_hilo_solver_restart.cpp)
    add_cfdx_test(test_mesh_family_volumes tests/numerical/test_mesh_family_volumes.cpp)
    add_cfdx_test(test_source_term tests/numerical/test_source_term.cpp)
    add_cfdx_test(test_temporal_physics tests/unit/test_temporal.cpp)
    add_cfdx_test(test_dual_time_stepping tests/unit/test_dual_time_stepping.cpp)
    add_cfdx_test(test_dual_time_adaptive tests/unit/test_dual_time_adaptive.cpp)
    add_cfdx_test(test_dual_time_field_driver tests/unit/test_dual_time_field_driver.cpp)
    add_cfdx_test(test_dual_time_field_integrator tests/unit/test_dual_time_field_integrator.cpp)
    add_cfdx_test(test_dual_time_physical_lifecycle tests/unit/test_dual_time_physical_lifecycle.cpp)
    add_cfdx_test(test_dual_time_navier_stokes tests/unit/test_dual_time_navier_stokes.cpp)
    # Additional independent numerical/transactional regression coverage.
    add_cfdx_test(test_dual_time_checkpoint_contract tests/unit/test_dual_time_checkpoint_contract.cpp)
    add_cfdx_test(test_thermal_conductance_finite tests/unit/test_thermal_conductance_finite.cpp)
    add_cfdx_test(test_thermal_component_anchoring tests/unit/test_thermal_component_anchoring.cpp)
    add_cfdx_test(test_case_numerics_report tests/unit/test_case_numerics_report.cpp)
    add_cfdx_test(test_temporal_history tests/unit/test_temporal_history.cpp)
    add_cfdx_test(test_core_temporal tests/unit/test_core_temporal.cpp)
    add_cfdx_test(test_newton_field tests/unit/test_newton_field.cpp)
    add_cfdx_test(test_simulation_controller tests/unit/test_simulation_controller.cpp)
    add_cfdx_test(test_adaptive_cfl tests/unit/test_adaptive_cfl.cpp)
    add_cfdx_test(test_n256_continuation tests/unit/test_n256_continuation.cpp)
    add_cfdx_test(test_timestep_control tests/unit/test_timestep_control.cpp)
    add_cfdx_test(test_wall_face_reconstruction_mms tests/unit/test_wall_face_reconstruction_mms.cpp)
    add_cfdx_test(test_wall_face_reconstruction_quadratic tests/unit/test_wall_face_reconstruction_quadratic.cpp)
    add_cfdx_test(test_wall_face_reconstruction_quadratic_3d tests/unit/test_wall_face_reconstruction_quadratic_3d.cpp)
    add_cfdx_test(test_wall_quadratic_stencil tests/unit/test_wall_quadratic_stencil.cpp)
    add_cfdx_test(test_continuation tests/unit/test_continuation.cpp)
    add_cfdx_test(test_local_time_stepping tests/unit/test_local_time_stepping.cpp)
    add_cfdx_test(test_local_cfl_physical_contract tests/unit/test_local_cfl_physical_contract.cpp)
    add_cfdx_test(test_incompressible tests/unit/test_incompressible.cpp)
    add_cfdx_test(test_m1_m4_physics tests/unit/test_m1_m4_physics.cpp)
    add_cfdx_test(test_m1_m4_validation tests/validation/test_m1_m4_validation.cpp)
    add_cfdx_test(test_solver_control tests/unit/test_solver_control.cpp)
    add_cfdx_test(test_convergence_monitor tests/unit/test_convergence_monitor.cpp)
    add_cfdx_test(test_initialization tests/unit/test_initialization.cpp)
    add_cfdx_test(test_initial_face_flux_contract tests/unit/test_initial_face_flux_contract.cpp)
    add_executable(test_n7_convergence_qualification tests/validation/test_n7_convergence_qualification.cpp)
    target_link_libraries(test_n7_convergence_qualification PRIVATE cfdx_core)
    target_include_directories(test_n7_convergence_qualification PRIVATE ${CMAKE_SOURCE_DIR}/tests)
    add_test(NAME test_n7_convergence_qualification COMMAND test_n7_convergence_qualification)
    set_tests_properties(test_n7_convergence_qualification PROPERTIES
        LABELS "n7;qualification;validation;sanitizer-slow")
    add_executable(test_n7_adaptive_relaxation_re400
        tests/validation/test_n7_adaptive_relaxation_re400.cpp)
    target_link_libraries(test_n7_adaptive_relaxation_re400 PRIVATE cfdx_core)
    target_include_directories(test_n7_adaptive_relaxation_re400 PRIVATE ${CMAKE_SOURCE_DIR}/tests)
    add_test(NAME test_n7_adaptive_relaxation_re400
             COMMAND test_n7_adaptive_relaxation_re400)
    set_tests_properties(test_n7_adaptive_relaxation_re400 PROPERTIES
        LABELS "n7;qualification;validation;sanitizer-slow;long"
        TIMEOUT 1800)
    add_cfdx_test(test_n7_causal_overshoot_regression tests/unit/test_n7_causal_overshoot_regression.cpp)
    set_tests_properties(test_n7_causal_overshoot_regression PROPERTIES
        LABELS "n7;regression;unit")
    add_executable(test_n11_scalar_conservation tests/validation/test_n11_scalar_conservation.cpp)
    target_link_libraries(test_n11_scalar_conservation PRIVATE cfdx_core)
    target_include_directories(test_n11_scalar_conservation PRIVATE ${CMAKE_SOURCE_DIR}/tests)
    add_test(NAME test_n11_scalar_conservation COMMAND test_n11_scalar_conservation)
    set_tests_properties(test_n11_scalar_conservation PROPERTIES
        LABELS "n11;qualification;validation")
    add_cfdx_test(test_finite_volume_transport tests/unit/test_finite_volume_transport.cpp)
    add_cfdx_test(test_tvd_skew_affine_mms tests/validation/test_tvd_skew_affine_mms.cpp)
    if(CFDX_DIAGNOSTIC_FAST_COMPILE AND CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
        target_compile_options(test_tvd_skew_affine_mms PRIVATE -O0 -g0)
    endif()
    set_tests_properties(test_tvd_skew_affine_mms PROPERTIES LABELS "naca;fv;anisotropy;regression" TIMEOUT 60)
    add_cfdx_test(test_convection_continuation tests/unit/test_convection_continuation.cpp)
    set_tests_properties(test_convection_continuation PROPERTIES LABELS "fv;convection;regression")
    add_cfdx_test(test_vof_curvature_contract tests/unit/test_vof_curvature_contract.cpp)
    add_cfdx_test(test_variable_viscosity_transpose_stress tests/unit/test_variable_viscosity_transpose_stress.cpp)
    add_cfdx_test(test_steady_incompressible_solver tests/validation/test_steady_incompressible_solver.cpp)
    add_cfdx_test(test_vtu_writer_validation tests/validation/test_vtu_writer_validation.cpp)
    add_cfdx_test(test_solver_vtu_provenance tests/validation/test_solver_vtu_provenance.cpp)
    add_executable(test_ghia_cavity tests/validation/test_ghia_cavity.cpp)
    target_link_libraries(test_ghia_cavity PRIVATE cfdx_core)
    target_include_directories(test_ghia_cavity PRIVATE ${CMAKE_SOURCE_DIR}/tests)
    add_test(NAME test_ghia_cavity_quick COMMAND test_ghia_cavity --quick)
    add_test(NAME test_ghia_cavity_pressure_line_search COMMAND test_ghia_cavity --quick-line-search)
    set_tests_properties(test_ghia_cavity_pressure_line_search PROPERTIES LABELS "experimental;pressure;validation" TIMEOUT 120)
    set_tests_properties(test_ghia_cavity_quick PROPERTIES
        LABELS "phase13;validation")
    # Production PCD is an explicit N8 qualification test. It must never be
    # pulled into the quick smoke path because its coupled Krylov/preconditioner
    # cost is materially different from the SIMPLE Ghia regression.
    if(CFDX_ENABLE_LONG_VALIDATION)
        # Matched-grid Re=100 profiles for comparison with the public OpenFOAM
        # N=20/40/80/160 campaign. Keep the additional study in total validation.
        add_test(NAME test_ghia_cavity_profile_study COMMAND test_ghia_cavity --profile-study)
        set_tests_properties(test_ghia_cavity_profile_study PROPERTIES
            LABELS "phase13;validation;campaign;long"
            # The 2026-10-31 run completed N=20/40/80, then reached N=160
            # iteration 7450/16000 at the 3600 s timeout. The momentum RHS
            # residual was still decreasing (1.75e-8 at iteration 7450)
            # toward the unchanged 1e-8 convergence gate. Run this largest
            # grid serially to avoid contention with other long campaigns;
            # this changes only the wall-clock allowance, not any numerical
            # iteration cap, residual criterion, reference or refinement gate.
            RUN_SERIAL TRUE
            TIMEOUT 5400)
        # Run a bounded low-resolution preflight first. The dependency prevents
        # the physical PCD qualification from starting when the nested solver
        # already exhibits runaway behaviour on the smaller case.
        add_test(NAME test_ghia_cavity_n8_pcd_preflight COMMAND test_ghia_cavity --pcd-preflight)
        set_tests_properties(test_ghia_cavity_n8_pcd_preflight PROPERTIES
            LABELS "n8;qualification;validation;long;preflight"
            TIMEOUT 120)
        add_test(NAME test_ghia_cavity_n8_pcd COMMAND test_ghia_cavity --pcd)
        set_tests_properties(test_ghia_cavity_n8_pcd PROPERTIES
            LABELS "n8;qualification;validation;long"
            TIMEOUT 720
            DEPENDS test_ghia_cavity_n8_pcd_preflight)
        # PCD Schur-action A/B benchmark on the REAL assembled Ghia coupled
        # systems (evidence-only replay through the coupled_assembly_callback
        # hook; the test header documents the five action variants). This is a
        # measurement test: the physical case remains the responsibility of
        # test_ghia_cavity_n8_pcd, no production tolerance, gate, budget or
        # oracle is modified, and the baseline variant must reproduce the
        # production 1e-10 convergence on every captured stage or the test
        # fails (capture-fidelity guard). The ctest budget bounds the capture
        # run (five nonlinear iterations) plus the ten replayed coupled
        # solves, each capped by the production 5000 coupled budget.
        add_cfdx_test(test_pcd_schur_action_benchmark
            tests/validation/test_pcd_schur_action_benchmark.cpp)
        set_tests_properties(test_pcd_schur_action_benchmark PROPERTIES
            LABELS "n8;schur;benchmark;validation;long"
            TIMEOUT 1200)
    endif()
    # Merge-gated observed-order tripwire. Three resolutions at 16/32/64 give a
    # Richardson-style order in about 90s, so observed-order evidence now gates
    # every merge instead of running only in the skipped long-validation
    # workflow. The 32/64/128 campaign stays behind CFDX_ENABLE_LONG_VALIDATION.
    add_test(NAME test_ghia_cavity_order COMMAND test_ghia_cavity --gate)
    set_tests_properties(test_ghia_cavity_order PROPERTIES
        LABELS "phase13;validation;campaign;long"
        TIMEOUT 900)
    if(CFDX_ENABLE_LONG_VALIDATION)
        add_test(NAME test_ghia_cavity COMMAND test_ghia_cavity)
        set_tests_properties(test_ghia_cavity PROPERTIES
            LABELS "phase13;validation;long")
    endif()
    add_executable(test_phase9_acceptance tests/validation/test_phase9_acceptance.cpp)
    target_link_libraries(test_phase9_acceptance PRIVATE cfdx_core)
    target_include_directories(test_phase9_acceptance PRIVATE ${CMAKE_SOURCE_DIR}/tests)
    # Full N8 pressure-velocity matrix: deliberately not the --quick smoke test.
    # This exercises SIMPLE, SIMPLEC, PISO, PIMPLE, fractional-step and COUPLED.
    add_test(NAME test_n8_pressure_velocity_matrix COMMAND test_phase9_acceptance)
    set_tests_properties(test_n8_pressure_velocity_matrix PROPERTIES
        LABELS "n8;qualification;validation;sanitizer-slow"
        RUN_SERIAL TRUE)
    add_test(NAME test_couette_quick COMMAND test_phase9_acceptance --quick)
    # Phase 9 diagnostics must be deterministic under CTest. The validation
    # workflow may set these variables at the shell level, but CTest test
    # properties are the authoritative per-test environment and avoid losing
    # the microscope when the test is launched through CTest.
    set_tests_properties(test_couette_quick PROPERTIES
        LABELS "phase9;validation;coupled-ns"
        ENVIRONMENT "CFDX_DEBUG_CELL=33;CFDX_FREEZE_STATE=1;CFDX_DEBUG_COUPLED=1")
    if(CFDX_ENABLE_LONG_VALIDATION)
        add_test(NAME test_phase9_acceptance COMMAND test_phase9_acceptance)
        set_tests_properties(test_phase9_acceptance PROPERTIES
            LABELS "phase9;validation;coupled-ns;long"
            ENVIRONMENT "CFDX_DEBUG_CELL=33;CFDX_FREEZE_STATE=1;CFDX_DEBUG_COUPLED=1")
    endif()
    add_cfdx_test(test_m2_m4_solver_validation tests/validation/test_m2_m4_solver_validation.cpp)
    add_cfdx_test(test_phase10_turbulence_hardening tests/validation/test_phase10_turbulence_hardening.cpp)
    add_cfdx_test(test_turbulence_qualification_equations tests/unit/test_turbulence_qualification_equations.cpp)
    add_cfdx_test(test_production_turbulence_contract tests/unit/test_production_turbulence_contract.cpp)
    add_cfdx_test(test_thermohydraulic_observables tests/unit/test_thermohydraulic_observables.cpp)
    add_cfdx_test(test_production_sst_thermal_coupling tests/unit/test_production_sst_thermal_coupling.cpp)
    add_cfdx_test(test_solid_conduction_selection tests/unit/test_solid_conduction_selection.cpp)
    add_cfdx_test(test_energy_integration_contracts tests/validation/test_energy_integration_contracts.cpp)
    add_cfdx_test(test_energy_independent_acceptance tests/unit/test_energy_independent_acceptance.cpp)
    add_cfdx_test(test_sst_closure_input_contract tests/unit/test_sst_closure_input_contract.cpp)
    add_cfdx_test(test_cht_integration_contracts tests/validation/test_cht_integration_contracts.cpp)
    add_cfdx_test(test_sst_integration_gaps tests/audit/test_sst_integration_gaps.cpp)
    add_cfdx_test(test_production_radiation_contract tests/unit/test_production_radiation_contract.cpp)
    add_cfdx_test(test_n11_sa_negative_nu_tilde_policy tests/unit/test_n11_sa_negative_nu_tilde_policy.cpp)
    add_cfdx_test(test_n11_bound_reporting_hardening tests/unit/test_n11_bound_reporting_hardening.cpp)
    add_cfdx_test(test_phase10_model_registry tests/validation/test_phase10_model_registry.cpp)
    add_cfdx_test(test_wall_distance_methods tests/unit/test_wall_distance_methods.cpp)
    add_cfdx_test(test_wall_distance_transport_implicit tests/unit/test_wall_distance_transport_implicit.cpp)
    set_tests_properties(test_wall_distance_transport_implicit PROPERTIES LABELS "wall-distance;transport;nonlinear" TIMEOUT 90)
    # The 65^3 stress case is kept in full/weekly Release validation (long).
    # The 33^3 transport check remains in the PR Release + sanitizer suites.
    add_cfdx_test(test_wall_distance_transport_stress65 tests/unit/test_wall_distance_transport_stress65.cpp)
    set_tests_properties(test_wall_distance_transport_stress65 PROPERTIES
        LABELS "wall-distance;transport;nonlinear;sanitizer-slow;long" TIMEOUT 600)

    add_cfdx_test(test_wall_distance_scale_and_poisson tests/unit/test_wall_distance_scale_and_poisson.cpp)
    set_tests_properties(test_wall_distance_scale_and_poisson PROPERTIES LABELS "wall-distance;precision;scale;poisson" TIMEOUT 60)
    add_cfdx_test(test_wall_distance_difficult_surfaces tests/unit/test_wall_distance_difficult_surfaces.cpp)
    set_tests_properties(test_wall_distance_difficult_surfaces PROPERTIES LABELS "wall-distance;analytical;difficult-geometry" TIMEOUT 90)
    add_cfdx_test(test_wall_distance_full_method_audit tests/unit/test_wall_distance_full_method_audit.cpp)
    set_tests_properties(test_wall_distance_full_method_audit PROPERTIES LABELS "wall-distance;analytical;regression" TIMEOUT 90)
    add_cfdx_test(test_wall_distance_curved_qualification tests/benchmarks/wall_distance_curved_raw.cpp)
    set_tests_properties(test_wall_distance_curved_qualification PROPERTIES LABELS "wall-distance;analytical;curved" TIMEOUT 120)
    add_cfdx_test(test_wall_distance_precision tests/unit/test_wall_distance_precision.cpp)
    set_tests_properties(test_wall_distance_precision PROPERTIES LABELS "wall-distance;precision;regression" TIMEOUT 90)
    add_cfdx_test(test_wall_distance_service tests/unit/test_wall_distance_service.cpp)
    set_tests_properties(test_wall_distance_service PROPERTIES LABELS "wall-distance;service;qualification" TIMEOUT 90)
    add_cfdx_test(test_wall_distance_service_matrix tests/unit/test_wall_distance_service_matrix.cpp)
    set_tests_properties(test_wall_distance_service_matrix PROPERTIES LABELS "wall-distance;service;all-methods" TIMEOUT 90)
    add_cfdx_test(test_wall_distance_invalid_results tests/unit/test_wall_distance_invalid_results.cpp)
    add_cfdx_test(test_wall_distance_godunov_ridges tests/unit/test_wall_distance_godunov_ridges.cpp)
    add_cfdx_test(test_wall_distance_advection_residual tests/unit/test_wall_distance_advection_residual.cpp)

    add_test(NAME benchmark_wall_distance_naca0012
        COMMAND cfdx_naca0012_wall_distance_comparison
                ${CMAKE_SOURCE_DIR}/tests/data/su2/mesh_NACA0012_inv.su2
                ${CMAKE_BINARY_DIR}/wall_distance_naca0012.csv 25)
    set_tests_properties(benchmark_wall_distance_naca0012 PROPERTIES
        LABELS "phase13;validation;benchmark;wall-distance"
        TIMEOUT 180)
    add_cfdx_test(test_n11_fw1_nearest_normal_fallback tests/unit/test_n11_fw1_nearest_normal_fallback.cpp)
add_cfdx_test(test_n11_fw2_positivity_clamp_counter tests/unit/test_n11_fw2_positivity_clamp_counter.cpp)
    add_cfdx_test(test_n11_b1_b2_b3_linalg_guards tests/unit/test_n11_b1_b2_b3_linalg_guards.cpp)
    add_cfdx_test(test_n11_b4_b5_amg_footprint tests/unit/test_n11_b4_b5_amg_footprint.cpp)
    add_test(NAME benchmark_wall_distance_bvh_rays
             COMMAND cfdx_wall_distance_complex_benchmark --ray-only
                     ${CMAKE_BINARY_DIR}/wall_distance_ray_benchmark_only.csv)
    set_tests_properties(benchmark_wall_distance_bvh_rays PROPERTIES
        LABELS "phase13;validation;benchmark;wall-distance")
    add_test(NAME benchmark_wall_distance_complex
             COMMAND cfdx_wall_distance_complex_benchmark
                     ${CMAKE_BINARY_DIR}/wall_distance_complex_benchmark.csv
                     ${CMAKE_BINARY_DIR}/wall_distance_ray_benchmark.csv)
    set_tests_properties(benchmark_wall_distance_complex PROPERTIES
        LABELS "phase13;validation;benchmark;wall-distance")
    add_cfdx_test(test_phase10_sst_limiter tests/validation/test_phase10_sst_limiter.cpp)
    add_cfdx_test(test_analytical_benchmarks tests/validation/test_analytical_benchmarks.cpp)
    add_cfdx_test(test_vmfl036_reference_case tests/validation/test_vmfl036_reference_case.cpp)
    add_cfdx_test(test_axisymmetric_vmfl036_kernel tests/validation/test_axisymmetric_vmfl036_kernel.cpp)
    add_executable(test_vmfl036_axisymmetric tests/validation/test_vmfl036_axisymmetric.cpp)
    target_link_libraries(test_vmfl036_axisymmetric PRIVATE cfdx_core)
    target_include_directories(test_vmfl036_axisymmetric PRIVATE ${CMAKE_SOURCE_DIR}/tests)
    target_compile_definitions(test_vmfl036_axisymmetric PRIVATE CFDX_SOURCE_DIR="${CMAKE_SOURCE_DIR}")
    if(Python3_Interpreter_FOUND)
        target_compile_definitions(test_vmfl036_axisymmetric PRIVATE CFDX_PYTHON_EXECUTABLE="${Python3_EXECUTABLE}")
    endif()
    add_test(NAME test_vmfl036_axisymmetric_quick COMMAND test_vmfl036_axisymmetric --quick)
    set_tests_properties(test_vmfl036_axisymmetric_quick PROPERTIES LABELS "phase14;validation;axisymmetric")
    if(CFDX_ENABLE_LONG_VALIDATION)
        add_test(NAME test_vmfl036_axisymmetric COMMAND test_vmfl036_axisymmetric)
        set_tests_properties(test_vmfl036_axisymmetric PROPERTIES LABELS "phase14;validation;axisymmetric;long")
        add_test(NAME test_vmfl036_alpha_sensitivity
                 COMMAND test_vmfl036_axisymmetric --alpha-sweep
                         ${CMAKE_BINARY_DIR}/validation-report/vmfl036-alpha-sweep.json)
        set_tests_properties(test_vmfl036_alpha_sensitivity PROPERTIES
            LABELS "phase14;validation;axisymmetric;long;validation-total")
    endif()
    set_tests_properties(test_axisymmetric_vmfl036_kernel PROPERTIES LABELS "phase14;validation;axisymmetric")
    target_compile_definitions(test_vmfl036_reference_case PRIVATE
        CFDX_SOURCE_DIR="${CMAKE_SOURCE_DIR}"
    )
    if(Python3_Interpreter_FOUND)
        target_compile_definitions(test_vmfl036_reference_case PRIVATE
            CFDX_PYTHON_EXECUTABLE="${Python3_EXECUTABLE}"
        )
    endif()
    set_tests_properties(test_vmfl036_reference_case PROPERTIES LABELS "phase14;validation;reference")
    # Opt-in only: compile large header-based test drivers quickly for forensic
    # local debugging. Do not use these binaries for optimized performance claims.
    option(CFDX_DIAGNOSTIC_FAST_COMPILE
        "Build header-heavy validation drivers at -O0 (diagnostics only)" OFF)
    add_executable(test_bfs_qualification tests/validation/test_bfs_driver_smoke.cpp)
    if(CFDX_DIAGNOSTIC_FAST_COMPILE AND CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
        target_compile_options(test_bfs_qualification PRIVATE -O0 -g0)
    endif()
    target_link_libraries(test_bfs_qualification PRIVATE cfdx_core)
    add_test(NAME test_bfs_quick COMMAND test_bfs_qualification --quick ${CMAKE_CURRENT_BINARY_DIR}/validation_meshes_quick/bfs_re200_n16.h5)
    set_tests_properties(test_bfs_quick PROPERTIES LABELS "qualification;validation")
    add_executable(test_naca0012_qualification tests/validation/test_naca0012_geometry.cpp)
    # Header-heavy qualification target: keep incremental compile cost tractable.
    if(CFDX_DIAGNOSTIC_FAST_COMPILE AND CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
        target_compile_options(test_naca0012_qualification PRIVATE -O0 -g0)
    else()
        target_compile_options(test_naca0012_qualification PRIVATE -O1)
    endif()
    target_link_libraries(test_naca0012_qualification PRIVATE cfdx_core)
    if(Python3_Interpreter_FOUND)
        # Small, fail-closed wall-model comparability contract, no CFD solve.
        add_test(NAME test_bfs_sst_wall_contract_v6
            COMMAND ${Python3_EXECUTABLE} -m pytest -q
                ${CMAKE_SOURCE_DIR}/tests/python/test_bfs_sst_wall_contract_v6.py)
        set_tests_properties(test_bfs_sst_wall_contract_v6 PROPERTIES
            LABELS "bfs;sst;wall;qualification;regression" TIMEOUT 20)
        add_test(NAME test_naca_farfield_face_flux_audit
            COMMAND ${Python3_EXECUTABLE} -m pytest -q
                ${CMAKE_SOURCE_DIR}/tests/python/test_naca_farfield_face_flux.py)
        set_tests_properties(test_naca_farfield_face_flux_audit PROPERTIES
            LABELS "boundary;momentum;diagnostic;regression" TIMEOUT 30)
        add_test(NAME test_naca_mesh_similarity_gate
            COMMAND ${Python3_EXECUTABLE}
                ${CMAKE_SOURCE_DIR}/tests/python/test_naca_mesh_similarity_gate.py)
        set_tests_properties(test_naca_mesh_similarity_gate PROPERTIES
            LABELS "mesh;gci;qualification;regression" TIMEOUT 15)
        add_test(NAME test_naca_force_mesh_qualification
            COMMAND ${Python3_EXECUTABLE}
                ${CMAKE_SOURCE_DIR}/tests/python/test_naca_force_mesh_qualification.py)
        set_tests_properties(test_naca_force_mesh_qualification PROPERTIES
            LABELS "forces;mesh;gci;qualification;regression" TIMEOUT 15)
        add_test(NAME test_naca_surface_force_oracle
            COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/tests/python/test_naca_surface_force_oracle.py)
        set_tests_properties(test_naca_surface_force_oracle PROPERTIES
            LABELS "naca;forces;qualification;regression" TIMEOUT 20)
        add_test(NAME test_naca_compare_mesh_families
            COMMAND ${Python3_EXECUTABLE}
                ${CMAKE_SOURCE_DIR}/tests/python/test_naca_compare_mesh_families.py)
        set_tests_properties(test_naca_compare_mesh_families PROPERTIES
            LABELS "anisotropy;mesh;gci;qualification;regression" TIMEOUT 15)
        add_test(NAME test_naca_wall_radial_comparison
            COMMAND ${Python3_EXECUTABLE} -m pytest -q
                ${CMAKE_SOURCE_DIR}/tests/python/test_naca_wall_radial_comparison.py)
        set_tests_properties(test_naca_wall_radial_comparison PROPERTIES
            LABELS "forces;anisotropy;mesh;regression" TIMEOUT 20)
        add_test(NAME test_naca_force_certificate_fail_closed
            COMMAND ${Python3_EXECUTABLE}
                ${CMAKE_SOURCE_DIR}/tests/python/test_naca_force_certificate_fail_closed.py
                $<TARGET_FILE:test_naca0012_qualification>
                ${CMAKE_CURRENT_BINARY_DIR}/validation_meshes_quick/naca0012_laminar_n64.h5)
        set_tests_properties(test_naca_force_certificate_fail_closed PROPERTIES
            LABELS "forces;qualification;regression" TIMEOUT 45
            FIXTURES_REQUIRED cfdx_validation_meshes_quick)
    endif()
    add_test(NAME test_naca0012_quick COMMAND test_naca0012_qualification --quick ${CMAKE_CURRENT_BINARY_DIR}/validation_meshes_quick/naca0012_laminar_n64.h5)
    set_tests_properties(test_naca0012_quick PROPERTIES LABELS "qualification;validation")
    if(Python3_Interpreter_FOUND)
        set_tests_properties(test_bfs_quick test_naca0012_quick PROPERTIES FIXTURES_REQUIRED cfdx_validation_meshes_quick)
    endif()
    if(CFDX_ENABLE_LONG_VALIDATION)
        add_test(NAME test_bfs_qualification COMMAND test_bfs_qualification ${CMAKE_CURRENT_BINARY_DIR}/validation_meshes/bfs_re200_n16.h5 ${CMAKE_CURRENT_BINARY_DIR}/validation_meshes/bfs_re200_n32.h5 ${CMAKE_CURRENT_BINARY_DIR}/validation_meshes/bfs_re200_n64.h5)
        set_tests_properties(test_bfs_qualification PROPERTIES LABELS "qualification;validation;long")
        add_test(NAME test_naca0012_qualification COMMAND test_naca0012_qualification ${CMAKE_CURRENT_BINARY_DIR}/validation_meshes/naca0012_laminar_n64.h5 ${CMAKE_CURRENT_BINARY_DIR}/validation_meshes/naca0012_laminar_n128.h5 ${CMAKE_CURRENT_BINARY_DIR}/validation_meshes/naca0012_laminar_n256.h5)
        set_tests_properties(test_naca0012_qualification PROPERTIES LABELS "qualification;validation;long")
        set_tests_properties(test_naca0012_qualification PROPERTIES
            ENVIRONMENT "CFDX_NACA_MATRIX_DUMP_PREFIX=${CMAKE_CURRENT_BINARY_DIR}/naca-pressure-qualification;CFDX_NACA_AB_ALPHA_U=0.60;CFDX_NACA_AB_ALPHA_P=0.10")
        if(Python3_Interpreter_FOUND)
            set_tests_properties(test_bfs_qualification test_naca0012_qualification PROPERTIES FIXTURES_REQUIRED cfdx_validation_meshes_full)
        endif()
    endif()
    # Wall-shear reconstruction audit (GG vs WLS vs 1D) - post-processing
    # only, no solver method change. The quick test runs the wall MMS on the
    # channel mesh without any solve; the long campaign adds the NACA0012
    # Re=1000 three-level comparison where the spread is the measurement
    # (explicitly NOT gated).
    add_executable(test_naca0012_wall_shear_audit tests/validation/test_naca0012_wall_shear_audit.cpp)
    target_link_libraries(test_naca0012_wall_shear_audit PRIVATE cfdx_core)
    add_test(NAME test_naca0012_wall_shear_audit_quick COMMAND test_naca0012_wall_shear_audit --quick ${CMAKE_CURRENT_BINARY_DIR}/validation_meshes_quick/channel_n16.h5)
    set_tests_properties(test_naca0012_wall_shear_audit_quick PROPERTIES LABELS "qualification;validation")
    if(Python3_Interpreter_FOUND)
        set_tests_properties(test_naca0012_wall_shear_audit_quick PROPERTIES FIXTURES_REQUIRED cfdx_validation_meshes_quick)
    endif()
    if(CFDX_ENABLE_LONG_VALIDATION)
        add_test(NAME test_naca0012_wall_face_reconstruction_mms
            COMMAND test_naca0012_wall_shear_audit --face-mms
                ${CMAKE_CURRENT_BINARY_DIR}/validation_meshes/naca0012_laminar_n64.h5)
        set_tests_properties(test_naca0012_wall_face_reconstruction_mms PROPERTIES
            LABELS "qualification;validation;long")
        if(Python3_Interpreter_FOUND)
            set_tests_properties(test_naca0012_wall_face_reconstruction_mms PROPERTIES
                FIXTURES_REQUIRED cfdx_validation_meshes_full)
        endif()
        add_test(NAME test_naca0012_wall_shear_audit COMMAND test_naca0012_wall_shear_audit ${CMAKE_CURRENT_BINARY_DIR}/validation_meshes/channel_n16.h5 ${CMAKE_CURRENT_BINARY_DIR}/validation_meshes/naca0012_laminar_n64.h5 ${CMAKE_CURRENT_BINARY_DIR}/validation_meshes/naca0012_laminar_n128.h5 ${CMAKE_CURRENT_BINARY_DIR}/validation_meshes/naca0012_laminar_n256.h5)
        set_tests_properties(test_naca0012_wall_shear_audit PROPERTIES LABELS "qualification;validation;long")
        set_tests_properties(test_naca0012_wall_shear_audit PROPERTIES
            ENVIRONMENT "CFDX_NACA_MATRIX_DUMP_PREFIX=${CMAKE_CURRENT_BINARY_DIR}/naca-pressure-wall-shear;CFDX_NACA_AB_ALPHA_U=0.60;CFDX_NACA_AB_ALPHA_P=0.10")
        if(Python3_Interpreter_FOUND)
            set_tests_properties(test_naca0012_wall_shear_audit PROPERTIES FIXTURES_REQUIRED cfdx_validation_meshes_full)
        endif()
    endif()
    if(Python3_Interpreter_FOUND)
        add_test(NAME test_naca_controlled_campaign_parser
            COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/tests/python/test_naca_controlled_campaign.py)
        set_tests_properties(test_naca_controlled_campaign_parser PROPERTIES
            LABELS "qualification;validation;infrastructure")
        add_test(NAME test_analyze_naca_pressure_spectrum
            COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/tests/python/test_analyze_naca_pressure_spectrum.py)
        set_tests_properties(test_analyze_naca_pressure_spectrum PROPERTIES
            LABELS "qualification;validation;infrastructure")
        add_test(NAME test_generate_2d_validation_meshes COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/scripts/generate_2d_validation_meshes.py all --output-dir ${CMAKE_CURRENT_BINARY_DIR}/validation_meshes)
        # CTest DEPENDS orders only tests explicitly selected by -R; it does
        # not schedule mesh generation for a filtered test invocation.
        # A fixture automatically adds this setup test whenever a mesh-based
        # qualification test is selected, even in an otherwise clean build.
        # The quick fixtures must never generate the n256 production mesh;
        # they live in an independent directory to avoid races with long jobs.
        add_test(NAME test_generate_quick_validation_meshes
            COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/scripts/generate_2d_validation_meshes.py
                    all --quick --output-dir ${CMAKE_CURRENT_BINARY_DIR}/validation_meshes_quick)
        set_tests_properties(test_generate_quick_validation_meshes PROPERTIES
            LABELS "qualification;mesh;validation;quick"
            FIXTURES_SETUP cfdx_validation_meshes_quick)
        set_tests_properties(test_generate_2d_validation_meshes PROPERTIES
            LABELS "qualification;mesh;validation"
            FIXTURES_SETUP cfdx_validation_meshes_full)
        add_test(NAME test_naca_mesh_symmetry_extrusion
            COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/tests/python/test_naca_mesh_symmetry_extrusion.py)
        set_tests_properties(test_naca_mesh_symmetry_extrusion PROPERTIES
            LABELS "qualification;mesh;validation;3d")

        add_test(NAME test_naca_radial_sweep
            COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/tests/python/test_naca_radial_sweep.py)
        set_tests_properties(test_naca_radial_sweep PROPERTIES
            LABELS "mesh;validation;diagnostics"
            WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
            TIMEOUT 60)
        add_test(NAME test_generate_naca3d_mesh
            COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/scripts/generate_2d_validation_meshes.py naca3d
                    --output-dir ${CMAKE_CURRENT_BINARY_DIR}/validation_meshes)
        set_tests_properties(test_generate_naca3d_mesh PROPERTIES
            LABELS "qualification;mesh;validation;3d" FIXTURES_SETUP cfdx_naca3d_meshes)
        add_test(NAME test_naca0012_extruded_3d_quick
            COMMAND test_naca0012_qualification --quick
                    ${CMAKE_CURRENT_BINARY_DIR}/validation_meshes/naca0012_extruded_3d_n64_z2.h5)
        set_tests_properties(test_naca0012_extruded_3d_quick PROPERTIES
            LABELS "qualification;mesh;validation;3d"
            FIXTURES_REQUIRED cfdx_naca3d_meshes)
        add_executable(test_naca3d_thermal_turbulence_smoke
            tests/validation/test_naca3d_thermal_turbulence_smoke.cpp)
        target_link_libraries(test_naca3d_thermal_turbulence_smoke PRIVATE cfdx_core)
        add_test(NAME test_naca3d_thermal_turbulence_smoke
            COMMAND test_naca3d_thermal_turbulence_smoke
                ${CMAKE_CURRENT_BINARY_DIR}/validation_meshes/naca0012_extruded_3d_n16_z2.h5)
        set_tests_properties(test_naca3d_thermal_turbulence_smoke PROPERTIES
            LABELS "qualification;validation;3d;thermal;turbulence;smoke"
            FIXTURES_REQUIRED cfdx_naca3d_meshes)
        # This is the previously failing non-trivial 3-D conduction MMS.
        # Keep it in the Release PR gate and preserve its diagnostic output
        # on failure; sanitizer runs omit it only because the mesh solve is
        # classified as a sanitizer-slow qualification workload.
        add_test(NAME test_naca3d_linear_conduction_mms
            COMMAND test_naca3d_thermal_turbulence_smoke --linear-conduction
                ${CMAKE_CURRENT_BINARY_DIR}/validation_meshes/naca0012_extruded_3d_thermal_n16_z2.h5)
        set_tests_properties(test_naca3d_linear_conduction_mms PROPERTIES
            LABELS "qualification;validation;3d;thermal;conduction;sanitizer-slow"
            FIXTURES_REQUIRED cfdx_naca3d_meshes
            TIMEOUT 180)
        add_executable(test_naca3d_wall_quadratic_mesh
            tests/validation/test_naca3d_wall_quadratic_mesh.cpp)
        target_link_libraries(test_naca3d_wall_quadratic_mesh PRIVATE cfdx_core)
        add_test(NAME test_naca3d_wall_quadratic_mesh
            COMMAND test_naca3d_wall_quadratic_mesh
                ${CMAKE_CURRENT_BINARY_DIR}/validation_meshes/naca0012_extruded_3d_wall_n16_z4.h5)
        set_tests_properties(test_naca3d_wall_quadratic_mesh PROPERTIES
            LABELS "qualification;validation;3d;wall;quadratic;mesh"
            FIXTURES_REQUIRED cfdx_naca3d_meshes
            TIMEOUT 120)
    endif()
    add_executable(test_channel_qualification tests/validation/test_channel_qualification.cpp)
    target_link_libraries(test_channel_qualification PRIVATE cfdx_core)
    target_include_directories(test_channel_qualification PRIVATE ${CMAKE_SOURCE_DIR}/tests)
    add_test(NAME test_channel_quick COMMAND test_channel_qualification --quick ${CMAKE_CURRENT_BINARY_DIR}/validation_meshes_quick/channel_n16.h5)
    set_tests_properties(test_channel_quick PROPERTIES LABELS "qualification;validation;sanitizer-slow")
    if(Python3_Interpreter_FOUND)
        set_tests_properties(test_channel_quick PROPERTIES FIXTURES_REQUIRED cfdx_validation_meshes_quick)
    endif()
    if(CFDX_ENABLE_LONG_VALIDATION)
        add_test(NAME test_channel_qualification COMMAND test_channel_qualification ${CMAKE_CURRENT_BINARY_DIR}/validation_meshes/channel_n16.h5 ${CMAKE_CURRENT_BINARY_DIR}/validation_meshes/channel_n32.h5 ${CMAKE_CURRENT_BINARY_DIR}/validation_meshes/channel_n64.h5)
        set_tests_properties(test_channel_qualification PROPERTIES LABELS "qualification;validation;long")
        if(Python3_Interpreter_FOUND)
            set_tests_properties(test_channel_qualification PROPERTIES FIXTURES_REQUIRED cfdx_validation_meshes_full)
        endif()
    endif()
    add_cfdx_test(test_numerical_model_verification tests/validation/test_numerical_model_verification.cpp)
    add_executable(test_poiseuille_diagnostics tests/validation/test_poiseuille_diagnostics.cpp)
    target_link_libraries(test_poiseuille_diagnostics PRIVATE cfdx_core)
    target_include_directories(test_poiseuille_diagnostics PRIVATE ${CMAKE_SOURCE_DIR}/tests)
    add_test(NAME test_poiseuille_quick COMMAND test_poiseuille_diagnostics --quick)
    set_tests_properties(test_poiseuille_quick PROPERTIES
        LABELS "phase13;validation")
    if(CFDX_ENABLE_LONG_VALIDATION)
        add_test(NAME test_poiseuille_diagnostics COMMAND test_poiseuille_diagnostics)
        set_tests_properties(test_poiseuille_diagnostics PROPERTIES
            LABELS "phase13;validation;long")
    endif()
    add_cfdx_test(test_mms_scalar_diffusion tests/validation/test_mms_scalar_diffusion.cpp)
    add_executable(test_mesh_refinement_order tests/validation/test_mesh_refinement_order.cpp)
    target_link_libraries(test_mesh_refinement_order PRIVATE cfdx_core)
    target_include_directories(test_mesh_refinement_order PRIVATE ${CMAKE_SOURCE_DIR}/tests)
    if(CFDX_ENABLE_LONG_VALIDATION)
        add_test(NAME test_mesh_refinement_order COMMAND test_mesh_refinement_order)
        set_tests_properties(test_mesh_refinement_order PROPERTIES
            LABELS "phase13;validation;long")
    endif()
    add_cfdx_test(test_wls_planar_field tests/validation/test_wls_planar_field.cpp)
    add_cfdx_test(test_wls_intrinsic_dimension tests/validation/test_wls_intrinsic_dimension.cpp)
    add_cfdx_test(test_pressure_flux_split tests/validation/test_pressure_flux_split.cpp)
    add_cfdx_test(test_pressure_continuity_line_search tests/validation/test_pressure_continuity_line_search.cpp)
    add_cfdx_test(test_pressure_affine_flux_trials tests/validation/test_pressure_affine_flux_trials.cpp)
    add_cfdx_test(test_wall_face_traction_mms tests/validation/test_wall_face_traction_mms.cpp)
    add_cfdx_test(test_wall_shear_quadratic_fit tests/validation/test_wall_shear_quadratic_fit.cpp)
    add_cfdx_test(test_naca_state_io tests/validation/test_naca_state_io.cpp)
    add_cfdx_test(test_naca_paired_restart tests/validation/test_naca_paired_restart.cpp)
    add_cfdx_test(test_naca_farfield_flux_contract tests/validation/test_naca_farfield_flux_contract.cpp)
    add_cfdx_test(test_inlet_outlet_velocity_faces tests/validation/test_inlet_outlet_velocity_faces.cpp)
    if(Python3_Interpreter_FOUND)
        add_test(NAME test_naca_wall_pressure_grid_audit
            COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/tests/validation/test_naca_wall_pressure_grid_audit.py)
        # Optional diagnostic dependency only; not required by CFDX production.
        execute_process(
            COMMAND ${Python3_EXECUTABLE} -c "import numpy, scipy.spatial"
            RESULT_VARIABLE CFDX_NACA_SCIPY_STATUS
            OUTPUT_QUIET ERROR_QUIET)
        if(CFDX_NACA_SCIPY_STATUS EQUAL 0)
            add_test(NAME test_naca_prolong_initial_state
                COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/tests/validation/test_naca_prolong_initial_state.py)
        else()
            message(STATUS "NACA optional prolongation test not registered (SciPy unavailable)")
        endif()
        add_test(NAME test_naca_split_farfield_generator
            COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/tests/validation/test_naca_split_farfield_generator.py)
        add_test(NAME test_naca_wall_profiles_symmetry
            COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/tests/validation/test_analyze_naca_wall_profiles.py)
        add_test(NAME test_naca_wall_shear_independent
            COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/tests/validation/test_naca_wall_shear_independent.py)
        add_test(NAME test_naca_ab_qualification_contract
            COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/tests/validation/test_naca_ab_qualification.py)
        set_tests_properties(test_naca_split_farfield_generator
            test_naca_ab_qualification_contract
            PROPERTIES LABELS "validation;contract;quick")
    endif()
    add_cfdx_test(test_pressure_split_skew_poisson_mms tests/validation/test_pressure_split_skew_poisson_mms.cpp)
    add_cfdx_test(test_nonorthogonal_skew_campaign tests/validation/test_nonorthogonal_skew_campaign.cpp)
    add_cfdx_test(test_nonorthogonal_laplacian_campaign tests/validation/test_nonorthogonal_laplacian_campaign.cpp)
    add_cfdx_test(test_transient_mms tests/validation/test_transient_mms.cpp)
    add_cfdx_test(test_transient_mms_closure tests/validation/test_transient_mms_closure.cpp)
    add_cfdx_test(test_transient_mms_3d_stiff tests/validation/test_transient_mms_3d_stiff.cpp)
    add_cfdx_test(test_n12_momentum_mms tests/validation/test_n12_momentum_mms.cpp)
    add_cfdx_test(test_n12_pressure_continuity_mms tests/validation/test_n12_pressure_continuity_mms.cpp)
    add_cfdx_test(test_n12_coupled_pressure_velocity_mms tests/validation/test_n12_coupled_pressure_velocity_mms.cpp)
    set_tests_properties(
        test_mms_scalar_diffusion
        test_transient_mms
        test_transient_mms_closure
        test_transient_mms_3d_stiff
        test_n12_momentum_mms
        test_n12_pressure_continuity_mms
        PROPERTIES LABELS "n12;mms;validation")
    set_tests_properties(
        test_n12_coupled_pressure_velocity_mms
        PROPERTIES LABELS "n12;mms;validation;long;validation-total")
    add_cfdx_test(test_polyhedral_laplacian_campaign tests/validation/test_polyhedral_laplacian_campaign.cpp)
    add_cfdx_test(test_polyhedral_poisson_convergence tests/validation/test_polyhedral_poisson_convergence.cpp)
    add_cfdx_test(test_convection_scheme_verification tests/validation/test_convection_scheme_verification.cpp)
    add_cfdx_test(test_convection_3d_verification tests/validation/test_convection_3d_verification.cpp)
    add_cfdx_test(test_convection_blending tests/validation/test_convection_blending.cpp)
    add_cfdx_test(test_n16_weno5z tests/validation/test_n16_weno5z.cpp)
    set_tests_properties(test_n16_weno5z PROPERTIES LABELS "n16;validation;experimental")
    add_cfdx_test(test_temporal_order_matrix tests/validation/test_temporal_order_matrix.cpp)
    add_cfdx_test(test_gradient_verification tests/validation/test_gradient_verification.cpp)
    add_cfdx_test(test_polyhedral_gradient_campaign tests/validation/test_polyhedral_gradient_campaign.cpp)
    add_cfdx_test(test_n10_difficult_mesh_robustness tests/validation/test_n10_difficult_mesh_robustness.cpp)
    add_executable(test_n10_external_fixture_import tests/validation/test_n10_external_fixture_import.cpp)
    target_link_libraries(test_n10_external_fixture_import PRIVATE cfdx_core)
    target_include_directories(test_n10_external_fixture_import PRIVATE ${CMAKE_SOURCE_DIR}/tests)
    add_executable(test_n10_fixture_numerical_qualification tests/validation/test_n10_fixture_numerical_qualification.cpp)
    target_link_libraries(test_n10_fixture_numerical_qualification PRIVATE cfdx_core)
    target_include_directories(test_n10_fixture_numerical_qualification PRIVATE ${CMAKE_SOURCE_DIR}/tests)
    add_executable(test_n10_fixture_production_case tests/validation/test_n10_fixture_production_case.cpp)
    target_link_libraries(test_n10_fixture_production_case PRIVATE cfdx_core)
    target_include_directories(test_n10_fixture_production_case PRIVATE ${CMAKE_SOURCE_DIR}/tests)
    if(Python3_Interpreter_FOUND)
        add_test(NAME test_n10_qualification
            COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/scripts/n10_qualification.py
                    --build-dir ${CMAKE_BINARY_DIR})
        set_tests_properties(test_n10_qualification PROPERTIES
            LABELS "n10;qualification;validation"
            RUN_SERIAL TRUE)
        add_test(NAME test_n10_mesh_fixture_manifest
            COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/scripts/validate_mesh_fixture_manifest.py)
        set_tests_properties(test_n10_mesh_fixture_manifest PROPERTIES
            LABELS "n10;mesh;provenance;validation"
            WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})
    endif()
    set_tests_properties(
        test_n10_difficult_mesh_robustness
        test_nonorthogonal_skew_campaign
        test_nonorthogonal_laplacian_campaign
        test_polyhedral_laplacian_campaign
        test_gradient_verification
        test_polyhedral_gradient_campaign
        test_polyhedral_poisson_convergence
        PROPERTIES LABELS "validation;qualification;n10")
    # The Poisson solution-convergence assembly is a black-box indicator
    # campaign (hundreds of production operator applications per level);
    # keep it in the long/weekly Release qualification, not in the fast
    # PR or DebugSanitizers pass. All accuracy tolerances stay unchanged.
    set_tests_properties(test_polyhedral_poisson_convergence PROPERTIES
        LABELS "n10;qualification;validation;sanitizer-slow;long"
        TIMEOUT 1800)
    add_cfdx_test(test_convection_polyhedral_campaign tests/validation/test_convection_polyhedral_campaign.cpp)
    add_cfdx_test(test_convection_solver_qualification tests/validation/test_convection_solver_qualification.cpp)
    set_tests_properties(test_convection_solver_qualification PROPERTIES LABELS "phase13;validation;qualification")
    set_tests_properties(test_convection_polyhedral_campaign PROPERTIES LABELS "phase13;validation;qualification")
    add_cfdx_test(test_fluent_vmfl_reference tests/validation/test_fluent_vmfl_reference.cpp)
    add_cfdx_test(test_benchmark_matrix tests/validation/test_benchmark_matrix.cpp)
    add_cfdx_test(test_level_b_reference_benchmarks tests/validation/test_level_b_reference_benchmarks.cpp)
    add_cfdx_test(test_level_c_coupled_verification tests/validation/test_level_c_coupled_verification.cpp)
    set_tests_properties(test_level_c_coupled_verification PROPERTIES LABELS "validation;coupled-ns")

    # Canonical engineering qualification cases. These labels make the
    # qualification subset independently selectable from ordinary unit tests.
    add_cfdx_test(test_cht_validation tests/validation/test_cht_validation.cpp)
    add_cfdx_test(test_thermal_vv tests/validation/test_thermal_vv.cpp)
    add_cfdx_test(test_thermal_zones_vv tests/validation/test_thermal_zones_vv.cpp)
    add_cfdx_test(test_thermal_case_contracts tests/unit/test_thermal_case_contracts.cpp)
    add_cfdx_test(test_thermal_driver_vv tests/validation/test_thermal_driver_vv.cpp)
    set_tests_properties(test_thermal_driver_vv PROPERTIES LABELS "thermal;validation")
    add_cfdx_test(test_production_energy_stage_vv tests/validation/test_production_energy_stage_vv.cpp)
    add_cfdx_test(test_production_s2s_energy_stage_vv tests/validation/test_production_s2s_energy_stage_vv.cpp)
    add_cfdx_test(test_production_s2s_energy_outer_loop_vv tests/validation/test_production_s2s_energy_outer_loop_vv.cpp)
    add_cfdx_test(test_production_buoyancy_outer_loop_vv tests/validation/test_production_buoyancy_outer_loop_vv.cpp)
    add_cfdx_test(test_buoyancy_acceleration_contract tests/unit/test_buoyancy_acceleration_contract.cpp)
    add_cfdx_test(test_natural_convection_de_vahl_davis tests/validation/test_natural_convection_de_vahl_davis.cpp)
    add_cfdx_test(test_radiation_vv tests/validation/test_radiation_vv.cpp)
    add_cfdx_test(test_s2s_radiation_vv tests/validation/test_s2s_radiation_vv.cpp)
    add_cfdx_test(test_s2s_radiosity_verified tests/unit/test_s2s_radiosity_verified.cpp)
    add_cfdx_test(test_s2s_area_scale_reciprocity tests/unit/test_s2s_area_scale_reciprocity.cpp)
    set_tests_properties(test_s2s_area_scale_reciprocity PROPERTIES
        LABELS "thermal;validation;regression")
    set_tests_properties(
        test_buoyancy_acceleration_contract test_s2s_radiosity_verified
        PROPERTIES LABELS "phase13;thermal;regression")
    add_cfdx_test(test_thermal_radiation_model_matrix tests/validation/test_thermal_radiation_model_matrix.cpp)
    add_cfdx_test(test_thermal_radiation_regression tests/validation/test_thermal_radiation_regression.cpp)
    add_cfdx_test(test_thermal_challenge_vv tests/validation/test_thermal_challenge_vv.cpp)
    add_cfdx_test(test_thermophysical_models_vv tests/validation/test_thermophysical_models_vv.cpp)
    set_tests_properties(
        test_ghia_cavity_quick
        test_couette_quick
        test_poiseuille_quick
        test_mms_scalar_diffusion
        test_cht_validation
        test_thermal_vv
        test_radiation_vv
        test_s2s_radiation_vv
        PROPERTIES LABELS "qualification;validation")
    set_tests_properties(test_couette_quick test_ghia_cavity_quick
        PROPERTIES LABELS "qualification;validation;sanitizer-slow")

    add_test(NAME test_turbulence_qualification_matrix
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/scripts/validate_turbulence_qualification_matrix.py
                ${CMAKE_SOURCE_DIR}/docs/validation/TURBULENCE_QUALIFICATION_MATRIX.json)
    set_tests_properties(test_turbulence_qualification_matrix PROPERTIES
        LABELS "qualification;validation;turbulence")

    # Engineering qualification registry contract. This is intentionally a
    # metadata gate: numerical qualification remains the responsibility of
    # the executable case and its retained calculation evidence.
    if(Python3_Interpreter_FOUND)
        add_test(NAME test_cfdx_qualification_registry
            COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/scripts/validate_qualification_registry.py
                    ${CMAKE_SOURCE_DIR}/docs/validation/CFDX_QUALIFICATION_REGISTRY.json)
        set_tests_properties(test_cfdx_qualification_registry PROPERTIES
            LABELS "qualification;validation")
        # Keep the evidence verifier's mutation tests: a physically unproved
        # NACA result must not be promoted only because its executable exits 0.
        add_test(NAME test_cfdx_qualification_evidence_selftest
            COMMAND ${Python3_EXECUTABLE}
                    ${CMAKE_SOURCE_DIR}/tests/python/test_qualification_evidence_gate.py)
        set_tests_properties(test_cfdx_qualification_evidence_selftest PROPERTIES
            LABELS "qualification;validation;selftest" TIMEOUT 30)
        add_test(NAME test_three_mesh_physical_gate_selftest
            COMMAND ${Python3_EXECUTABLE} -m unittest discover
                    -s ${CMAKE_SOURCE_DIR}/tests/python
                    -p test_qualify_mesh_series.py)
        set_tests_properties(test_three_mesh_physical_gate_selftest PROPERTIES
            LABELS "qualification;validation;selftest")
    endif()

    # Phase 13 verification labels. The campaign driver selects these tests
    # without conflating unit/regression coverage with numerical verification.
    set_tests_properties(test_backend_equivalence test_n13_restart_equivalence
        PROPERTIES LABELS "phase13;validation;n13")
    set_tests_properties(test_mms_scalar_diffusion
        test_m1_m4_validation test_m2_m4_solver_validation test_cht_validation
        test_thermal_vv test_radiation_vv test_s2s_radiation_vv test_thermal_radiation_model_matrix
        test_thermal_challenge_vv
        test_phase10_turbulence_hardening test_thermophysical_models_vv
        test_analytical_benchmarks test_benchmark_matrix
        test_level_b_reference_benchmarks test_level_c_coupled_verification
        test_steady_incompressible_solver test_matrix_free_fv_operator
        test_temporal_physics test_core_temporal
        PROPERTIES LABELS "phase13;validation")
    add_cfdx_test(test_schur_infrastructure tests/unit/test_schur_infrastructure.cpp)
    add_cfdx_test(test_exact_schur tests/unit/test_exact_schur.cpp)
    add_cfdx_test(test_n9_schur_oracle tests/unit/test_n9_schur_oracle.cpp)
    add_cfdx_test(test_augmented_lagrangian_schur_oracle tests/unit/test_augmented_lagrangian_schur_oracle.cpp)
    add_cfdx_test(test_simplerc_schur tests/unit/test_simplerc_schur.cpp)
    add_cfdx_test(test_lsc_bfbt_schur tests/unit/test_lsc_bfbt_schur.cpp)
    add_cfdx_test(test_pcd_schur tests/unit/test_pcd_schur.cpp)
    add_cfdx_test(test_sst_jfnk_v22 tests/unit/test_sst_jfnk_v22.cpp)
    add_cfdx_test(test_sst_wall_owner_sync_v21 tests/unit/test_sst_wall_owner_sync_v21.cpp)
    add_cfdx_test(test_sst_anderson_v20 tests/unit/test_sst_anderson_v20.cpp)
    add_cfdx_test(test_sst_equilibrated_v19 tests/unit/test_sst_equilibrated_v19.cpp)
    add_cfdx_test(test_sst_wall_owner_v18 tests/unit/test_sst_wall_owner_v18.cpp)
    add_cfdx_test(test_pcd_fp_equilibration tests/unit/test_pcd_fp_equilibration.cpp)
    add_cfdx_test(test_pcd_fp_bisided_basis_v13 tests/unit/test_pcd_fp_bisided_basis_v13.cpp)
    add_cfdx_test(test_global_nonlinear_acceptance_v13 tests/unit/test_global_nonlinear_acceptance_v13.cpp)
    add_cfdx_test(test_pcd_bilateral_deflation_v14 tests/unit/test_pcd_bilateral_deflation_v14.cpp)
    add_cfdx_test(test_pcd_full_rank_action_v15 tests/unit/test_pcd_full_rank_action_v15.cpp)
    add_cfdx_test(test_pcd_fp_refinement_v16 tests/unit/test_pcd_fp_refinement_v16.cpp)
    add_cfdx_test(test_coupled_block_residual_v16 tests/unit/test_coupled_block_residual_v16.cpp)
    add_cfdx_test(test_coupled_matrix_capture_v16 tests/unit/test_coupled_matrix_capture_v16.cpp)
    add_cfdx_test(test_coupled_monolithic_ilut_v16 tests/unit/test_coupled_monolithic_ilut_v16.cpp)
    add_cfdx_test(test_sst_kqr_wall_v16 tests/unit/test_sst_kqr_wall_v16.cpp)
    add_cfdx_test(test_global_nonlinear_contraction_v14 tests/unit/test_global_nonlinear_contraction_v14.cpp)
    add_cfdx_test(test_sst_wall_triplet_cell_audit_v13 tests/unit/test_sst_wall_triplet_cell_audit_v13.cpp)
    add_cfdx_test(test_sst_wall_triplet_v15 tests/unit/test_sst_wall_triplet_v15.cpp)
    add_cfdx_test(test_sst_wall_operator_v17 tests/unit/test_sst_wall_operator_v17.cpp)
    add_cfdx_test(test_sst_fp64_stall_v14 tests/unit/test_sst_fp64_stall_v14.cpp)
    add_cfdx_test(test_pcd_fp_strong_component_anchor tests/unit/test_pcd_fp_strong_component_anchor.cpp)
    set_tests_properties(test_pcd_fp_strong_component_anchor PROPERTIES LABELS "pcd;linalg;qualification")
    # V38 read-only pressure Schur operator capture. No experimental
    # preconditioner or physical threshold is activated by this test.
    if(CFDX_ENABLE_PCD_V38_DENSE_AUDIT_TESTS)
        if(NOT Python3_Interpreter_FOUND)
            message(FATAL_ERROR "V38 dense Schur audit needs a Python interpreter")
        endif()
        execute_process(
            COMMAND ${Python3_EXECUTABLE} -c "import numpy, scipy"
            RESULT_VARIABLE CFDX_V38_SCIPY_AVAILABLE
            OUTPUT_QUIET ERROR_QUIET)
        if(NOT CFDX_V38_SCIPY_AVAILABLE EQUAL 0)
            message(FATAL_ERROR "V38 dense Schur audit requires numpy and scipy")
        endif()
        add_test(NAME test_diagnose_pcd_schur_v38
            COMMAND ${Python3_EXECUTABLE}
                ${CMAKE_SOURCE_DIR}/tests/python/test_diagnose_pcd_schur_v38.py)
        set_tests_properties(test_diagnose_pcd_schur_v38 PROPERTIES
            LABELS "pcd;diagnostic;regression;scipy" TIMEOUT 40)
        add_test(NAME test_diagnose_pcd_orientations_v39
            COMMAND ${Python3_EXECUTABLE}
                ${CMAKE_SOURCE_DIR}/tests/python/test_diagnose_pcd_orientations_v39.py)
        set_tests_properties(test_diagnose_pcd_orientations_v39 PROPERTIES
            LABELS "pcd;diagnostic;regression;scipy" TIMEOUT 40)
    endif()

    if(Python3_Interpreter_FOUND)
        add_test(NAME test_bfs_global_merit_period_v42
            COMMAND ${Python3_EXECUTABLE}
                ${CMAKE_SOURCE_DIR}/tests/python/test_bfs_outer_period_v42.py)
        set_tests_properties(test_bfs_global_merit_period_v42
            PROPERTIES LABELS "bfs;global;v42;regression;diagnostic" TIMEOUT 15)
        add_test(NAME test_bfs_pcd_recovery_evidence_v42
            COMMAND ${Python3_EXECUTABLE}
                ${CMAKE_SOURCE_DIR}/tests/python/test_audit_bfs_pcd_recovery_v42.py)
        set_tests_properties(test_bfs_pcd_recovery_evidence_v42
            PROPERTIES LABELS "bfs;pcd;v42;regression;diagnostic" TIMEOUT 15)
    endif()
    add_cfdx_test(test_sst_two_cycle_v41 tests/unit/test_sst_two_cycle_v41.cpp)
    if(Python3_Interpreter_FOUND)
        add_test(NAME test_bfs_outer_fields_v43
            COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/tests/python/test_bfs_outer_fields_v43.py)
        set_tests_properties(test_bfs_outer_fields_v43 PROPERTIES
            LABELS "bfs;coupled;sst;v43;regression;diagnostic;quick" TIMEOUT 20)
    endif()
    add_cfdx_test(test_coupled_outer_step_v43 tests/unit/test_coupled_outer_step_v43.cpp)
    if(Python3_Interpreter_FOUND)
        add_test(NAME test_compare_bfs_period4_v44
            COMMAND ${Python3_EXECUTABLE}
                ${CMAKE_CURRENT_SOURCE_DIR}/tests/python/test_compare_bfs_period4_v44.py)
        set_tests_properties(test_compare_bfs_period4_v44 PROPERTIES
            LABELS "bfs;sst;coupled;experimental;regression;diagnostic" TIMEOUT 20)
    endif()
    if(Python3_Interpreter_FOUND)
        add_test(NAME test_bfs_v45_evidence
            COMMAND ${Python3_EXECUTABLE}
                ${CMAKE_CURRENT_SOURCE_DIR}/tests/python/test_bfs_v45_evidence.py)
        set_tests_properties(test_bfs_v45_evidence PROPERTIES
            LABELS "bfs;sst;coupled;v45;forensics;regression" TIMEOUT 20)
    endif()
    if(Python3_Interpreter_FOUND)
        add_test(NAME test_bfs_v45_momentum_evidence
            COMMAND ${Python3_EXECUTABLE}
                ${CMAKE_CURRENT_SOURCE_DIR}/tests/python/test_bfs_v45_momentum_hotspots.py)
        set_tests_properties(test_bfs_v45_momentum_evidence PROPERTIES
            LABELS "bfs;sst;coupled;v45;forensics;regression" TIMEOUT 20)
    endif()
    add_cfdx_test(test_coupled_zero_step_flux_v47
        tests/unit/test_coupled_zero_step_flux_v47.cpp)
    set_tests_properties(test_coupled_zero_step_flux_v47 PROPERTIES
        LABELS "bfs;coupled;rhie_chow;v47;diagnostic;regression" TIMEOUT 20)
    # Self-contained V48 coefficient-homotopy contract. No large solver TU.
    # V49: bounded, read-only native flux fixed point (no production gate).
    if(Python3_Interpreter_FOUND)
        add_test(NAME test_bfs_native_rc_v49_forensics
            COMMAND ${Python3_EXECUTABLE}
                ${CMAKE_SOURCE_DIR}/tests/python/test_bfs_native_rc_v49.py)
        set_tests_properties(test_bfs_native_rc_v49_forensics PROPERTIES
            LABELS "bfs;rhie_chow;v49;regression;diagnostic" TIMEOUT 20)
    endif()
    if(Python3_Interpreter_FOUND)
        add_test(NAME test_bfs_native_six_v50_forensics
            COMMAND ${Python3_EXECUTABLE}
                ${CMAKE_SOURCE_DIR}/tests/python/test_bfs_native_six_v50.py)
        set_tests_properties(test_bfs_native_six_v50_forensics PROPERTIES
            LABELS "bfs;coupled;v50;regression;diagnostic" TIMEOUT 20)
    endif()
    # V50: a signed six-field FV residual vector assembled on ONE native flux.
    # This is diagnostic storage and an oracle contract, not a new convergence
    # gate or an activated production Newton method.
    if(Python3_Interpreter_FOUND)
        add_test(NAME test_bfs_fphys_v51_forensics
            COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/tests/python/test_bfs_fphys_v51.py)
        set_tests_properties(test_bfs_fphys_v51_forensics PROPERTIES
            LABELS "bfs;v51;nonlinear;forensics" TIMEOUT 20)
    endif()
    # Lightweight, independent radiation research oracles; neither exercises
    # nor certifies the production DOM solve.
    add_cfdx_test(test_dom_v51_anderson_math tests/validation/test_dom_v51_anderson_math.cpp)
    add_cfdx_test(test_dom_layered_oracle_v52 tests/validation/test_dom_layered_oracle_v52.cpp)
    set_tests_properties(test_dom_v51_anderson_math test_dom_layered_oracle_v52
        PROPERTIES LABELS "radiation;research;oracle;quick" TIMEOUT 20)
    if(Python3_Interpreter_FOUND)
        add_test(NAME test_audit_v52_six_schur
            COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/tests/python/test_audit_v52_six_schur.py)
        set_tests_properties(test_audit_v52_six_schur PROPERTIES
            LABELS "bfs;coupled;schur;v52;regression" TIMEOUT 20)
    endif()
    if(Python3_Interpreter_FOUND)
        add_test(NAME test_audit_v52_frozen_jfnk
            COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/tests/python/test_audit_v52_frozen_jfnk.py)
        set_tests_properties(test_audit_v52_frozen_jfnk PROPERTIES
            LABELS "bfs;coupled;schur;newton;v52;regression" TIMEOUT 20)
    endif()
    if(Python3_Interpreter_FOUND)
        add_test(NAME test_audit_v53_global_block
            COMMAND ${Python3_EXECUTABLE}
                ${CMAKE_SOURCE_DIR}/tests/python/test_audit_v53_global_block.py)
        set_tests_properties(test_audit_v53_global_block PROPERTIES
            LABELS "bfs;coupled;schur;jfnk;v53;regression" TIMEOUT 20)
    endif()
    if(Python3_Interpreter_FOUND)
        add_test(NAME test_audit_v54_krylov
            COMMAND ${Python3_EXECUTABLE}
                ${CMAKE_SOURCE_DIR}/tests/python/test_audit_v54_krylov.py)
        set_tests_properties(test_audit_v54_krylov PROPERTIES
            LABELS "bfs;jfnk;v54;fail_closed;regression" TIMEOUT 20)
    endif()
    add_cfdx_test(test_frozen_physical_jacobian_v54 tests/unit/test_frozen_physical_jacobian_v54.cpp)
    add_cfdx_test(test_convective_face_tangent_v55 tests/unit/test_convective_face_tangent_v55.cpp)
    # V56: identical production limiter kernel and branch-aware face tangent.
    if(Python3_Interpreter_FOUND)
        add_test(NAME test_audit_v56_tangent
            COMMAND ${Python3_EXECUTABLE}
                ${CMAKE_SOURCE_DIR}/tests/python/test_audit_v56_tangent.py)
        set_tests_properties(test_audit_v56_tangent PROPERTIES
            LABELS "bfs;fv;tangent;v56;fail_closed" TIMEOUT 20)
    endif()
    add_cfdx_test(test_convective_limited_tangent_v56
        tests/unit/test_convective_limited_tangent_v56.cpp)
    add_executable(test_bfs152_face_tangent_v56
        tests/unit/test_bfs152_face_tangent_v56.cpp)
    target_link_libraries(test_bfs152_face_tangent_v56 PRIVATE cfdx_core)
    add_test(NAME test_bfs152_face_tangent_v56
        COMMAND test_bfs152_face_tangent_v56
                ${CMAKE_SOURCE_DIR}/tests/data/bfs152_mesh_v56.dat)
    set_tests_properties(test_convective_limited_tangent_v56
        PROPERTIES LABELS "bfs;fv;tangent;v56;regression" TIMEOUT 20)
    set_tests_properties(test_bfs152_face_tangent_v56
        PROPERTIES LABELS "bfs;fv;tangent;v56;mesh" TIMEOUT 120)
    set_property(TEST test_bfs152_face_tangent_v56 PROPERTY
        WORKING_DIRECTORY "${CMAKE_SOURCE_DIR}")
    # Real BFS152 HDF5 topology preserved as a text fixture; only the test
    # fields, not the connectivity or geometry, are synthetic.
    set_property(TEST test_bfs152_face_tangent_v56 PROPERTY
        PASS_REGULAR_EXPRESSION "V56_BFS152_FACE_AUDIT")
    if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
        target_compile_options(test_bfs152_face_tangent_v56 PRIVATE -O0 -g0)
    endif()
    set_property(TEST test_bfs152_face_tangent_v56 PROPERTY
        REQUIRED_FILES "${CMAKE_SOURCE_DIR}/tests/data/bfs152_mesh_v56.dat")

    set_tests_properties(test_convective_face_tangent_v55 PROPERTIES LABELS "bfs;momentum;branch;v55;regression" TIMEOUT 20)
    set_tests_properties(test_frozen_physical_jacobian_v54 PROPERTIES
        LABELS "bfs;jfnk;v54;fidelity;regression" TIMEOUT 120)
    # Header-heavy forensic test only: fast compilation, never a perf claim.
    if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
        target_compile_options(test_frozen_physical_jacobian_v54 PRIVATE -O0 -g0)
    endif()
    if(Python3_Interpreter_FOUND)
        add_test(NAME test_audit_v57_six_schur
            COMMAND ${Python3_EXECUTABLE}
                ${CMAKE_SOURCE_DIR}/tests/python/test_audit_v57_six_schur.py)
        set_tests_properties(test_audit_v57_six_schur PROPERTIES
            LABELS "bfs;jfnk;v57;fail_closed;mutation" TIMEOUT 30)
    endif()
    # V57: read-only chain-rule stages and true residual at every Krylov direction.
    add_cfdx_test(test_physical_chain_tangent_v57
        tests/unit/test_physical_chain_tangent_v57.cpp)
    add_cfdx_test(test_krylov_truth_v57
        tests/unit/test_krylov_truth_v57.cpp)
    add_cfdx_test(test_hybrid_physical_jv_v57
        tests/unit/test_hybrid_physical_jv_v57.cpp)
    set_tests_properties(test_physical_chain_tangent_v57 test_krylov_truth_v57
        test_hybrid_physical_jv_v57
        PROPERTIES LABELS "bfs;fphys;v57;fail_closed" TIMEOUT 40)
    if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
        target_compile_options(test_physical_chain_tangent_v57 PRIVATE -O0 -g0)
        target_compile_options(test_krylov_truth_v57 PRIVATE -O0 -g0)
        target_compile_options(test_hybrid_physical_jv_v57 PRIVATE -O0 -g0)
    endif()
    if(Python3_Interpreter_FOUND)
        add_test(NAME test_audit_v58_branches
            COMMAND ${Python3_EXECUTABLE}
                ${CMAKE_SOURCE_DIR}/tests/python/test_audit_v58_branches.py)
        set_tests_properties(test_audit_v58_branches PROPERTIES
            LABELS "bfs;v58;branch;fail_closed" TIMEOUT 20)
    endif()
    if(Python3_Interpreter_FOUND)
        add_test(NAME test_audit_v58_krylov_branches
            COMMAND ${Python3_EXECUTABLE}
                ${CMAKE_SOURCE_DIR}/tests/python/test_audit_v58_krylov_branches.py)
        set_tests_properties(test_audit_v58_krylov_branches PROPERTIES
            LABELS "bfs;v58;branch;krylov;fail_closed" TIMEOUT 20)
    endif()
    # V58: reproducible one-sided physical face-flux branch oracle on
    # real BFS152 connectivity; synthetic scalar/flux fields only.
    add_executable(test_convective_branch_oracle_v58
        tests/unit/test_convective_branch_oracle_v58.cpp)
    target_link_libraries(test_convective_branch_oracle_v58 PRIVATE cfdx_core)
    if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
        target_compile_options(test_convective_branch_oracle_v58 PRIVATE -O0 -g0)
    endif()
    add_test(NAME test_convective_branch_oracle_v58
        COMMAND test_convective_branch_oracle_v58
                ${CMAKE_SOURCE_DIR}/tests/data/bfs152_mesh_v56.dat)
    set_tests_properties(test_convective_branch_oracle_v58 PROPERTIES
        LABELS "bfs;fv;branch;v58;fail_closed" TIMEOUT 120
        PASS_REGULAR_EXPRESSION "V58_BFS152_BRANCH_PASS")
    # V61: opt-in, two-scale Richardson frozen 6N Jacobian. Detect actual
    # multiple-branch kinks before attempting Arnoldi; never enable by default.
    add_cfdx_test(test_frozen_richardson_v61
        tests/unit/test_frozen_richardson_v61.cpp)
    set_tests_properties(test_frozen_richardson_v61 PROPERTIES
        LABELS "bfs;jfnk;sst;v61;fidelity;fail_closed" TIMEOUT 60)
    if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
        target_compile_options(test_frozen_richardson_v61 PRIVATE -O0 -g0)
    endif()
    # V62: a single reproducible perturbation picks the active set for all
    # Jacobian columns; base Fphys and every Newton acceptance veto are intact.
    add_cfdx_test(test_common_active_set_anchor_v62
        tests/unit/test_common_active_set_anchor_v62.cpp)
    set_tests_properties(test_common_active_set_anchor_v62 PROPERTIES
        LABELS "bfs;sst;jfnk;v62;active_set;fail_closed" TIMEOUT 60)
    if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
        target_compile_options(test_common_active_set_anchor_v62 PRIVATE -O0 -g0)
    endif()
    add_cfdx_test(test_physical_remainder_rates_v61
        tests/unit/test_physical_remainder_rates_v61.cpp)
    set_tests_properties(test_physical_remainder_rates_v61 PROPERTIES
        LABELS "bfs;sst;rhie_chow;v61;multirate;fail_closed" TIMEOUT 30)
    if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
        target_compile_options(test_physical_remainder_rates_v61 PRIVATE -O0 -g0)
    endif()
    # PCD 4N exact-Schur SciPy audit is optionally registered for short CI.
    # The real captured BFS matrices are provided separately as evidence,
    # never read from a hidden developer path during an ordinary unit test.
    option(CFDX_ENABLE_PCD_V61_FORENSIC_TESTS
        "Register optional SciPy exact-saddle PCD audit tests" OFF)
    if(CFDX_ENABLE_PCD_V61_FORENSIC_TESTS)
        if(NOT Python3_Interpreter_FOUND)
            message(FATAL_ERROR "V61 PCD oracle needs Python3")
        endif()
        execute_process(
            COMMAND ${Python3_EXECUTABLE} -c "import numpy, scipy"
            RESULT_VARIABLE CFDX_V61_SCIPY_OK OUTPUT_QUIET ERROR_QUIET)
        if(NOT CFDX_V61_SCIPY_OK EQUAL 0)
            message(FATAL_ERROR "V61 PCD oracle requires numpy+scipy")
        endif()
        add_test(NAME test_pcd_v61_exact_schur_oracle
            COMMAND ${Python3_EXECUTABLE} -m unittest -q
                tests.python.test_pcd_v61_exact_schur_oracle)
        set_tests_properties(test_pcd_v61_exact_schur_oracle PROPERTIES
            LABELS "pcd;bfs;schur;v61;forensic;fail_closed" TIMEOUT 30)
        set_property(TEST test_pcd_v61_exact_schur_oracle PROPERTY
            WORKING_DIRECTORY "${CMAKE_SOURCE_DIR}")
    endif()
    # V62: only a fail-closed, bounded algebraic baseline for PCD. The six
    # production Schur names are never relabelled as successful by this oracle.
    if(Python3_Interpreter_FOUND)
        add_test(NAME test_pcd_v62_selfp_reference
            COMMAND ${Python3_EXECUTABLE} -m unittest -q
                tests.python.test_pcd_v62_selfp_reference)
        set_tests_properties(test_pcd_v62_selfp_reference PROPERTIES
            LABELS "bfs;pcd;schur;v62;forensic;fail_closed" TIMEOUT 60)
        set_property(TEST test_pcd_v62_selfp_reference PROPERTY
            WORKING_DIRECTORY "${CMAKE_SOURCE_DIR}")
    endif()
    # V63: native seventh selfp/ILU0 Schur (separate from the six historical
    # variants) and colored sparse six-field Fphys Jacobian. No default enable.
    add_cfdx_test(test_native_selfp_schur_v63
        tests/unit/test_native_selfp_schur_v63.cpp)
    add_cfdx_test(test_sparse_local_physical_jacobian_v63
        tests/unit/test_sparse_local_physical_jacobian_v63.cpp)
    set_tests_properties(test_native_selfp_schur_v63
        test_sparse_local_physical_jacobian_v63 PROPERTIES
        LABELS "bfs;coupled;sst;v63;experimental;fail_closed" TIMEOUT 30)
    if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
        target_compile_options(test_sparse_local_physical_jacobian_v63
            PRIVATE -O0 -g0)
    endif()
    add_executable(cfdx_native_selfp_replay_v63 EXCLUDE_FROM_ALL
        tools/diagnostics/cfdx_native_selfp_replay_v63.cpp)
    target_link_libraries(cfdx_native_selfp_replay_v63 PRIVATE cfdx_core)
    if(Python3_Interpreter_FOUND)
        add_test(NAME test_native_selfp_v63_contract
            COMMAND ${Python3_EXECUTABLE} -m unittest -q
                tests.python.test_native_selfp_v63_contract)
        set_tests_properties(test_native_selfp_v63_contract PROPERTIES
            LABELS "bfs;schur;v63;fail_closed" TIMEOUT 20)
        set_property(TEST test_native_selfp_v63_contract PROPERTY
            WORKING_DIRECTORY "${CMAKE_SOURCE_DIR}")
    endif()
    # V60: independent decomposition of physical Jv with fresh RC/rAU/SST.
    add_cfdx_test(test_physical_remainder_audit_v60
        tests/unit/test_physical_remainder_audit_v60.cpp)
    set_tests_properties(test_physical_remainder_audit_v60 PROPERTIES
        LABELS "bfs;jfnk;sst;rhie_chow;v60;diagnostic;fail_closed" TIMEOUT 30)
    if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
        target_compile_options(test_physical_remainder_audit_v60 PRIVATE -O0 -g0)
    endif()
    # V59: generalized SOU branch is frozen at the physical base; its test
    # uses actual BFS152 connectivity but synthetic velocity directions.
    add_executable(test_frozen_sou_active_set_v59
        tests/unit/test_frozen_sou_active_set_v59.cpp)
    target_link_libraries(test_frozen_sou_active_set_v59 PRIVATE cfdx_core)
    if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
        target_compile_options(test_frozen_sou_active_set_v59 PRIVATE -O0 -g0)
    endif()
    add_test(NAME test_frozen_sou_active_set_v59
        COMMAND test_frozen_sou_active_set_v59
            ${CMAKE_SOURCE_DIR}/tests/data/bfs152_mesh_v56.dat)
    set_tests_properties(test_frozen_sou_active_set_v59 PROPERTIES
        LABELS "bfs;sst;coupled;frozen_active_set;v59;regression" TIMEOUT 120
        PASS_REGULAR_EXPRESSION "V59_FROZEN_SOU_PASS")
    add_cfdx_test(test_global_jv_linearity_v53 tests/unit/test_global_jv_linearity_v53.cpp)
    set_tests_properties(test_global_jv_linearity_v53 PROPERTIES
        LABELS "bfs;coupled;jfnk;v53;regression" TIMEOUT 25)
    add_cfdx_test(test_global_sst_block_v53 tests/unit/test_global_sst_block_v53.cpp)
    set_tests_properties(test_global_sst_block_v53 PROPERTIES
        LABELS "bfs;sst;coupled;jfnk;v53;regression" TIMEOUT 45)
    add_cfdx_test(test_global_physical_newton_v52 tests/unit/test_global_physical_newton_v52.cpp)
    set_tests_properties(test_global_physical_newton_v52 PROPERTIES
        LABELS "bfs;coupled;newton;v52;experimental;regression" TIMEOUT 60)
    add_cfdx_test(test_physical_six_candidate_v51 tests/unit/test_physical_six_candidate_v51.cpp)
    set_tests_properties(test_physical_six_candidate_v51 PROPERTIES
        LABELS "bfs;v51;nonlinear;regression" TIMEOUT 20)
    add_executable(test_state_only_six_residual_v50
        tests/unit/test_state_only_six_residual_v50.cpp)
    target_include_directories(test_state_only_six_residual_v50 PRIVATE ${CMAKE_SOURCE_DIR}/src)
    add_test(NAME test_state_only_six_residual_v50 COMMAND test_state_only_six_residual_v50)
    set_tests_properties(test_state_only_six_residual_v50 PROPERTIES
        LABELS "bfs;coupled;v50;regression;diagnostic" TIMEOUT 20)
    add_executable(test_state_only_rhie_chow_v49
        tests/unit/test_state_only_rhie_chow_v49.cpp)
    target_include_directories(test_state_only_rhie_chow_v49 PRIVATE ${CMAKE_SOURCE_DIR}/src)
    add_test(NAME test_state_only_rhie_chow_v49 COMMAND test_state_only_rhie_chow_v49)
    set_tests_properties(test_state_only_rhie_chow_v49 PROPERTIES
        LABELS "bfs;rhie_chow;v49;regression;diagnostic" TIMEOUT 20)
    add_executable(test_coupled_flux_homotopy_v48
        tests/unit/test_coupled_flux_homotopy_v48.cpp)
    target_include_directories(test_coupled_flux_homotopy_v48 PRIVATE ${CMAKE_SOURCE_DIR}/src)
    add_test(NAME test_coupled_flux_homotopy_v48 COMMAND test_coupled_flux_homotopy_v48)
    set_tests_properties(test_coupled_flux_homotopy_v48 PROPERTIES
        LABELS "bfs;coupled;rhie_chow;v48;regression;quick" TIMEOUT 20)
    if(Python3_Interpreter_FOUND)
        add_test(NAME test_bfs_homotopy_v48_forensics
            COMMAND ${Python3_EXECUTABLE}
                ${CMAKE_SOURCE_DIR}/tests/python/test_bfs_homotopy_v48.py)
        set_tests_properties(test_bfs_homotopy_v48_forensics PROPERTIES
            LABELS "bfs;coupled;rhie_chow;v48;forensics;quick" TIMEOUT 20)
    endif()
    add_cfdx_test(test_coupled_composite_backtracking_v47
        tests/unit/test_coupled_composite_backtracking_v47.cpp)
    set_tests_properties(test_coupled_composite_backtracking_v47 PROPERTIES
        LABELS "bfs;sst;coupled;v47;experimental;regression" TIMEOUT 20)
    if(Python3_Interpreter_FOUND)
        add_test(NAME test_bfs_v47_backtracking_evidence
            COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/tests/python/test_bfs_v47_backtracking_evidence.py)
        set_tests_properties(test_bfs_v47_backtracking_evidence PROPERTIES
            LABELS "bfs;sst;coupled;v47;forensics;regression" TIMEOUT 20)
    endif()
    add_cfdx_test(test_post_sst_face_forensics_v46 tests/unit/test_post_sst_face_forensics_v46.cpp)
    if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
        # Header-heavy forensic fixture: compile speed only, no performance qualification.
        target_compile_options(test_post_sst_face_forensics_v46 PRIVATE -O0 -g0)
    endif()
    set_tests_properties(test_post_sst_face_forensics_v46 PROPERTIES
        LABELS "bfs;momentum;v46;regression;diagnostic" TIMEOUT 30)
    if(Python3_Interpreter_FOUND)
        add_test(NAME test_bfs_v46_face_evidence
            COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/tests/python/test_bfs_v46_face_evidence.py)
        set_tests_properties(test_bfs_v46_face_evidence PROPERTIES
            LABELS "bfs;momentum;v46;regression;diagnostic" TIMEOUT 20)
    endif()
    add_cfdx_test(test_post_sst_momentum_hotspot_v45 tests/unit/test_post_sst_momentum_hotspot_v45.cpp)
    set_tests_properties(test_post_sst_momentum_hotspot_v45 PROPERTIES
        LABELS "bfs;coupled;sst;v45;forensics;regression" TIMEOUT 20)
    add_cfdx_test(test_coupled_phase_escape_v45 tests/unit/test_coupled_phase_escape_v45.cpp)
    set_tests_properties(test_coupled_phase_escape_v45 PROPERTIES
        LABELS "bfs;coupled;sst;v45;regression;experimental;quick" TIMEOUT 20)
    add_cfdx_test(test_coupled_full_period_v44 tests/unit/test_coupled_full_period_v44.cpp)
    set_tests_properties(test_coupled_full_period_v44 PROPERTIES
        LABELS "bfs;sst;coupled;experimental;regression" TIMEOUT 20)
    set_tests_properties(test_coupled_outer_step_v43 PROPERTIES
        LABELS "bfs;coupled;v43;regression;quick" TIMEOUT 20)
    add_cfdx_test(test_outer_field_period_v43 tests/unit/test_outer_field_period_v43.cpp)
    set_tests_properties(test_outer_field_period_v43 PROPERTIES
        LABELS "bfs;coupled;sst;v43;regression;diagnostic;quick" TIMEOUT 20)
    add_cfdx_test(test_sst_stall_forensics_v42 tests/unit/test_sst_stall_forensics_v42.cpp)
    add_cfdx_test(test_pcd_blocklocal_recovery_v42 tests/unit/test_pcd_blocklocal_recovery_v42.cpp)
    set_tests_properties(test_sst_stall_forensics_v42 test_pcd_blocklocal_recovery_v42
        PROPERTIES LABELS "bfs;sst;pcd;v42;regression;diagnostic" TIMEOUT 30)
    if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
        # Header-heavy diagnostic tests: no performance assertions are made.
        target_compile_options(test_sst_stall_forensics_v42 PRIVATE -O0 -g0)
        target_compile_options(test_pcd_blocklocal_recovery_v42 PRIVATE -O0 -g0)
    endif()
    if(Python3_Interpreter_FOUND)
        add_test(NAME test_bfs_v41_forensics
            COMMAND ${Python3_EXECUTABLE}
                ${CMAKE_SOURCE_DIR}/tests/python/test_bfs_v41_forensics.py)
        set_tests_properties(test_bfs_v41_forensics PROPERTIES
            LABELS "bfs;sst;v41;regression;diagnostic" TIMEOUT 20)
    endif()
    set_tests_properties(test_sst_two_cycle_v41 PROPERTIES LABELS
        "sst;v41;regression;experimental" TIMEOUT 20)
    add_cfdx_test(test_pcd_schur_row_audit_v40
        tests/unit/test_pcd_schur_row_audit_v40.cpp)
    add_cfdx_test(test_coupled_fingerprint_v40
        tests/unit/test_coupled_fingerprint_v40.cpp)
    set_tests_properties(test_pcd_schur_row_audit_v40
        test_coupled_fingerprint_v40 PROPERTIES
        LABELS "bfs;schur;pcd;diagnostic;regression" TIMEOUT 20)
    add_cfdx_test(test_global_joint_jv_v40
        tests/unit/test_global_joint_jv_v40.cpp)
    set_tests_properties(test_global_joint_jv_v40 PROPERTIES
        LABELS "bfs;coupled;jfnk;experimental;regression" TIMEOUT 20)
    if(Python3_Interpreter_FOUND)
        add_test(NAME test_bfs_two_grids_v40
            COMMAND ${Python3_EXECUTABLE}
              ${CMAKE_SOURCE_DIR}/tests/python/test_bfs_two_grids_v40.py)
        set_tests_properties(test_bfs_two_grids_v40 PROPERTIES
            LABELS "bfs;schur;diagnostic;regression" TIMEOUT 20)
        add_test(NAME test_bfs_schur_fingerprint_v40
            COMMAND ${Python3_EXECUTABLE}
              ${CMAKE_SOURCE_DIR}/tests/python/test_bfs_schur_fingerprint_v40.py)
        set_tests_properties(test_bfs_schur_fingerprint_v40 PROPERTIES
            LABELS "bfs;schur;diagnostic;regression" TIMEOUT 20)
    endif()
    add_cfdx_test(test_pcd_reverse_commutator_v39
        tests/unit/test_pcd_reverse_commutator_v39.cpp)
    set_tests_properties(test_pcd_reverse_commutator_v39 PROPERTIES
        LABELS "pcd;linalg;regression;experimental" TIMEOUT 20)
    add_cfdx_test(test_pcd_pressure_operator_capture_v38
        tests/unit/test_pcd_pressure_operator_capture_v38.cpp)
    set_tests_properties(test_pcd_pressure_operator_capture_v38 PROPERTIES
        LABELS "pcd;diagnostic;regression" TIMEOUT 30)

    add_cfdx_test(test_pcd_fp_replay tests/validation/test_pcd_fp_replay.cpp)
    add_cfdx_test(test_pcd_pressure_inflow_boundary tests/validation/test_pcd_pressure_inflow_boundary.cpp)
    set_tests_properties(test_pcd_fp_strong_component_anchor PROPERTIES LABELS "pcd;linalg;qualification")
    add_test(NAME test_pcd_fp_replay_capture COMMAND test_pcd_fp_replay --self-test)
    set_tests_properties(test_pcd_fp_replay_capture PROPERTIES LABELS "pcd;linalg;replay")
    add_cfdx_test(test_pressure_velocity_jacobian_certificate
        tests/unit/test_pressure_velocity_jacobian_certificate.cpp)
    add_cfdx_test(test_schur_inverse_quality_certificate
        tests/unit/test_schur_inverse_quality_certificate.cpp)
    add_cfdx_test(test_coupled_assembly_certificate
        tests/unit/test_coupled_assembly_certificate.cpp)
    add_cfdx_test(test_coupled_flux_equivalence_certificate
        tests/unit/test_coupled_flux_equivalence_certificate.cpp)
    add_cfdx_test(test_cell_overlapping_schwarz
        tests/unit/test_cell_overlapping_schwarz.cpp)
    add_cfdx_test(test_small_dense_schur_oracle
        tests/unit/test_small_dense_schur_oracle.cpp)
    add_cfdx_test(test_coupled_schur_selection tests/unit/test_coupled_schur_selection.cpp)
    add_cfdx_test(test_coupled_schur_action_guard tests/unit/test_coupled_schur_action_guard.cpp)
    add_cfdx_test(test_lsc_bfbt_schur_null_space tests/unit/test_lsc_bfbt_schur_null_space.cpp)
    add_cfdx_test(test_schur_approximation_comparison tests/unit/test_schur_approximation_comparison.cpp)
    add_cfdx_test(test_schur_quantitative_qualification tests/unit/test_schur_quantitative_qualification.cpp)
    add_cfdx_test(test_mgr_preconditioner tests/unit/test_mgr_preconditioner.cpp)
    add_cfdx_test(test_wall_distance_turbulence tests/unit/test_wall_distance_turbulence.cpp)
    add_cfdx_test(test_wall_turbulence_contract_guard tests/unit/test_wall_turbulence_contract_guard.cpp)
    set_tests_properties(test_wall_turbulence_contract_guard PROPERTIES
        LABELS "turbulence;validation;regression")
    add_cfdx_test(test_geometry_cache tests/unit/test_geometry_cache.cpp)
    add_cfdx_test(test_coupled_block_schur_amg tests/validation/test_coupled_block_schur_amg.cpp)
    add_cfdx_test(test_n8_schur_production_benchmark tests/validation/test_n8_schur_production_benchmark.cpp)
    add_cfdx_test(test_n8_schur_representative_cfd tests/validation/test_n8_schur_representative_cfd.cpp)
    add_cfdx_test(test_n8_schur_complete_krylov tests/validation/test_n8_schur_complete_krylov.cpp)
    add_cfdx_test(test_n8_amg_anisotropy_scaling tests/validation/test_n8_amg_anisotropy_scaling.cpp)
    add_cfdx_test(test_anisotropic_krylov_matrix tests/validation/test_anisotropic_krylov_matrix.cpp)
    add_cfdx_test(test_petsc_hypre_native_port_anisotropy tests/validation/test_petsc_hypre_native_port_anisotropy.cpp)
    add_cfdx_test(test_neumann_anisotropic_pressure_qualification tests/validation/test_neumann_anisotropic_pressure_qualification.cpp)
    set_tests_properties(test_neumann_anisotropic_pressure_qualification PROPERTIES LABELS "linalg;anisotropy;neumann;qualification" TIMEOUT 120)
    set_tests_properties(test_petsc_hypre_native_port_anisotropy PROPERTIES LABELS "linalg;anisotropy;native_port" TIMEOUT 90)
    set_tests_properties(test_anisotropic_krylov_matrix PROPERTIES LABELS "linalg;anisotropy;qualification" TIMEOUT 120)
    add_test(NAME test_amg_sparse_coarse_regression COMMAND test_anisotropic_krylov_matrix --coarse-stall)
    set_tests_properties(test_amg_sparse_coarse_regression PROPERTIES LABELS "linalg;anisotropy;regression" TIMEOUT 10)
    add_cfdx_test(test_n9_common_schur_qualification tests/validation/test_n9_common_schur_qualification.cpp)
    add_cfdx_test(test_n9_s10_pressure_reference_policies tests/validation/test_n9_s10_pressure_reference_policies.cpp)
    # Keep compilation of the large steady-solver integration oracle bounded.
    # This does not change optimization of the CFDX production library.
    if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
        target_compile_options(test_n9_s10_pressure_reference_policies PRIVATE -O0)
    endif()
    # Run each production Schur model as an independent physical test.
    # The 32x32 Ghia cavity is expensive for some preconditioners; splitting
    # the cases lets CI parallelize them without weakening any physical gate.
    add_executable(test_n9_physical_matrix tests/validation/test_n9_physical_matrix.cpp)
    if(CFDX_DIAGNOSTIC_FAST_COMPILE AND CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
        target_compile_options(test_n9_physical_matrix PRIVATE -O0 -g0)
    endif()
    target_link_libraries(test_n9_physical_matrix PRIVATE cfdx_core)
    target_include_directories(test_n9_physical_matrix PRIVATE ${CMAKE_SOURCE_DIR}/tests)
    foreach(schur_model IN ITEMS pcd lsc bfbt simple simplec)
        add_test(
            NAME test_n9_physical_matrix_${schur_model}
            COMMAND test_n9_physical_matrix --schur-model ${schur_model})
    endforeach()
    set_tests_properties(
        test_n9_physical_matrix_pcd
        test_n9_physical_matrix_lsc
        test_n9_physical_matrix_bfbt
        test_n9_physical_matrix_simple
        test_n9_physical_matrix_simplec
        PROPERTIES
            LABELS "n9;qualification;validation;long;validation-total"
            TIMEOUT 1800)
    # The unsharded full-matrix invocation keeps the controls the shards
    # deliberately skip: the five segregated algorithms on the shared
    # benchmarks, the cross-algorithm physical-equivalence gates and the
    # per-algorithm skew Couette campaign. It stays the declared
    # scripts/n9_physical_campaign.py campaign test and a long-validation
    # campaign; the workflow shards qualify the coupled Schur models in
    # parallel within their own budgets.
    add_test(NAME test_n9_physical_matrix COMMAND test_n9_physical_matrix)
    set_tests_properties(test_n9_physical_matrix PROPERTIES
        LABELS "n9;qualification;validation;long;validation-total"
        # The unsharded physical matrix reached this 1800 s deadline in the
        # 2026-10-28 total-validation run while the individual Schur shards
        # passed in 411-1462 s. Allow time for the cross-algorithm controls;
        # no convergence or physical acceptance criterion is changed.
        TIMEOUT 5400)
    set_tests_properties(test_n9_s10_pressure_reference_policies PROPERTIES
        LABELS "n9;qualification;validation;long;validation-total"
        TIMEOUT 300
        RUN_SERIAL TRUE)
    add_cfdx_test(test_n9_s9_rhie_chow_consistency tests/validation/test_n9_s9_rhie_chow_consistency.cpp)
    set_tests_properties(test_n9_s9_rhie_chow_consistency PROPERTIES
        LABELS "n9;qualification;validation;long;validation-total"
        TIMEOUT 300
        RUN_SERIAL TRUE)
    add_cfdx_test(test_n9_negative_diagnostics tests/validation/test_n9_negative_diagnostics.cpp)
    set_tests_properties(test_n9_negative_diagnostics PROPERTIES
        LABELS "n9;qualification;validation;validation-total;long"
        TIMEOUT 600
        RUN_SERIAL TRUE)
    if(CFDX_ENABLE_MPI AND MPI_FOUND)
        add_executable(test_mpi_partition tests/unit/test_mpi_partition.cpp)
        add_executable(test_n13_mpi_equivalence tests/validation/test_n13_mpi_equivalence.cpp)
        add_executable(test_mpi_deterministic tests/unit/test_mpi_deterministic.cpp)
        add_executable(test_mpi_fused_reduction tests/unit/test_mpi_fused_reduction.cpp)
        add_executable(test_mpi_krylov_reduction tests/unit/test_mpi_krylov_reduction.cpp)
        add_executable(test_phase8_mpi_poisson tests/validation/test_phase8_mpi_poisson.cpp)
        add_executable(test_n8_mpi_boundary tests/validation/test_n8_mpi_boundary.cpp)
        if(CFDX_ENABLE_PARALLEL_HDF5 AND HDF5_FOUND)
            add_executable(cfdx_mpi_poisson_restart apps/mpi_poisson_restart/main.cpp)
            target_link_libraries(cfdx_mpi_poisson_restart PRIVATE cfdx_core MPI::MPI_CXX)
            add_executable(test_phase5_distributed tests/unit/test_phase5_distributed.cpp)
            add_executable(test_phase5_restart_writer tests/unit/test_phase5_restart_writer.cpp)
            add_executable(test_phase5_restart_reader tests/unit/test_phase5_restart_reader.cpp)
            target_link_libraries(test_phase5_distributed PRIVATE cfdx_core MPI::MPI_CXX)
            target_link_libraries(test_phase5_restart_writer PRIVATE cfdx_core MPI::MPI_CXX)
            target_link_libraries(test_phase5_restart_reader PRIVATE cfdx_core MPI::MPI_CXX)
            target_include_directories(test_phase5_distributed PRIVATE ${CMAKE_SOURCE_DIR}/tests)
            target_include_directories(test_phase5_restart_writer PRIVATE ${CMAKE_SOURCE_DIR}/tests)
            target_include_directories(test_phase5_restart_reader PRIVATE ${CMAKE_SOURCE_DIR}/tests)
        endif()
        target_link_libraries(test_mpi_deterministic PRIVATE cfdx_core MPI::MPI_CXX)
        target_include_directories(test_mpi_deterministic PRIVATE ${CMAKE_SOURCE_DIR}/tests)
        target_link_libraries(test_mpi_partition PRIVATE cfdx_core MPI::MPI_CXX)
        target_link_libraries(test_n13_mpi_equivalence PRIVATE cfdx_core MPI::MPI_CXX)
        target_link_libraries(test_mpi_fused_reduction PRIVATE cfdx_core MPI::MPI_CXX)
        target_link_libraries(test_mpi_krylov_reduction PRIVATE cfdx_core MPI::MPI_CXX)
        target_link_libraries(test_phase8_mpi_poisson PRIVATE cfdx_core MPI::MPI_CXX)
        target_link_libraries(test_n8_mpi_boundary PRIVATE cfdx_core MPI::MPI_CXX)
        target_include_directories(test_mpi_partition PRIVATE ${CMAKE_SOURCE_DIR}/tests)
        target_include_directories(test_n13_mpi_equivalence PRIVATE ${CMAKE_SOURCE_DIR}/tests)
        target_include_directories(test_mpi_fused_reduction PRIVATE ${CMAKE_SOURCE_DIR}/tests)
        target_include_directories(test_mpi_krylov_reduction PRIVATE ${CMAKE_SOURCE_DIR}/tests)
        set(CFDX_MPIEXEC_NUMPROCS_FLAG "${MPIEXEC_NUMPROCS_FLAG}")
        if(CFDX_MPIEXEC_NUMPROCS_FLAG STREQUAL "")
            set(CFDX_MPIEXEC_NUMPROCS_FLAG "-n")
        endif()
        # Only Open MPI accepts --oversubscribe. MPICH/Hydra rejects it
        # before starting the restart reader. Preserve three-rank readers on
        # two-core Open MPI CI workers without sending a vendor flag to all MPI.
        set(CFDX_MPIEXEC_OVERSUBSCRIBE_FLAG "")
        execute_process(COMMAND "${MPIEXEC_EXECUTABLE}" --version
            OUTPUT_VARIABLE CFDX_MPIEXEC_VERSION_OUTPUT
            ERROR_VARIABLE CFDX_MPIEXEC_VERSION_ERROR
            RESULT_VARIABLE CFDX_MPIEXEC_VERSION_RESULT)
        if(CFDX_MPIEXEC_VERSION_RESULT EQUAL 0 AND
           "${CFDX_MPIEXEC_VERSION_OUTPUT}${CFDX_MPIEXEC_VERSION_ERROR}" MATCHES "Open MPI|OpenRTE")
            set(CFDX_MPIEXEC_OVERSUBSCRIBE_FLAG "--oversubscribe")
        endif()
        add_test(NAME test_mpi_deterministic
                 COMMAND ${MPIEXEC_EXECUTABLE} ${CFDX_MPIEXEC_NUMPROCS_FLAG} 2
                         ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test_mpi_deterministic> ${MPIEXEC_POSTFLAGS})
        add_test(NAME test_n13_mpi_equivalence
                 COMMAND ${MPIEXEC_EXECUTABLE} ${CFDX_MPIEXEC_NUMPROCS_FLAG} 2
                         ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test_n13_mpi_equivalence> ${MPIEXEC_POSTFLAGS})
        set_tests_properties(test_n13_mpi_equivalence PROPERTIES
            LABELS "phase13;validation;n13"
            ENVIRONMENT "LSAN_OPTIONS=suppressions=${CMAKE_SOURCE_DIR}/tests/sanitizers/lsan_mpi.supp")
        add_test(NAME test_mpi_partition
                 COMMAND ${MPIEXEC_EXECUTABLE} ${CFDX_MPIEXEC_NUMPROCS_FLAG} 2
                         ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test_mpi_partition> ${MPIEXEC_POSTFLAGS})
        add_test(NAME test_mpi_fused_reduction
                 COMMAND ${MPIEXEC_EXECUTABLE} ${CFDX_MPIEXEC_NUMPROCS_FLAG} 2
                         ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test_mpi_fused_reduction> ${MPIEXEC_POSTFLAGS})
        add_test(NAME test_mpi_krylov_reduction
                 COMMAND ${MPIEXEC_EXECUTABLE} ${CFDX_MPIEXEC_NUMPROCS_FLAG} 2
                         ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test_mpi_krylov_reduction> ${MPIEXEC_POSTFLAGS})
        add_test(NAME test_phase8_mpi_poisson
                 COMMAND ${MPIEXEC_EXECUTABLE} ${CFDX_MPIEXEC_NUMPROCS_FLAG} 2
                         ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test_phase8_mpi_poisson> ${MPIEXEC_POSTFLAGS})
        add_test(NAME test_n8_mpi_boundary
                 COMMAND ${MPIEXEC_EXECUTABLE} ${CFDX_MPIEXEC_NUMPROCS_FLAG} 2
                         ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test_n8_mpi_boundary> ${MPIEXEC_POSTFLAGS})
        set_tests_properties(test_n8_mpi_boundary PROPERTIES
            LABELS "n8;qualification;validation;mpi")
        set_tests_properties(test_phase8_mpi_poisson PROPERTIES LABELS "phase13;validation")
        if(CFDX_ENABLE_PARALLEL_HDF5 AND HDF5_FOUND)
            add_test(NAME test_phase5_distributed
                     COMMAND ${MPIEXEC_EXECUTABLE} ${CFDX_MPIEXEC_NUMPROCS_FLAG} 2
                             ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test_phase5_distributed> ${MPIEXEC_POSTFLAGS})
            add_test(NAME test_production_mpi_poisson_writer
                     COMMAND ${MPIEXEC_EXECUTABLE} ${CFDX_MPIEXEC_NUMPROCS_FLAG} 2
                             ${MPIEXEC_PREFLAGS} $<TARGET_FILE:cfdx_mpi_poisson_restart>
                             --mode writer
                             --checkpoint ${CMAKE_BINARY_DIR}/production_poisson_checkpoint.h5
                             --reference ${CMAKE_BINARY_DIR}/production_poisson_reference.h5
                             ${MPIEXEC_POSTFLAGS})
            add_test(NAME test_production_mpi_poisson_reader
                     COMMAND ${MPIEXEC_EXECUTABLE} ${CFDX_MPIEXEC_OVERSUBSCRIBE_FLAG} ${CFDX_MPIEXEC_NUMPROCS_FLAG} 3
                             ${MPIEXEC_PREFLAGS} $<TARGET_FILE:cfdx_mpi_poisson_restart>
                             --mode reader
                             --checkpoint ${CMAKE_BINARY_DIR}/production_poisson_checkpoint.h5
                             --reference ${CMAKE_BINARY_DIR}/production_poisson_reference.h5
                             ${MPIEXEC_POSTFLAGS})
            set_tests_properties(test_production_mpi_poisson_reader PROPERTIES
                DEPENDS test_production_mpi_poisson_writer)
            add_test(NAME test_phase5_restart_writer
                     COMMAND ${MPIEXEC_EXECUTABLE} ${CFDX_MPIEXEC_NUMPROCS_FLAG} 2
                             ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test_phase5_restart_writer> ${MPIEXEC_POSTFLAGS})
            add_test(NAME test_phase5_restart_reader
                     COMMAND ${MPIEXEC_EXECUTABLE} ${CFDX_MPIEXEC_OVERSUBSCRIBE_FLAG} ${CFDX_MPIEXEC_NUMPROCS_FLAG} 3
                             ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test_phase5_restart_reader> ${MPIEXEC_POSTFLAGS})
            set_tests_properties(test_phase5_restart_reader PROPERTIES DEPENDS test_phase5_restart_writer)
        endif()
        if(CMAKE_BUILD_TYPE STREQUAL "DebugSanitizers")
            # OpenMPI/hwloc allocates process-global state during MPI_Init which
            # is reported as a leak after MPI_Finalize by LeakSanitizer. Keep
            # ASan/UBSan active for the MPI regression, but exclude those
            # external-library teardown allocations from the leak check.
            # N13 has the same external OpenMPI/hwloc teardown behavior as the
            # other MPI sanitizer tests. Its numerical equivalence and reduction
            # assertions remain active; only LeakSanitizer's process-global
            # external-library teardown check is disabled for these MPI tests.
            set_tests_properties(test_n13_mpi_equivalence test_mpi_deterministic
                test_mpi_partition test_mpi_fused_reduction test_mpi_krylov_reduction
                test_phase8_mpi_poisson test_n8_mpi_boundary PROPERTIES
                ENVIRONMENT "LSAN_OPTIONS=detect_leaks=0")
        endif()
    endif()
    add_cfdx_test(test_convergence_history tests/unit/test_convergence_history.cpp)
    add_cfdx_test(test_execution_summary tests/unit/test_execution_summary.cpp)
    add_cfdx_test(test_restart_mapping tests/unit/test_restart_mapping.cpp)
    add_cfdx_test(test_transport_models tests/unit/test_transport_models.cpp)
    add_cfdx_test(test_transport_field_contract tests/unit/test_transport_field_contract.cpp)
    add_cfdx_test(test_equation_of_state_consistency tests/unit/test_equation_of_state_consistency.cpp)
    add_cfdx_test(test_sst_blending tests/unit/test_sst_blending.cpp)
    # Research-only scalar bridge: requires a wide long double oracle.
    option(CFDX_ENABLE_SST_FP64_RESEARCH "Enable independent SST FP64 research tests" OFF)
    if(CFDX_ENABLE_SST_FP64_RESEARCH)
        add_executable(test_sst_fp64_research tests/unit/test_sst_fp64_research.cpp)
        target_include_directories(test_sst_fp64_research PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/src)
        target_compile_features(test_sst_fp64_research PRIVATE cxx_std_17)
        add_test(NAME test_sst_fp64_research COMMAND test_sst_fp64_research)
        set_tests_properties(test_sst_fp64_research PROPERTIES
            LABELS "sst;lean;research;fp64;production-bridge" TIMEOUT 30)
    endif()
    add_cfdx_test(test_th03_sst_scale_diagnostic_v10 tests/unit/test_th03_sst_scale_diagnostic_v10.cpp)
    add_cfdx_test(test_thermo_transport_contracts tests/unit/test_thermo_transport_contracts.cpp)
    add_cfdx_test(test_thermophysical_models tests/unit/test_thermophysical_models.cpp)
    add_cfdx_test(test_m5_m7_foundations tests/unit/test_m5_m7_foundations.cpp)
    if(CFDX_BUILD_RUNTIME_TESTS)
        add_cfdx_test(test_runtime_execution_ooc tests/unit/test_runtime_execution_ooc.cpp)
        add_cfdx_test(test_runtime_pipeline tests/unit/test_runtime_pipeline.cpp)
        add_cfdx_test(test_phase6_runtime_acceptance tests/validation/test_phase6_runtime_acceptance.cpp)
        add_cfdx_test(test_ooc_pipeline tests/unit/test_ooc_pipeline.cpp)
        add_cfdx_test(test_phase7_ooc_validation tests/validation/test_phase7_ooc_validation.cpp)
    endif()
    if(CFDX_ENABLE_GPU)
        add_cfdx_test(test_cuda_runtime tests/unit/test_cuda_runtime.cpp)
        add_cfdx_test(test_phase8_cuda_poisson tests/validation/test_phase8_cuda_poisson.cpp)
        add_executable(test_n13_cuda_equivalence tests/validation/test_n13_cuda_equivalence.cpp)
        target_link_libraries(test_n13_cuda_equivalence PRIVATE cfdx_core)
        add_test(NAME test_n13_cuda_equivalence COMMAND test_n13_cuda_equivalence)
        set_tests_properties(test_n13_cuda_equivalence PROPERTIES LABELS "phase13;validation;n13;hardware")
    endif()

    # HDF5 tests require the native reader/writer implementation.
    if(CFDX_HAS_HDF5)
        add_cfdx_test(test_hdf5_writer tests/unit/test_hdf5_writer.cpp)
        add_cfdx_test(test_hdf5_roundtrip tests/unit/test_hdf5_roundtrip.cpp)
        add_cfdx_test(test_field_roundtrip tests/unit/test_field_roundtrip.cpp)
        add_cfdx_test(test_case_hdf5_io tests/unit/test_case_hdf5_io.cpp)
    else()
        add_cfdx_test(test_hdf5_unavailable tests/unit/test_hdf5_unavailable.cpp)
    endif()

    # Memory Planner tests
    add_cfdx_test(test_memory_planner_validation tests/unit/test_memory_planner_validation.cpp)

    # Plan completion tests
    add_cfdx_test(test_plan_complet tests/unit/test_plan_complet.cpp)

    # Module validation tests (M0.8-T06 to T10, M0.9-T05, M0.10-T01)
    add_cfdx_test(test_validation_simple tests/unit/test_validation_simple.cpp)
    add_cfdx_test(test_openfoam_importer tests/unit/test_openfoam_importer.cpp)
    if(CFDX_HAS_HDF5)
        add_cfdx_test(test_cross_import_equivalence tests/unit/test_cross_import_equivalence.cpp)
    endif()
    if(Python3_Interpreter_FOUND)
        add_test(NAME test_cpp_harness_execution_contract
            COMMAND ${Python3_EXECUTABLE}
                    ${CMAKE_SOURCE_DIR}/scripts/check_cpp_test_execution.py
                    --root ${CMAKE_SOURCE_DIR} --self-test)
        set_tests_properties(test_cpp_harness_execution_contract PROPERTIES
            LABELS "audit;test-infrastructure"
            WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})
        add_test(NAME test_n9_s8_naca0012_contract
            COMMAND ${Python3_EXECUTABLE}
                    ${CMAKE_SOURCE_DIR}/tests/python/test_n9_s8_naca0012_contract.py)
        set_tests_properties(test_n9_s8_naca0012_contract PROPERTIES
            LABELS "n9;qualification;validation;total-validation"
            WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})
    endif()
    if(Python3_Interpreter_FOUND AND CFDX_HAS_HDF5)
        add_test(NAME test_solid_conduction_contract_e2e
            COMMAND ${Python3_EXECUTABLE}
                    ${CMAKE_SOURCE_DIR}/tests/python/test_solid_conduction_contract_e2e.py)
        set_tests_properties(test_solid_conduction_contract_e2e PROPERTIES
            LABELS "thermal;integration;validation"
            ENVIRONMENT "CFDX_THERMAL_SOLVER=$<TARGET_FILE:cfdx_thermal_solver>"
            TIMEOUT 120)
        add_test(NAME test_t2_campaign_verdict
            COMMAND ${Python3_EXECUTABLE}
                    ${CMAKE_SOURCE_DIR}/tests/python/test_t2_campaign_verdict.py)
        set_tests_properties(test_t2_campaign_verdict PROPERTIES
            LABELS "thermal;qualification;validation"
            TIMEOUT 30)
        add_test(NAME test_production_thermal_restart_e2e
            COMMAND ${Python3_EXECUTABLE}
                    ${CMAKE_SOURCE_DIR}/tests/python/test_production_thermal_restart_e2e.py)
        set_tests_properties(test_production_thermal_restart_e2e PROPERTIES
            LABELS "thermal;integration;restart"
            ENVIRONMENT "CFDX_PRODUCTION_SOLVER=$<TARGET_FILE:cfdx_production_solver>"
            TIMEOUT 120)
        add_test(NAME test_imported_thermal_contracts
            COMMAND ${Python3_EXECUTABLE}
                    ${CMAKE_SOURCE_DIR}/tests/python/test_imported_thermal_contracts.py)
        set_tests_properties(test_imported_thermal_contracts PROPERTIES
            LABELS "thermal;integration;io"
            ENVIRONMENT "PYTHONPATH=${CMAKE_SOURCE_DIR}/src/cfdx/python"
            TIMEOUT 30)
        add_test(NAME test_n9_coupled_schur_case_selection
            COMMAND ${Python3_EXECUTABLE}
                    ${CMAKE_SOURCE_DIR}/tests/python/test_n9_coupled_schur_case_selection.py)
        set_tests_properties(test_n9_coupled_schur_case_selection PROPERTIES
            LABELS "n9;schur;integration;validation;validation-total"
            ENVIRONMENT "CFDX_PRODUCTION_SOLVER=\$<TARGET_FILE:cfdx_production_solver>;PYTHONPATH=${CMAKE_SOURCE_DIR}/src/cfdx/python"
            WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})
        add_test(NAME test_n9_poiseuille_body_force_production
            COMMAND ${Python3_EXECUTABLE}
                    ${CMAKE_SOURCE_DIR}/tests/python/test_n9_poiseuille_body_force_production.py)
        set_tests_properties(test_n9_poiseuille_body_force_production PROPERTIES
            LABELS "n9;qualification;integration;validation;validation-total;long"
            ENVIRONMENT "CFDX_PRODUCTION_SOLVER=\$<TARGET_FILE:cfdx_production_solver>;PYTHONPATH=${CMAKE_SOURCE_DIR}/src/cfdx/python"
            WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
            TIMEOUT 900)
    endif()

    if(Python3_Interpreter_FOUND)
        add_test(NAME test_compare_naca_continuation
            COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/tests/python/test_compare_naca_continuation.py)
        set_tests_properties(test_compare_naca_continuation PROPERTIES
            LABELS "naca;validation;diagnostics"
            WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
            ENVIRONMENT "PYTHONPATH=${CMAKE_SOURCE_DIR}"
            TIMEOUT 30)
    endif()

    if(Python3_Interpreter_FOUND)
        add_test(NAME test_missing_qualification_case_contracts COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/scripts/test_missing_qualification_case_contracts.py)
        set_tests_properties(test_missing_qualification_case_contracts PROPERTIES LABELS "qualification;validation")
    endif()

    if(Python3_Interpreter_FOUND)
        if(CFDX_HAS_HDF5)
            # End-to-end OpenFOAM result import through the production executable.
            # This is intentionally bounded: each subprocess has a 30 s timeout.
            add_test(NAME test_openfoam_results_cli_production_e2e
                     COMMAND ${Python3_EXECUTABLE} -m pytest -q
                             ${CMAKE_SOURCE_DIR}/tests/python/test_openfoam_results_cli.py)
            set_tests_properties(test_openfoam_results_cli_production_e2e PROPERTIES
                LABELS "openfoam;integration;qualification"
                ENVIRONMENT "CFDX_PRODUCTION_SOLVER=$<TARGET_FILE:cfdx_production_solver>;PYTHONPATH=${CMAKE_SOURCE_DIR}/src/cfdx/python"
                WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
                TIMEOUT 120)
            add_test(NAME test_cell_hotspots_native_e2e
                     COMMAND ${Python3_EXECUTABLE} -m pytest -q
                             ${CMAKE_SOURCE_DIR}/tests/python/test_cell_hotspots_native_e2e.py)
            set_tests_properties(test_cell_hotspots_native_e2e PROPERTIES
                LABELS "diagnostics;integration;convergence"
                ENVIRONMENT "CFDX_PRODUCTION_SOLVER=$<TARGET_FILE:cfdx_production_solver>;CFDX_PRODUCTION_MESH=${CMAKE_SOURCE_DIR}/tests/data/cavity_with_patches.msh;PYTHONPATH=${CMAKE_SOURCE_DIR}/src/cfdx/python"
                TIMEOUT 90)
            # V36 meshio-free end-to-end trace qualification on a generated
            # native HDF5 quick mesh. Software-only, never a physical BFS PASS.
            add_test(NAME test_cell_hotspots_native_hdf5_v36
                     COMMAND ${Python3_EXECUTABLE}
                             ${CMAKE_SOURCE_DIR}/tests/python/test_cell_hotspots_native_hdf5_v36.py)
            set_tests_properties(test_cell_hotspots_native_hdf5_v36 PROPERTIES
                LABELS "diagnostics;integration;native;regression"
                ENVIRONMENT "CFDX_PRODUCTION_SOLVER=$<TARGET_FILE:cfdx_production_solver>;CFDX_PRODUCTION_MESH=${CMAKE_CURRENT_BINARY_DIR}/validation_meshes_quick/bfs_re200_n16.h5;PYTHONPATH=${CMAKE_SOURCE_DIR}/src/cfdx/python"
                FIXTURES_REQUIRED cfdx_validation_meshes_quick
                TIMEOUT 100)
            add_test(NAME test_production_solver_e2e
                     COMMAND ${Python3_EXECUTABLE}
                             ${CMAKE_SOURCE_DIR}/tests/python/test_production_solver_e2e.py)
            set_tests_properties(test_production_solver_e2e PROPERTIES
                ENVIRONMENT "CFDX_PRODUCTION_SOLVER=$<TARGET_FILE:cfdx_production_solver>;CFDX_PRODUCTION_MESH=${CMAKE_SOURCE_DIR}/tests/data/cavity_with_patches.msh;PYTHONPATH=${CMAKE_SOURCE_DIR}/src/cfdx/python")
            add_test(NAME test_sst_persisted_cli_restart_e2e
                     COMMAND ${Python3_EXECUTABLE} -m pytest -q
                             ${CMAKE_SOURCE_DIR}/tests/python/test_sst_persisted_cli_restart_e2e.py)
            set_tests_properties(test_sst_persisted_cli_restart_e2e PROPERTIES
                LABELS "sst;integration;regression"
                ENVIRONMENT "CFDX_PRODUCTION_SOLVER=$<TARGET_FILE:cfdx_production_solver>;PYTHONPATH=${CMAKE_SOURCE_DIR}/src/cfdx/python"
                TIMEOUT 300)
            add_test(NAME test_production_solver_numerics_e2e
                     COMMAND ${Python3_EXECUTABLE}
                             ${CMAKE_SOURCE_DIR}/tests/python/test_production_solver_numerics_e2e.py)
            set_tests_properties(test_production_solver_numerics_e2e PROPERTIES
                ENVIRONMENT "CFDX_PRODUCTION_SOLVER=$<TARGET_FILE:cfdx_production_solver>;PYTHONPATH=${CMAKE_SOURCE_DIR}/src/cfdx/python")
        endif()
        # Both tests need meshio/numpy/h5py (the geometry matrix imports
        # h5py itself and drives scripts/meshio_import.py, which imports
        # h5py unconditionally); registering them without the modules only
        # produces ModuleNotFoundError failures unrelated to CFDX itself.
        execute_process(
            COMMAND ${Python3_EXECUTABLE} -c "import meshio, numpy, h5py"
            RESULT_VARIABLE CFDX_MESHIO_TEST_DEPS_RESULT
            OUTPUT_QUIET ERROR_QUIET)
        if(CFDX_MESHIO_TEST_DEPS_RESULT EQUAL 0)
            add_test(NAME test_meshio_bridge
                     COMMAND ${Python3_EXECUTABLE}
                             ${CMAKE_SOURCE_DIR}/tests/mesh/test_meshio_bridge.py
                             ${CMAKE_SOURCE_DIR}/scripts/meshio_import.py)
        else()
            message(STATUS
                "Skipping test_meshio_bridge: meshio/numpy/h5py not available")
        endif()
        if(CFDX_MESHIO_TEST_DEPS_RESULT EQUAL 0)
            add_test(NAME test_mesh_geometry_matrix
                     COMMAND ${Python3_EXECUTABLE}
                             ${CMAKE_SOURCE_DIR}/tests/mesh/test_mesh_geometry_matrix.py
                             ${CMAKE_SOURCE_DIR}/scripts/meshio_import.py)
        else()
            message(STATUS
                "Skipping test_mesh_geometry_matrix: meshio/numpy/h5py not available")
        endif()
    endif()

    # I/O adapter tests (M0.10-T03)
    # C++ solver adapters are now thin stubs (format parsing moved to Python).
    add_cfdx_test(test_gap_analysis tests/unit/test_gap_analysis.cpp)

    # Thermal production-path qualification label (T1 / issue #880).
    set_tests_properties(test_thermal_zones_vv PROPERTIES LABELS "qualification;validation;phase13")
    set_tests_properties(test_production_energy_stage_vv PROPERTIES LABELS "qualification;validation;phase13")
    set_tests_properties(test_production_s2s_energy_stage_vv PROPERTIES LABELS "qualification;validation;phase13")
    set_tests_properties(test_production_s2s_energy_outer_loop_vv PROPERTIES LABELS "qualification;validation;phase13")
    set_tests_properties(test_production_buoyancy_outer_loop_vv PROPERTIES LABELS "qualification;validation;phase13")
    set_tests_properties(test_natural_convection_de_vahl_davis PROPERTIES LABELS "thermal;buoyancy;benchmark;prequalification;long" TIMEOUT 450)
    # Ra=10000 is NOT yet qualified. Explicit opt-in avoids conflating a
    # potentially stalled/failed experimental study with the established gate.
    if(CFDX_ENABLE_EXPERIMENTAL_RAYLEIGH_10000)
        add_test(NAME test_natural_convection_de_vahl_davis_ra10000
            COMMAND $<TARGET_FILE:test_natural_convection_de_vahl_davis> --ra 10000)
        set_tests_properties(test_natural_convection_de_vahl_davis_ra10000
            PROPERTIES LABELS "thermal;buoyancy;benchmark;experimental;long" TIMEOUT 1200)
    endif()

endif()


# Experimental pressure-gradient skewness correction: affine face reconstruction.
if(CFDX_BUILD_TESTS)
    add_cfdx_test(test_pressure_skew_gradient_affine tests/validation/test_pressure_skew_gradient_affine.cpp)
    add_cfdx_test(test_pressure_anisotropic_affine_flux tests/validation/test_pressure_anisotropic_affine_flux.cpp)
    set_tests_properties(test_pressure_anisotropic_affine_flux PROPERTIES LABELS "validation;pressure;anisotropy" TIMEOUT 120)
endif()

# NACA 3-grid trailing-edge affine MMS: gradient verification, NOT flow validation.
if(CFDX_BUILD_TESTS AND CFDX_ENABLE_LONG_VALIDATION)
    add_executable(test_naca_trailing_edge_gradient_mms tests/validation/test_naca_trailing_edge_gradient_mms.cpp)
    target_link_libraries(test_naca_trailing_edge_gradient_mms PRIVATE cfdx_core)
    add_test(NAME test_naca_trailing_edge_gradient_mms COMMAND test_naca_trailing_edge_gradient_mms
        ${CMAKE_CURRENT_BINARY_DIR}/validation_meshes/naca0012_laminar_n64.h5
        ${CMAKE_CURRENT_BINARY_DIR}/validation_meshes/naca0012_laminar_n128.h5
        ${CMAKE_CURRENT_BINARY_DIR}/validation_meshes/naca0012_laminar_n256.h5)
    set_tests_properties(test_naca_trailing_edge_gradient_mms PROPERTIES
        LABELS "numerics;gradient;validation;long"
        FIXTURES_REQUIRED cfdx_validation_meshes_full)
endif()

# Production mesh/gradient contracts: face centroid, warped faces, Neumann
# pressure boundary, 3D skew/2D extrusion and conservative deferred fluxes.
if(CFDX_BUILD_TESTS)
    add_cfdx_test(test_production_boundary_wls_v6
        tests/validation/test_production_boundary_wls_v6.cpp)
    set_tests_properties(test_production_boundary_wls_v6 PROPERTIES
        LABELS "verification;gradient;diffusion;pressure;geometry")
    # Verify the physical Neumann (normal-gradient) face flux on skew meshes:
    # never add a deferred non-orthogonal flux to a prescribed normal flux.
    add_cfdx_test(test_neumann_skew_flux_equation
        tests/validation/test_neumann_skew_flux_equation.cpp)
    set_tests_properties(test_neumann_skew_flux_equation PROPERTIES
        LABELS "verification;diffusion;boundary;geometry")
endif()

# TH-03 V9: opt-in pressure equilibration must not bypass the reusable
# CG/AMG context or certify the transformed residual as the physical one.
if(CFDX_BUILD_TESTS)
    add_cfdx_test(test_reusable_scaled_pressure_cg_v9
        tests/unit/test_reusable_scaled_pressure_cg_v9.cpp)
    set_tests_properties(test_reusable_scaled_pressure_cg_v9 PROPERTIES
        LABELS "verification;pressure;krylov;scaling")
endif()

if(CFDX_BUILD_TESTS)
    add_cfdx_test(test_pressure_linear_diagnostics_v9
        tests/unit/test_pressure_linear_diagnostics_v9.cpp)
    set_tests_properties(test_pressure_linear_diagnostics_v9 PROPERTIES
        LABELS "verification;pressure;mass;diagnostic")
endif()

# V11 numerical qualification: independent checks for active vector components
# and dimensional SST convergence. Neither test asserts benchmark validation.
if(CFDX_BUILD_TESTS)
    add_cfdx_test(test_momentum_residual_certification_v11 tests/unit/test_momentum_residual_certification_v11.cpp)
    add_cfdx_test(test_sst_relative_convergence_v11 tests/unit/test_sst_relative_convergence_v11.cpp)
endif()


# CFDX V5: opt-in production-captured COUPLED preconditioner comparison.
# Disabled by default; the dedicated workflow explicitly enables the target.
option(
    CFDX_BUILD_COUPLED_COMPARISON
    "Build production-captured COUPLED comparison"
    OFF
)

if(CFDX_BUILD_COUPLED_COMPARISON)
    add_executable(
        cfdx_coupled_production_comparison
        tools/benchmarks/cfdx_coupled_production_comparison.cpp
    )
    target_link_libraries(cfdx_coupled_production_comparison PRIVATE cfdx_core)
    target_include_directories(
        cfdx_coupled_production_comparison
        PRIVATE ${CMAKE_SOURCE_DIR}/tests
    )
endif()

if(CFDX_BUILD_TESTS AND Python3_Interpreter_FOUND)
    add_test(
        NAME test_coupled_comparison_v5_protocol
        COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_SOURCE_DIR}/tools/benchmarks/run_coupled_preconditioner_comparison.py
            --selftest
    )
    set_tests_properties(
        test_coupled_comparison_v5_protocol
        PROPERTIES LABELS "schur;benchmark;unit;v5"
    )
endif()

# V7: portable double-double scalar assembly (no wide long double needed).


# V7: portable double-double scalar assembly (no wide long double needed).
if(CFDX_BUILD_TESTS)
    add_cfdx_test(test_portable_double_double_v7 tests/unit/test_portable_double_double_v7.cpp)
    set_tests_properties(test_portable_double_double_v7 PROPERTIES
        LABELS "pressure;assembly;precision;portability")
endif()

# V35 merge: targeted V23-V34 SST qualification tests.
if(CFDX_BUILD_TESTS)
    add_cfdx_test(test_sst_block_preconditioner_v23 tests/unit/test_sst_block_preconditioner_v23.cpp)
    add_cfdx_test(test_sst_spatial_block_preconditioner_v24 tests/unit/test_sst_spatial_block_preconditioner_v24.cpp)
    add_cfdx_test(test_sst_globalization_v25 tests/unit/test_sst_globalization_v25.cpp)
    add_cfdx_test(test_sst_globalization_v26 tests/unit/test_sst_globalization_v26.cpp)
    add_cfdx_test(test_sst_trust_subspace_v27 tests/unit/test_sst_trust_subspace_v27.cpp)
    add_cfdx_test(test_sst_adaptive_trust_v28 tests/unit/test_sst_adaptive_trust_v28.cpp)
    add_cfdx_test(test_sst_pseudo_transient_v29 tests/unit/test_sst_pseudo_transient_v29.cpp)
    add_cfdx_test(test_sst_coupled_ptc_v30 tests/unit/test_sst_coupled_ptc_v30.cpp)
    add_cfdx_test(test_sst_outer_ptc_v31 tests/unit/test_sst_outer_ptc_v31.cpp)
    add_cfdx_test(test_sst_outer_ptc_balance_v32 tests/unit/test_sst_outer_ptc_balance_v32.cpp)
    add_cfdx_test(test_sst_hotspot_v31 tests/unit/test_sst_hotspot_v31.cpp)
    add_cfdx_test(test_sst_row_trace_v33 tests/unit/test_sst_row_trace_v33.cpp)
    add_cfdx_test(test_sst_anisotropic_oracles_v33 tests/unit/test_sst_anisotropic_oracles_v33.cpp)
    add_cfdx_test(test_sst_branch_preconditioner_v34 tests/unit/test_sst_branch_preconditioner_v34.cpp)
endif()

# CFDX integrated radiation V57 research branch, opt-in by construction.
# This does NOT switch the production DOM/CHT solver and does not run in CI
# unless specifically requested. Long five-depth campaigns are separate.
option(CFDX_ENABLE_RADIATION_RESEARCH_V57
    "Build standalone V57 HO angular hi+lo / SMM research qualification" OFF)
if(CFDX_ENABLE_RADIATION_RESEARCH_V57)
    if(NOT CFDX_BUILD_TESTS)
        message(FATAL_ERROR "Radiation V57 research requires CFDX_BUILD_TESTS=ON")
    endif()
    add_cfdx_test(test_dom_angular_hilo_v57 tests/validation/test_dom_angular_hilo_v57.cpp)
    add_cfdx_test(test_dom_holo_hilo_v57 tests/validation/test_dom_holo_hilo_v57.cpp)
    if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
        target_compile_options(test_dom_angular_hilo_v57 PRIVATE -O1 -g0)
        target_compile_options(test_dom_holo_hilo_v57 PRIVATE -O1 -g0)
    endif()
    add_test(NAME test_dom_angular_hilo_v57_analytic COMMAND test_dom_angular_hilo_v57 --analytic)
    add_test(NAME test_dom_angular_hilo_v57_extreme COMMAND test_dom_angular_hilo_v57 --extreme)
    add_test(NAME test_dom_angular_hilo_v57_family COMMAND test_dom_angular_hilo_v57 --family)
    add_test(NAME test_dom_holo_hilo_v57_extreme_one COMMAND test_dom_holo_hilo_v57 --extreme-one)
    add_test(NAME test_dom_holo_hilo_v57_family_one COMMAND test_dom_holo_hilo_v57 --family-one)
    set_tests_properties(test_dom_angular_hilo_v57 test_dom_angular_hilo_v57_analytic
        test_dom_angular_hilo_v57_extreme test_dom_angular_hilo_v57_family
        test_dom_holo_hilo_v57 test_dom_holo_hilo_v57_extreme_one
        test_dom_holo_hilo_v57_family_one PROPERTIES
        LABELS "radiation;v57;experimental;cpu;hilo" TIMEOUT 600 RUN_SERIAL TRUE)
    if(CFDX_ENABLE_LONG_VALIDATION)
        add_test(NAME test_dom_holo_hilo_v57_extreme COMMAND test_dom_holo_hilo_v57 --extreme)
        add_test(NAME test_dom_holo_hilo_v57_family COMMAND test_dom_holo_hilo_v57 --family)
        set_tests_properties(test_dom_holo_hilo_v57_extreme test_dom_holo_hilo_v57_family
            PROPERTIES LABELS "radiation;v57;experimental;cpu;long" TIMEOUT 1200 RUN_SERIAL TRUE)
    endif()
    # Legacy comparators are available when explicitly requested by --extended.
    add_cfdx_test(test_dom_hilo_arithmetic_v55 tests/validation/test_dom_hilo_arithmetic_v55.cpp)
    add_cfdx_test(test_dom_holo_hilo_v56 tests/validation/test_dom_holo_hilo_v56.cpp)
    add_cfdx_test(test_dom_independent_angular_v54 tests/validation/test_dom_independent_angular_v54.cpp)
    add_cfdx_test(test_dom_holo_amg_v53 tests/validation/test_dom_holo_amg_v53.cpp)
    if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
        foreach(tgt IN ITEMS test_dom_holo_hilo_v56 test_dom_independent_angular_v54 test_dom_holo_amg_v53)
            target_compile_options(${tgt} PRIVATE -O0 -g0)
        endforeach()
    endif()
    add_test(NAME test_dom_independent_angular_v54_analytic COMMAND test_dom_independent_angular_v54 --analytic)
    set_tests_properties(test_dom_hilo_arithmetic_v55 test_dom_holo_hilo_v56
        test_dom_independent_angular_v54 test_dom_independent_angular_v54_analytic
        test_dom_holo_amg_v53
        PROPERTIES LABELS "radiation;v57;research;legacy" TIMEOUT 600 RUN_SERIAL TRUE)
    # Real 640-cell V54 stress is opt-in LONG, not part of the fast research suite.
    if(CFDX_ENABLE_LONG_VALIDATION)
        add_test(NAME test_dom_independent_angular_v54_stress
            COMMAND test_dom_independent_angular_v54 --stress-640)
        set_tests_properties(test_dom_independent_angular_v54_stress PROPERTIES
            LABELS "radiation;v57;research;legacy;long" TIMEOUT 1200 RUN_SERIAL TRUE)
    endif()
endif()

# V64 causal audit: stand-alone bounded contract, no new Schur or Newton method.
if(CFDX_BUILD_TESTS)
    if(Python3_Interpreter_FOUND)
        add_test(NAME test_bfs_committed_v64_evidence
            COMMAND ${Python3_EXECUTABLE} -m unittest -q
                tests.python.test_bfs_committed_v64)
        set_tests_properties(test_bfs_committed_v64_evidence PROPERTIES
            LABELS "bfs;sst;physical;nonlinear;fail_closed;v64" TIMEOUT 20
            WORKING_DIRECTORY "${CMAKE_SOURCE_DIR}")
    endif()
    if(Python3_Interpreter_FOUND)
        add_test(NAME test_bfs_causal_v64_evidence
            COMMAND ${Python3_EXECUTABLE} -m unittest -q
                tests.python.test_bfs_causal_v64)
        set_tests_properties(test_bfs_causal_v64_evidence PROPERTIES
            LABELS "bfs;sst;causal;fail_closed;v64" TIMEOUT 20
            WORKING_DIRECTORY "${CMAKE_SOURCE_DIR}")
    endif()
    add_executable(test_bfs_causal_ablation_v64
        tests/unit/test_bfs_causal_ablation_v64.cpp)
    target_include_directories(test_bfs_causal_ablation_v64 PRIVATE
        ${CMAKE_SOURCE_DIR}/src)
    add_test(NAME test_bfs_causal_ablation_v64 COMMAND test_bfs_causal_ablation_v64)
    set_tests_properties(test_bfs_causal_ablation_v64 PROPERTIES
        LABELS "bfs;sst;fphys;causal;read_only;v64" TIMEOUT 20)
endif()

# V65: same-state, same-operator physical merit on existing V47 trials.
# This is OFF by default in production and is not a physical PASS by itself.
if(CFDX_BUILD_TESTS)
    # V70: same-candidate Rhie-Chow pressure response and fail-closed mass projection.
    if(Python3_Interpreter_FOUND)
        add_test(NAME test_bfs_v71_evidence_falsification
            COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/tests/python/test_bfs_v71_evidence.py)
        set_tests_properties(test_bfs_v71_evidence_falsification PROPERTIES
            LABELS "bfs;sst;v71;regression;falsification")
    endif()

    # V72: repeat existing V71 operator until physical flux closure or fail closed.
    # V73: bounded after-SST direction audit on the same F_phys and original V65 guards.
    add_executable(test_bfs_post_sst_direction_v73
        tests/unit/test_bfs_post_sst_direction_v73.cpp)
    target_include_directories(test_bfs_post_sst_direction_v73 PRIVATE ${CMAKE_SOURCE_DIR}/src)
    add_test(NAME test_bfs_post_sst_direction_v73 COMMAND test_bfs_post_sst_direction_v73)
    set_tests_properties(test_bfs_post_sst_direction_v73 PROPERTIES
        LABELS "bfs;sst;v73;direction;fail-closed;experimental" TIMEOUT 30)
    if(Python3_Interpreter_FOUND)
        add_test(NAME test_bfs_v73_evidence_falsification
            COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/tests/python/test_bfs_v73_evidence.py)
        set_tests_properties(test_bfs_v73_evidence_falsification PROPERTIES
            LABELS "bfs;sst;v73;falsification" TIMEOUT 30)
    endif()

    add_executable(test_bfs_joint_fixed_point_v72
        tests/unit/test_bfs_joint_fixed_point_v72.cpp)
    target_include_directories(test_bfs_joint_fixed_point_v72 PRIVATE ${CMAKE_SOURCE_DIR}/src)
    add_test(NAME test_bfs_joint_fixed_point_v72 COMMAND test_bfs_joint_fixed_point_v72)
    set_tests_properties(test_bfs_joint_fixed_point_v72 PROPERTIES
        LABELS "bfs;sst;v72;conservation;rollback;experimental" TIMEOUT 30)
    if(Python3_Interpreter_FOUND)
        add_test(NAME test_bfs_v72_evidence_falsification
            COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/tests/python/test_bfs_v72_evidence.py)
        set_tests_properties(test_bfs_v72_evidence_falsification PROPERTIES
            LABELS "bfs;sst;v72;certificates;falsification" TIMEOUT 30)
    endif()

    add_executable(test_bfs_joint_momentum_sst_v71
        tests/unit/test_bfs_joint_momentum_sst_v71.cpp)
    target_include_directories(test_bfs_joint_momentum_sst_v71 PRIVATE ${CMAKE_SOURCE_DIR}/src)
    add_test(NAME test_bfs_joint_momentum_sst_v71 COMMAND test_bfs_joint_momentum_sst_v71)
    set_tests_properties(test_bfs_joint_momentum_sst_v71 PROPERTIES LABELS "bfs;sst;v71;experimental")

    add_executable(test_bfs_sst_rc_conservative_v70
        tests/unit/test_bfs_sst_rc_conservative_v70.cpp)
    target_include_directories(test_bfs_sst_rc_conservative_v70 PRIVATE ${CMAKE_SOURCE_DIR}/src)
    add_test(NAME test_bfs_sst_rc_conservative_v70 COMMAND test_bfs_sst_rc_conservative_v70)
    set_tests_properties(test_bfs_sst_rc_conservative_v70 PROPERTIES
        LABELS "bfs;sst;v70;conservation;pressure;fail_closed" TIMEOUT 30)
    # V70: actual shared carrier/SST transaction rollback/commit tests.
    add_executable(test_bfs_v70_full_rollback
        tests/unit/test_bfs_v70_full_rollback.cpp)
    target_include_directories(test_bfs_v70_full_rollback PRIVATE ${CMAKE_SOURCE_DIR}/src)
    add_test(NAME test_bfs_v70_full_rollback COMMAND test_bfs_v70_full_rollback)
    set_tests_properties(test_bfs_v70_full_rollback PROPERTIES
        LABELS "bfs;sst;v70;rollback;atomic;fail_closed" TIMEOUT 30)
    if(Python3_Interpreter_FOUND)
        add_test(NAME test_bfs_v70_evidence_falsification
            COMMAND ${Python3_EXECUTABLE} -m unittest -q
                tests.python.test_bfs_v70_evidence)
        set_tests_properties(test_bfs_v70_evidence_falsification PROPERTIES
            LABELS "bfs;sst;v70;forensics;fail_closed" TIMEOUT 20
            WORKING_DIRECTORY "${CMAKE_SOURCE_DIR}")
    endif()
    # V69: same physical-state RC/SST retransport, read-only fixed-point audit.
    add_executable(test_bfs_sst_flux_picard_v69
        tests/unit/test_bfs_sst_flux_picard_v69.cpp)
    target_include_directories(test_bfs_sst_flux_picard_v69 PRIVATE ${CMAKE_SOURCE_DIR}/src)
    add_test(NAME test_bfs_sst_flux_picard_v69 COMMAND test_bfs_sst_flux_picard_v69)
    set_tests_properties(test_bfs_sst_flux_picard_v69 PROPERTIES
        LABELS "bfs;sst;v69;picard;causal;read_only;fail_closed" TIMEOUT 30)
    # V68: identical-state SST FV flux substitution, fail-closed.
    add_executable(test_bfs_sst_flux_swap_v68
        tests/unit/test_bfs_sst_flux_swap_v68.cpp)
    target_include_directories(test_bfs_sst_flux_swap_v68 PRIVATE ${CMAKE_SOURCE_DIR}/src)
    add_test(NAME test_bfs_sst_flux_swap_v68 COMMAND test_bfs_sst_flux_swap_v68)
    set_tests_properties(test_bfs_sst_flux_swap_v68 PROPERTIES
        LABELS "bfs;sst;v68;causal;read_only;fail_closed" TIMEOUT 30)
    # V67: opt-in read-only counterfactual two-block SST damping probe.
    add_executable(test_bfs_block_probe_v67
        tests/unit/test_bfs_block_probe_v67.cpp)
    target_include_directories(test_bfs_block_probe_v67 PRIVATE ${CMAKE_SOURCE_DIR}/src)
    add_test(NAME test_bfs_block_probe_v67 COMMAND test_bfs_block_probe_v67)
    set_tests_properties(test_bfs_block_probe_v67 PROPERTIES
        LABELS "bfs;sst;v67;counterfactual;fail_closed" TIMEOUT 20)
    # V66 read-only causal audit of carrier phi, rAU, nut and omega FV rows.
    # No new Schur/PCD/Newton method; keep the binary entirely opt-in.
    add_executable(test_bfs_flux_sst_causal_v66
        tests/unit/test_bfs_flux_sst_causal_v66.cpp)
    target_include_directories(test_bfs_flux_sst_causal_v66 PRIVATE
        ${CMAKE_SOURCE_DIR}/src)
    add_test(NAME test_bfs_flux_sst_causal_v66
        COMMAND test_bfs_flux_sst_causal_v66)
    set_tests_properties(test_bfs_flux_sst_causal_v66 PROPERTIES
        LABELS "bfs;sst;v66;causal;fail_closed" TIMEOUT 20)
    add_executable(test_comparable_physical_merit_v65
        tests/unit/test_comparable_physical_merit_v65.cpp)
    target_include_directories(test_comparable_physical_merit_v65 PRIVATE
        ${CMAKE_CURRENT_SOURCE_DIR}/src)
    add_test(NAME test_comparable_physical_merit_v65
        COMMAND test_comparable_physical_merit_v65)
    set_tests_properties(test_comparable_physical_merit_v65 PROPERTIES
        LABELS "bfs;v65;v47;rhie_chow;physical;fail_closed" TIMEOUT 20)
endif()

if(CFDX_BUILD_TESTS AND Python3_Interpreter_FOUND)
    add_test(NAME test_bfs_sst_rc_picard_v69_evidence
        COMMAND ${Python3_EXECUTABLE} -m unittest -q
            tests.python.test_bfs_v69_sst_rc_picard)
    set_tests_properties(test_bfs_sst_rc_picard_v69_evidence PROPERTIES
        LABELS "bfs;sst;v69;picard;causal;fail_closed" TIMEOUT 20
        WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})
endif()

if(CFDX_BUILD_TESTS AND Python3_Interpreter_FOUND)
    add_test(NAME test_bfs_flux_swap_v68_evidence
        COMMAND ${Python3_EXECUTABLE} -m unittest -q
            tests.python.test_bfs_v68_flux_swap)
    set_tests_properties(test_bfs_flux_swap_v68_evidence PROPERTIES
        LABELS "bfs;sst;v68;causal;fail_closed" TIMEOUT 20
        WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})
    add_test(NAME test_bfs_block_v67_evidence
        COMMAND ${Python3_EXECUTABLE} -m unittest -q
            tests.python.test_bfs_v67_block_probe)
    set_tests_properties(test_bfs_block_v67_evidence PROPERTIES
        LABELS "bfs;sst;v67;counterfactual;fail_closed" TIMEOUT 20
        WORKING_DIRECTORY "${CMAKE_SOURCE_DIR}")
endif()

if(CFDX_BUILD_TESTS AND Python3_Interpreter_FOUND)
    add_test(NAME test_bfs_causal_v66_evidence
        COMMAND ${Python3_EXECUTABLE} -m unittest -q
            tests.python.test_bfs_causal_v66)
    set_tests_properties(test_bfs_causal_v66_evidence PROPERTIES
        LABELS "bfs;sst;v66;causal;fail_closed" TIMEOUT 20
        WORKING_DIRECTORY "${CMAKE_SOURCE_DIR}")
endif()

if(CFDX_BUILD_TESTS AND Python3_Interpreter_FOUND)
    add_test(NAME test_bfs_globalization_v65_evidence
        COMMAND ${Python3_EXECUTABLE} -m unittest -q
            tests.python.test_bfs_globalization_v65)
    set_tests_properties(test_bfs_globalization_v65_evidence PROPERTIES
        LABELS "bfs;v65;v47;physical;regression;fail_closed" TIMEOUT 20
        WORKING_DIRECTORY "${CMAKE_SOURCE_DIR}")
endif()

# V76 plotting comparator requires NumPy/Matplotlib and is optional in CI.
# The standalone test checks only parsers/physics-reference provenance and does
# not substitute for an actual CFDX/OpenFOAM field comparison.
option(CFDX_ENABLE_BFS_V76_PLOTS_TESTS "Enable external Python plotting/forensic tests" OFF)
if(CFDX_BUILD_TESTS AND Python3_Interpreter_FOUND AND CFDX_ENABLE_BFS_V76_PLOTS_TESTS)
    add_test(NAME test_bfs_comparison_plots_v76
        COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_SOURCE_DIR}/tests/python/test_bfs_comparison_plots_v76.py)
    set_tests_properties(test_bfs_comparison_plots_v76 PROPERTIES
        LABELS "bfs;sst;v76;reference;plots;forensics" TIMEOUT 30)
endif()

# V76: local log-positive SST 4x4 Newton / experimental regularization.
# Standalone test only; full CFDX native integration requires the V6 source tree.
if(CFDX_BUILD_TESTS)
    add_executable(test_bfs_sst_implicit_block_v76
        tests/unit/test_bfs_sst_implicit_block_v76.cpp)
    target_include_directories(test_bfs_sst_implicit_block_v76 PRIVATE ${CMAKE_SOURCE_DIR}/src)
    add_test(NAME test_bfs_sst_implicit_block_v76
        COMMAND test_bfs_sst_implicit_block_v76)
    set_tests_properties(test_bfs_sst_implicit_block_v76 PROPERTIES
        LABELS "bfs;sst;v76;newton;experimental;fail-closed" TIMEOUT 30)
endif()

# V75: common-state SST budget forensics. Opt-in only, never a physical
# acceptance or native-linear-certification test.
if(CFDX_BUILD_TESTS)
    add_executable(test_bfs_sst_budget_forensics_v75
        tests/unit/test_bfs_sst_budget_forensics_v75.cpp)
    target_include_directories(test_bfs_sst_budget_forensics_v75 PRIVATE ${CMAKE_SOURCE_DIR}/src)
    add_test(NAME test_bfs_sst_budget_forensics_v75
        COMMAND test_bfs_sst_budget_forensics_v75)
    set_tests_properties(test_bfs_sst_budget_forensics_v75 PROPERTIES
        LABELS "bfs;sst;v75;forensics;fail-closed" TIMEOUT 20)
endif()
if(CFDX_BUILD_TESTS AND Python3_Interpreter_FOUND)
    add_test(NAME test_bfs_v75_evidence_falsification
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/tests/python/test_bfs_v75_evidence.py)
    set_tests_properties(test_bfs_v75_evidence_falsification PROPERTIES
        LABELS "bfs;sst;v75;falsification" TIMEOUT 20)
endif()

# V74: fixed V73 direction continuation and independent SST wall-regime audit.
if(CFDX_BUILD_TESTS)
    add_executable(test_bfs_single_direction_continuation_v74
        tests/unit/test_bfs_single_direction_continuation_v74.cpp)
    target_include_directories(test_bfs_single_direction_continuation_v74 PRIVATE ${CMAKE_SOURCE_DIR}/src)
    add_test(NAME test_bfs_single_direction_continuation_v74
        COMMAND test_bfs_single_direction_continuation_v74)
    set_tests_properties(test_bfs_single_direction_continuation_v74 PROPERTIES
        LABELS "bfs;sst;v74;physical;fail-closed" TIMEOUT 30)
    add_executable(test_bfs_wall_regime_v74
        tests/unit/test_bfs_wall_regime_v74.cpp)
    target_include_directories(test_bfs_wall_regime_v74 PRIVATE ${CMAKE_SOURCE_DIR}/src)
    add_test(NAME test_bfs_wall_regime_v74 COMMAND test_bfs_wall_regime_v74)
    set_tests_properties(test_bfs_wall_regime_v74 PROPERTIES
        LABELS "bfs;sst;v74;wall;validation" TIMEOUT 30)
endif()
if(CFDX_BUILD_TESTS AND Python3_Interpreter_FOUND)
    add_test(NAME test_bfs_v74_evidence_falsification
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/tests/python/test_bfs_v74_evidence.py)
    set_tests_properties(test_bfs_v74_evidence_falsification PROPERTIES
        LABELS "bfs;sst;v74;falsification" TIMEOUT 30)
endif()

# V77 genuine native VTU postprocessing and wall-regime evidence, diagnostic only.
# Explicit opt-in: these Python tests require optional vtk/h5py/scipy/matplotlib.
option(CFDX_ENABLE_BFS_V77_NATIVE_DIAGNOSTIC_TESTS
    "Register optional native CFDX VTU/BFS wall-family postprocessing tests" OFF)
if(CFDX_BUILD_TESTS AND CFDX_ENABLE_BFS_V77_NATIVE_DIAGNOSTIC_TESTS)
    if(NOT Python3_Interpreter_FOUND)
        message(FATAL_ERROR "V77 native diagnostic tests need Python3")
    endif()
    execute_process(COMMAND ${Python3_EXECUTABLE} -c
        "import vtk, h5py, scipy, numpy, matplotlib"
        RESULT_VARIABLE CFDX_BFS_V77_PY_STATUS OUTPUT_QUIET ERROR_QUIET)
    if(NOT CFDX_BFS_V77_PY_STATUS EQUAL 0)
        message(FATAL_ERROR "V77 native diagnostics require vtk, h5py, scipy, numpy, matplotlib")
    endif()
    # V78 correct-mesh benchmark comparability gate (no V&V from BFS152).
    add_test(NAME test_bfs_geometry_comparability_v78
        COMMAND ${Python3_EXECUTABLE} -m unittest -q
            tests.python.test_bfs_geometry_comparability_v78)
    set_tests_properties(test_bfs_geometry_comparability_v78 PROPERTIES
        WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
        LABELS "bfs;v78;mesh;reference;fail-closed" TIMEOUT 25)
    add_test(NAME test_bfs_geometry_comparability_v78_validation
        COMMAND ${Python3_EXECUTABLE} -m unittest -q
            tests.python.test_bfs_geometry_comparability_v78_validation)
    set_tests_properties(test_bfs_geometry_comparability_v78_validation PROPERTIES
        WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
        LABELS "bfs;v78;mesh;reference;fail-closed;validation" TIMEOUT 60)
    add_test(NAME test_bfs_mesh_comparison_plots_v78_validation
        COMMAND ${Python3_EXECUTABLE} -m unittest -q
            tests.python.test_bfs_mesh_comparison_plots_v78_validation)
    set_tests_properties(test_bfs_mesh_comparison_plots_v78_validation PROPERTIES
        WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
        LABELS "bfs;v78;mesh;fail-closed;validation" TIMEOUT 60)
    add_test(NAME test_bfs_native_diagnostic_comparison_v77
        COMMAND ${Python3_EXECUTABLE} -m unittest -q
            tests.python.test_bfs_native_diagnostic_comparison_v77)
    set_tests_properties(test_bfs_native_diagnostic_comparison_v77 PROPERTIES
        WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
        LABELS "bfs;v77;native;comparison;fail-closed" TIMEOUT 35)
    add_test(NAME test_bfs_native_diagnostic_comparison_v77_validation
        COMMAND ${Python3_EXECUTABLE} -m unittest -q
            tests.python.test_bfs_native_diagnostic_comparison_v77_validation)
    set_tests_properties(test_bfs_native_diagnostic_comparison_v77_validation PROPERTIES
        WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
        LABELS "bfs;v77;native;comparison;fail-closed;validation" TIMEOUT 180)
    add_test(NAME test_bfs_wall_family_preflight_v77
        COMMAND ${Python3_EXECUTABLE} -m unittest -q
            tests.python.test_bfs_wall_family_preflight_v77)
    set_tests_properties(test_bfs_wall_family_preflight_v77 PROPERTIES
        WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
        LABELS "bfs;v77;wall;qualification;fail-closed" TIMEOUT 35)
    add_test(NAME test_bfs_wall_family_preflight_v77_validation
        COMMAND ${Python3_EXECUTABLE} -m unittest -q
            tests.python.test_bfs_wall_family_preflight_v77_validation)
    set_tests_properties(test_bfs_wall_family_preflight_v77_validation PROPERTIES
        WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
        LABELS "bfs;v77;wall;qualification;fail-closed;validation" TIMEOUT 60)
endif()

if(CFDX_BUILD_TESTS AND CFDX_ENABLE_BFS_V77_NATIVE_DIAGNOSTIC_TESTS AND Python3_Interpreter_FOUND)
    add_test(NAME test_bfs_native_budget_forensics_v77
        COMMAND ${Python3_EXECUTABLE} -m unittest -q
            tests.python.test_bfs_native_budget_forensics_v77)
    set_tests_properties(test_bfs_native_budget_forensics_v77 PROPERTIES
        WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
        LABELS "bfs;v77;native;budget;fail-closed" TIMEOUT 35)
endif()

# V79: the external high/low pressure oracle is READ-ONLY, never a solver gate.
if(CFDX_BUILD_TESTS)
    add_executable(test_pressure_split_oracle_v79
        tests/unit/test_pressure_split_oracle_v79.cpp)
    target_include_directories(test_pressure_split_oracle_v79 PRIVATE ${CMAKE_SOURCE_DIR}/src)
    add_test(NAME test_pressure_split_oracle_v79 COMMAND test_pressure_split_oracle_v79)
    set_tests_properties(test_pressure_split_oracle_v79 PROPERTIES
        LABELS "bfs;v79;pressure;precision;fail-closed" TIMEOUT 20)
endif()
option(CFDX_ENABLE_BFS_V79_PRECISION_AUDIT
    "Enable optional SciPy BFS pressure precision oracle tests" OFF)
if(CFDX_BUILD_TESTS AND CFDX_ENABLE_BFS_V79_PRECISION_AUDIT)
    if(NOT Python3_Interpreter_FOUND)
        message(FATAL_ERROR "V79 pressure precision oracle needs Python3")
    endif()
    execute_process(COMMAND ${Python3_EXECUTABLE} -c "import numpy, scipy"
        RESULT_VARIABLE CFDX_V79_SCIPY_STATUS OUTPUT_QUIET ERROR_QUIET)
    if(NOT CFDX_V79_SCIPY_STATUS EQUAL 0)
        message(FATAL_ERROR "V79 pressure oracle requires optional numpy/scipy")
    endif()
    add_test(NAME test_bfs_pressure_precision_oracle_v79
        COMMAND ${Python3_EXECUTABLE} -m unittest -q
            tests.python.test_bfs_pressure_precision_oracle_v79)
    set_tests_properties(test_bfs_pressure_precision_oracle_v79 PROPERTIES
        WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
        LABELS "bfs;v79;pressure;precision;fail-closed" TIMEOUT 30)
    add_test(NAME test_bfs_pressure_precision_oracle_v79_validation
        COMMAND ${Python3_EXECUTABLE} -m unittest -q
            tests.python.test_bfs_pressure_precision_oracle_v79_validation)
    set_tests_properties(test_bfs_pressure_precision_oracle_v79_validation PROPERTIES
        WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
        LABELS "bfs;v79;pressure;precision;fail-closed" TIMEOUT 30)
endif()
if(CFDX_BUILD_TESTS AND CFDX_ENABLE_BFS_V79_PRECISION_AUDIT)
    add_test(NAME test_bfs_pressure_face_defect_refine_v79
        COMMAND ${Python3_EXECUTABLE} -m unittest -q
            tests.python.test_bfs_pressure_face_defect_refine_v79)
    set_tests_properties(test_bfs_pressure_face_defect_refine_v79 PROPERTIES
        WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
        LABELS "bfs;v79;pressure;physical-face;fail-closed" TIMEOUT 30)
    add_test(NAME test_bfs_pressure_face_defect_refine_v79_validation
        COMMAND ${Python3_EXECUTABLE} -m unittest -q
            tests.python.test_bfs_pressure_face_defect_refine_v79_validation)
    set_tests_properties(test_bfs_pressure_face_defect_refine_v79_validation PROPERTIES
        WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
        LABELS "bfs;v79;pressure;physical-face;fail-closed" TIMEOUT 30)
endif()
if(CFDX_BUILD_TESTS AND CFDX_ENABLE_BFS_V79_PRECISION_AUDIT)
    add_test(NAME test_plot_bfs_pressure_v79
        COMMAND ${Python3_EXECUTABLE} -m unittest -q
            tests.python.test_plot_bfs_pressure_v79)
    set_tests_properties(test_plot_bfs_pressure_v79 PROPERTIES
        WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
        LABELS "bfs;v79;pressure;comparison;fail-closed" TIMEOUT 30)
    add_test(NAME test_plot_bfs_pressure_v79_validation
        COMMAND ${Python3_EXECUTABLE} -m unittest -q
            tests.python.test_plot_bfs_pressure_v79_validation)
    set_tests_properties(test_plot_bfs_pressure_v79_validation PROPERTIES
        WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
        LABELS "bfs;v79;pressure;comparison;fail-closed" TIMEOUT 30)
endif()
if(CFDX_BUILD_TESTS AND CFDX_ENABLE_BFS_V79_PRECISION_AUDIT)
    add_test(NAME test_plot_bfs_pressure_cell_defects_v79_validation
        COMMAND ${Python3_EXECUTABLE} -m unittest -q
            tests.python.test_plot_bfs_pressure_cell_defects_v79_validation)
    set_tests_properties(test_plot_bfs_pressure_cell_defects_v79_validation PROPERTIES
        WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
        LABELS "bfs;v79;pressure;physical-face;fail-closed" TIMEOUT 30)
endif()

# V80: opt-in native high/low pressure defect refinement; simple algebraic
# certificate does not authorize a physical U,p,k,omega transaction.
if(CFDX_BUILD_TESTS)
    add_executable(test_pressure_native_defect_v80
        tests/unit/test_pressure_native_defect_v80.cpp)
    target_include_directories(test_pressure_native_defect_v80 PRIVATE ${CMAKE_SOURCE_DIR}/src)
    add_test(NAME test_pressure_native_defect_v80 COMMAND test_pressure_native_defect_v80)
    set_tests_properties(test_pressure_native_defect_v80 PROPERTIES
        LABELS "pressure;native;v80;conservation;fail-closed" TIMEOUT 20)
endif()

# V80 opt-in bounded-runtime diagnostic: -O1 on the production translation unit.
# Does not change normal optimized Release or default fast-compile settings.
option(CFDX_V80_DIAGNOSTIC_RUNTIME_O1 "Use -O1 for V80 BFS SST diagnosis, not for benchmarks" OFF)
if(CFDX_V80_DIAGNOSTIC_RUNTIME_O1 AND
   CMAKE_CXX_COMPILER_ID MATCHES "^(GNU|Clang)$")
    target_compile_options(cfdx_production_solver PRIVATE -O1 -g0)
endif()
if(CFDX_BUILD_TESTS AND Python3_Interpreter_FOUND)
    add_test(NAME test_bfs_native_v80_evidence
        COMMAND ${Python3_EXECUTABLE} -m unittest -q tests.python.test_bfs_native_v80_evidence)
    set_tests_properties(test_bfs_native_v80_evidence PROPERTIES
        WORKING_DIRECTORY "${CMAKE_SOURCE_DIR}"
        LABELS "bfs;pressure;v80;physical;fail-closed" TIMEOUT 20)
    add_test(NAME test_plot_bfs_native_v80_validation
        COMMAND ${Python3_EXECUTABLE} -m unittest -q
            tests.python.test_plot_bfs_native_v80_validation)
    set_tests_properties(test_plot_bfs_native_v80_validation PROPERTIES
        WORKING_DIRECTORY "${CMAKE_SOURCE_DIR}"
        LABELS "bfs;pressure;v80;physical;fail-closed" TIMEOUT 60)
endif()

# V81 optional read-only SST progress instrumentation.
if(CFDX_BUILD_TESTS)
    add_executable(test_sst_progress_v81 tests/unit/test_sst_progress_v81.cpp)
    target_include_directories(test_sst_progress_v81 PRIVATE ${CMAKE_SOURCE_DIR}/src)
    add_test(NAME test_sst_progress_v81 COMMAND test_sst_progress_v81)
    set_tests_properties(test_sst_progress_v81 PROPERTIES LABELS
        "sst;v81;diagnostic;fail-closed" TIMEOUT 20)
endif()
if(CFDX_BUILD_TESTS AND Python3_Interpreter_FOUND)
    add_test(NAME test_bfs_sst_v81_evidence
        COMMAND ${Python3_EXECUTABLE} -m unittest -q
            tests.python.test_bfs_sst_v81_evidence)
    set_tests_properties(test_bfs_sst_v81_evidence PROPERTIES
        WORKING_DIRECTORY "${CMAKE_SOURCE_DIR}"
        LABELS "sst;bfs;v81;provenance;fail-closed" TIMEOUT 20)
    add_test(NAME test_plot_bfs_sst_v81_validation
        COMMAND ${Python3_EXECUTABLE} -m unittest -q
            tests.python.test_plot_bfs_sst_v81_validation)
    set_tests_properties(test_plot_bfs_sst_v81_validation PROPERTIES
        WORKING_DIRECTORY "${CMAKE_SOURCE_DIR}"
        LABELS "sst;bfs;v81;provenance;fail-closed" TIMEOUT 60)
    add_test(NAME test_run_bfs_sst_sensitivity_v81_validation
        COMMAND ${Python3_EXECUTABLE} -m unittest -q
            tests.python.test_run_bfs_sst_sensitivity_v81_validation)
    set_tests_properties(test_run_bfs_sst_sensitivity_v81_validation PROPERTIES
        WORKING_DIRECTORY "${CMAKE_SOURCE_DIR}"
        LABELS "sst;bfs;v81;provenance;fail-closed" TIMEOUT 60)
endif()

# V82 opt-in SST spatial block trial, standalone fail-closed proof.
if(CFDX_BUILD_TESTS)
    add_executable(test_sst_implicit_spatial_v82 tests/unit/test_sst_implicit_spatial_v82.cpp)
    target_include_directories(test_sst_implicit_spatial_v82 PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/src")
    target_compile_features(test_sst_implicit_spatial_v82 PRIVATE cxx_std_17)
    add_test(NAME test_sst_implicit_spatial_v82 COMMAND test_sst_implicit_spatial_v82)
endif()

if(CFDX_BUILD_TESTS AND Python3_Interpreter_FOUND)
    add_test(NAME test_bfs_sst_v82_evidence
        COMMAND ${Python3_EXECUTABLE} -m unittest -q tests.python.test_bfs_sst_v82_evidence)
    set_tests_properties(test_bfs_sst_v82_evidence PROPERTIES
        WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}"
        LABELS "sst;bfs;v82;provenance;fail-closed" TIMEOUT 20)
    add_test(NAME test_plot_bfs_sst_v82_validation
        COMMAND ${Python3_EXECUTABLE} -m unittest -q
            tests.python.test_plot_bfs_sst_v82_validation)
    set_tests_properties(test_plot_bfs_sst_v82_validation PROPERTIES
        WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}"
        LABELS "sst;bfs;v82;provenance;fail-closed" TIMEOUT 60)
    add_test(NAME test_run_bfs_sst_v82_first_transaction_validation
        COMMAND ${Python3_EXECUTABLE} -m unittest -q
            tests.python.test_run_bfs_sst_v82_first_transaction_validation)
    set_tests_properties(test_run_bfs_sst_v82_first_transaction_validation PROPERTIES
        WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}"
        LABELS "sst;bfs;v82;provenance;fail-closed" TIMEOUT 60)
endif()

# V83 bounded inexact outer-progress policy: never a final convergence certificate.
if(CFDX_BUILD_TESTS)
    add_executable(test_sst_outer_progress_v83 tests/unit/test_sst_outer_progress_v83.cpp)
    target_include_directories(test_sst_outer_progress_v83 PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/src")
    target_compile_features(test_sst_outer_progress_v83 PRIVATE cxx_std_17)
    add_test(NAME test_sst_outer_progress_v83 COMMAND test_sst_outer_progress_v83)
    set_tests_properties(test_sst_outer_progress_v83 PROPERTIES LABELS
        "sst;v83;provisional;fail-closed" TIMEOUT 20)
endif()

if(CFDX_BUILD_TESTS AND Python3_Interpreter_FOUND)
    add_test(NAME test_bfs_v83_case
        COMMAND ${Python3_EXECUTABLE} -m unittest -q tests.python.test_bfs_v83_case)
    set_tests_properties(test_bfs_v83_case PROPERTIES
        WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}"
        LABELS "sst;bfs;v83;provenance;fail-closed" TIMEOUT 20)
endif()

# V84 bounded nonmonotone post-SST outer progress. V8 final gates unchanged.
if(CFDX_BUILD_TESTS)
    add_executable(test_global_outer_progress_v84 tests/unit/test_global_outer_progress_v84.cpp)
    target_include_directories(test_global_outer_progress_v84 PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/src")
    target_compile_features(test_global_outer_progress_v84 PRIVATE cxx_std_17)
    add_test(NAME test_global_outer_progress_v84 COMMAND test_global_outer_progress_v84)
    set_tests_properties(test_global_outer_progress_v84 PROPERTIES LABELS
        "sst;v84;progress;fail-closed" TIMEOUT 20)
endif()

# V85 opt-in six-state progression. No changes to V8 final qualification.
if(CFDX_BUILD_TESTS)
    add_executable(test_global_outer_progress_v85 tests/unit/test_global_outer_progress_v85.cpp)
    target_include_directories(test_global_outer_progress_v85 PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/src")
    target_compile_features(test_global_outer_progress_v85 PRIVATE cxx_std_17)
    add_test(NAME test_global_outer_progress_v85 COMMAND test_global_outer_progress_v85)
    set_tests_properties(test_global_outer_progress_v85 PROPERTIES LABELS
        "sst;v85;progress;fail-closed" TIMEOUT 20)
endif()

# V86: independent native evidence, provenance and physical-spike audit.
# No solver equation or final convergence threshold is modified by these tests.
if(CFDX_BUILD_TESTS AND Python3_Interpreter_FOUND)
    add_test(NAME test_bfs_v86_native_evidence
        COMMAND ${Python3_EXECUTABLE} -m unittest -q tests.python.test_bfs_v86_native_evidence)
    set_tests_properties(test_bfs_v86_native_evidence PROPERTIES
        WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}"
        LABELS "bfs;v86;provenance;physical;fail-closed" TIMEOUT 30)
endif()

# V86 BFS-only explicit opt-in trust-region guard: does NOT certify convergence.
if(CFDX_BUILD_TESTS)
    add_executable(test_bfs_field_trust_guard_v86 tests/unit/test_bfs_field_trust_guard_v86.cpp)
    target_include_directories(test_bfs_field_trust_guard_v86 PRIVATE "${CMAKE_SOURCE_DIR}/src")
    target_compile_features(test_bfs_field_trust_guard_v86 PRIVATE cxx_std_17)
    add_test(NAME test_bfs_field_trust_guard_v86 COMMAND test_bfs_field_trust_guard_v86)
    set_tests_properties(test_bfs_field_trust_guard_v86 PROPERTIES
        LABELS "bfs;v86;sst;trust-region;fail-closed" TIMEOUT 20)
endif()

# V87 necessary-only early velocity rejection: post-SST V86 gate remains mandatory.
if(CFDX_BUILD_TESTS)
    add_executable(test_bfs_early_velocity_screen_v87 tests/unit/test_bfs_early_velocity_screen_v87.cpp)
    target_include_directories(test_bfs_early_velocity_screen_v87 PRIVATE "${CMAKE_SOURCE_DIR}/src")
    target_compile_features(test_bfs_early_velocity_screen_v87 PRIVATE cxx_std_17)
    add_test(NAME test_bfs_early_velocity_screen_v87 COMMAND test_bfs_early_velocity_screen_v87)
    set_tests_properties(test_bfs_early_velocity_screen_v87 PROPERTIES
        LABELS "bfs;v87;sst;early-reject;fail-closed" TIMEOUT 20)
endif()

if(CFDX_BUILD_TESTS)
    add_executable(test_bfs_local_step_trust_v88 tests/unit/test_bfs_local_step_trust_v88.cpp)
    target_include_directories(test_bfs_local_step_trust_v88 PRIVATE "${CMAKE_SOURCE_DIR}/src")
    target_compile_features(test_bfs_local_step_trust_v88 PRIVATE cxx_std_17)
    add_test(NAME test_bfs_local_step_trust_v88 COMMAND test_bfs_local_step_trust_v88)
    set_tests_properties(test_bfs_local_step_trust_v88 PROPERTIES
        LABELS "bfs;v88;sst;local-trust;fail-closed" TIMEOUT 20)
endif()

if(CFDX_BUILD_TESTS)
    if(CFDX_BUILD_TESTS AND Python3_Interpreter_FOUND)
        add_test(NAME test_bfs_pressure_regions_v90
            COMMAND ${Python3_EXECUTABLE} -m unittest -q tests.python.test_bfs_pressure_regions_v90)
        set_tests_properties(test_bfs_pressure_regions_v90 PROPERTIES
            WORKING_DIRECTORY "${CMAKE_SOURCE_DIR}"
            LABELS "bfs;v90;physical;provenance;fail-closed" TIMEOUT 25)
    endif()
    add_executable(test_bfs_pseudo_provisional_v90 tests/unit/test_bfs_pseudo_provisional_v90.cpp)
    target_include_directories(test_bfs_pseudo_provisional_v90 PRIVATE "${CMAKE_SOURCE_DIR}/src")
    target_compile_features(test_bfs_pseudo_provisional_v90 PRIVATE cxx_std_17)
    add_test(NAME test_bfs_pseudo_provisional_v90 COMMAND test_bfs_pseudo_provisional_v90)
    set_tests_properties(test_bfs_pseudo_provisional_v90 PROPERTIES LABELS "bfs;v90;regression")
    add_executable(test_bfs_pressure_transverse_v89 tests/unit/test_bfs_pressure_transverse_v89.cpp)
    target_include_directories(test_bfs_pressure_transverse_v89 PRIVATE "${CMAKE_SOURCE_DIR}/src")
    target_compile_features(test_bfs_pressure_transverse_v89 PRIVATE cxx_std_17)
    add_test(NAME test_bfs_pressure_transverse_v89 COMMAND test_bfs_pressure_transverse_v89)
    set_tests_properties(test_bfs_pressure_transverse_v89 PROPERTIES
        LABELS "bfs;v89;pressure;transverse;fail-closed" TIMEOUT 20)
endif()
if(CFDX_BUILD_TESTS)
    add_executable(test_bfs_selective_retry_v89 tests/unit/test_bfs_selective_retry_v89.cpp)
    target_include_directories(test_bfs_selective_retry_v89 PRIVATE "${CMAKE_SOURCE_DIR}/src")
    target_compile_features(test_bfs_selective_retry_v89 PRIVATE cxx_std_17)
    add_test(NAME test_bfs_selective_retry_v89 COMMAND test_bfs_selective_retry_v89)
    set_tests_properties(test_bfs_selective_retry_v89 PROPERTIES
        LABELS "bfs;v89;pressure;transverse;retry;fail-closed" TIMEOUT 20)
endif()

# Optional Python test dependencies: the validation-mesh generators import
# h5py/numpy unconditionally and a few tests run under pytest. Registering
# them (and non-anchor tests consuming the generated meshes) on a machine without
# those modules only produces ModuleNotFoundError failures unrelated to
# CFDX itself, so disable them at configure time instead. CI installs the
# modules, so the registered suite there is unchanged.
if(CFDX_BUILD_TESTS AND Python3_Interpreter_FOUND)
    execute_process(
        COMMAND ${Python3_EXECUTABLE} -c "import h5py, numpy"
        RESULT_VARIABLE CFDX_H5PY_TEST_DEPS_RESULT
        OUTPUT_QUIET ERROR_QUIET)
    if(NOT CFDX_H5PY_TEST_DEPS_RESULT EQUAL 0)
        message(STATUS
            "Disabling validation-mesh tests: h5py/numpy not available")
        foreach(_cfdx_h5py_test IN ITEMS
                test_generate_2d_validation_meshes
                test_generate_quick_validation_meshes
                test_generate_naca3d_mesh
                test_naca_force_certificate_fail_closed
                test_channel_quick
                test_naca0012_wall_shear_audit_quick
                test_cell_hotspots_native_hdf5_v36
                test_naca0012_extruded_3d_quick
                test_naca3d_thermal_turbulence_smoke
                test_naca3d_linear_conduction_mms
                test_naca3d_wall_quadratic_mesh
                test_naca0012_wall_face_reconstruction_mms
                test_naca_trailing_edge_gradient_mms
                test_bfs_v83_case
                test_bfs_v86_native_evidence
                test_bfs_pressure_regions_v90
                test_bfs_six_schur_common_input_v37
                test_audit_v52_six_schur
                test_naca_mesh_symmetry_extrusion
                test_naca_radial_sweep
                test_naca_split_farfield_generator
                test_bfs_two_grids_v40
                test_bfs_schur_fingerprint_v40
                test_n9_s8_naca0012_contract)
            if(TEST ${_cfdx_h5py_test})
                set_tests_properties(${_cfdx_h5py_test}
                    PROPERTIES DISABLED TRUE)
            endif()
        endforeach()
    endif()
    execute_process(
        COMMAND ${Python3_EXECUTABLE} -c "import pytest"
        RESULT_VARIABLE CFDX_PYTEST_DEPS_RESULT
        OUTPUT_QUIET ERROR_QUIET)
    if(NOT CFDX_PYTEST_DEPS_RESULT EQUAL 0)
        message(STATUS "Disabling pytest tests: pytest not available")
        foreach(_cfdx_pytest_test IN ITEMS
                test_bfs_sst_wall_contract_v6
                test_cell_hotspots_native_e2e
                test_naca_farfield_face_flux_audit
                test_naca_wall_radial_comparison
                test_openfoam_results_cli_production_e2e
                test_sst_persisted_cli_restart_e2e)
            if(TEST ${_cfdx_pytest_test})
                set_tests_properties(${_cfdx_pytest_test}
                    PROPERTIES DISABLED TRUE)
            endif()
        endforeach()
    endif()
    execute_process(
        COMMAND ${Python3_EXECUTABLE} -c "import numpy, scipy"
        RESULT_VARIABLE CFDX_SCIPY_DEPS_RESULT
        OUTPUT_QUIET ERROR_QUIET)
    if(NOT CFDX_SCIPY_DEPS_RESULT EQUAL 0)
        message(STATUS "Disabling scipy tests: numpy/scipy not available")
        foreach(_cfdx_scipy_test IN ITEMS
                test_pcd_v62_selfp_reference)
            if(TEST ${_cfdx_scipy_test})
                set_tests_properties(${_cfdx_scipy_test}
                    PROPERTIES DISABLED TRUE)
            endif()
        endforeach()
    endif()
endif()
