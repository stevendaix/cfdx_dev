# CFDX

CFDX is a high-performance, general-purpose computational fluid dynamics
(CFD) framework written in C++17, with Python tooling for mesh import,
case preparation and post-processing.

## Documentation

The full documentation lives in [`docs/`](docs/README.md) and is split
into four domains:

- [Theory](docs/theory/README.md) — methods and mathematics
- [User](docs/user/README.md) — using CFDX
- [Developer](docs/developer/README.md) — implementation and extension
- [V&V](docs/vv/README.md) — verification and validation evidence

## Building

CFDX uses CMake (3.16 or newer) and a C++17 compiler. Optional
dependencies include MPI and HDF5; when they are not found, the
corresponding features are disabled and CMake reports that at configure
time.

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel
ctest --test-dir build -LE long --output-on-failure
```

For a minimal serial build without MPI or HDF5:

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Debug \
  -DCFDX_ENABLE_MPI=OFF -DCFDX_USE_HDF5_SERIAL=OFF \
  -DCFDX_BUILD_RUNTIME_TESTS=OFF
cmake --build build --parallel --target cfdx_core cfdx_production_solver
```

Some Python tests additionally require packages such as `meshio`,
`h5py`, `numpy` and `pytest`; tests whose dependencies are missing are
skipped at configure time. In particular, both meshio tests
(`test_meshio_bridge`, `test_mesh_geometry_matrix`) require all of
`meshio`, `numpy` and `h5py`.

## Repository layout

- `src/cfdx/` — core library (mesh, geometry, fields, solvers, I/O)
- `apps/` — executables (production solver, thermal solver, converter…)
- `tests/` — unit, integration, numerical and validation tests
- `scripts/` — Python tooling and mesh import bridges
- `docs/` — theory, user, developer and V&V documentation
