# CSR / Lean runtime conformance — audit and test evidence

**Status:** implementation-level regression coverage added; cross-language fixture equivalence remains open.  
**Scope:** mesh topology only. No solver, discretization, tolerance, or qualification policy changes.

## 1. Contract being compared

The Lean module `formal/lean/CFDX/Geometry/CsrTopology.lean` defines
`CsrCellFaceStorage` over `OwnerNeighbourTopology`. Its relevant fields are:

| Lean assumption | Runtime representation / check |
|---|---|
| `cellFaces : Cell → List Face` | `CellConnectivity::faces()` with `offsets()` in `src/cfdx/core/mesh/cell.h` |
| `nodup` | `Mesh::topo_validate()` reference-count check, together with required owner/neighbour membership |
| `owner_stores` | owner-cell scan in `Mesh::topo_validate()` |
| `neighbour_stores` | neighbour-cell scan in `Mesh::topo_validate()` for internal faces |
| `only_owner_neighbour_stores` | derived at runtime from the expected total reference count plus mandatory owner/neighbour references |
| boundary has no neighbour | `FaceOwnership::BOUNDARY == -1` and `FaceOwnership::is_consistent()` |

The implementation is in:
- `src/cfdx/core/mesh/mesh.h` — `Mesh::topo_validate()`;
- `src/cfdx/core/mesh/cell.h` — CSR offsets and face references;
- `src/cfdx/core/mesh/ownership.h` — owner/neighbour and the unique boundary sentinel;
- `formal/lean/CFDX/FiniteVolume/Conservation.lean` and
  `formal/lean/CFDX/Geometry/CsrTopology.lean` — abstract mathematical contract.

## 2. Why the global reference-count check matters

For a valid topology, the required number of cell-face references is

`2 * n_internal_faces + n_boundary_faces`.

The validator separately requires every face to occur in its owner cell and,
for every internal face, in its neighbour cell. These mandatory occurrences
already account for the full expected count. Therefore, if the total count is
also exact, an additional duplicate or a third-cell occurrence cannot be
present without violating the count. This is the runtime argument supporting
the Lean `nodup` and `only_owner_neighbour_stores` conditions.

This reasoning depends on the owner/neighbour validation and the CSR offsets
being valid. It is not a proof that every possible memory-corrupted object is
safe to inspect; malformed-offset hardening is a separate concern.

## 3. Regression coverage added

`tests/unit/test_mesh.cpp` now includes deterministic cases for:

1. a valid two-cell, one-internal-face CSR fixture;
2. duplicate occurrence of a boundary face in its owner cell;
3. a boundary face referenced by a third/non-owner cell;
4. duplicate occurrence of an internal face in its neighbour cell.

The negative cases preserve the expected global reference count (12) while
introducing an extra occurrence and compensating for it by omitting a required
owner occurrence. They therefore exercise the actual cardinality argument:
the validator must reject because a mandatory owner reference is missing,
not merely because the total CSR length is wrong. The neighbour-duplicate
case similarly verifies that an extra neighbour occurrence cannot be hidden
by an otherwise exact global count.

These tests do not claim that the validator has an independent per-cell
`NoDup` scan; the current runtime argument is the combination of exact total
cardinality and mandatory owner/neighbour membership. They complement the
existing cube, invalid-owner, out-of-range-reference, and boundary-patch
tests.

## 4. Evidence boundary

This closes a useful implementation-test gap: the exact runtime validator
paths that support the Lean storage assumptions now have explicit positive
and negative regression cases.

It does **not** yet establish a machine-checked correspondence between a
runtime `Mesh` and a Lean `CsrCellFaceStorage`. The current C++ tests and
Lean model are separate representations. A later stage should introduce a
versioned topology fixture/manifest (cell count, face count, owner,
neighbour, CSR offsets, CSR face ids) consumed by both test paths, or export
that manifest from C++ and validate it independently in Lean.

No universal conformance claim should be made until that shared-fixture step
is implemented and CI evidence is attached to the same commit.

## 5. Validation plan

- Run the existing `test_mesh` target in Release and DebugSanitizers.
- Run Lean/Mathlib verification unchanged; this PR does not modify Lean.
- Inspect the exact-head CI jobs and preserve all existing gates.
- Do not infer numerical qualification from topology unit tests.

## 6. Symbolic scalar matrix graph reuse — experimental

`ScalarCsrPattern` constructs a sorted, unique cell-adjacency CSR graph once from the owner/neighbour topology, including explicit diagonal entries and coalescing repeated cell pairs. The finite-volume numeric assembler can accumulate face coefficients directly into this graph in the original face traversal order, then use `SparseMatrix::from_sorted_csr`; the legacy map/COO path remains the default. `CFDX_SCALAR_CSR_ASSEMBLY=1` opts in on a steady fixed mesh. A missing graph slot and a mismatched mesh fail explicitly. Numeric values are per-assembly and no global cache is used. This is not yet a persistent matrix allocation or preconditioner reuse implementation.

The runtime oracle in `tests/unit/test_finite_volume_transport.cpp` compares all CSR offsets/columns/values, source, diagonal and conservation metrics with zero tolerance across signed/zero flux, constant/variable diffusion, bounded/unbounded convection, and ten reconstruction schemes. This is implementation-level evidence pending CI; it does not claim that Lean verifies C++ or that a speedup has been measured. No equation or convergence gate is changed.

## 7. Numeric buffers and reusable preconditioner context

`assemble_scalar_equation_into` accepts a caller-owned workspace and retained equation. On a certified identical symbolic graph it refreshes the numeric values in place, retaining CSR offsets, columns, coefficients, RHS and diagonal allocations. Non-finite candidates are rejected before publishing the replacement. The original returning API is kept. The SST inner transport loop retains separate k/omega equations and shares only temporary assembly scratch; no graph is reused across different meshes. The existing preconditioner lifecycle context skips snapshot copies on an unchanged matrix and retains graph snapshots on numeric refresh. The implementation does not change preconditioner selection or assume that every `update_values` implementation avoids a rebuild. Targeted tests require stable buffer addresses, legacy-equivalent coefficients, and rejection without modifying the last valid equation. Exact-head tests and performance measurements are required before promotion.

## 2026-12-12 — Production momentum retained buffers and scalar PC sessions

The full vector-viscosity momentum assembler now has an `into` overload; the legacy returning API remains available. The outer steady solve retains three independent equations only for the explicit CSR option, and one caller-owned scratch workspace. Every assembly overwrites the coefficients and RHS before relaxation, including after a rejected trial. `CFDX_SCALAR_PC_REUSE=1` now also retains one scalar session per momentum component in the segregated steady path; coupled and pressure dispatch are unchanged. Session counters are reported separately and numeric updates do not necessarily imply retained factorization. The matched cavity workflow now executes legacy / CSR / PC / CSR+PC and checks exact CSR-only aligned fields plus fixed 1e-8 absolute velocity/mean-free pressure and 1e-12 cell mass comparisons for preconditioner variants. These are comparison gates, not changes to solver convergence tolerances. The native anisotropic benchmark reports actual setup failure reasons. Exact-head tests pending.

## Retained numeric staging and non-orthogonal scratch

AMG numeric refresh retains a separate staging level vector, copies into its existing capacity, and swaps certified numeric buffers only after all levels pass. Rejected refreshes leave active levels intact. This trades retained memory for fewer repeated allocations; the level-vector resize counter is not a count of all internal allocations. The native A/B CSV now includes grid/operator complexity and staging resize count. The scalar assembly workspace also retains non-orthogonal face flux scratch, zeroed on every assembly; the standalone returning API is unchanged. No discretization, thresholds or baseline scenarios changed. Exact-head tests and memory/time measurements remain required.

## Avoid redundant copies within retained AMG staging

The finest staging matrix refresh copies only coefficients after exact graph comparison; coarse staging matrices retain their graph and the Galerkin numeric product replaces every coefficient after verifying the pruned graph. The original matrix and transfer remain untouched until the transaction commits. The cumulative `staging_graph_copies` counter records full matrix copies required by this path, not all reads or allocations. A repeated scale-only refresh must not increment the counter; the test also retains independent true residual verification. No change to numerical operators, pruning threshold, or failure policy.
