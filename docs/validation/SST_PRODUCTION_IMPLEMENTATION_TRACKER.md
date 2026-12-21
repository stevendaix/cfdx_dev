# SST production-solver implementation tracker

**Status date:** 2026-10-23  
**Overall status:** IN PROGRESS — RANS production selection remains fail-closed.  
**Scope:** Track implementation and qualification evidence for end-to-end SST in CFDX. Update this file in each turbulence PR; do not mark a gate complete without exact-HEAD evidence. Numerical-core implementation is governed by [the RANS/SST method fiche](../audits/09-turbulence-rans.md).

## Current baseline

- [x] Production driver rejects unsupported non-laminar turbulence selections instead of silently solving laminar equations (merged PR #941).
- [x] SST transport APIs, dynamic blending, and explicit opt-in production outer-loop coupling originally developed in #1032 are carried forward in synchronized PR #1047; production E2E and physical qualification remain open.
- [x] Cellwise momentum-viscosity assembly overload exists and has uniform-coefficient equivalence coverage.
- [x] Production solver consumes a cellwise turbulent-viscosity field consistently in predictor, final nonlinear residual, and independent momentum conservation reconstruction (PR #967 merged; end-to-end SST remains disabled).
- [x] The solve accepts an explicit opt-in `SSTProductionRuntime`; SST state is validated and snapshotted per outer attempt, transport is called with the current pressure-corrected mass flux, and `nu_t` refreshes `mu_eff` for the next predictor (synchronized PR #1047, exact-head main CI passed at b1b8ca9; decisive production E2E tests remain open).
- [x] Add a non-production SST case preflight for explicit positive initial `k`/`omega` and validated inlet turbulence intensity/length scale; derive the standard inlet estimates without enabling the production selector.
- [x] Represent explicit per-patch `k`/`omega` boundary-condition types in the persistent case schema and HDF5 round-trip, with compatibility validation.
- [ ] Connect persisted case scalar-boundary metadata and DAT state restoration to the application driver's runtime construction; the current runtime requires the caller to supply validated state and boundary contracts explicitly.
- [ ] Production-path transport MMS on three or more meshes.
- [ ] Frozen DNS channel qualification (Moser–Kim–Mansour), with mesh/y+ sensitivity and independent balance checks.
- [ ] Flat-plate and NACA0012 turbulent validation after channel qualification.

## Latest implementation increment

- [x] Make the experimental implicit k-production tangent follow the
  branch used to assemble the source: the supplied wall production is
  held fixed, and the active cap uses its local limiter. The compensated
  split preserves the original source at the linearization point;
  defaults, boundary conditions and acceptance gates are unchanged.
  The V33/V81 audits and the two physical cell budgets now read the
  full limited production, not the compensated explicit `Sk` term.
  Regressions: `test_sst_closure_input_contract` covers the wall, capped
  and unlimited slopes; `test_sst_wall_operator_v17` checks that the
  implicit split preserves both physical budgets. This does not
  qualify BFS/SST.

- [x] Add `initialize_sst_production_state_from_mesh(...)`: production mesh geometry supplies exact BVH wall distance and boundary-aware strain rate to SST state initialization.
- [x] Add a regression for computed positive wall distance, nonzero strain from fixed inlet data, initialized `k`/`omega`, derived `nu_t`, and invalid velocity-field shape.
- [x] Production outer-loop ownership/advance is wired through opt-in SSTProductionRuntime (original implementation #1032, synchronized in PR #1047). Production E2E and application case/restart wiring remain open.

## Work packages

### T0 — Cellwise effective viscosity plumbing

**Intent:** Establish one authoritative cellwise dynamic-viscosity vector,
`mu_eff[c] = rho * (nu + nu_t[c])`, and use it in every momentum equation path.

- [x] Add an optional cellwise kinematic turbulent-viscosity input to solver controls.
- [x] Reject wrong-sized, negative, or non-finite cell values before mutating the solution (unit regression added).
- [x] Reject ambiguous simultaneous nonzero scalar and cellwise turbulent-viscosity inputs (unit regression added).
- [x] Use the same effective-viscosity vector for all three momentum predictors.
- [x] Use that vector when reconstructing the final momentum equations used for nonlinear acceptance.
- [x] Use the same vector in the independent post-solve momentum flux/balance audit.
- [x] Regression: uniform cellwise viscosity is algebraically equivalent to the legacy scalar-viscosity path (existing assembly regression).
- [x] Regression: invalid cellwise viscosity is rejected.
- [x] Exact-head CI/build/test evidence reviewed for PR #967 before merge.

**Merged prerequisite:** [#967 — cellwise effective viscosity](https://github.com/stevendaix/cfdx_dev/pull/967) (merged).  
**Known risk:** this plumbing alone does not enable SST and must not bypass the production RANS guard.

### T1 — SST fields and boundary contract

- [x] Add preflight validation for explicit initial `k`/`omega` and inlet intensity/length-scale inputs, plus a standard inlet estimate helper (unit tests added; not wired into production selection).
- [x] Add explicit persisted SST scalar-boundary metadata for fixed values, zero gradients, zero wall `k`, and SST wall `omega`; reject missing, duplicate, and patch-incompatible declarations (component tests; not yet consumed by production transport assembly).
- [x] Define a validated in-memory production-state bundle for `k`, `omega`, and derived `nu_t` (PR #993); production-loop ownership is still open.
- [x] Define component-level initialization and DAT restart contracts; reject missing/inconsistent fields (PRs #1006, #1007, #1008, #1009). Production lifecycle wiring and trajectory-equivalence qualification remain open.
- [x] Define persisted scalar-boundary metadata and runtime adapters, including resolved-wall omega face values (PRs #998, #1000); case-to-live-production transport wiring remains open.
- [x] Compute wall distance from the production mesh and validate positivity/finiteness (PR #1024; exact-HEAD unit/CI evidence passed).
- [x] Provide a boundary-aware SST strain-rate reconstruction using explicit fixed-value velocity patch data; retain the existing zero-gradient overload unchanged.
- [ ] Wire production velocity BCs into the boundary-aware strain-rate path and qualify gradient accuracy on representative meshes.
- [ ] Compute `F1`/`F2` from the current accepted state and documented SST equations.
- [x] Provide a reusable atomic transaction primitive covering `U`, `p`, authoritative `phi`, and all SST state fields (PR #995); connecting it to the production nonlinear retry loop remains open.

### T2 — Coupled outer iteration and convergence

- [x] The opt-in production path calls the transactional `k`/`omega` transport update with the current authoritative mass flux (PR #1032); production E2E and physical qualification remain open.
- [ ] Apply declared under-relaxation and positivity/boundedness handling without clipping away failures.
- [x] Refresh wall distance, boundary-aware strain rate, blending and `nu_t` from the current carrier field before the first predictor and during each SST transport step (PR #1032).
- [x] Rebuild `mu_eff[c] = rho * (nu + nu_t[c])` after an accepted coupled iteration for the next momentum predictor (PR #1032).
- [x] Add independent SST convergence/boundedness and dimensionless relative `nu_t`-change gates without mixing dimensional transport residuals into the normalized carrier metric (PR #1047).
- [x] Per-attempt SST snapshot/restore is connected to carrier retry/rejection and unexpected-exception paths; nested rollback regression is covered by PR #1030.
- [ ] Expand the production-solver SST smoke test into decisive E2E assertions for transport invocation, `nu_t`/`mu_eff` refresh timing, and exact restoration after a real retry/rejection. The current smoke test proves the opt-in path is exercised but does not yet prove all three behaviors.
- [ ] Keep unsupported models fail-closed.

### T3 — Transport verification and physical qualification

- [ ] Introduce a reviewed manufactured-source seam through the actual SST transport assembly.
- [ ] Verify each transport equation using independently derived exact source and boundary data.
- [ ] Run at least three mesh levels and report volume-weighted L1, L2, Linf and observed order.
- [ ] Freeze the DNS dataset/version/hash, normalization, sampling plane and comparison metrics before running.
- [ ] Validate turbulent channel: mean velocity, Reynolds stresses where available, friction velocity, y+ distribution, mass balance and pressure-gradient/bulk-flow balance.
- [ ] Demonstrate mesh/y+ sensitivity and solver-iteration convergence.
- [ ] Validate flat plate, then turbulent NACA0012 only after preceding gates pass.

## Related work

- PR #941 — production guard and audit baseline (merged).
- PR #970 — SST strain-rate utility, merged as `374c8fb4` (not production coupling).
- PR #971 — explicit boundary-value Gauss gradient API, merged as `257070a6` (Dirichlet face-value contract only; not full wall treatment).
- PR #972 — closed as superseded by #973; its tracker correction is included in this branch.
- Issue #943 — end-to-end SST coupling plan (created by the prior work; verify issue state/number if the tracker is moved).

### T1 implementation increment — production-owned state contract

- [x] Introduce an explicit `SSTProductionState` bundle for cellwise `k`, `omega`, `nu_t`, wall distance and strain rate.
- [x] Validate field dimensions and finite/physical value ranges before the bundle is used.
- [x] Add explicit value snapshot/restore helpers and unit regressions covering every owned field.
- [x] Wire the validated state into `solve_steady_incompressible` through the explicit opt-in runtime (PR #1032); case/restart construction and production E2E tests remain open.
- [ ] Wire the existing initialization/DAT restore helpers into application case/HDF5 lifecycle and prove continuous-versus-restarted production trajectory equivalence; no implicit defaults or guessed values.
- [x] Extend outer retry/rejection handling to restore SST state alongside carrier rollback and authoritative face mass flux (PR #1032; nested regression in #1030).

This section records the state before PR #1032 and is superseded for production-loop ownership by the latest increment below. PR #1032 now calls SST transport from the opt-in production loop and couples its state to retry/acceptance. The general RANS selector remains fail-closed, and physical qualification is still outstanding.

### T1 implementation increment — atomic carrier/SST transaction primitive

- [x] Add a transaction primitive that snapshots/restores the carrier velocity, pressure, authoritative face mass flux, and all fields in `SSTProductionState` as one unit.
- [x] Test exact rollback across all state groups and verify commit retains candidate fields.
- [x] Connect SST snapshot/restore to production retry/acceptance in PR #1032; nested commit-then-outer-reject regression is in #1030.
- [ ] Define HDF5/restart initialization and construct the state from the actual production mesh.
- [x] Keep the general production turbulence selector fail-closed. The opt-in runtime does not enable the general RANS selector or imply physical qualification.

## Evidence log

| 2026-10-23 | On code head `b1b8ca98654f29818e0b3d8de0b257be211e6a67`, Release/DebugSanitizers, numerical maturity, numerical maturity audit, audit gate, docs, GUI CI, N10 fixture verification and pre-commit passed; total validation and N9 qualification/physical workflows were skipped. Branch was then reconciled with `master` at `1a411dc24312338b39cce30693e8c5ab9b8e9ebc` by merge commit `c14104192dd3d602a289e8ad4d054b474942297e`. The merge commit's exact-head checks are running; no result is claimed yet. Compare reports 20 commits ahead and 0 behind master. | Main synchronization is complete; merge remains blocked on exact-head CI and production E2E, application restart wiring, and trajectory equivalence. No physical qualification claim. |

| Date | Change / evidence | Decision |
|---|---|---|
| 2026-10-19 | Source audit: production solver used one scalar `mu_eff` in predictor, final residual, and independent conservation reconstruction; cellwise assembly overload already exists. | T0 first. Do not enable RANS yet. |
| 2026-10-19 | PR #967 merged as `03ac6f6c`; cellwise effective-viscosity plumbing is integrated. | T0 complete; no RANS enablement implied. |
| 2026-10-19 | PRs #970/#971 passed exact-HEAD CI and numerical maturity workflows, then merged as `374c8fb4` and `257070a6`. | Strain-rate and explicit Dirichlet-face-gradient prerequisites integrated; physical and end-to-end SST gates remain open. |
| 2026-10-19 | Added `sst_case_contract.h` to validate explicit initial k/omega and inlet intensity/length scale, with unit coverage. | Component/preflight only; production guard unchanged. |
| 2026-10-19 | Added typed per-patch SST scalar BC metadata and HDF5 round-trip coverage for inlet fixed values and wall `k=0`/SST-omega wall treatment. Compatibility validator rejects incomplete/duplicate or patch-incompatible contracts. | Persistent metadata only; restart semantics and production application remain open. |
| 2026-10-21 | PR #1024 merged as `63e195ac`; mesh-derived SST initializer uses production mesh wall distance and boundary-aware strain rate. Exact-head DebugSanitizers, Release, audit gate, numerical-maturity, and N10 fixture workflows passed. | Mesh-derived initialization prerequisite complete; live production-loop ownership, SST transport coupling, turbulence convergence, and physical qualification remain open. |

## Merge/promotion rules

- No gate is complete merely because a component unit test passes.
- No merge while required CI is pending or unclear.
- Do not widen tolerances, disable tests, silently fall back to laminar, or substitute a laminar case for DNS evidence.
- Keep the production turbulence guard until all required coupling and qualification gates pass.


### T1 implementation increment — validated DAT state hydration bridge

- [x] Read explicit DAT `k` and `omega` into candidate fields and reject checkpoints without `omega`.
- [x] Stage carrier `U`/`p` and SST fields on temporaries; malformed/incomplete restart must leave the caller's state unchanged.
- [x] Recompute strain-rate magnitude from the restored velocity and recompute `nu_t` from restored `k`/`omega`, current-mesh wall distance and SST blending.
- [ ] Integrate the bridge into the production solve lifecycle and prove continuous-vs-restarted trajectory equivalence.
- [ ] Recompute wall distance through the production wall-distance provider on restart and validate provider/operator equivalence.
- [ ] Keep the RANS/SST selector fail-closed until full coupled-loop and physical qualification gates pass.

This helper is a restart-state bridge only; it is not yet called by the production driver and does not qualify end-to-end SST.

### T1 implementation increment — explicit SST restart scalars

- [x] Extend the native DAT checkpoint format to version 4 with a stable, named `omega` scalar field alongside the existing `k` field.
- [x] Validate omega field shape and finiteness before writing; reject a requested omega field when the checkpoint does not contain it.
- [x] Add a round-trip regression for iteration/time, `k`, and `omega` on the same identified mesh.
- [ ] Wire this format into production SST restart initialization and verify restart-equivalent solution trajectories.
- [ ] Recompute derived `nu_t`, wall distance and strain rate from validated current fields/mesh after restart; do not treat cached derived values as authoritative.
- [ ] Add interrupted/corrupt-checkpoint atomicity coverage before declaring the production restart path complete.

This increment defines persistent scalar names only. It does not serialize the full `SSTProductionState`, establish restart-equivalent production behavior, or enable the RANS selector.

### T1 implementation increment — runtime boundary adapter (merged in PR #998)

- [x] Translate persisted SST fixed-value and zero-gradient conditions into the existing scalar transport boundary API.
- [x] Translate `WALL_K_ZERO` to a zero fixed-value condition for `k`.
- [x] Preserve `WALL_OMEGA_SST` as an explicit unresolved wall-operator obligation; never silently approximate it as fixed-value or zero-gradient.
- [x] Add unit regressions for inlet/outlet mapping and fail-closed wall-omega behavior.
- [ ] Apply this adapter in the production case path only after a qualified SST wall-omega operator exists.
- [ ] Couple boundary handling to production transport and restart state; the production RANS selector remains fail-closed.


### T2 implementation increment — resolved-wall omega face operator (PR #1000 merged)

- [x] Implement the documented resolved-wall value \(\omega_w=6\nu/(\beta_1 y_1^2)\) with finite-positive validation.
- [x] Build explicit per-face omega values from wall patch names and owner-cell-to-face normal distances; reject missing patches, degenerate faces, and patches with no faces.
- [x] Thread the optional face-value contract through SST transport and the transactional update without changing default behavior for existing callers.
- [x] Add a unit regression for the formula and invalid geometry inputs.
- [x] Add a mesh-level integration regression proving only requested wall faces receive finite values and non-wall faces remain unset.
- [x] Build and run targeted numerical tests and the required CI checks on exact HEAD `ff8da5a931e52389e32d777d3a6a9ce2a8f3dcda`.
- [x] Keep the production RANS selector fail-closed until state initialization/restart, full momentum coupling, MMS and turbulent-channel DNS qualification are complete.


### T1 implementation increment — explicit production-state initialization (PR #1006 merged)

- [x] Build uniform initial (k) and (omega) fields only from the explicit case scalar fields validated by the SST case contract.
- [x] Require mesh-sized, finite positive wall distance and finite non-negative strain rate supplied by the production caller; do not invent either field.
- [x] Compute initial (F_2) from the initialized fields and refresh (
u_t) using the SST closure before validating the complete state.
- [x] Add unit coverage for valid initialization and invalid wall-distance/strain-rate input.
- [ ] Wire the initializer to production case loading after restart semantics and wall-distance/strain-rate producers are defined.
- [ ] Add per-cell restart read/write and exact restart-equivalence coverage.
- [ ] Keep the production RANS selector fail-closed; this helper is not a coupled production solve or physical qualification.

| 2026-10-20 | PR #1000 merged as `62166fec`: resolved wall-(omega) face operator and mesh-level face assignment regression; all applicable required workflows on exact head passed. Long validation, thermal/radiation regression and physical SST campaigns were skipped by path filters. | Wall operator component complete; no RANS enablement. |
| 2026-10-20 | Began explicit production-state initializer: requires case-declared initial (k,omega), valid SST boundary metadata, and caller-supplied mesh-sized wall-distance/strain-rate fields; initializes closure (
u_t) and rejects invalid input. | Initialization contract only; production caller/restart/coupled iteration remain open. |


### T1 implementation increment — boundary-aware SST strain rate (PR #1015 merged)

- [x] Add an explicit patch-name to fixed velocity-value overload for SST strain-rate reconstruction.
- [x] Preserve zero-gradient extrapolation for patches without a fixed-value entry and exclude EMPTY extrusion faces from the gradient sum.
- [x] Reject non-finite velocity and boundary values, invalid face ownership, missing boundary patch assignment and invalid cell volumes.
- [x] Add regression coverage proving a fixed-value inlet changes the computed strain invariant and non-finite boundary values fail closed.
- [x] Verify an affine velocity field with fixed-value boundary data on an orthogonal box mesh (PR #1017).
- [x] Preserve fixed velocity boundary values when reconstructing strain rate from a DAT-restored velocity (PR #1018).
- [ ] Connect the production driver's declared velocity BCs to this overload for the live solve.
- [ ] Verify gradient accuracy with boundary-aware manufactured fields on representative non-orthogonal meshes before using it for SST production coupling.

This paragraph records the state before PR #1032 and is superseded for live-loop coupling by that PR. The boundary-aware reconstruction utility still has an open accuracy gate on representative non-orthogonal meshes; PR #1032 wires the utility into the opt-in SST path, but application case/restart construction and production E2E assertions remain open.


### T1 implementation increment — restart boundary-data correctness (PR #1018 merged)

- [x] Expose an explicit fixed-velocity-boundary map on the DAT SST restoration helper.
- [x] Reconstruct restored strain rate with the boundary-aware gradient overload instead of silently assuming zero-gradient boundaries.
- [x] Add a DAT restart regression with non-zero inlet velocity and assert finite, positive restored strain rate.
- [ ] Wire restart restoration into the production driver's actual case/restart lifecycle.
- [ ] Prove continuous-versus-restarted production trajectory equivalence, including mass flux and all SST-owned fields.

Evidence: PR #1017 merged the affine-field boundary reconstruction test; PR #1018 merged the restart-boundary fix. At the time those PRs landed, the work repaired restart reconstruction only. PR #1032 subsequently added opt-in outer-loop coupling; production case/restart lifecycle and physical qualification remain open.


### T1 implementation increment — transport-field shape validation (PR #1020 merged)

- [x] Validate scalar dimension as well as cell/face count for `k`, `omega`, strain rate, wall distance, `nu_t`, and authoritative face mass flux before a transactional transport update.
- [x] Add regressions rejecting vector-valued `k` and vector-valued face mass flux.
- [x] Exact-HEAD CI passed on PR head `4aaa801a8bbf1133b5c608c2bf13f72aa647a932`: Release, DebugSanitizers, GUI/headless, production solver E2E, numerical maturity suite, N10 public fixtures, audit gate, and all applicable N-jobs succeeded. Path-filtered long validation and total-validation workflows were skipped and are not claimed as evidence.
- [x] Merge PR #1020 as `a878408494b5b28d22251adb53adfbf710b8aa65`.

**Decision:** the helper now rejects malformed field shapes at its API boundary. This is input-contract hardening only; it does not integrate SST transport into `solve_steady_incompressible` or enable the production RANS selector.

## Follow-up correction — initialization ordering

- [x] Move the production SST derived-state refresh after `apply_initialization(...)` so uniform/profile/DAT carrier initialization is reflected in wall-aware strain rate and `nu_t` before the first momentum predictor.
- [x] Validate the caller-provided SST state before initialization; derive mesh/carrier-dependent fields only after the initialized velocity is authoritative.
- [ ] Add a focused regression that observes the first predictor's effective viscosity after nontrivial initialization/restart. The existing smoke test does not expose that internal timing directly.
- [ ] Run exact-HEAD Release and DebugSanitizers plus the numerical-maturity and audit workflows before merge.

## Next increment — production E2E and case/restart lifecycle

Synchronized PR #1047 carries the opt-in production outer-loop coupling originally developed in #1032: it refreshes mesh/carrier-derived state, advances SST transport using the current authoritative mass flux, restores SST on retry/rejection, gates convergence on transport status and boundedness, and refreshes `mu_eff` for the next momentum predictor. Remaining work:

1. Expand the production-solver SST smoke test into decisive E2E assertions for transport invocation, `nu_t`/`mu_eff` refresh timing, and exact restoration after a real retry/rejection.
2. Construct `SSTProductionRuntime` from persisted case boundary metadata and initialized or DAT-restored state in the application driver; resolve geometric `WALL_OMEGA_SST` face values explicitly and fail closed when unsupported.
3. Prove continuous-versus-restarted production trajectory equivalence, including authoritative mass flux and all SST-owned fields.
4. Complete transport MMS on at least three mesh levels, frozen DNS channel qualification and mesh/y+ sensitivity, then flat-plate and NACA0012 validation.
5. Keep the general RANS/SST selector fail-closed until physical qualification gates pass.



### Follow-up implementation — issue #1067 (PR in progress)

The next implementation increment is intentionally limited to closing the three production integration gaps below. Do not mark any item complete until a regression exercises the production solve path on the exact PR head.

- [ ] **First-predictor closure and retry rollback:** observe the effective viscosity actually consumed by the first momentum assembly after SST initialization; force a retry after authoritative pressure-corrected face mass flux changes; assert exact restoration of carrier fields, flux, SST-owned fields, convergence monitor, and tentative history before retry.
- [ ] **Application lifecycle:** construct the opt-in runtime from loaded case boundary metadata and DAT-restored state; resolve geometric `WALL_OMEGA_SST` face values from the current mesh; reject incomplete/unsupported inputs without defaults.
- [ ] **Restart equivalence:** compare continuous and interrupted/restarted production trajectories at equivalent accepted iterations for `U`, `p`, authoritative face mass flux, `k`, `omega`, `nu_t`, wall distance, and strain rate; verify malformed checkpoints leave caller state unchanged.

The production RANS/SST selector remains fail-closed. This work is software-integration evidence only; it does not qualify the model physically. No tolerance widening, disabled tests, or silent fallback is allowed.

### Follow-up implementation — SST DAT hydration in the solver API

- [x] When the explicit SST runtime and InitializationMode::Restart are both selected, route the checkpoint's named k and omega fields into the active SSTProductionState through the same staged DAT reader used for carrier U/p.
- [x] Reject caller-supplied k/omega restart targets that disagree with the active SST runtime, avoiding two competing state owners.
- [x] Add a production-solver regression that checks the effective viscosity consumed by the first momentum predictor against the restarted k/omega values.
- [ ] Run the new regression and exact-HEAD Release/DebugSanitizers/numerical-maturity/audit workflows; no test result is claimed until CI reports it.
- [ ] Construct SSTProductionRuntime from persisted case boundary metadata in the application driver, including explicit wall-omega face values. This solver-API change does not complete application case construction.
- [ ] Prove interrupted/restarted trajectory equivalence across carrier fields, authoritative mass flux, and all SST-owned state.



## 2026-10-26 follow-up — application runtime and restart trajectory

**Implementation status: code added; exact-HEAD CI and runtime fixture evidence pending. No physical qualification is claimed.**

- [x] Add an explicit `--experimental-sst` application opt-in. Without this flag, the production turbulence selector remains fail-closed; the flag accepts only case metadata explicitly selecting k-omega SST and does not enable other RANS models.
- [x] Build the runtime from `.cfdx.h5` case metadata: density/kinematic viscosity, explicit initial `k`/`omega`, scalar patch conditions, fixed velocity boundary data, and mesh-derived wall distance/strain.
- [x] Resolve `WALL_OMEGA_SST` to per-face values using the geometric owner-cell-to-face normal distance and the existing `6 nu / (beta1 y^2)` wall formula. Missing/invalid wall geometry fails closed.
- [x] Route the active runtime `k` and `omega` into the solver's staged DAT reader; restart initialization also stages and validates the checkpoint before the solver call.
- [x] Reject the experimental option for non-CFDX-HDF5 inputs and coupled energy, buoyancy, or S2S-radiation cases not yet qualified with SST.
- [x] Add a production solver regression comparing a two-iteration continuous path against a one-iteration + DAT-restart path for `U`, `p`, face mass flux, `k`, `omega`, `nu_t`, wall distance and strain rate.
- [x] Add explicit gate tests proving that the experimental flag permits SST only and does not permit other RANS models.
- [ ] Run and inspect exact-HEAD Release and DebugSanitizers, numerical maturity, audit gate, docs, GUI CI and N10 fixture workflows. Do not infer success from earlier heads.
- [ ] Add a true application-level fixture that invokes `cfdx_production_solver --experimental-sst` on a persisted SST case, including a wall-`omega` patch and a DAT restart; the current app wiring is not yet backed by this full CLI fixture.
- [ ] Demonstrate restart trajectory equivalence on a multi-cell representative mesh and preserve the comparison artifacts.
- [ ] Complete transport MMS and frozen DNS/flat-plate/NACA qualification before removing the explicit experimental status or changing the default production selector.

**Current decision:** keep this increment draft until exact-HEAD CI is green and the CLI-level case/restart fixture is added. The opt-in is an integration seam, not evidence that SST is production-qualified.


## 2026-11-30 follow-up — CLI restart diagnostic and exact-HEAD status

- [x] Improve `tests/python/test_sst_persisted_cli_restart_e2e.py` so one failure report includes strict comparisons for all four fields exposed by the Python DAT reader: `U`, `p`, `k`, and `omega`.
- [x] Preserve the original serialization-equivalence tolerances (`rtol=2e-10`, `atol=2e-12`); no solver equation, acceptance threshold, or skip condition was changed.
- [x] Record the exact-HEAD investigation in issue #1207: the application driver hydrates SST cell fields before entering the solver, while the normal solver initialization transaction reads the DAT again; authoritative face mass flux is restored separately through the solver's `DatRestartFields`.
- [ ] Inspect the all-field failure report on exact HEAD `db51c4976b3b979a6bc10e90017328f95e2cebc4` once Release CTest/Python regression completes.
- [ ] Localize the first divergence across the initialization boundary and first momentum predictor. The current CLI regression compares only the four cell fields returned by `read_dat_restart`; it does not claim direct equality of face mass flux or derived `nu_t`, wall distance, and strain rate.
- [ ] Complete exact-HEAD Release and DebugSanitizers and inspect the BFS/SST campaign artifacts. At the latest status check, both main build/test jobs and the BFS/SST campaign were still running; pre-commit, Lean 4, audit, GUI, TH prerequisites, N10 fixture verification and COUPLED V5 protocol jobs had passed.

**Decision:** restart trajectory equivalence remains unresolved and the general RANS/SST selector remains fail-closed. The diagnostic test change is not a solver fix and does not establish physical SST/BFS qualification.


## 2026-11-30 follow-up — first momentum predictor state capture

### Exact result on HEAD `b2bf948486f4fbd8d7f7a28ccec47aec279a9ac2`

Release build passed. CTest completed with **532/533** tests; the only failure was `test_sst_persisted_cli_restart_e2e`. Python regression completed with **2208 passed, 1 failed, 109 skipped**, the same test. The test now exposed all final persisted-field mismatches while preserving `rtol=2e-10`, `atol=2e-12`:

| Field | Mismatched entries | Max absolute difference | Max relative difference |
|---|---:|---:|---:|
| U | 36/36 | 3.52385418e-05 | 9.778289e-02 (near-zero transverse components dominate) |
| p | 12/12 | 1.5296e-04 | 3.5744e-04 |
| k | 12/12 | 2.76157803e-07 | 2.40410e-05 |
| omega | 12/12 | 9.52864971e-05 | 1.86335e-05 |

The simultaneous drift of carrier and turbulence fields means this cannot be described as a single-field serialization mismatch. It is consistent with a different state or operator entering the second outer iteration, but the final-state data alone do not prove where the first divergence occurs.

### New read-only predictor instrumentation — HEAD `b8cb6787b15e96e1225b2c5666c56787a7df7f29`

- [x] Add an observational callback at the existing `momentum_predictor_callback` hook, immediately before momentum-component assembly.
- [x] Export the first predictor snapshots to `sst_momentum_predictor_states.json`: U, p, face mdot, effective dynamic viscosity, k, omega, nu_t, strain-rate and wall distance.
- [x] Extend the CLI restart regression to compare the continuous run's iteration-2 predictor input against the restarted run's iteration-1 predictor input.
- [x] Keep the final DAT U/p/k/omega comparison and its strict original tolerances; no convergence gate, solver equation or physical acceptance threshold is changed.
- [ ] Read the predictor comparison from the exact-HEAD CI artifact and identify whether the first divergence precedes the momentum predictor or occurs during/after that iteration.
- [ ] Complete Release, DebugSanitizers and BFS/SST campaign on the exact diagnostic HEAD. The previous b2bf948 DebugSanitizers job was cancelled when the branch advanced; no sanitizer result is transferable to b8cb678.

**Decision:** the new callback is diagnostic-only. It does not repair the restart path. The SST trajectory-equivalence gate remains failed until the first divergent state/operator is identified and corrected; the production RANS/SST selector remains fail-closed and BFS physical qualification remains NOT_QUALIFIED.


## 2026-12-01 — Exact-HEAD predictor comparison and CI forensics (`3689c1ba`)

Exact HEAD: `3689c1ba853d04bc533c72d579c280ffcecc8b8a`.

### Exact-HEAD CI

- Pre-commit Fast Guards, Lean 4/Mathlib, documentation, GUI CI, TH production prerequisites, N10 fixture verification, audit gate, qualification-profile activation and COUPLED V5 build/protocol passed.
- Release: build passed; CTest 532/533 and Python 2208 passed, 1 failed, 109 skipped. The only failure is `test_sst_persisted_cli_restart_e2e`.
- DebugSanitizers: build passed; CTest 521/522, with the same SST restart regression as the only failure.
- BFS/SST A/B run 46498485877: SIMPLE and SIMPLE V41 each timed out after 2700 s without convergence evidence; PCD auto and lumped-mass commutator failed within seconds. Full artifact 15423993358 was uploaded. No physical BFS gate passed.

### First-predictor comparison

At the first momentum predictor, the diagnostic reports differences in derived fields:

| Field | max absolute difference | max relative difference |
|---|---:|---:|
| `mu_eff` | 1.442498702e-4 | 1.050791687e-2 |
| `nu_t` | 1.202082252e-4 | 8.349086699e-2 |
| `strain_rate` | 2.236967428e-1 | 9.109660120e-2 |

The first-predictor comparison does not report differences for U, p, mdot, k, omega or wall-distance. After the subsequent step, the persisted U/p/k/omega fields all differ (max absolute differences respectively 3.52385418e-5, 1.5296e-4, 2.76157803e-7 and 9.52864971e-5). Original strict tolerances remain `rtol=2e-10`, `atol=2e-12`.

### Code-path finding and next diagnostic

`restore_sst_production_state_from_dat` reads U/p/k/omega into candidate fields, recomputes strain-rate from restored U and fixed velocity boundary values, recomputes nu_t from k/omega, wall-distance and strain-rate, validates, then publishes the candidate state. The production driver subsequently calls the solver with the DAT path and k/omega pointers; the solver also executes its normal DAT initialization transaction. Face mass flux is passed separately.

The present evidence localizes the first *observed* discrepancy to the derived SST state at predictor entry. It does not yet prove whether the cause is the pre-restore helper, the solver's normal DAT transaction, the boundary values used by the strain-rate reconstruction, or the ordering of the derived-state refresh.

Next experiment: capture the same fields at four control points in both trajectories: (1) immediately after SST pre-restore, (2) immediately after the solver's normal DAT transaction, (3) after the SST derived-state refresh, and (4) immediately before momentum assembly. Include the effective fixed-velocity boundary values and a refresh generation/sequence marker. Do not remove either restoration until this identifies the first transition that changes the state.

**Decision:** no numerical fix is claimed. No tolerance or physical gate is changed. SST remains experimental; BFS physical qualification remains NOT_QUALIFIED. Issue #1207 contains the corresponding forensic update.


## 2026-12-01 — Post-CI restart-path audit (`857ebe4`)

Exact HEAD `857ebe4d51a56ebc2c54bd26fc0d80b26b760a31` CI is complete:

- Release: build passed, N12 quick gate passed, CTest 532/533, Python 2208 passed / 1 failed / 109 skipped. Sole failure: `test_sst_persisted_cli_restart_e2e`.
- DebugSanitizers: build passed, CTest 521/522; same sole SST restart failure.
- BFS/SST: SIMPLE and V41 timed out at 2700 s; PCD auto and PCD lumped-mass commutator failed in under 5 s. No physical BFS gate passed.
- Pre-commit, Lean, audit, docs, GUI, TH prerequisites, N10, COUPLED V5 and qualification-profile activation passed.

### New source-level observation

On the SST restart path, `apps/production_solver/main.cpp` first calls `restore_sst_production_state_from_dat` (around lines 2197–2207), which restores U/p/k/omega and reconstructs wall-distance, strain-rate and nu_t. Later it calls `solve_steady_incompressible` with the same DAT path (around lines 3438–3440), while passing caller-owned k/omega and face-mass-flux fields through `DatRestartFields`. The solver therefore performs its normal DAT transaction a second time.

Derived SST fields are not DAT fields. The helper computes them before the second solver-owned restore. The current callback only captures predictor entry; it does not observe immediately after the internal DAT transaction. Thus the duplicate-restore ordering is now the leading structural hypothesis, but it is not proven to be causal: both reads nominally target the same checkpoint and the helper has SST closure validation responsibilities, while the solver transaction owns normal U/p/face-flux and iteration metadata restoration.

The strain-rate reconstruction uses `compute_sst_strain_rate_with_boundary_values`, which applies boundary-aware WLS gradients from the supplied fixed-value patch map; absent patches use zero-gradient extrapolation. Equal cell-centred U alone is therefore not sufficient evidence of equal reconstructed strain-rate unless the exact effective boundary map is also equal.

### Required next instrumentation

Add a read-only observation seam immediately after the solver's normal DAT initialization transaction and before its first predictor. Capture U/p/k/omega/mdot, current nu_t/strain-rate/wall-distance, and the effective fixed-velocity boundary map there, then capture the same state immediately before predictor assembly. The four-stage comparison must cross the actual internal solver restore boundary; additional main-level pre-call snapshots cannot substitute for it.

No numerical correction is claimed. No tolerance, convergence predicate or physical qualification gate was changed. SST remains experimental and BFS remains NOT_QUALIFIED. Issue #1207 has the corresponding source-level forensic comment.

## 2026-12-02 — Exact-HEAD restart audit and corrected initialization ordering (`db6d1c6`)

Exact PR HEAD: `db6d1c67ad18a9ec9da016f2cfdeef1d8b688f9d`.

### Exact-HEAD CI

- Pre-commit Fast Guards, Lean 4/Mathlib, audit gate, documentation, GUI CI, TH production prerequisites, N10 fixture verification, qualification-profile activation and COUPLED V5 build/protocol passed.
- Release: build, fast CTest and N12 quick gate passed; CTest **532/533**. The sole failing test is `test_sst_persisted_cli_restart_e2e`; Python regression: **2208 passed, 1 failed, 109 skipped**, same test.
- DebugSanitizers: build and fast CTest completed; **521/522**, same sole SST restart regression.
- BFS/SST campaign run `46718835006`: SIMPLE and SIMPLE+V41 both `TIMEOUT_INCOMPLETE` at 2700 s; PCD auto failed after 2.72 s; PCD lumped-mass commutator failed after 0.715 s. The quick BFS fixture exited zero but is not physical qualification. Full artifact: `15536656117`.
- No BFS physical gate passed. Keep BFS `NOT_QUALIFIED` and SST experimental.

### Restart regression measurements

The exact-HEAD failure reports the first-predictor derived-state differences:
- `mu_eff`: max_abs `1.442498702e-4`, max_rel `1.050791687e-2`;
- `nu_t`: max_abs `1.202082252e-4`, max_rel `8.349086699e-2`;
- `strain_rate`: max_abs `2.236967428e-1`, max_rel `9.109660120e-2`.

The test also reports final U/p/k/omega differences. Strict comparison tolerances remain `rtol=2e-10`, `atol=2e-12`.

### Source audit — correction to the duplicate-DAT hypothesis

The solver source at this exact HEAD establishes this order in `solve_steady_incompressible`:

1. `apply_initialization(...)` executes the normal DAT transaction and restores the active SST k/omega targets.
2. `initialized_state_callback` runs immediately after that transaction.
3. `refresh_sst_production_derived_state_from_mesh(...)` recomputes wall distance, strain rate and `nu_t` from the post-initialization U and the solver's effective fixed-velocity boundary map.
4. `mu_eff` is then rebuilt from the refreshed `nu_t`.
5. The restored face mass flux is installed later, before the first momentum predictor.

Therefore the duplicate DAT read is confirmed, but the earlier claim that the solver enters the first predictor with a stale derived SST state merely because the second DAT read follows the driver's helper is **not supported**: an explicit derived-state refresh occurs after the internal restore. The exact source also shows that `initialized_state_callback` is a useful observation point before refresh, while the existing momentum-predictor callback observes the state after refresh.

### Next diagnostic — no speculative numerical change

Extend the read-only CLI evidence to capture and compare:
- A: immediately after `restore_sst_production_state_from_dat` in the driver;
- B: inside `initialized_state_callback`, immediately after the solver-owned DAT transaction and before derived refresh;
- C: at the first predictor callback, after derived refresh and after restored face flux installation.

Each snapshot must include U/p/k/omega, wall distance, strain rate and `nu_t`; the predictor snapshot must also retain mdot and effective `mu_eff`. Serialize the exact fixed-velocity patch map used by both the driver and solver so equality is checked rather than assumed. Compare continuous iteration 2 against restarted iteration 1 at matching control points.

Do not remove either DAT read, change the refresh, alter tolerances, or tune SST damping until this experiment identifies the first transition where the trajectories diverge.

## 2026-12-02 — Three-stage SST restart instrumentation added (`046eff7`)

The read-only diagnostic now records the actual state across the three initialization boundaries identified above:

- **A — driver hydration:** immediately after `restore_sst_production_state_from_dat`, write `sst_driver_pre_solver_state.json` with U/p/k/omega, nu_t, strain rate, wall distance and the driver's fixed-velocity patch map.
- **B — solver DAT transaction:** the existing `initialized_state_callback` writes `sst_pre_refresh_state.json` immediately after `apply_initialization` and before `refresh_sst_production_derived_state_from_mesh`, with the same fields and patch map.
- **C — predictor entry:** the existing predictor snapshot continues to record U/p/k/omega, nu_t, strain rate, wall distance, mdot and mu_eff; it now also records the fixed-velocity patch map after the derived-state refresh and face-flux restoration.

The Python CLI regression reports A→B and B→C field deltas and checks the patch-map identity, alongside the existing continuous-iteration-2 versus restarted-iteration-1 strict predictor comparison. These intermediate deltas are diagnostic-only; they do not create new acceptance conditions. The original strict equivalence gate remains unchanged at `rtol=2e-10`, `atol=2e-12`.

**Verification status:** instrumentation and regression changes are committed, but no build, Python test, Release, DebugSanitizers or exact-HEAD CI result is available yet for `046eff7`. The current PR head must be checked after workflows run. No root cause or numerical correction is claimed.

## 2026-12-03 — Forensic analysis of exact-HEAD BFS/SST campaign (`5afd8dc`)

Workflow run `46977232019` completed on exact branch HEAD `5afd8dc5697c1502cec327e8ce670b296fece161`. Build and artifact upload succeeded; the controlled campaign failed. Complete artifact `15672580245` (44,198,399 bytes; SHA-256 `83d527129a11c5bf4f5e651e4a592b9592b88c262097fef8e0fe1ce5085ee1f9`).

### PCD blocker is the first coupled linear solve

Both PCD variants fail at nonlinear iteration 1, before any SST transport or outer convergence evidence:

- `bfs_pcd_auto`: FGMRES, actual preconditioner `coupled_block_schur`, resolved Schur `pcd`; status `1`, 2000 iterations, true relative residual `5.981975e-3` (absolute residual `5.790201e-3`).
- `bfs_pcd_lumped_mass_commutator`: same dispatch, status `1`, 2000 iterations, true relative residual `6.441945e-3` (absolute residual `6.235424e-3`). Runtime trace confirms the expected `LumpedMassCommutator` action is enabled.

Both stop with `COUPLED_LINEAR_UNCHANGED_RETRY_V37 ... committed=0 qualified=0`; no convergence JSON is produced. The commutator option does not resolve the FGMRES stagnation. This is a coupled linear-preconditioner blocker, independent of the SST restart and SST transport defects.

### SIMPLE and SIMPLE-V41 reach the SST transport blocker

- `bfs_simple`: 859 outer iterations observed; timeout at 2700 s during `SST_TRANSPORT_BEGIN` at iteration 859.
- `bfs_simple_v41_two_cycle`: 860 outer iterations observed; same timeout at iteration 860. V41 does not remove the stall.

At iterations 857–858, the k returned-state residual is approximately `2.6e-12` to `9.0e-12`, while the omega residual remains approximately `12.08`. Global nonlinear merit remains approximately `3.21`; the state is explicitly `qualified=0`. Thus the current inner bottleneck is omega, not k or the pressure correction.

### V42 row evidence: not a floating-point cancellation signature

At the last available SST stall, the worst omega row is cell 1 (local criterion) or cell 16 (row-scaled criterion). For the SIMPLE case, cell 1 has:

- native signed FV residual `-9.168989707`;
- RHS `9.219558900`, diagonal contribution `1.292496401`, off-diagonal contribution `-1.241927208`;
- row L1 `4.28056e-3`, local field scale `6.65162e2`;
- physical source contribution `-9.168989707`, convection `-2.10440e-1`, diffusion `1.43966e-1`, destruction `6.64741e-2`, cross diffusion `0`;
- source-identity error `0`, FV closure error about `1.8e-15`;
- cancellation ratio `1.0055` (near unity, i.e. no severe cancellation);
- `owner_constraint=0`, `wall_dirichlet_faces=1`.

V41 shows the same pattern: omega row-scaled defect remains about `2.27e3`, with local relative defect about `2.93`. Therefore the event name `SST_FP64_PRECISION_STALL_V14` must not be interpreted as proof of catastrophic FP64 cancellation. The V42 evidence shows a large physical omega row defect dominated by the assembled source contribution, with internally consistent source and FV budget identities. It does **not** yet identify which omega source/closure term is physically or algebraically wrong.

### Next targeted audit

1. Capture the inner omega linear solve status and before/after linear residual at the precision-stall event; current log omits these fields.
2. Emit the omega source decomposition and current `k`, `omega`, `S`, `F1/F2`, wall distance and wall-production state at the worst cells, then independently recompute the omega source terms.
3. Trace whether the wall-adjacent Dirichlet face contribution and the interior production/destruction terms use consistent sign, volume scaling, and the same returned-state `F1/F2`/cross-diffusion values.
4. Keep PCD separate: investigate FGMRES/preconditioner action and the exact first-iteration coupled operator without changing SST controls.
5. Do not change convergence tolerances, relax the nonlinear gate, or promote either campaign.

### Verification status

This campaign artifact is from the exact code HEAD `5afd8dc`, but it is a BFS/SST workflow, not a Release/DebugSanitizers run of the SST restart E2E. The A/B/C restart instrumentation therefore remains unverified by an exact-head restart CI result. No physical BFS certificate was produced.

## 2026-12-03 — Omega stall diagnostics expanded (`17008ca`)

Following the artifact review, the V42 stall record now emits the actual inner linear solver status and before/after residuals for both k and omega. The worst omega rows also report the returned local state and source inputs: k, omega, strain rate, wall distance, F1/F2, cross-gradient, nu_t, omega Su/Sp, gamma_w, wall production G and owner-constraint target when present. This is read-only evidence; the convergence gate and state are untouched.

The first pre-commit run on the code increment caught only Ruff formatting in the previously added Python E2E diagnostics. Those formatting changes were applied in `17008ca`; Ruff check itself had passed. Exact-head pre-commit and C++ build/test verification for the formatted HEAD are pending. The subsequent BFS/SST workflow is also pending.

The source-level interpretation remains provisional: artifact V42 shows a large omega FV row defect dominated by the assembled source contribution, with near-unity cancellation ratio and internally consistent source/FV budget identities. It does not yet prove which source, boundary term or coefficient is incorrect. The added output is intended to make that next distinction possible.
