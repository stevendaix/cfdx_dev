# CFDX local CI — pre-push checks

Goal: detect failures before a remote push, reuse the native build and avoid
a GitHub Actions campaign for each correction. This is a local Linux/POSIX
preflight, not a GitHub Actions emulator or an authoritative merge check.

## Usage

Use a dedicated trusted checkout, a locally committed candidate, and a
locally available baseline (e.g. origin/master). Install the same build and
Python prerequisites as .github/workflows/cfdx-ci.yml and Ruff in advance.
The runner does not clone, install packages, push, or access GitHub.

    python -m unittest discover -s tools/local_ci -p 'test_*.py' -v
    python tools/local_ci/local_ci.py knowledge --base origin/master --work-dir /tmp/cfdx-ci
    python tools/local_ci/local_ci.py policy --base origin/master --work-dir /tmp/cfdx-ci
    python tools/local_ci/local_ci.py release --base origin/master --work-dir /tmp/cfdx-ci --jobs 4
    python tools/local_ci/local_ci.py sanitizers --base origin/master --work-dir /tmp/cfdx-ci --jobs 2

Use --plan to inspect commands without executing or claiming a PASS.
Use an operator-selected persistent external workspace for repeated builds;
the per-profile CMake directory is reused. Keep one dedicated checkout per
worker/workspace; do not edit or switch branches while a job is running.
The file lock prevents concurrent runs sharing that workspace, not external
processes editing the checkout. Use trusted source and build directories.

## Scope

All profiles lint/format changed existing Python files with Ruff (missing
Ruff fails the step rather than silently skipping). knowledge runs offline
Knowledge tests and the MCP contract if present. policy runs the existing
CI policy and CTest/CI Python test families. release and sanitizers configure,
build and execute native CTest with the same label exclusions as the hosted
fast matrix. Sanitizers also use the existing unity setting and sanitizer
environment. Native jobs do not reproduce the hosted Python regression,
N12 gate, NACA benchmark, full N-level or physical campaigns. The existing
qualification.py catalog remains the authority for domain qualification.

Results: SHA/base/profile, each command, exit code and elapsed duration in
a uniquely named JSON file. A full, clean checkout is required before and after;
index flags that hide tracked files (assume-unchanged or skip-worktree,
including sparse checkouts) invalidate local evidence.
Missing suites, nonzero exit, timeout or source drift cannot be a PASS.
Timeout kills the POSIX process group. A local report is not signed or
independently attested and must never be published as a protected GitHub
check. Native CTest writes fresh JUnit evidence per run. Release and sanitizer
runs report passing and skipped counts and require at least one test to
actually pass; an all-skipped run cannot be a PASS. JUnit must also have
consistent suite/case structure, unique test names, finite nonnegative elapsed
times and matching declared counters (including disabled versus skipped).
Discovered Python
unittest suites likewise require at least one actual successful test;
all-skipped or expected-failure-only suites cannot qualify.

## Agent workflow

1. Inspect open PRs and existing evidence. Work on one coherent increment.
2. Run targeted local tests and lint before pushing, where a checkout exists.
3. Group corrections into a single coherent push per tested increment, not a
   series of speculative remote commits. Do not repeatedly retrigger unchanged
   HEADs. Prefer a local build and reuse its cache.
4. If full checkout is unavailable, run an extracted test with explicit
   limitations or batch one remote correction, without claiming native proof.
5. Keep all current GitHub required checks, independent review and numerical
   qualification. Do not relax thresholds or skip gates. Heavy workflow
   trigger changes require a separate reviewed impact matrix with tests.

No new GitHub workflow is introduced by this tool. No permanent worker is
provisioned. A future step is to measure GitHub job minutes and queue time,
share the native command definitions with hosted CI, add targeted profile
execution and persistent isolated workers, then reduce redundant remote
campaigns only after checking branch protection and equivalent coverage.

## Targeted numerical preflight

For a small equation audit, compile only the explicit native test targets
and require every named CTest result in a fresh JUnit artifact:

    python tools/local_ci/local_ci.py targeted --target test_null_space --test test_null_space --base origin/master --work-dir /tmp/cfdx-ci

Repeat --target and --test when the regression needs multiple executables,
including any required fixture targets. The CTest regex is anchored and
escaped. The existing ctest_timings.py validator rejects missing, duplicate,
failed or skipped selected tests. A partial selection is never a full
qualification.

For a domain, reuse the existing qualification.py catalog (no duplicate
test mapping):

    python tools/local_ci/local_ci.py targeted --domain linalg --scope quick --base origin/master --work-dir /tmp/cfdx-ci
    python tools/local_ci/local_ci.py targeted --domain momentum --scope extended --base origin/master --work-dir /tmp/cfdx-ci

Quick builds only the catalog's listed targets; extended builds all targets
as required by the canonical helper. Total is deliberately rejected. The
default MPI/HDF5 configuration matches the hosted targeted profile; --mpi
OFF is a separate local serial configuration, not equivalent MPI evidence.
Optional ccache is detected locally for all native profiles (release,
sanitizers and targeted). Build trees are keyed by checkout path,
exact commit and profile (including MPI mode). This prevents old binaries from validating a different commit
when restored sources have unchanged timestamps. Use ccache for reuse across
commits. Old build trees can be removed under the work directory when no CI
command is running. Use a fresh work directory after a toolchain change.
Every execution has a distinct artifact directory named in its JSON report. The clean-checkout, lock, timeout and local-only evidence rules
remain in force. No new Actions workflow or remote trigger is introduced.

## Historical compiler-cache diagnostics

`cache_diagnostics.py` accepts one JSON record per observed, completed build job
(`run`, `job`, `head`, `name`, `buildSeconds`, and `summary` containing the
ccache restoration line and final human-readable counters). It checks count and
rounding consistency and reports build durations, cache misses, cleanups, and
observed saturation. It does not change cache limits, start CI, or establish a
speedup or qualification. Compare identical SHA, tools and runner before any
optimization experiment; independently verify the available cache quota.
