#!/usr/bin/env python3
"""Compare PCGAMG on exactly the CSR benchmark_native_sa exported.

Run in a serial PETSc installation with petsc4py and scipy. All timers exclude
matrix/RHS loading and the independently calculated residual and error.
"""

import argparse
import csv
import statistics
import sys
import time
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cases", type=Path)
    parser.add_argument("--repeats", type=int, default=5)
    args = parser.parse_args()
    if args.repeats < 1:
        parser.error("--repeats must be positive")
    try:
        import numpy as np
        from petsc4py import PETSc
        from scipy.io import mmread
    except ImportError as exc:
        print(f"Reference not available: {exc}", file=sys.stderr)
        return 77
    if PETSc.COMM_WORLD.getSize() != 1:
        parser.error("Use exactly one MPI rank")
    if np.dtype(PETSc.ScalarType) != np.dtype("float64"):
        parser.error("Use real double precision PETSc")

    writer = csv.writer(sys.stdout)
    writer.writerow(
        (
            "kind",
            "n",
            "pass",
            "iters",
            "setup_ms",
            "cold_solve_ms",
            "warm_solve_ms",
            "residual",
            "error",
        )
    )
    print(
        f"PETSc {PETSc.Sys.getVersion()}; FGMRES(35), GAMG defaults; "
        "rtol=1e-10, atol=0, max_it=250",
        file=sys.stderr,
    )
    success = True
    for kind in ("pressure", "conduction_A", "conduction_B"):
        csr = mmread(args.cases / f"{kind}.mtx").tocsr()
        csr.sort_indices()
        rhs = np.loadtxt(args.cases / f"{kind}.rhs")
        exact = np.loadtxt(args.cases / f"{kind}.exact")
        setup, cold, warm, iterations = [], [], [], []
        residual, error, passed = 0.0, 0.0, True
        for _ in range(args.repeats):
            matrix = PETSc.Mat().createAIJ(
                size=csr.shape,
                csr=(
                    csr.indptr.astype(PETSc.IntType),
                    csr.indices.astype(PETSc.IntType),
                    csr.data.astype(PETSc.ScalarType),
                ),
                comm=PETSc.COMM_SELF,
            )
            null = None
            if kind == "pressure":
                null = PETSc.NullSpace().create(constant=True, comm=PETSc.COMM_SELF)
                matrix.setNullSpace(null)
                matrix.setNearNullSpace(null)
            b = PETSc.Vec().createWithArray(rhs.copy(), comm=PETSc.COMM_SELF)
            x = b.duplicate()
            ksp = PETSc.KSP().create(comm=PETSc.COMM_SELF)
            ksp.setOperators(matrix)
            ksp.setType("fgmres")
            ksp.setGMRESRestart(35)
            ksp.setPCSide(PETSc.PC.Side.RIGHT)
            ksp.setNormType(PETSc.KSP.NormType.UNPRECONDITIONED)
            ksp.setTolerances(rtol=1e-10, atol=0.0, max_it=250)
            ksp.getPC().setType("gamg")
            ksp.setInitialGuessNonzero(False)
            start = time.perf_counter()
            ksp.setUp()
            setup.append(1000 * (time.perf_counter() - start))
            for samples in (cold, warm):
                x.set(0)
                start = time.perf_counter()
                ksp.solve(b, x)
                samples.append(1000 * (time.perf_counter() - start))
                sol = x.getArray(readonly=True).copy()
                iterations.append(ksp.getIterationNumber())
                r = np.linalg.norm(csr @ sol - rhs) / np.linalg.norm(rhs)
                e = sol - exact
                if kind == "pressure":
                    e -= e.mean()
                err = np.linalg.norm(e) / np.linalg.norm(exact)
                residual, error = max(residual, r), max(error, err)
                passed &= ksp.getConvergedReason() > 0 and r <= 1e-9 and err <= 1e-7
            ksp.destroy()
            x.destroy()
            b.destroy()
            matrix.destroy()
            if null is not None:
                null.destroy()
        success &= passed
        writer.writerow(
            (
                kind,
                csr.shape[0],
                int(passed),
                max(iterations),
                statistics.median(setup),
                statistics.median(cold),
                statistics.median(warm),
                residual,
                error,
            )
        )
    return 0 if success else 1


if __name__ == "__main__":
    sys.exit(main())
