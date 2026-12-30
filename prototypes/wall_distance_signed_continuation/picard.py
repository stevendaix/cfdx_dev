"""Research-only frozen-coefficient AD; uniform non-cut native cube.
Dimensionless q=d/h; fixed native seeds and outer boundaries unchanged.
Not a port of OpenFOAM, nor a historical AD certificate.
"""
import argparse
import os
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
import time
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import bicgstab, LinearOperator, spilu
from solve import SignedAD


def weights(p, q, direction, diffusion, epsilon):
    delta = q[p.ids, None] - q[p.neighbours]
    if direction == "signed":
        pos = np.maximum(delta, 0)
        g = pos[:, ::2] - pos[:, 1::2]
        norm = np.linalg.norm(g, axis=1)
        u = np.divide(g, norm[:, None], out=np.zeros_like(g), where=norm[:, None] > 1e-14)
        adv = np.empty_like(delta)
        adv[:, ::2] = np.maximum(u, 0)
        adv[:, 1::2] = np.maximum(-u, 0)
    elif direction == "face":
        # Centred nodal gradient; one-sided on the domain boundary.
        # All face normals are shared and renormalized after interpolation.
        g = np.stack(np.gradient(q.reshape((p.n,)*3))[::-1], axis=-1).reshape(-1, 3)
        norm = np.linalg.norm(g, axis=1)
        u = np.divide(g, norm[:, None], out=np.zeros_like(g), where=norm[:, None] > 1e-14)
        adv = np.empty_like(delta)
        for f in range(6):
            uf = u[p.ids] + u[p.neighbours[:, f]]
            normf = np.linalg.norm(uf, axis=1)
            outward = (-1 if f % 2 == 0 else 1) * uf[:, f//2]
            normal = np.divide(outward, normf, out=np.zeros_like(outward), where=normf > 1e-14)
            # div(U q) - q div(U), first-order upwind on shared faces.
            adv[:, f] = np.maximum(-normal, 0)
    else:
        raise ValueError(direction)
    gamma = .08 if diffusion == "constant" else epsilon * q[p.ids, None]
    return adv + gamma


def assemble(p, w, q):
    coeff = np.column_stack((w.sum(axis=1), -w))
    A = sparse.csr_matrix((coeff[p.keep], (p.row, p.col)), shape=(len(p.ids),)*2)
    rhs = 1 + np.sum(w * np.where(p.keep[:,1:], 0, q[p.neighbours]), axis=1)
    return A, rhs


def residual(p, q, direction, diffusion, epsilon):
    w = weights(p, q, direction, diffusion, epsilon)
    return np.sum(w*(q[p.ids,None]-q[p.neighbours]), axis=1)-1


def cube_reduction(p):
    """Octahedral symmetry only for the native centred cube; certify full field.
    Fixed values are never modified, and mask/fixed data must be symmetric.
    """
    import copy
    reduced = copy.copy(p)
    n = p.n
    ids = np.arange(n**3)
    coord = np.column_stack((ids % n, ids//n % n, ids//(n*n)))
    canonical = np.sort(np.minimum(coord, n-1-coord),axis=1)
    key = canonical[:,0]+n*canonical[:,1]+n*n*canonical[:,2]
    if not np.array_equal(p.kind,p.kind[key]):
        raise ValueError("mask is not cube symmetric")
    fixed = p.kind!=0
    if np.max(np.abs(p.q[fixed]-p.q[key[fixed]]))>1e-11:
        raise ValueError("fixed data is not cube symmetric")
    reps, inverse = np.unique(key[p.ids],return_inverse=True)
    reduced.ids = reps
    reduced.neighbours = reps[:,None]+np.array([-1,1,-n,n,-n*n,n*n])
    mapping=np.full(n**3,-1,dtype=np.int32)
    mapping[p.ids]=inverse
    cols=np.column_stack((mapping[reps],mapping[reduced.neighbours]))
    reduced.keep=cols>=0
    reduced.row=np.broadcast_to(np.arange(len(reps),dtype=np.int32)[:,None],cols.shape)[reduced.keep]
    reduced.col=cols[reduced.keep]
    q=p.q.copy()
    mean=np.bincount(inverse,weights=q[p.ids])/np.bincount(inverse)
    q[p.ids]=mean[inverse]
    return reduced, inverse, q

def run(args):
    full = SignedAD(args.n, args.prefix)
    p = full
    inverse = None
    q = p.q.copy()
    if args.warm:
        warm=np.fromfile(args.warm,dtype=np.float64)
        if (warm.shape!=full.initial.shape or np.any(~np.isfinite(warm)) or np.any(warm<0)
                or not np.array_equal(warm[full.kind!=0],full.initial[full.kind!=0])):
            raise ValueError("invalid warm field or fixed data")
        q[full.ids]=warm[full.ids]/full.h
    if args.cube_symmetry:
        if args.warm:
            raise ValueError("warm field and symmetry cannot be combined")
        if args.direction != "signed":
            raise ValueError("symmetry experiment currently restricted to signed direction")
        p, inverse, q = cube_reduction(full)
        print(f"representative_rows={len(p.ids)} full_rows={len(full.ids)}",flush=True)
    previous = q.copy()
    t = time.monotonic()
    P = None
    status = "budget"
    for it in range(args.steps):
        w = weights(p, q, args.direction, args.diffusion, args.epsilon)
        A, rhs = assemble(p, w, q)
        # Reuse preconditioner between outer iterations, rebuild on failure.
        for attempt in range(2):
            if P is None or attempt:
                if args.n <= 48 or args.cube_symmetry:
                    ilu = spilu(A.tocsc(), drop_tol=.003, fill_factor=5, permc_spec="COLAMD")
                    P = LinearOperator(A.shape, ilu.solve)
                else:
                    from twolevel import build
                    P = build(p, A, block=8, levels=3 if args.n>=96 else 2)
            counter = [0]
            # Solve the correction, not the absolute field: otherwise
            # a relative linear tolerance against large fixed-boundary RHS
            # can falsely stall the strict nonlinear infinity gate.
            correction_rhs = rhs - A @ q[p.ids]
            if np.linalg.norm(correction_rhs) < 1e-11:
                dx, info = np.zeros_like(correction_rhs), 0
            else:
                dx, info = bicgstab(A, correction_rhs, M=P, rtol=1e-10, atol=1e-11,
                                    maxiter=150, callback=lambda _:counter.__setitem__(0,counter[0]+1))
            x = q[p.ids] + dx
            linear = np.max(np.abs(A@x-rhs))
            if info == 0 and linear < 1e-6 and np.all(np.isfinite(x)) and np.min(x)>=0:
                break
        else:
            status = "linear_failed"
            print(f"linear_failed info={info} inf={linear:.8g}", flush=True)
            break
        previous = q.copy()
        q[p.ids] += args.omega*(x-q[p.ids])
        if inverse is not None:
            q[full.ids]=q[p.ids][inverse]
        change = np.max(np.abs(q[p.ids]-previous[p.ids]))
        rr = np.max(np.abs(residual(p,q,args.direction,args.diffusion,args.epsilon)))
        orig = np.max(np.abs(p.residual(q,0)))
        print(f"it={it+1} own={rr:.10g} historical={orig:.10g} update_h={change:.10g} linear_inf={linear:.3g} krylov={counter[0]} sec={time.monotonic()-t:.2f}", flush=True)
        if rr < 1e-8 and change < 1e-8:
            status = "own_converged"
            break
        if time.monotonic()-t > args.timeout:
            status = "timeout"
            break
    full.save(args.output,previous,q)
    if inverse is not None:
        full_residual=np.max(np.abs(residual(full,q,args.direction,args.diffusion,args.epsilon)))
        full_change=np.max(np.abs(q[full.ids]-previous[full.ids]))
        print(f"full_own={full_residual:.10g} full_update_h={full_change:.10g}",flush=True)
        if full_residual>=1e-8 or full_change>=1e-8:
            status="full_gate_failed"
    print(f"status={status}", flush=True)
    return 0 if status == "own_converged" else 1


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("n",type=int)
    ap.add_argument("prefix")
    ap.add_argument("output")
    ap.add_argument("--direction",choices=["signed","face"],default="signed")
    ap.add_argument("--diffusion",choices=["constant","distance"],default="constant")
    ap.add_argument("--epsilon",type=float,default=.1)
    ap.add_argument("--omega",type=float,default=.7)
    ap.add_argument("--warm",help="full-resolution saved physical field, fixed data must match")
    ap.add_argument("--cube-symmetry",action="store_true",help="native centred cube only; independently certify full field")
    ap.add_argument("--steps",type=int,default=80)
    ap.add_argument("--timeout",type=float,default=180)
    a=ap.parse_args()
    if not (0<a.omega<=1 and a.epsilon>0 and a.steps>0 and a.timeout>0):
        ap.error("invalid solver controls")
    raise SystemExit(run(a))
