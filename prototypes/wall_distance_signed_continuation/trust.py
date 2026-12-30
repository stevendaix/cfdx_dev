"""Damped least-squares fallback on the ORIGINAL signed residual (research)."""
import argparse
import time

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import lsmr
from solve import SignedAD


def run(n, prefix, checkpoint, steps):
    p = SignedAD(n, prefix)
    q = p.q.copy()
    start = np.fromfile(checkpoint, dtype=np.float64)
    if start.size != n**3 or not np.array_equal(start[p.kind != 0], p.initial[p.kind != 0]) or np.any(~np.isfinite(start)) or np.any(start < 0):
        raise ValueError("invalid checkpoint")
    q[p.ids] = start[p.ids] / p.h
    t = time.monotonic()
    last = np.inf
    for it in range(steps):
        f, J = p.residual(q, 0, True)
        norm = np.linalg.norm(f)
        inf = np.max(np.abs(f))
        if inf < 1e-08 and last < 1e-08:
            print("passed research gates", flush=True)
            return
        scale = 1 / np.maximum(np.sqrt(np.asarray(J.power(2).sum(axis=0)).ravel()), 1e-08)
        A = J @ sparse.diags(scale)
        for damp in (0.001, 0.01, 0.1, 1.0):
            x = lsmr(A, -f, damp=damp, atol=1e-06, btol=1e-06, maxiter=80)
            dx = x[0] * scale
            if not np.all(np.isfinite(dx)):
                continue
            for k in range(24):
                alpha = 2.0 ** (-k)
                trial = q.copy()
                trial[p.ids] += alpha * dx
                if np.any(trial[p.ids] < 0):
                    continue
                ft = p.residual(trial, 0)
                if np.linalg.norm(ft) < norm:
                    break
            else:
                continue
            break
        else:
            raise RuntimeError("no descent on original residual")
        last = alpha * np.max(np.abs(dx))
        p.save(prefix, q, trial)
        q = trial
        print(f"it={it} inf={np.max(np.abs(ft)):.9g} l2={np.linalg.norm(ft):.9g} update_h={last:.3g} alpha={alpha:.3g} damp={damp} lsmr_iters={x[2]} t={time.monotonic() - t:.1f}", flush=True)
    raise RuntimeError("bounded research steps exhausted")

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("n", type=int)
    ap.add_argument("prefix")
    ap.add_argument("checkpoint")
    ap.add_argument("--steps", type=int, default=30)
    a = ap.parse_args()
    run(a.n, a.prefix, a.checkpoint, a.steps)
