"""Experimental continuation of the historical signed AD equation, interior non-cut cube only."""
import argparse
import time

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import LinearOperator, gmres, spilu


class SignedAD:
    def __init__(self, n, prefix):
        self.n = n
        self.smooth_ratio = 0.0
        self.homotopy = "normalization"
        self.smooth_godunov = False
        self.h = 2 / (n - 1)
        if not 8 <= n <= 128:
            raise ValueError("cube size must be 8..128")
        self.initial = np.fromfile(prefix + ".initial", dtype=np.float64)
        self.kind = np.fromfile(prefix + ".mask", dtype=np.uint8)
        if self.initial.size != n**3 or self.kind.size != n**3:
            raise ValueError("invalid native field")
        if np.any(~np.isfinite(self.initial)) or np.any(self.initial < 0) or np.any(self.kind > 2):
            raise ValueError("invalid native field or mask")
        self.ids = np.flatnonzero(self.kind == 0)
        i, j, k = self.ids % n, self.ids // n % n, self.ids // (n*n)
        if not self.ids.size or np.any((i==0)|(j==0)|(k==0)|(i==n-1)|(j==n-1)|(k==n-1)):
            raise ValueError("active cells must be interior")
        self.neighbours = self.ids[:, None] + np.array([-1, 1, -n, n, -n * n, n * n])
        if np.any(self.kind[self.neighbours] == 2):
            raise ValueError("cut stencil not supported")
        self.q = self.initial / self.h
        mapping = np.full(n**3, -1, dtype=np.int32)
        mapping[self.ids] = np.arange(self.ids.size, dtype=np.int32)
        cols = np.column_stack((mapping[self.ids], mapping[self.neighbours]))
        self.keep = cols >= 0
        self.row = np.broadcast_to(np.arange(self.ids.size, dtype=np.int32)[:, None], cols.shape)[self.keep]
        self.col = cols[self.keep]

    def residual(self, q, eps, jac=False):
        delta = q[self.ids, None] - q[self.neighbours]
        blend = eps if self.homotopy == "godunov" else 0.0
        regularization = eps * 0.1 if self.homotopy == "godunov" else eps
        sigma = self.smooth_ratio * eps
        if sigma > 0:
            radius = np.hypot(delta, sigma)
            ab = 0.5 * (delta + radius)
            active = 0.5 * (1 + delta / radius)
        else:
            ab = np.maximum(delta, 0)
            active = delta > 0
        a, b = (ab[:, ::2], ab[:, 1::2])
        g = a - b
        norm = np.sqrt((g * g).sum(axis=1) + regularization * regularization)
        inv = np.divide(1.0, norm, out=np.zeros_like(norm), where=norm > 1e-14)
        if sigma > 0:
            rad = np.hypot(g, sigma)
            mag = rad - sigma
            num = (0.5 * (mag * (a + b) + g * g)).sum(axis=1)
        else:
            mag = np.abs(g)
            m = np.maximum(a, b)
            num = (mag * m).sum(axis=1)
        if blend:
            god = 0.5 * (a + b + mag) if sigma > 0 and self.smooth_godunov else np.maximum(a, b)
            gnorm = np.sqrt((god * god).sum(axis=1))
        else:
            gnorm = 0.0
        f = (1 - blend) * num * inv + blend * gnorm + 0.08 * delta.sum(axis=1) - 1
        if not jac:
            return f
        common = (num * inv**3)[:, None] * g
        if sigma > 0:
            s = g / rad
            da = 0.5 * (s * (a + b) + mag + 2 * g) * inv[:, None] - common
            db = 0.5 * (-s * (a + b) + mag - 2 * g) * inv[:, None] + common
        else:
            sign = np.sign(g)
            da = (sign * m + mag * (a >= b)) * inv[:, None] - common
            db = (-sign * m + mag * (b > a)) * inv[:, None] + common
        if blend:
            ginv = np.divide(1.0, gnorm, out=np.zeros_like(gnorm), where=gnorm > 1e-14)
            if sigma > 0 and self.smooth_godunov:
                ga = god * ginv[:, None] * 0.5 * (1 + g / rad)
                gb = god * ginv[:, None] * 0.5 * (1 - g / rad)
            else:
                ga = god * ginv[:, None] * ((a > b) + 0.5 * (a == b))
                gb = god * ginv[:, None] * ((b > a) + 0.5 * (a == b))
            da = (1 - blend) * da + blend * ga
            db = (1 - blend) * db + blend * gb
        # Differentiate the active signed branches, then add diffusion.
        d = np.empty_like(delta)
        d[:, ::2] = da
        d[:, 1::2] = db
        d *= active
        d += 0.08
        vals = np.column_stack((d.sum(axis=1), -d))
        return (f, sparse.csr_matrix((vals[self.keep], (self.row, self.col)), shape=(self.ids.size,) * 2))

    def save(self, prefix, prev, q):
        # Never round-trip the fixed native values through dimensionless units.
        for suffix, field in [(".prev", prev), (".out", q)]:
            physical = self.initial.copy()
            physical[self.ids] = field[self.ids] * self.h
            physical.tofile(prefix + suffix)

    def check_jacobian(self):
        rng = np.random.default_rng(8731)
        q = self.q.copy()
        q[self.ids] += rng.uniform(-0.02, 0.02, self.ids.size)
        v = rng.normal(size=self.ids.size)
        v /= np.max(np.abs(v))
        f, J = self.residual(q, 0.2, True)
        step = 1e-06
        delta = q[self.ids, None] - q[self.neighbours]
        ab = np.maximum(delta, 0)
        g = ab[:, ::2] - ab[:, 1::2]
        smooth = np.all(np.abs(delta) > 4 * step, axis=1) & np.all((np.abs(g) > 4 * step) | (ab[:, ::2] == 0) & (ab[:, 1::2] == 0), axis=1)
        if not np.any(smooth):
            raise RuntimeError("no differentiable rows")
        plus = q.copy()
        minus = q.copy()
        plus[self.ids] += step * v
        minus[self.ids] -= step * v
        fd = (self.residual(plus, 0.2) - self.residual(minus, 0.2)) / (2 * step)
        err = np.linalg.norm((fd - J @ v)[smooth]) / max(np.linalg.norm(fd[smooth]), 1e-30)
        err_all = np.linalg.norm(fd - J @ v) / max(np.linalg.norm(fd), 1e-30)
        print(f"jacobian_relative_error={err:.3g} smooth_rows={smooth.sum()}/{len(smooth)} all_rows_error={err_all:.3g}", flush=True)
        if err > 3e-06:
            raise RuntimeError("Jacobian check failed")


def run(args):
    p = SignedAD(args.n, args.prefix)
    p.smooth_ratio = args.smooth_ratio
    p.homotopy = args.homotopy
    p.smooth_godunov = args.smooth_godunov
    p.check_jacobian()
    q = p.q.copy()
    if args.warm:
        from scipy.ndimage import zoom
        coarse = np.fromfile(args.warm, dtype=np.float64)
        nc = round(coarse.size ** (1 / 3))
        if nc ** 3 != coarse.size or nc >= p.n or np.any(~np.isfinite(coarse)) or np.any(coarse < 0):
            raise ValueError("invalid warm-start field")
        interpolated = zoom(coarse.reshape(nc, nc, nc), p.n / nc, order=1, grid_mode=False).ravel()
        q[p.ids] = interpolated[p.ids] / p.h
    if args.resume:
        checkpoint = np.fromfile(args.resume, dtype=np.float64)
        if checkpoint.size != p.n**3 or np.any(~np.isfinite(checkpoint)) or np.any(checkpoint < 0) or (not np.array_equal(checkpoint[p.kind != 0], p.initial[p.kind != 0])):
            raise ValueError("invalid or incompatible checkpoint")
        q[p.ids] = checkpoint[p.ids] / p.h
    prev = q.copy()
    print("initial_original", np.max(np.abs(p.residual(q, 0))), flush=True)
    total = 0
    schedule = [float(x) for x in args.schedule.split(",")]
    t0 = time.monotonic()
    for eps in schedule:
        P = None
        last = np.inf
        for it in range(args.max_steps):
            f, J = p.residual(q, eps, True)
            inf = np.max(np.abs(f))
            norm = np.linalg.norm(f)
            if inf < args.stage_tol and (eps > 0 or last < 1e-08):
                print(f"stage={eps:g} accepted residual={inf:.8g} original={np.max(np.abs(p.residual(q, 0))):.8g} update_h={last:.8g}", flush=True)
                field = p.initial.copy()
                field[p.ids] = q[p.ids] * p.h
                field.tofile(args.prefix + f".eps{eps:g}")
                break
            if time.monotonic() - t0 > args.timeout:
                raise TimeoutError("research budget")
            for attempt in range(2):
                if P is None or attempt:
                    tick = time.monotonic()
                    for shift in (0.0, 0.001, 0.01, 0.1):
                        try:
                            # Shift only the preconditioner, not the Newton operator.
                            K = J if shift == 0 else J + sparse.diags(shift * np.maximum(np.abs(J.diagonal()), 1.0))
                            if args.preconditioner == "twolevel":
                                from twolevel import build
                                P = build(p, K, args.block)
                            else:
                                ilu = spilu(K.tocsc(), drop_tol=args.drop, fill_factor=args.fill, permc_spec="COLAMD")
                                P = LinearOperator(J.shape, ilu.solve)
                            print(f"  preconditioner shift={shift}", flush=True)
                            break
                        except RuntimeError as err:
                            print(f"  factorization rejected shift={shift}: {err}", flush=True)
                    else:
                        raise RuntimeError("no valid factorization")
                    print(f"  preconditioner time={time.monotonic() - tick:.2f}", flush=True)
                linear_tol = min(1e-05, max(1e-10, inf * 0.001))
                count = [0]
                dx, info = gmres(J, -f, M=P, restart=32, maxiter=args.krylov, rtol=linear_tol, atol=0, callback=lambda _: count.__setitem__(0, count[0] + 1), callback_type="pr_norm")
                true = np.linalg.norm(J @ dx + f) / max(norm, 1e-30)
                if info == 0 and true < max(2 * linear_tol, 1e-10) and np.all(np.isfinite(dx)):
                    break
                print(f"  rejected linear info={info} true={true:.3g}", flush=True)
            else:
                raise RuntimeError("linear solver failed")
            for k in range(24):
                alpha = 2.0 ** (-k)
                trial = q.copy()
                trial[p.ids] += alpha * dx
                if np.any(trial[p.ids] < 0) or not np.all(np.isfinite(trial[p.ids])):
                    continue
                ft = p.residual(trial, eps)
                if np.linalg.norm(ft) <= (1 - 0.0001 * alpha) * norm:
                    break
            else:
                raise RuntimeError("nonlinear line search failed")
            prev = q
            q = trial
            last = alpha * np.max(np.abs(dx))
            total += 1
            print(f"eps={eps:g} it={it} inf={np.max(np.abs(ft)):.8g} L2={np.linalg.norm(ft):.6g} update_h={last:.4g} alpha={alpha:.4g} linear={count[0]}/{true:.2g} time={time.monotonic() - t0:.1f}", flush=True)
            p.save(args.prefix, prev, q)
            if it % args.refresh == args.refresh - 1:
                P = None
        else:
            raise RuntimeError("stage budget exhausted")
    print(f"done steps={total} elapsed={time.monotonic() - t0:.2f}", flush=True)

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("n", type=int)
    ap.add_argument("prefix")
    ap.add_argument("--warm", default="")
    ap.add_argument("--resume", default="")
    ap.add_argument("--preconditioner", choices=["ilu", "twolevel"], default="ilu")
    ap.add_argument("--block", type=int, default=8)
    ap.add_argument("--smooth-ratio", type=float, default=0.0)
    ap.add_argument("--homotopy", choices=["normalization", "godunov"], default="normalization")
    ap.add_argument("--smooth-godunov", action="store_true")
    ap.add_argument("--schedule", default=".5,.2,.08,.03,.01,.003,.001,0")
    ap.add_argument("--max-steps", type=int, default=30)
    ap.add_argument("--krylov", type=int, default=4)
    ap.add_argument("--drop", type=float, default=0.005)
    ap.add_argument("--fill", type=float, default=5)
    ap.add_argument("--refresh", type=int, default=3)
    ap.add_argument("--stage-tol", type=float, default=1e-09)
    ap.add_argument("--timeout", type=float, default=240)
    run(ap.parse_args())
