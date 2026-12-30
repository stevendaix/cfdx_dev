import sys
import time
from solve import SignedAD, np, gmres
from twolevel import build
p = SignedAD(128, sys.argv[1])
t = time.monotonic()
f, J = p.residual(p.q, 0.5, True)
print("rows", J.shape[0], "nnz", J.nnz, "assembly_seconds", time.monotonic() - t, "original_residual", np.max(np.abs(p.residual(p.q, 0))), flush=True)
t = time.monotonic()
levels = int(sys.argv[2]) if len(sys.argv) > 2 else 3
if levels not in (2, 3):
    raise ValueError("levels must be 2 or 3")
P = build(p, J, 8, levels=levels)
setup = time.monotonic() - t
count = [0]
dx, info = gmres(J, -f, rtol=1e-05, atol=0, restart=32, maxiter=2, M=P, callback=lambda _: count.__setitem__(0, count[0] + 1), callback_type="pr_norm")
true = np.linalg.norm(J @ dx + f) / np.linalg.norm(f)
print("setup", setup, "total", time.monotonic() - t, "iterations", count[0], "info", info, "true_linear_residual", true, flush=True)
if info != 0 or true > 2e-05:
    raise RuntimeError("no linear certificate")
norm = np.linalg.norm(f)
for k in range(24):
    trial = p.q.copy()
    alpha = 2.0 ** (-k)
    trial[p.ids] += alpha * dx
    if np.min(trial[p.ids]) < 0:
        continue
    ft = p.residual(trial, 0.5)
    if np.linalg.norm(ft) <= (1 - 0.0001 * alpha) * norm:
        p.save(sys.argv[1], p.q, trial)
        print("one nonlinear step", "alpha", alpha, "L2 before", norm, "after", np.linalg.norm(ft), "original_inf", np.max(np.abs(p.residual(trial, 0))), flush=True)
        break
else:
    raise RuntimeError("no accepted nonlinear step")
