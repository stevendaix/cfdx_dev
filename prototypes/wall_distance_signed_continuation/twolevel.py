"""Experimental geometric aggregation and block-ILU V-cycle."""
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import LinearOperator, spilu


def build(p, J, block=8, coarsen=2, levels=2):
    n = p.n
    ids = p.ids
    x = ids % n
    y = ids // n % n
    z = ids // (n * n)

    def cycle(A, x, y, z, n, depth):
        if depth == 1:
            return spilu(A.tocsc(), drop_tol=0.003, fill_factor=6, permc_spec="COLAMD").solve

        def groups(s):
            m = (n + s - 1) // s
            return np.unique(x // s + m * (y // s + m * (z // s)), return_inverse=True)
        _, b = groups(block)
        coo = A.tocoo()
        inside = b[coo.row] == b[coo.col]
        B = sparse.csc_matrix((coo.data[inside], (coo.row[inside], coo.col[inside])), shape=A.shape)
        smoother = spilu(B, drop_tol=0.005, fill_factor=5, permc_spec="COLAMD")
        coarse_ids, c = groups(coarsen)
        P = sparse.csr_matrix((np.ones(len(c)), (np.arange(len(c)), c)), shape=(len(c), len(coarse_ids)))
        R = P.T.tocsr()
        coarse = (R @ A @ P).tocsr()
        nc = (n + coarsen - 1) // coarsen
        solve_coarse = cycle(coarse, coarse_ids % nc, coarse_ids // nc % nc, coarse_ids // (nc * nc), nc, depth - 1)

        def apply(v):
            u = smoother.solve(v)
            u += P @ solve_coarse(R @ (v - A @ u))
            u += smoother.solve(v - A @ u)
            return u
        return apply
    return LinearOperator(J.shape, cycle(J, x, y, z, n, levels))
