"""Fast (float) evaluation of degrows keys on the quadruple types; exact evaluation is degrows.scores."""
import numpy as np
from degrows import coef_table, cellmask
from quadtypes import Types


class Eval:
    def __init__(s, n, v):
        s.T = Types(n, v); U = s.T.U.astype(np.float64); s.U = U
        d = np.eye(16)
        s.Y = (U[:, :, None] * (U[:, None, :] - d[None])).reshape(len(U), 256)      # y != z pairs
        s.inter = (s.T.U[:, 3] + s.T.U[:, 7] + s.T.U[:, 11] + s.T.U[:, 15])

    def vec(s, key, K):
        c, i, P, Q, poly = key
        T = coef_table(c, poly, K).astype(np.float64); my = cellmask(c, P)
        if Q is None:
            w = np.where(my, T[:, 0], 0.0); sc = s.U @ w
        else:
            mz = cellmask(c, Q); W = T * my[:, None] * mz[None, :]; sc = s.Y @ W.reshape(256)
        if i is not None and i >= 0: sc = sc * (s.inter == i)
        return s.T.sym(sc[None, :])[0]

    def mat(s, keys, K):
        R = np.array([s.vec(k, K) for k in keys])
        return R
