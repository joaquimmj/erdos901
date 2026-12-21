"""Quadruple types (common interface).
An ordered quadruple of distinct n-edges (E0,E1,E2,E3) on v vertices is the vector u[0..15], u[m] = number of vertices whose
membership mask is m (bit i = in edge i); u[0] = v - sum.  A type is the canonical tuple g = (u[1],...,u[15]) maximised
lexicographically over the 24 orders of the edges.
A row is a score on ordered quadruples; its type vector is rowvec[t] = sum over the 24 orders p of score(p.u_t)
= (24/|orbit|) * sum of score over the distinct ordered patterns of the orbit.
Then  sum over ordered quadruples of H of score = sum_t Q_t rowvec[t] / 24 , Q_t = number of ordered quadruples of type t."""
import itertools, functools
import numpy as np

PERMS = list(itertools.permutations(range(4)))


def permute_mask(m, p):
    return sum(1 << p[i] for i in range(4) if m >> i & 1)


PM = np.array([[permute_mask(m, p) for m in range(16)] for p in PERMS])     # PM[k][m] = image of mask m


def canon(u):
    best = None
    for k in range(24):
        w = [0] * 16
        for m in range(16): w[PM[k][m]] = u[m]
        g = tuple(w[1:])
        if best is None or g > best: best = g
    return best


@functools.lru_cache(None)
def ordered(n, v):
    """All ordered patterns u (tuples of 16) of four distinct n-sets on v points."""
    out = []
    def rec(e, u):
        if e == 4:
            u = list(u); u[0] = v - sum(u[1:])
            if u[0] >= 0: out.append(tuple(u))
            return
        R = 1 << e
        def place(q, left, w):
            if q == R:
                if sum(w[1:]) + left > v: return
                w = list(w); w[R] = left
                # distinct from every earlier edge
                for j in range(e):
                    if sum(w[m] for m in range(1, 2 * R) if (m >> e & 1) != (m >> j & 1)) == 0: return
                rec(e + 1, tuple(w)); return
            for k in range(min(left, u[q]) + 1):
                w2 = list(w); w2[q] = u[q] - k; w2[q | R] = k
                place(q + 1, left - k, tuple(w2))
        place(1, n, tuple(u))
    u0 = [0] * 16; u0[1] = n
    rec(1, tuple(u0))
    return out


class Types:
    def __init__(s, n, v):
        s.n, s.v = n, v
        s.U = np.array(ordered(n, v), dtype=np.int64)           # ordered patterns
        keys = [canon(u) for u in s.U]
        s.types = sorted(set(keys), reverse=True)
        ix = {t: i for i, t in enumerate(s.types)}
        s.tix = np.array([ix[k] for k in keys])
        orb = np.bincount(s.tix, minlength=len(s.types))
        assert all(24 % o == 0 for o in orb)
        s.w = (24 // orb)[s.tix]                                 # stabiliser factor per ordered pattern
        s.N = len(s.types)

    def sym(s, scores):
        """scores: (R, P) per ordered pattern -> (R, N) type vectors."""
        scores = np.atleast_2d(scores)
        out = np.zeros((scores.shape[0], s.N), dtype=scores.dtype)
        for r in range(scores.shape[0]): out[r] = np.bincount(s.tix, weights=scores[r] * s.w, minlength=s.N) if scores.dtype != object else 0
        return out


if __name__ == "__main__":
    import sys, math
    n, v = map(int, sys.argv[1:3]); T = Types(n, v)
    mass = sum(math.factorial(v) // math.prod(math.factorial(x) for x in u) for u in T.U.tolist())
    print(n, v, "ordered", len(T.U), "types", T.N, "mass ok", mass == math.prod(math.comb(v, n) - i for i in range(4)))
