"""Ordered patterns and canonical types of four distinct n-sets (common interface of the four-edge LP).

An ordered pattern is g[0..15]: g[m] = number of points whose membership in (R0,R1,R2,R3) is the bit mask m
(g[0] = points in none of them).  A type is the tuple (g[1],...,g[15]); its canonical form is the
lexicographically LARGEST of the 24 tuples obtained by permuting the four rows.
mult(g) = number of labelled ordered quadruples with this ordered pattern = v! / prod g[m]!.
"""
from itertools import permutations
from math import factorial, comb, prod
from functools import lru_cache

PERMS = list(permutations(range(4)))
# PMAP[p][m] = image of the mask m when row k is renamed p[k]
PMAP = [[sum(((m >> k) & 1) << p[k] for k in range(4)) for m in range(16)] for p in PERMS]


def canon(g):
    """canonical 15-tuple of an ordered pattern g (length 16 or 15 = g[1..15])."""
    if len(g) == 15: g = (None,) + tuple(g)
    best = None
    for P in PMAP:
        h = [0] * 16
        for m in range(1, 16): h[P[m]] = g[m]
        t = tuple(h[1:])
        if best is None or t > best: best = t
    return best


def permute(g, p):
    """pattern of the quadruple (R_{p^-1}...) : row k of g becomes row p[k]."""
    P = PMAP[PERMS.index(tuple(p))]; h = [0] * 16
    for m in range(16): h[P[m]] = g[m]
    return tuple(h)


@lru_cache(None)
def ordered_patterns(n, v):
    """all ordered patterns (16-tuples) of 4 distinct n-sets in a v-set"""
    out = []
    def rec(k, g):
        if k == 4:
            if sum(g[1:]) <= v:
                h = list(g); h[0] = v - sum(g[1:]); out.append(tuple(h))
            return
        # row k takes x_m points from each existing region m (m < 2^k), and the rest from outside
        regs = list(range(1 << k)); bit = 1 << k
        def split(idx, left, h):
            if idx == len(regs):
                m0 = 0                                   # points taken from outside (region 0 of the first k rows)
                # region 0 is not stored for k rows: outside points are unbounded except by v (checked at the end)
                if left < 0: return
                h2 = list(h); h2[bit] += left
                # distinctness: |R_k & R_j| < n for every j < k
                for j in range(k):
                    if sum(h2[m] for m in range(16) if (m >> j) & 1 and m & bit) >= n: return
                rec(k + 1, h2)
                return
            m = regs[idx]
            if m == 0: split(idx + 1, left, h); return
            for x in range(min(left, h[m]) + 1):
                h2 = list(h); h2[m] -= x; h2[m | bit] += x
                split(idx + 1, left - x, h2)
        split(0, n, list(g))
    g = [0] * 16; g[1] = n
    rec(1, g)
    return out


def mult(g):
    return factorial(sum(g)) // prod(factorial(x) for x in g)


@lru_cache(None)
def types(n, v):
    """sorted list of canonical types, dict type -> index, and for each ordered pattern its type index"""
    P = ordered_patterns(n, v)
    T = sorted({canon(g) for g in P}); ix = {t: i for i, t in enumerate(T)}
    return T, ix, [ix[canon(g)] for g in P]


if __name__ == "__main__":
    import sys
    n, v = (int(x) for x in sys.argv[1:3])
    P = ordered_patterns(n, v); T, ix, tp = types(n, v)
    tot = sum(mult(g) for g in P); want = prod(comb(v, n) - i for i in range(4))
    print(f"n={n} v={v} ordered patterns {len(P)} types {len(T)} mass ok {tot == want}")
