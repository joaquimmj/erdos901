"""Degree / codegree polynomial rows at level four (family 1 of four_roots).

A row is given by a key
    (c, i, P, Q, poly)
  c    : number of context edges (0..3), they are the first c edges of the ordered quadruple (E0,E1,E2,E3);
  i    : -1, or (c == 2) the required value of |E0 & E1| (score 0 otherwise);
  P, Q : cells of the two distinguished vertices y, z with respect to the context edges (bit j = in E_j), or -1 = any;
         Q = None : one vertex y only (z absent);
  poly : polynomial in Dy = deg(y), Dz = deg(z), Cyz = codeg(y,z), as a tuple of ((a, b, e), coefficient) (Dy^a Dz^b Cyz^e),
         of degree a+b+e <= 4-c, coefficients integers.
Meaning:  sum over ordered distinct context edges, sum over y (and z != y) in the cells, of poly(Dy, Dz, Cyz).
If poly is a product of factors that are >= 0 at every vertex (pair) of every cover in the case at hand, the row is >= 0.
The quadruple score is obtained by expanding every power of a degree into a sum over edges, grouping equal edges, putting
new edges in slots c, c+1, ... and dividing by the number of ways to complete the quadruple; the whole row is multiplied by
prod_{j=c}^{3} (K-j) so that it is an integer polynomial in the 16 cell sizes.
"""
import itertools, functools
from fractions import Fraction
import numpy as np


def partitions(items):
    if not items:
        yield []; return
    first, rest = items[0], items[1:]
    for p in partitions(rest):
        yield [[first]] + p
        for k in range(len(p)):
            yield p[:k] + [[first] + p[k]] + p[k + 1:]


@functools.lru_cache(None)
def table(kinds, c, K):
    """kinds: tuple over factors in 'y','z','c'.  Returns integer 16x16 array T[my][mz] (scaled by prod_{j=c}^3 (K-j)) with
    sum over edge tuples of prod of indicators = (1/scale) * sum over ordered quadruples of T[mask(y)][mask(z)]."""
    T = np.zeros((16, 16), dtype=object); T[:, :] = 0
    m = len(kinds)
    for part in partitions(list(range(m))):
        nb = len(part)
        # each block -> a context slot (injective) or 'new'
        for asg in itertools.product(list(range(c)) + [None], repeat=nb):
            ctx = [a for a in asg if a is not None]
            if len(set(ctx)) != len(ctx): continue
            r = nb - len(ctx)
            if c + r > 4: continue
            slots = []; nxt = c
            for a in asg:
                if a is None: slots.append(nxt); nxt += 1
                else: slots.append(a)
            w = 1
            for j in range(c, c + r): w *= (K - j)
            for my in range(16):
                for mz in range(16):
                    ok = True
                    for blk, s in zip(part, slots):
                        for k in blk:
                            t = kinds[k]
                            if t in 'yc' and not my >> s & 1: ok = False; break
                            if t in 'zc' and not mz >> s & 1: ok = False; break
                        if not ok: break
                    if ok: T[my, mz] += w
    return T


def coef_table(c, poly, K):
    scale = 1
    for j in range(c, 4): scale *= (K - j)
    T = np.zeros((16, 16), dtype=object); T[:, :] = 0
    for (a, b, e), co in poly:
        if co == 0: continue
        assert a + b + e <= 4 - c, "degree too high"
        if a + b + e == 0: T += co; continue
        T += co * table(('y',) * a + ('z',) * b + ('c',) * e, c, K)
    return T


def cellmask(c, P):
    low = (1 << c) - 1
    return np.array([P is not None and (P == -1 or (m & low) == P) for m in range(16)])


def scores(key, U, K):
    """Exact integer scores (object array) of a row on ordered patterns U (P x 16, int)."""
    c, i, P, Q, poly = key
    T = coef_table(c, poly, K)
    my = cellmask(c, P)
    U = U.astype(object)
    if Q is None:
        s = (U[:, my] * T[my, 0][None, :]).sum(axis=1) if my.any() else np.zeros(len(U), dtype=object)
        # one vertex: only Dy enters; T[:,0] is the column for 'no z constraint' (z bits never asked)
    else:
        mz = cellmask(c, Q)
        s = np.zeros(len(U), dtype=object)
        for a in np.where(my)[0]:
            for b in np.where(mz)[0]:
                t = T[a, b]
                if t == 0: continue
                s = s + U[:, a] * (U[:, b] - (a == b)) * t
    if i is not None and i >= 0:
        assert c >= 2
        inter = U[:, 3] + U[:, 7] + U[:, 11] + U[:, 15]
        s = s * (inter == i)
    return s


# ---------- polynomial helpers (dict (a,b,e) -> int)
def P_(d): return {k: v for k, v in d.items() if v}
def pmul(p, q):
    r = {}
    for (a, b, e), x in p.items():
        for (a2, b2, e2), y in q.items():
            k = (a + a2, b + b2, e + e2); r[k] = r.get(k, 0) + x * y
    return P_(r)
def padd(p, q, s=1):
    r = dict(p)
    for k, v in q.items(): r[k] = r.get(k, 0) + s * v
    return P_(r)
def deg(p): return max((sum(k) for k in p), default=0)
def lin(dy=0, dz=0, cc=0, k=0): return P_({(1, 0, 0): dy, (0, 1, 0): dz, (0, 0, 1): cc, (0, 0, 0): k})
def frz(p): return tuple(sorted(p.items()))
def swap(p): return P_({(b, a, e): v for (a, b, e), v in p.items()})


def atoms(n, v, K, pairs, two):
    """Nonnegative factors (name, poly).  pairs: every pair of vertices is in an edge; two: z present.
    Valid at every vertex y (and every z != y) of every cover with K edges on v vertices (with the pair hypothesis if pairs)."""
    L = -(-(v - 1) // (n - 1)); Dmax = n * K - (v - 1) * L
    A = [("Dy", lin(dy=1))]
    if pairs: A += [("Dy-L", lin(dy=1, k=-L)), ("Dmax-Dy", lin(dy=-1, k=Dmax))]
    if two:
        A += [("Dz", lin(dz=1)), ("C", lin(cc=1)), ("Dy-C", lin(dy=1, cc=-1)), ("Dz-C", lin(dz=1, cc=-1))]
        if pairs:
            A += [("Dz-L", lin(dz=1, k=-L)), ("Dmax-Dz", lin(dz=-1, k=Dmax)), ("C-1", lin(cc=1, k=-1)),
                  ("link_y", lin(dy=n - 1, cc=-1, k=-(v - 2))), ("link_z", lin(dz=n - 1, cc=-1, k=-(v - 2)))]
    return A, L, Dmax


def quads(n, v, K, pairs, two, span=3):
    """Integrality factors (X-k)(X-k-1) >= 0 (X integer), k near the useful range."""
    L = -(-(v - 1) // (n - 1)); Q = []
    lo = L if pairs else 0
    for k in range(max(0, lo - 1), lo + span + 1): Q.append((f"q{k}(Dy)", pmul(lin(dy=1, k=-k), lin(dy=1, k=-k - 1))))
    if two:
        for k in range(max(0, lo - 1), lo + span + 1): Q.append((f"q{k}(Dz)", pmul(lin(dz=1, k=-k), lin(dz=1, k=-k - 1))))
        for k in range(1 if pairs else 0, 4): Q.append((f"q{k}(C)", pmul(lin(cc=1, k=-k), lin(cc=1, k=-k - 1))))
        for k in range(max(0, lo - 2), lo + span): Q.append((f"q{k}(Dy-C)", pmul(lin(dy=1, cc=-1, k=-k), lin(dy=1, cc=-1, k=-k - 1))))
    return Q


def family(n, v, K, pairs, contexts=(0, 1, 2, 3), span=3, maxrows=None):
    """Generate keys: products of nonnegative factors of total degree <= 4 - c."""
    keys = []; names = []
    for c in contexts:
        cells = [-1] if c == 0 else list(range(1 << c))
        conds = list(range(5)) if c == 2 else [-1]
        for two in (False, True):
            A, L, Dmax = atoms(n, v, K, pairs, two); Qd = quads(n, v, K, pairs, two, span)
            fac = [(nm, p, 1) for nm, p in A] + [(nm, p, 2) for nm, p in Qd]
            prods = {}
            for r in range(1, 5 - c):
                for combo in itertools.combinations_with_replacement(range(len(fac)), r):
                    d = sum(fac[j][2] for j in combo)
                    if d > 4 - c: continue
                    p = {(0, 0, 0): 1}
                    for j in combo: p = pmul(p, fac[j][1])
                    if not p or deg(p) == 0: continue
                    if two and all(a == 0 and e == 0 for (a, b, e) in p) : continue      # z only: same as one-vertex row
                    if two and all(b == 0 and e == 0 for (a, b, e) in p): continue       # y only
                    nm = "*".join(fac[j][0] for j in combo)
                    prods.setdefault(frz(p), nm)
            for i in conds:
                if two:
                    for P in cells:
                        for Q in cells:
                            for p, nm in prods.items(): keys.append((c, i, P, Q, p)); names.append(nm)
                else:
                    for P in cells:
                        for p, nm in prods.items(): keys.append((c, i, P, None, p)); names.append(nm)
    return keys, names
