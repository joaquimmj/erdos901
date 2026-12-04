#!/usr/bin/env python3
"""Classical design / geometry families tested for Property B.
Each family: build it, SAT-test 2-colourability (pysat Cadical), print the verdict."""
import itertools as it
from pysat.solvers import Cadical153


def two_col(E):
    """A proper 2-colouring (red set) or None if non-2-colourable."""
    V = sorted(set().union(*E)); idx = {x: i + 1 for i, x in enumerate(V)}
    with Cadical153() as s:
        s.add_clause([1])
        for e in E:
            s.add_clause([idx[x] for x in e]); s.add_clause([-idx[x] for x in e])
        if s.solve():
            m = s.get_model(); return {x for x in V if m[idx[x] - 1] > 0}
    return None


def gf(q):
    if q == 4:   # GF(4) = {0,1,w,w^2} as 2-bit vectors
        exp = [1, 2, 3]; log = {1: 0, 2: 1, 3: 2}
        return (lambda a, b: a ^ b), (lambda a, b: 0 if a == 0 or b == 0 else exp[(log[a] + log[b]) % 3])
    return (lambda a, b: (a + b) % q), (lambda a, b: a * b % q)


def pg2(q):
    """Points (normalised triples) and lines (frozensets of point indices) of PG(2,q)."""
    add, mul = gf(q)
    pts = []
    for v in it.product(range(q), repeat=3):
        if any(v):
            f = next(x for x in v if x); inv = next(y for y in range(1, q) if mul(f, y) == 1)
            w = tuple(mul(inv, x) for x in v)
            if w not in pts: pts.append(w)
    dot = lambda a, b: add(add(mul(a[0], b[0]), mul(a[1], b[1])), mul(a[2], b[2]))
    return pts, [frozenset(i for i, p in enumerate(pts) if dot(p, l) == 0) for l in pts]


def meets(lines, k, ok):
    """k-subsets meeting every line in a number of points from `ok`."""
    v = len(set().union(*lines))
    return [frozenset(S) for S in it.combinations(range(v), k) if all(len(L & set(S)) in ok for L in lines)]


def golay24():
    """Extended binary Golay code: span of cyclic shifts of the QR idempotent, plus parity bit."""
    Q = {(i * i) % 23 for i in range(1, 23)}
    for g in ([1 if (i == 0 or i in Q) else 0 for i in range(23)],
              [1 if (i == 0 or (i and i not in Q)) else 0 for i in range(23)],
              [1 if i in Q else 0 for i in range(23)]):
        basis = []
        for s in range(23):
            x = sum(g[(j - s) % 23] << j for j in range(23))
            for b in basis: x = min(x, x ^ b)
            if x: basis.append(x)
        if len(basis) != 12: continue
        words = [0]
        for b in basis: words += [w ^ b for w in words]
        out = []
        for w in words:
            S = {j for j in range(23) if w >> j & 1}
            if len(S) % 2: S.add(23)
            out.append(frozenset(S))
        if sum(len(c) == 8 for c in out) == 759: return out
    raise RuntimeError("no Golay code")


if __name__ == "__main__":
    fams = {}
    _, L4 = pg2(4)
    fams["PG(2,4) hyperovals (n=6)"] = meets(L4, 6, {0, 2})
    fams["PG(2,4) Baer subplanes (n=7)"] = meets(L4, 7, {1, 3})
    fams["PG(2,4) unitals (n=9)"] = meets(L4, 9, {1, 3})
    fams["PG(2,4) hyperovals + lines... skipped"] = None
    _, L5 = pg2(5)
    fams["PG(2,5) lines (n=6)"] = L5
    C = golay24(); octads = [c for c in C if len(c) == 8]
    fams["S(5,8,24) octads (n=8)"] = octads
    fams["S(4,7,23) heptads (n=7)"] = [c - {23} for c in octads if 23 in c]
    fams["S(3,6,22) hexads (n=6)"] = [c - {22, 23} for c in octads if {22, 23} <= c]
    fams["S(5,6,12)-free: Golay weight-12 (n=12)"] = [c for c in C if len(c) == 12]
    fams["Golay length-23 weight-7 + weight-8 words (n=7,8 mixed) skipped"] = None
    for name, E in fams.items():
        if E is None: continue
        c = two_col(E)
        print(f"{name}: {len(E)} edges on {len(set().union(*E))} pts -> "
              f"{'2-colourable (red class %d)' % len(c) if c is not None else 'NON-2-COLOURABLE'}", flush=True)
