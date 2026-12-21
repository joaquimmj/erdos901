#!/usr/bin/env python3
"""Third evaluation of the certificates, by the adversarial checker; shares no code with check_cert.py or check2.py.
One single primitive for every family: a random word (cell of each vertex) with prescribed cell counts inside each
group of vertices; Pr[edges e_j monochromatic for bit b_j] is a coefficient of a product of linear forms, computed with
int64 arrays (all numbers are <= 8^20 < 2^63) and one shift per vertex.  Products of cuts are expanded symbolically.
Usage: check_third.py cert.json ..."""
import json, sys, re
import numpy as np
from fractions import Fraction as F
from itertools import product, permutations
from math import comb, factorial, prod
def mult(c): return factorial(sum(c))//prod(factorial(x) for x in c)
def regions(n, v, t):                       # mask 4=e1, 2=e2, 1=e3 -> size
    z, a, b, c = t; r = {7: z, 6: a, 5: b, 3: c, 4: n-z-a-b, 2: n-z-a-c, 1: n-z-b-c}; r[0] = v-sum(r.values()); return r
class Word:
    """groups: list of (set of masks, tuple of cell counts)"""
    def __init__(s, groups): s.g = groups; s.memo = {}; s.den = prod(mult(c) for _, c in groups)
    def power(s, gi, key):                  # key: tuple of (allowed cells, size); product of (sum of x_j)^size, truncated
        if (gi, key) in s.memo: return s.memo[gi, key]
        c = s.g[gi][1]
        if not key: A = np.zeros([x+1 for x in c], dtype=np.int64); A[(0,)*len(c)] = 1
        else:
            al, m = key[-1]; B = s.power(gi, key[:-1]+(((al, m-1),) if m > 1 else ())); A = np.zeros_like(B)
            for j in al:
                if c[j]: lo = [slice(None)]*len(c); hi = list(lo); lo[j] = slice(None, -1); hi[j] = slice(1, None); A[tuple(hi)] += B[tuple(lo)]
        s.memo[gi, key] = A; return A
    def pr(s, R, cons):                     # cons: list of (edge mask bit, cut bit)
        tot = 0
        for sides in product((0, 1), repeat=len(cons)):
            w = 1
            for gi, (masks, c) in enumerate(s.g):
                if sum(R[m] for m in masks) != sum(c): return None
                sz = {}
                for m in masks:
                    al = tuple(j for j in range(len(c)) if all(j >> b & 1 == x for (e, b), x in zip(cons, sides) if m & e))
                    if R[m]: sz[al] = sz.get(al, 0)+R[m]
                if () in sz: w = 0; break
                w *= int(s.power(gi, tuple(sorted(sz.items(), key=lambda q: (len(q[0]), q))))[tuple(c)])
                if not w: break
            tot += w
        return F(tot, s.den)
def row(tag, n, v, K):
    """(dict ordered type -> coefficient, constant); triples (e1,e2,e2) stand for pairs, (e1,e1,e1) for single edges"""
    TY = [t for t in product(range(n+1), repeat=4) if min(regions(n, v, t).values()) >= 0]
    g = re.fullmatch(r"(E1|E2|[PQLUCDI])(\d*)(?::([\d,]+))?", tag); fam, k, a = g[1], g[2], tuple(map(int, g[3].split(","))) if g[3] else ()
    r = {}; ad = lambda t, x: r.__setitem__(t, r.get(t, 0)+x); PT = [t for t in TY if t[1] == t[2] == 0 and t[0]+t[3] == n]
    assert (fam in "DI") == bool(k); k = int(k or 0); assert len(a) == dict(E1=0, E2=0, P=5, Q=8, L=1, U=4, C=8, D=8, I=8)[fam]
    if fam == "E1": return {(n, 0, 0, 0): F(1)}, F(-K)
    if fam == "E2": return {t: F(1, K) for t in PT}, F(-K)
    if fam == "L":
        for t in TY:
            if t[0]+t[1] == a[0]: ad(t, F(1, K*K))
        ad((a[0], 0, 0, n-a[0]), F(-1, K)); return r, F(0)
    if fam == "U":                          # brute count of the positions of e3 given e1,e2
        i = a[0]+a[1]; assert a in TY; cells = (i, n-i, n-i, v-2*n+i); pick = (a[0], a[2], a[3], n-a[0]-a[2]-a[3])
        ad((i, 0, 0, n-i), F(prod(comb(x, y) for x, y in zip(cells, pick)))); ad(a, F(-1)); return r, F(0)
    if fam == "P":
        i, s, x, y, z = a; whole = (i, n-i, n-i, v-2*n+i); ins = (x, y, z, s-x-y-z); assert all(0 <= p <= q for p, q in zip(ins, whole))
        W = Word([(m, (q-p, p)) for m, p, q in zip(({7, 6}, {5, 4}, {3, 2}, {1, 0}), ins, whole)])
        for t in TY:
            if t[0]+t[1] == i: ad(t, W.pr(regions(n, v, t), [(1, 0)]))
        ad((i, 0, 0, n-i), F(-1)); return r, F(0)
    if fam in "QI":                         # x_e1 (f_A - u)(f_B - w)
        p, q = a[:4], a[4:]; assert sum(p) == n and sum(q) == v and all(0 <= x <= y for x, y in zip(p, q))
        u, w = (1, 1) if fam == "Q" else (k, k+1); assert fam == "Q" or q[1] == q[2] == 0
        W = Word([({7, 6, 5, 4}, p), ({3, 2, 1, 0}, tuple(y-x for x, y in zip(p, q)))])
        for t in TY: ad(t, W.pr(regions(n, v, t), [(2, 1), (1, 0)]))
        for t in PT: R = regions(n, v, t); ad(t, -w*W.pr(R, [(2, 1)])-u*W.pr(R, [(2, 0)]))
        return r, F(u*w*K)
    assert sum(a) == v; u, w = (1, 1) if fam == "C" else (k, k+1); W = Word([(set(range(8)), a)])
    if fam == "D": assert k >= 1 and a[2] == a[3] == a[4] == a[5] == 0
    # (f_2 - u)(f_1 - w)(f_0 - 1), index = cut bit
    for t in TY: ad(t, W.pr(regions(n, v, t), [(4, 2), (2, 1), (1, 0)]))
    for t in PT: R = regions(n, v, t); ad(t, -W.pr(R, [(4, 2), (2, 1)])-w*W.pr(R, [(4, 2), (2, 0)])-u*W.pr(R, [(4, 1), (2, 0)]))
    R = regions(n, v, (n, 0, 0, 0)); s = [K*W.pr(R, [(4, b)]) for b in range(3)]
    return r, w*s[2]+u*s[1]+u*w*s[0]-u*w
def main(paths):
    for p in paths:
        d = json.load(open(p)); n, v, K = d["n"], d["v"], d["K"]; assert v <= 20 and K <= comb(v, n); S = {}; c0 = F(0); nr = 0; seen = {}
        for tag, m in d["mult"].items():
            m = F(m); assert m >= 0 or tag[0] in "EL"; r, c = row(tag, n, v, K); c0 += m*c; nr += 1
            for t, x in r.items(): S[t] = S.get(t, 0)+m*x
        # symmetrise over S_3 by averaging, bound each ordered type by K^3
        B = c0
        for t in S:
            o = {(t[0],)+q for q in permutations(t[1:])}; s = sum(S.get(x, 0) for x in o)
            if t == min(o) and s > 0: B += K**3*s
            elif min(o) not in S and s > 0: B += K**3*s
        print("VERIFIED" if B < 0 else "REFUSED", p.split("/")[-1], n, v, K, "rows", nr, "const %.6e bound %.6e" % (c0, B), "exact", B == c0, flush=True)
if __name__ == "__main__": main(sys.argv[1:])
