#!/usr/bin/env python3
"""Brute-force check of local2 (root at any position, pivot possibly the root).  Usage: test_place2.py n v seed r"""
import sys, random, itertools
import numpy as np
from local2 import RLP, Place, kq
from test_place import tcounts

def has(kind, P, ab, hasx, r):
    """P: abs positions of the edge; ab: dict name -> abs position of specials"""
    srt = sorted(P); s = set(P); i, q, rr, p = (ab.get(k) for k in "iqrp")
    if kind == "A": return srt[-1] == i
    if kind == "B": return srt[0] == i
    if kind == "I": return i in s
    if kind == "G": return srt[0] == i and srt[1] == q
    if kind == "G3": return srt[0] == i and srt[1] == q and srt[2] == rr
    if kind == "L": return srt[-1] == q
    if kind == "M": return srt[-1] == q and i not in s
    if kind == "J": return q in s
    if kind == "P": return srt[-1] == rr and i not in s and q not in s
    if kind == "Y": return p in s
    raise ValueError(kind)

if __name__ == "__main__":
    n, v, seed, r = map(int, sys.argv[1:5]); random.seed(seed); x = v - 1; W = v - 1; rho = r - 0.5
    H = [frozenset(e) for e in random.sample(list(itertools.combinations(range(v), n)), random.randint(6, 10))]
    K = len(H); d = sum(x in e for e in H); M = RLP(n, v, K, d, 0, False); T = tcounts(M, H, x); t1 = np.r_[1., T]; P = Place(M, "first")
    absp = lambda s: s if s < r else s + 1
    piv = list(range(W)) + ["X"]; qs = []; desc = []
    for i in piv:
        for mono in [("A",), ("B",), ("I",), ("A", "B"), ("A", "A"), ("A", "B", "B"), ("A", "A", "B"), ("B", "I", "I"), ("A", "B", "I")]:
            qs.append(kq(W, rho, {"i": i}, mono)); desc.append(({"i": i}, None, mono))
        for q in range(W):
            if q <= (i if i != "X" else r - 1): continue
            for mono in [(), ("A",), ("B",), ("L",), ("M",), ("A", "M"), ("B", "L"), ("M", "M"), ("I", "J"), ("A", "B")]:
                qs.append(kq(W, rho, {"i": i, "q": q}, mono, "G")); desc.append(({"i": i, "q": q}, "G", mono))
            for rr in range(q + 1, W):
                if i == "X" and rr < r: continue
                for mono in [("P",), ("M", "P"), ("A", "P")]:
                    qs.append(kq(W, rho, {"i": i, "q": q, "r": rr}, mono, "G3")); desc.append(({"i": i, "q": q, "r": rr}, "G3", mono))
        for p in range(W):
            if i != "X" and p == i: continue
            for mono in [("A", "Y"), ("B", "Y"), ("A", "B", "Y")]:
                qs.append(kq(W, rho, {"i": i, "p": p}, mono)); desc.append(({"i": i, "p": p}, None, mono))
    got = P.run(qs) @ t1; exp = np.zeros(len(qs)); npm = 0
    for perm in itertools.permutations(range(W)):
        npm += 1; ap = {u: absp(perm[u]) for u in range(W)}; ap[x] = r
        E = [sorted(ap[u] for u in e) for e in H]
        for j, (sp, g, mono) in enumerate(desc):
            ab = {k: (r if s == "X" else absp(s)) for k, s in sp.items()}
            cnt = lambda k: sum(has(k, Pe, ab, None, r) for Pe in E)
            val = float(np.prod([cnt(k) for k in mono])) if mono else 1.
            if g: val *= cnt(g)
            exp[j] += val
    exp /= npm; err = np.abs(exp - got); bad = np.where(err > 1e-9 * np.maximum(1, np.abs(exp)))[0]
    print(n, v, "K", K, "d", d, "root at", r, "queries", len(qs), "nonzero", int((np.abs(exp) > 1e-12).sum()), "bad", len(bad), "max err %.1e" % err.max())
    for j in bad[:5]: print("  BAD", desc[j], got[j], exp[j])
