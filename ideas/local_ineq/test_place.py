#!/usr/bin/env python3
"""Brute-force check of local.Place: moments of local statistics against the average over ALL orders of the non-root vertices.
Usage: test_place.py n v seed [root]"""
import sys, random, itertools
import numpy as np
from collections import Counter
from local import RLP, can, Place, monomials

def tcounts(M, H, x):
    T = np.zeros(M.N); C = Counter()
    for a, b, c in itertools.product(H, repeat=3):
        m = 4 * (x in a) + 2 * (x in b) + (x in c); A, B, G = a - {x}, b - {x}, c - {x}; i = len(A & B & G)
        C[(m, i, len(A & B) - i, len(A & G) - i, len(B & G) - i)] += 1
    for t, k in C.items(): T[M.id[can(t)]] = k
    return T

def stat(kind, e, pos, spec_pos, root):
    """does edge e (positions of its non-root vertices, root flag) have the kind w.r.t. special positions"""
    ps, hasr = e
    s0 = spec_pos[0]; s1 = spec_pos[1] if len(spec_pos) > 1 else None; s2 = spec_pos[2] if len(spec_pos) > 2 else None
    lo = -1 if (hasr and root == "first") else min(ps); hi = 10**9 if (hasr and root == "last") else max(ps)
    srt = sorted(ps + ([-1] if hasr and root == "first" else []) + ([10**9] if hasr and root == "last" else []))
    if kind == "G":
        if len(spec_pos) == 2: return srt[0] == s0 and srt[1] == s1
        return srt[0] == s0 and srt[1] == s1 and srt[2] == s2
    if kind == "A": return hi == s0
    if kind == "B": return lo == s0
    if kind == "I": return s0 in ps
    if kind == "L": return hi == s1
    if kind == "M": return hi == s1 and s0 not in ps
    if kind == "J": return s1 in ps
    if kind == "F": return lo == s1 and s0 not in ps
    if kind == "K": return s1 in ps and s0 not in ps
    if kind == "P": return hi == s2 and s0 not in ps and s1 not in ps
    raise ValueError(kind)

if __name__ == "__main__":
    n, v, seed = map(int, sys.argv[1:4]); root = sys.argv[4] if len(sys.argv) > 4 else "first"
    random.seed(seed); x = v - 1
    H = [frozenset(e) for e in random.sample(list(itertools.combinations(range(v), n)), random.randint(6, 10))]
    K = len(H); d = sum(x in e for e in H)
    M = RLP(n, v, K, d, 0, False); T = tcounts(M, H, x); t1 = np.r_[1., T]; W = v - 1; P = Place(M, root)
    qs = []; desc = []
    for i in range(W):                       # pivot-only statistics
        for mono in monomials("ABI", 3):
            if not mono: continue
            f = {1: "ggg", 2: "gee", 3: "all"}[len(mono)]; ks = (mono[0],) * (3 - len(mono)) + tuple(mono) if len(mono) < 3 else tuple(mono)
            ks = (mono[0],) * 3 if len(mono) == 1 else (mono[0], mono[1], mono[1]) if len(mono) == 2 else tuple(mono)
            qs.append(((i, W - 1 - i), ks, f)); desc.append((i,))
    for i in range(W):
        for q in range(i + 1, W):
            for mono in monomials("ABILMJFK", 2):
                ks = ("G",) + {0: ("G", "G"), 1: (mono[0], mono[0]) if mono else None, 2: tuple(mono)}[len(mono)]
                f = {0: "ggg", 1: "gee", 2: "all"}[len(mono)]
                qs.append(((i, q - i - 1, W - 1 - q), ks, f)); desc.append((i, q))
    for i in range(W):
        for q in range(i + 1, W):
            for r in range(q + 1, W):
                for mono in [("L", "P"), ("M", "P"), ("A", "P"), ("P", "P"), ("P",), ("A", "M")]:
                    ks = ("G",) + (mono if len(mono) == 2 else mono * 2); f = "all" if len(mono) == 2 else "gee"
                    qs.append(((i, q - i - 1, r - q - 1, W - 1 - r), ks, f)); desc.append((i, q, r))
    R = P.run(qs); got = R @ t1
    exp = np.zeros(len(qs)); others = list(range(v - 1)); nperm = 0
    bysp = {}
    for j, sp in enumerate(desc): bysp.setdefault(sp, []).append(j)
    KS = "ABILMJFKP"
    for perm in itertools.permutations(range(W)):
        nperm += 1; pos = {others[j]: perm[j] for j in range(W)}
        E = [([pos[u] for u in e if u != x], x in e) for e in H]
        for sp, js in bysp.items():
            gs = sum(stat("G", g, None, sp, root) for g in E) if len(sp) > 1 else 0
            if len(sp) > 1 and not gs: continue
            cnt = {k: sum(stat(k, e, None, sp, root) for e in E) for k in KS if not (k in "LMJFK" and len(sp) < 2) and not (k == "P" and len(sp) < 3)}
            for j in js:
                caps, ks, f = qs[j]
                if ks[0] == "G":
                    exp[j] += gs if f == "ggg" else gs * cnt[ks[1]] if f == "gee" else gs * cnt[ks[1]] * cnt[ks[2]]
                else:
                    c = [cnt[k] for k in ks]; exp[j] += c[0] if f == "ggg" else c[0] * c[1] if f == "gee" else c[0] * c[1] * c[2]
    exp /= nperm; err = np.abs(exp - got); bad = np.where(err > 1e-9 * np.maximum(1, np.abs(exp)))[0]
    print(n, v, "K", K, "d", d, root, "queries", len(qs), "nonzero", int((np.abs(exp) > 0).sum()), "bad", len(bad), "max err %.1e" % err.max())
    for j in bad[:5]: print("  BAD", qs[j], desc[j], got[j], exp[j])
