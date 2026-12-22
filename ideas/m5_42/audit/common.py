"""Real hypergraphs, 2-colourability by complete enumeration, 4-tuple counts. Shared by gold41.py and direct.py."""
import os, sys, random
from collections import Counter
from itertools import combinations
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "../check"))
import check41 as K41

def noncol(H, v):
    """True iff every one of the 2^(v-1) colourings has a monochromatic edge (complete enumeration, blocks of 2^22)"""
    ms = [sum(1 << x for x in e) for e in H]
    for lo in range(0, 1 << (v - 1), 1 << 22):
        S = np.arange(lo, min(lo + (1 << 22), 1 << (v - 1)), dtype=np.int64)
        for m in ms:
            a = S & m; S = S[(a != m) & (a != 0)]
        if len(S): return False
    return True

FANO = [(i, (i + 1) % 7, (i + 3) % 7) for i in range(7)]
AG9 = [tuple(3 * x + y for x, y in l) for l in {tuple(sorted(((x, y), ((x + a) % 3, (y + b) % 3), ((x + 2 * a) % 3, (y + 2 * b) % 3)))) for x in range(3) for y in range(3) for a, b in ((0, 1), (1, 0), (1, 1), (1, 2))}]
K53 = list(combinations(range(5), 3))
def lift(F, n):
    """non-2-colourable 3-graph F on n points -> 5-graph on n+10 points"""
    H = {frozenset(f + (n + i, n + 5 + i)) for f in F for i in range(5)}
    return H | {frozenset(n + i + 5 * (s >> i & 1) for i in range(5)) for s in range(32) if bin(s).count("1") % 2}, n + 10
def lift6(F, n):
    """same idea with all pairs and all 5-sets of 6 new points: v = n+6"""
    return {frozenset(f + p) for f in F for p in combinations(range(n, n + 6), 2)} | set(map(frozenset, combinations(range(n, n + 6), 5))), n + 6

def cover(H, v, V, seed):
    """add random edges until all pairs of V points are covered and deg >= dmin (stays non-2-colourable)"""
    rng, H = random.Random(seed), set(H)
    un = {p for p in combinations(range(V), 2)} - {p for e in H for p in combinations(sorted(e), 2)}
    while un:
        best = None
        for _ in range(60):
            p = rng.choice(sorted(un)); e = frozenset(p) | set(rng.sample([x for x in range(V) if x not in p], 3))
            g = sum(q in un for q in combinations(sorted(e), 2))
            if best is None or g > best[0]: best = g, e
        H.add(best[1]); un -= set(combinations(sorted(best[1]), 2))
    return H
def covering(H, v):
    return len({p for e in H for p in combinations(sorted(e), 2)}) == v * (v - 1) // 2

_tab = {}
def Tvec(X, H):
    """orbit vector T of SPEC 2.2; every ordered 4-tuple is counted, region sizes from intersections"""
    v, K = X.v, len(H); A = np.zeros((K, v), np.int64)
    for i, e in enumerate(H): A[i, list(e)] = 1
    I2, I3 = A @ A.T, np.einsum("ax,bx,cx->abc", A, A, A); w = 6 ** np.arange(15, dtype=np.int64)
    if v not in _tab: _tab[v] = {sum(int(x) * int(w[i]) for i, x in enumerate(m[1:])): o for m, o in X.orb.items()}
    tot = Counter()
    for a in range(K):
        for b in range(K):
            I4 = np.einsum("x,cx,dx->cd", A[a] * A[b], A, A); z = np.zeros((K, K), np.int64)
            N = {0: z + v, 1: z + 5, 2: z + 5, 4: z + 5, 8: z + 5, 3: z + I2[a, b], 5: z + I2[a][:, None], 9: z + I2[a][None], 6: z + I2[b][:, None], 10: z + I2[b][None], 12: I2,
                 7: z + I3[a, b][:, None], 11: z + I3[a, b][None], 13: I3[a], 14: I3[b], 15: I4}
            code = z
            for u in range(1, 16):          # inclusion-exclusion over the supersets
                code = code + w[u - 1] * sum((-1) ** bin(s ^ u).count("1") * N[s] for s in range(16) if s & u == u)
            for x, y in zip(*np.unique(code, return_counts=True)): tot[int(x)] += int(y)
    T = [0] * X.n
    for x, y in tot.items(): T[_tab[v][x]] += y
    assert sum(T) == K ** 4 and all(t % s == 0 for t, s in zip(T, X.size))
    return [t // s for t, s in zip(T, X.size)]
