"""Distribution of ordered quadruple patterns of an explicit hypergraph, and direct evaluation of degree rows."""
import os
from collections import Counter
from itertools import combinations
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))


def load(name):
    return [frozenset(map(int, l.split())) for l in open(HERE + "/../../constructions/" + name) if l.strip() and l[0].isdigit()]


def fano():
    return [frozenset(e) for e in [(0, 1, 2), (0, 3, 4), (0, 5, 6), (1, 3, 5), (1, 4, 6), (2, 3, 6), (2, 4, 5)]]


def patterns(H, v):
    """Counter: ordered pattern u (tuple of 16) -> number of ordered quadruples of distinct edges."""
    M = np.array([sum(1 << x for x in e) for e in H], dtype=np.int64); K = len(H)
    cnt = Counter()
    full = (1 << v) - 1
    base = np.array([32 ** m for m in range(16)], dtype=object)
    for i in range(K):
        for j in range(K):
            if j == i: continue
            for k in range(K):
                if k in (i, j): continue
                rest = np.array([l for l in range(K) if l not in (i, j, k)])
                E, F, G = int(M[i]), int(M[j]), int(M[k]); Hh = M[rest]
                cols = []
                for m in range(8):
                    x = full
                    for b, S in enumerate((E, F, G)):
                        x &= S if m >> b & 1 else ~S
                    x = x & full
                    cols.append(np.bitwise_count((~Hh) & x)); 
                for m in range(8):
                    x = full
                    for b, S in enumerate((E, F, G)):
                        x &= S if m >> b & 1 else ~S
                    cols.append(np.bitwise_count(Hh & x & full))
                arr = np.stack(cols, axis=1).astype(np.int64)
                code = arr @ (32 ** np.arange(16, dtype=np.int64)[:12]).tolist() if False else None
                keys, c = np.unique(arr, axis=0, return_counts=True)
                for row, q in zip(map(tuple, keys.tolist()), c.tolist()): cnt[row] += q
    return cnt


def degrees(H, v):
    d = [0] * v; C = np.zeros((v, v), dtype=np.int64)
    for e in H:
        for x in e: d[x] += 1
        for x in e:
            for y in e:
                if x != y: C[x, y] += 1
    return d, C


def direct(H, v, key):
    """sum over ordered distinct context edges (with condition) and y (, z != y) in the cells of poly(Dy,Dz,Cyz)."""
    c, i, P, Q, poly = key
    d, C = degrees(H, v); K = len(H); tot = 0
    import itertools
    for ctx in itertools.permutations(range(K), c):
        es = [H[t] for t in ctx]
        if i is not None and i >= 0 and len(es[0] & es[1]) != i: continue
        cell = [sum(1 << b for b, e in enumerate(es) if x in e) for x in range(v)]
        ys = [x for x in range(v) if P == -1 or cell[x] == P]
        if Q is None:
            for y in ys: tot += sum(co * d[y] ** a for (a, b, e), co in poly)
        else:
            zs = [x for x in range(v) if Q == -1 or cell[x] == Q]
            for y in ys:
                for z in zs:
                    if z == y: continue
                    tot += sum(co * d[y] ** a * d[z] ** b * int(C[y, z]) ** e for (a, b, e), co in poly)
    return tot
