"""Loads the Gram tensors of gram4 and the linear rows (own implementation; families c, b, point, both, path of the manuscript cited in NOTES.md)."""
import numpy as np, os, subprocess, itertools
from math import comb, factorial
HERE = os.path.dirname(os.path.abspath(__file__)); BIN = os.environ.get('GRAM4', HERE + '/gram4')

class Block:
    __slots__ = ('key', 'N', 'ix', 'A')          # A[t] = packed upper triangle (rows a<=b)
    def full(s, t=None):
        A = s.A if t is None else s.A[t]; U = np.zeros(A.shape[:1] + (s.N, s.N)); i, j = np.triu_indices(s.N); U[:, i, j] = A; U[:, j, i] = A; return U
    def value(s, z): i, j = np.triu_indices(s.N); w = np.where(i == j, 1., 2.) * z[i] * z[j]; return s.A @ w

def gram(n, v, m, L, fams, out, sl=0, rmax=None, hmax=4, th=None):
    env = dict(os.environ); 
    if th: env['OMP_NUM_THREADS'] = str(th)
    subprocess.run([BIN, str(n), str(v), repr(float(m)), str(L), out, fams, str(sl), str(rmax or n), str(hmax)], check=True, env=env)
    X = open(out + '.txt').read().split('\n'); h = X[0].split(); T = int(h[4]); types = [tuple(map(int, l.split())) for l in X[1:T+1]]; B = []
    D = np.fromfile(out + '.bin'); o = 0
    for l in X[T+1:]:
        if not l: continue
        b = Block(); k, N, ix = l.split('|'); b.key = k; b.N = int(N); b.ix = [tuple(map(int, y.split(','))) for y in ix.split(';') if y]
        c = b.N * (b.N + 1) // 2; b.A = D[o:o + T * c].reshape(T, c); o += T * c; B.append(b)
    assert o == len(D); os.remove(out + '.bin'); G = None
    if 'H' in fams or 'p' in fams:
        G = np.fromfile(out + '.path').reshape(T, -1, 5), np.fromfile(out + '.mass').reshape(T, n); os.remove(out + '.path'); os.remove(out + '.mass')
    return types, B, G

P4 = [[sum(((q >> i) & 1) << p[i] for i in range(4)) for q in range(16)] for p in itertools.permutations(range(4))]
def occ(D, s):
    if len(D) == 1: return [(s,)] if s <= D[0] else []
    return [(x,) + r for x in range(min(D[0], s) + 1) for r in occ(D[1:], s - x)]

class Triples:
    """Rows linear in the fourth edge.  key (kind, cells of E,F,G, data)."""
    def __init__(s, n, v, m, L, types, pairs, smin=None):
        s.n, s.v, s.m, s.L = n, v, m, L; s.g = {}
        for t, g in enumerate(types):
            for p in P4:
                u = [0] * 16
                for q in range(16): u[p[q]] = g[q]
                c = tuple(u[r] + u[r + 8] for r in range(8)); s.g.setdefault(c, []).append((t, tuple(u[8:])))
        can = lambda c: max(tuple(c[sum(((q >> i) & 1) << p[i] for i in range(3))] for q in range(8)) for p in itertools.permutations(range(3)))
        s.keys = sorted({can(c) for c in s.g}); s.pairs = pairs; s.smin = smin or n
    def groups(s, sizes=None):
        """yields (columns, keys, dense rows)"""
        Cb = np.array([[comb(i, j) for j in range(s.v + 1)] for i in range(s.v + 1)], float); n, m, v = s.n, s.m, s.v
        for c in s.keys:
            X = s.g[c]; cols = sorted({t for t, _ in X}); pos = {t: i for i, t in enumerate(cols)}; a = np.array([y for _, y in X]); J = np.array([pos[t] for t, _ in X]); K = []; R = []
            def fold(M): o = np.zeros((M.shape[0], len(cols))); np.add.at(o.T, J, M.T); return o
            cc = np.array(c); b = np.array([x for z in (sizes or range(s.smin, v // 2 + 1)) for x in occ(c, z) if all(0 < sum(x[r] for r in range(8) if r >> i & 1) < n for i in range(3))])
            if len(b):
                N = np.ones((len(b), len(a))); N2 = N.copy(); W = np.ones(len(b))
                for r in range(8): N *= Cb[(cc[r] - a[:, r])[None, :], b[:, r][:, None]]; N2 *= Cb[(cc[r] - a[:, r])[None, :], (cc[r] - b[:, r])[:, None]]; W *= Cb[cc[r], b[:, r]]
                M = fold((N + N2) / W[:, None] - 1 / (m - 3)); ok = M.min(1) < -1e-12; R.append(M[ok]); K += [('c', c, tuple(map(int, x))) for x in b[ok]]
            for y in sorted(set(tuple(map(int, q)) for q in a)):
                w = np.prod([comb(p, q) for p, q in zip(c, y)])
                if w < m - 3: R.append(fold((w / (m - 3) - np.all(a == np.array(y), axis=1))[None, :])); K.append(('b', c, y))
            if s.pairs:
                for i in range(8):
                    if not c[i]: continue
                    R.append(fold((a[:, i] - c[i] * (s.L - bin(i).count('1')) / (m - 3))[None, :])); K.append(('point', c, (i,)))
                    for j in range(i, 8):
                        d = int(i == j)
                        if i & j or c[j] - d <= 0: continue
                        R.append(fold((a[:, i] * (a[:, j] - d) - c[i] * (c[j] - d) / (m - 3))[None, :].astype(float))); K.append(('both', c, (i, j)))
            if K: yield np.array(cols), K, np.vstack(R)

class Greedy:
    """rows key (path, i, start node, word); cells none, E, F, both"""
    def __init__(s, n, v, G): 
        s.n, s.v = n, v; s.T, s.M = G; s.D = {}; o = 0; s.off = {}
        for i in range(max(0, 2*n - v), n): D = (v - 2*n + i, n - i, n - i, i); s.D[i] = D; s.off[i] = o; o += np.prod([d + 1 for d in D])
    def node(s, i, b): D = s.D[i]; return s.off[i] + b[0] + (D[0] + 1) * (b[1] + (D[1] + 1) * (b[2] + (D[2] + 1) * b[3]))
    def row(s, i, b, w):
        D = s.D[i]; r = s.T[:, s.node(i, b), 0] - s.M[:, i]; b = list(b)
        for q in w: r = r + s.T[:, s.node(i, b), 1 + q]; b[q] += 1
        return r + s.T[:, s.node(i, [x - y for x, y in zip(D, b)]), 0]
    def best(s, x):
        """shortest path for each i: list of (value, i, b, word)"""
        C = np.einsum('t,tnk->nk', x, s.T); out = []
        for i, D in s.D.items():
            ms = x @ s.M[:, i]; F = {}; bst = (1e9,)
            if ms <= 0: continue
            for b in itertools.product(*(range(d + 1) for d in D)):
                k = s.node(i, b); y = (C[k, 0], b, ())
                for q in range(4):
                    if b[q]:
                        p = tuple(b[z] - (z == q) for z in range(4)); f = F[p]; val = f[0] + C[s.node(i, p), 1 + q]
                        if val < y[0]: y = (val, f[1], f[2] + (q,))
                F[b] = y; e = y[0] + C[s.node(i, tuple(d - z for d, z in zip(D, b))), 0]
                if e < bst[0]: bst = (e, y[1], y[2])
            out.append(((bst[0] - ms), i, bst[1], bst[2]))
        return out
