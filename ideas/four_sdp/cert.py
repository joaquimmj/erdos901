"""Turns a floating dual solution into integer rows in the key format of ../veille/check41.py (families of the manuscript:
c b point both pair higher local old guest path panel) ; other squares keep our own keys ('X', family, parameters..., z)."""
import itertools, json, numpy as np
from math import comb, prod, factorial
from fractions import Fraction
from model import occ
def triples(n, v):
    cc = lambda i, j, k, h: (v-3*n+i+j+k-h, n-i-j+h, n-i-k+h, i-h, n-j-k+h, j-h, k-h, h)
    return [cc(*t) for t in itertools.product(range(n), repeat=4) if t[0] <= t[1] <= t[2] and t[3] <= t[0] and min(cc(*t)) >= 0]
def linkey(n, v, key, TR):
    f, c, d = key
    for p in itertools.permutations(range(3)):
        q = [sum(((r >> i) & 1) << p[i] for i in range(3)) for r in range(8)]          # cell r of ours -> cell q[r]
        e = [0] * 8
        for r in range(8): e[q[r]] = c[r]
        if tuple(e) in TR:
            i = TR.index(tuple(e))
            if f in 'cb':
                y = [0] * 8
                for r in range(8): y[q[r]] = d[r]
                return (f, i, *y)
            return (f, i, *[q[r] for r in d])
def sqkey(n, v, m, key, ix, z):
    """(key, factor) with  their score = factor * our entry"""
    f, *k = key.split(); k = list(map(int, k)); D = dict(zip(ix, z)); g = lambda x: int(D.get(x, 0))
    if f == 'P':
        i, *r = k; C = (i, n-i, n-i, v-2*n+i); X = [x for x in occ(C, n) if x not in ((i, n-i, 0, 0), (i, 0, n-i, 0)) and all(min(a, b-a) >= c for a, b, c in zip(x, C, r))]
        return ('higher' if any(r) else 'pair', i, *r, *map(g, X)), m - 3
    if f in 'LG' and not any(k[2:]):
        s, e = k[:2]; X = [x for x in occ((e, n-e, s-e, v-n-s+e), n) if x != (e, n-e, 0, 0)]
        return ('local' if f == 'L' else 'guest', s, e, *map(g, X)), (m-2)*(m-3)*comb(v, s)
    if f == 'O' and not any(k[1:]): return ('old', k[0], 0, 0, *[g((x, 0, 0, n-x)) for x in range(n+1)]), (m-3)*comb(v, k[0])
    if f == 'H' and not any(k[2:]) and 2*k[0]+k[1] == v:
        s, h = k[:2]; return ('panel', s, h, *[g((a, b, 0, 0)) for a in range(n+1) for b in range(1 << h) if 0 <= n-a-bin(b).count('1') <= s]), (m-1)*(m-2)*(m-3)*factorial(v)
    return ('X', *key.split(), *map(int, z)), None
def extract(M, B, n, v, m, digits=7, drop=1e-3):
    """list of (key, weight in their units, our row as a function of the type)"""
    a = np.sort(np.concatenate([M.lam] + [np.linalg.eigvalsh(X) for X in M.X])); a = a[a > 0]; cut = a[np.searchsorted(np.cumsum(a), drop * M.tau)]      # smallest weights, total <= drop*tau, are left out
    TR = triples(n, v); out = []; k = 0; cells = lambda i: (v-2*n+i, n-i, n-i, i)
    for ks, sc in zip(M.keys, M.sc):
        for q, a in zip(ks, sc):
            l = M.lam[k] / a; w = M.lam[k]; k += 1
            if w < cut: continue
            if q[0] == 'path': out.append((('path', q[1], *q[2], *q[3]), l / ((m-2)*(m-3)*prod(map(factorial, cells(q[1]))))))
            else: out.append((linkey(n, v, q, TR), l / ((m-3)*(prod(map(comb, q[1], q[2])) if q[0] == 'c' else 1))))
    by = {b.key: b for b in B}
    for (key, keep, q, _), X in zip(M.B, M.X):
        ev, U = np.linalg.eigh(X)
        for e, u in zip(ev, U.T):
            if e < cut: continue
            z = np.zeros(by[key].N); z[keep] = q * u; a = np.abs(z).max(); zi = np.rint(z / a * 10**digits).astype(np.int64); c, f = sqkey(n, v, m, key, by[key].ix, zi); w = e * a * a / 10**(2*digits)
            out.append((c, w / f if f else w))
    return out
def write(path, n, v, m, rows, bits=40):
    """integer multipliers: common power of two, each keeps at least `bits` significant bits"""
    F = [Fraction(float(w)) for _, w in rows]; lo = min(F); s = 1
    while lo * s < 2**bits: s *= 2
    json.dump([v, m, [[list(k), int(f * s)] for (k, _), f in zip(rows, F)]], open(path, 'w'))
