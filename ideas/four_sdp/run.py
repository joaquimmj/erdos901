"""usage: run.py v m famset [options]   famsets: comma list of gram specs, see SPECS"""
import sys, time, json, os, numpy as np, resource
from model import *; from ipm4 import SDP
from math import comb, prod, factorial
def rsum(k): f, *r = k.split(); r = list(map(int, r)); return sum(r[-4:]) if f in 'PLG' else 0 if f == 'B' else sum(r[-2:])
def aziz(k):                                  # the squares used in the manuscript
    f, *r = k.split(); r = list(map(int, r)); return f == 'P' and sum(r[-4:]) <= 1 or f in 'LGOH' and rsum(k) == 0
def build(n, v, m, sel, fams, out, sl=0, hmax=4, L=None, x0=None, paths=(), sizes=None):
    pairs = v >= 22; L = L or -(-(v - 1) // 4); ty, B, G = gram(n, v, m, L, fams + 'p', out, sl=sl, hmax=hmax)
    if not pairs: B = [b for b in B if b.key[0] not in 'GIJ']
    p = np.array([factorial(v) / prod(map(factorial, g)) for g in ty])
    if x0 is None: x0 = p ** .4; x0 /= x0.sum()
    M = SDP(len(ty), x0); T = Triples(n, v, m, L, ty, pairs)
    for c, K, R in T.groups(sizes): M.add_rows(c, K, R)
    for b in B:
        if sel(b.key): M.add_block(b)
    Gr = Greedy(n, v, G); 
    if len(paths): M.add_rows(np.arange(len(ty)), [('path',) + p for p in paths], np.array([Gr.row(*p) for p in paths]))
    return ty, B, Gr, M
def solve(n, v, m, sel, fams, out, rounds=8, paths=None, verb=False, x0=None, tol=1e-4, **kw):
    paths = set(paths or []); t = time.time()
    for r in range(rounds):
        ty, B, Gr, M = build(n, v, m, sel, fams, out, x0=x0, paths=sorted(paths), **kw); tau = M.solve(tol=tol, verb=verb, cb=True); new = 0
        for x in M.hist[-3:] + [M.x]:
            for val, i, b, w in Gr.best(x):
                ms = x @ Gr.M[:, i]
                if val < -max(1e-3, 0) * ms * 1 and (i, b, w) not in paths: paths.add((i, b, w)); new += 1
        print(f'  v={v} m={m} round {r} rows {sum(map(len, M.keys))} blocks {len(M.B)} n2 {sum(b[3].shape[1]**2 for b in M.B)} tau {tau:.4e} gap {M.gap:.1e} res {M.res:.1e} it {M.it} newpaths {new} {time.time()-t:.0f}s', flush=True)
        x0 = .5 * M.x / M.x.sum() + .5 * M.x0 if False else x0
        if not new: break
    return M, paths, ty, B, Gr
