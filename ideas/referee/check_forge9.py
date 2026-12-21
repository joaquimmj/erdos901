#!/usr/bin/env python3
"""Settles D3: a C row with 9 cells (sum v, last one ignored by check_cert.py) gives a full FALSE proof.
L = the listed vertices, S1 cuts L in two halves with < n vertices each, S2=S3=L.  check_cert.py forgets the products
involving edges outside L, so the row reads (A1-1)(A2-1)(A3-1)+sum B_i with A1=0: negative on the complete hypergraph.
For K=C(v,n) the counting rows U, L, E1, E2 force T, so an exact Farkas certificate is written down directly.
Usage: check_forge9.py DIR   (writes DIR/nine_*.json; then run check_cert.py on them)"""
import sys, os, json, inspect
from fractions import Fraction as F
from itertools import product
from math import comb
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H+"/../triples_lp"); import check_cert as cc
src = inspect.getsource(cc.check).replace("json.load(open(path))", "path").replace("    worst=const", "    return tot,const\n    worst=const")
ns = dict(vars(cc)); exec(src, ns)
def forge(n, v, h, out):
    K = comb(v, n); tag = f"C:0,0,0,{h},0,0,0,{h},{v-2*h}"; a, c = ns["check"](dict(n=n, v=v, K=K, mult={tag: "1"}))
    TY = cc.types(n, v); I = range(max(0, 2*n-v), n+1); pt = lambda i: (i, 0, 0, n-i); mult = {tag: F(1)}
    N = {i: a.pop(cc.can(pt(i)), F(0)) for i in I}; a = {t: x for t, x in a.items() if x}   # one ordered representative
    mu = {i: min([F(0)]+[x for t, x in a.items() if t[0]+t[1] == i]) for i in I}
    P = {pt(i): i for i in I}
    for t in TY: a[t] = a.get(t, F(0))-mu[t[0]+t[1]]        # subtract mu_i*(sum_t T_t - K N_i), all coefficients >= 0
    for i in I: mult[f"L:{i}"] = -mu[i]*K*K; N[i] += mu[i]*K
    for t, x in a.items():                                  # T_t <= pos*N_i
        i = t[0]+t[1]
        if cc.can(t) in {cc.can(p) for p in P}: N[next(P[p] for p in P if cc.can(p) == cc.can(t))] += x; continue
        if x: mult["U:%d,%d,%d,%d" % t] = x; N[i] += x*comb(i, t[0])*comb(n-i, t[2])*comb(n-i, t[3])*comb(v-2*n+i, n-t[0]-t[2]-t[3])
    m = min(N.values()); mult["E2"] = -m*K                  # sum N_i = K^2
    for i in I:
        N[i] -= m; 
    for i in I:                                             # N_i = T[(i,n-i,0,0)] <= C(n,i)C(v-n,n-i) N_n
        if i < n and N[i]: k = "U:%d,%d,0,0" % (i, n-i); mult[k] = mult.get(k, F(0))+N[i]; N[n] += N[i]*comb(n, i)*comb(v-n, n-i)
    mult["E1"] = -N[n]
    json.dump(dict(n=n, v=v, K=K, mult={k: str(x) for k, x in mult.items()}), open(out, "w"))
if __name__ == "__main__":
    D = sys.argv[1]; os.makedirs(D, exist_ok=True)
    forge(4, 10, 3, D+"/nine_n4_v10_K210.json"); forge(5, 17, 4, D+"/nine_n5_v17_K6188.json")
