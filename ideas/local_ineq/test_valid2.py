#!/usr/bin/env python3
"""val(T_H) for the families of blocks2 on real non-2-colourable hypergraphs (must be >= 1), root (a vertex of max or min degree)
at absolute position r; plus the exact/sampled sum_i P[indicator] with the 3rd-vertex indicator.  Usage: test_valid2.py name r max|min [samples]"""
import sys, itertools, random
import numpy as np
sys.path.insert(0, "../..")
import hg
from local2 import RLP, Place
from blocks2 import family
from test_place import tcounts
from test_valid import inner_min

def load(name):
    if name == "fano": H = hg.fano()
    elif name == "k53": H = list(itertools.combinations(range(5), 3))
    else: H = hg.read_edges({"st": "../../constructions/seymour_toft.txt", "aht": "../../constructions/aht51.txt"}[name])
    return [frozenset(e) for e in H]

def brute(H, x, r, n, samples, three):
    V = sorted(set().union(*H)); others = [u for u in V if u != x]; W = len(others); tot = 0.; cnt = 0; bad = 0
    perms = itertools.permutations(others) if W <= 8 else (random.Random(2).sample(others, W) for _ in range(samples))
    for o in perms:
        order = list(o[:r]) + [x] + list(o[r:]); pos = {u: p for p, u in enumerate(order)}; P = [sorted(pos[u] for u in e) for e in H]
        last = [p[-1] for p in P]; s = 0
        for i in range(len(order)):
            if i not in last: continue
            ok = False
            for p in P:
                if p[0] != i: continue
                q = p[1]; m = sum(1 for pf in P if pf[-1] == q and i not in pf)
                if m < 1: continue
                if three:
                    rr = p[2]; l3 = sum(1 for pf in P if pf[-1] == rr and i not in pf and q not in pf)
                    if l3 < 1: continue
                ok = True; break
            s += ok
        tot += s; cnt += 1; bad += (s == 0)
    return tot / cnt, bad, cnt

if __name__ == "__main__":
    name, r, which = sys.argv[1], int(sys.argv[2]), sys.argv[3]; ns = int(sys.argv[4]) if len(sys.argv) > 4 else 3000
    H = load(name); V = sorted(set().union(*H)); n = len(H[0]); v = len(V); K = len(H); deg = {u: sum(u in e for e in H) for u in V}
    x0 = (max if which == "max" else min)(V, key=lambda u: deg[u]); mp = {x0: v - 1}; k = 0
    for u in V:
        if u != x0: mp[u] = k; k += 1
    H = [frozenset(mp[u] for u in e) for e in H]; x = v - 1; d = deg[x0]; d0 = min(deg.values()); Dm = max(deg.values())
    M = RLP(n, v, K, d, 0, True, d0=d0, rootmax=Dm); T = tcounts(M, H, x); t1 = np.r_[1., T]; P = Place(M, "first"); rho = r - 0.5
    print(name, "v", v, "K", K, "root deg", d, "degrees", d0, "..", Dm, "root at", r, "rows min %.1e" % (M.R[:, 0] + M.R[:, 1:] @ T).min())
    for three in (False, True):
        S, bad, cnt = brute(H, x, r, n, ns, three); print("  brute (%s, %d orders): sum_i P[ind] = %.4f, orders without indicator: %d" % ("m,p" if three else "m", cnt, S, bad))
    for pv, gv in (("ab", ""), ("ab", "m"), ("ab", "mp"), ("abd", "m")):
        fam = family(P, M, rho, pvars=pv, gvars=gv, D=Dm, d0=d0)
        val = 0.; sts = set()
        for A, lo, C in fam: z, st = inner_min(A, lo, C @ t1); val += z; sts.add(st)
        print("  family p=%s g=%s : val(T_H) = %.4f %s" % (pv, gv or "-", val, sts), flush=True)
