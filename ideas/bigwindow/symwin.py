#!/usr/bin/env python3
"""Exact window replacement LP, reduced by symmetry (large windows).

Same problem as ideas/lns_window/window.py: H explicit n-uniform non-2-colourable, window W,
D = edges of H inside W, rest = H - D.  New edges are n-subsets of W; every pattern on W that
extends to a proper colouring of rest needs a monochromatic new edge.  The LP relaxation
    min sum x_c   s.t.  sum_{c mono in p} x_c >= 1  (p extendable),  0 <= x <= 1
is invariant under G = Aut(rest) restricted to W (plus colour swap), so it has an optimal
G-invariant solution: one variable per candidate orbit, one row per pattern orbit.
That LP has the same optimum as the full one; ceil(LP) >= |D| proves no replacement is smaller.
Extendability is decided by SAT once per pattern orbit.

Usage: symwin.py --file H.txt --window 17,18,... [--time 800]
"""
import argparse, json, sys, time
from itertools import combinations
import numpy as np
import igraph, numba
from scipy.optimize import linprog
from scipy.sparse import csr_matrix

sys.path.insert(0, "/home/user/erdos901")
from hg import read_edges


def window_group(rest, W, v):
    """generators of Aut(rest) fixing W setwise, as permutations of positions 0..w-1"""
    g = igraph.Graph(v + len(rest))
    g.add_edges([(x, v + j) for j, e in enumerate(rest) for x in e])
    Ws = set(W)
    col = [0 if x in Ws else 1 for x in range(v)] + [2] * len(rest)
    pos = {x: i for i, x in enumerate(W)}
    gens = []
    for p in g.automorphism_group(color=col):
        q = [pos[p[x]] for x in W]
        if q != list(range(len(W))): gens.append(q)
    return gens


def permute_bits(x, perm):
    y = np.zeros_like(x)
    for i, j in enumerate(perm):
        y |= ((x >> i) & 1) << j
    return y


def orbits(items, gens, normalize=None):
    """orbit label of each item (sorted int64 array) under gens (union-find, low memory)"""
    N = len(items); par = np.arange(N)
    for g in gens:
        for lo in range(0, N, 1 << 21):
            img = permute_bits(items[lo:lo + (1 << 21)], g)
            if normalize is not None: img = normalize(img)
            idx = np.searchsorted(items, img)
            assert (items[idx] == img).all()
            _union(par, np.arange(lo, lo + len(idx)), idx)
    root = _roots(par)
    _, lab = np.unique(root, return_inverse=True)
    return lab, int(lab.max()) + 1


@numba.njit(cache=True)
def _find(par, x):
    while par[x] != x:
        par[x] = par[par[x]]; x = par[x]
    return x


@numba.njit(cache=True)
def _union(par, a, b):
    for k in range(len(a)):
        ra, rb = _find(par, a[k]), _find(par, b[k])
        if ra != rb: par[max(ra, rb)] = min(ra, rb)


@numba.njit(cache=True)
def _pattern_union(par, perm, full):
    for x in range(len(par)):
        p = 2 * x; q = 0
        for i in range(len(perm)):
            q |= ((p >> i) & 1) << perm[i]
        if q & 1: q ^= full
        ra, rb = _find(par, x), _find(par, q >> 1)
        if ra != rb: par[max(ra, rb)] = min(ra, rb)


def pattern_orbit_reps(w, gens):
    """smallest member of each orbit of patterns (bit 0 = 0, colour swap) under gens"""
    par = np.arange(1 << (w - 1), dtype=np.int64 if w > 31 else np.int32)
    for g in gens: _pattern_union(par, np.array(g, dtype=np.int64), (1 << w) - 1)
    root = _roots(par)
    return 2 * np.nonzero(root == np.arange(len(par), dtype=par.dtype))[0].astype(np.int64)


@numba.njit(cache=True)
def _roots(par):
    out = np.empty_like(par)
    for x in range(len(par)): out[x] = _find(par, x)
    return out


def run(H, W, n, tl=800, log=print, ext=None):
    t0 = time.time()
    v = max(map(max, H)) + 1
    W = sorted(W); w = len(W); Ws = set(W)
    D = [e for e in H if e <= Ws]; rest = [e for e in H if not e <= Ws]
    gens = window_group(rest, W, v)
    cands = np.array(sorted(sum(1 << i for i in c) for c in combinations(range(w), n)), dtype=np.int64)
    clab, ck = orbits(cands, gens)
    pats = pattern_orbit_reps(w, gens); pk = len(pats)
    log(f"  w={w} |D|={len(D)} gens={len(gens)} cand orbits {ck}/{len(cands)} pattern orbits {pk}/{1 << (w - 1)} ({time.time()-t0:.1f}s)")
    if ext is None:
        from pysat.solvers import Cadical153
        s = Cadical153()
        for e in rest:
            s.add_clause([x + 1 for x in e]); s.add_clause([-(x + 1) for x in e])
        ext = lambda p: s.solve(assumptions=[(W[b] + 1) if p >> b & 1 else -(W[b] + 1) for b in range(w)])
    reps = [int(p) for p in pats if ext(int(p))]
    nb = np.array([bin(p).count("1") for p in reps])
    out = {"w": w, "D": len(D), "gens": len(gens), "cand_orbits": int(ck), "pattern_orbits": int(pk),
           "ext_orbits": len(reps)}
    log(f"  extendable pattern orbits {len(reps)} ({time.time()-t0:.1f}s)")
    if not reps: out.update(status="rest_suffices"); return out
    if (np.maximum(nb, w - nb) < n).any(): out.update(status="impossible"); return out
    osize = np.bincount(clab, minlength=ck).astype(float)
    rows = []
    for p in reps:
        m = cands & p
        mono = (m == 0) | (m == cands)
        rows.append(np.bincount(clab[mono], minlength=ck))
    A = csr_matrix(np.array(rows, dtype=float))
    r = linprog(osize, A_ub=-A, b_ub=-np.ones(len(reps)), bounds=(0, 1), method="highs",
                options={"time_limit": max(5, tl - (time.time() - t0))})
    out["lp"] = r.fun if r.status == 0 else None
    out["status"] = ("lp_proves_no_gain" if np.ceil(r.fun - 1e-6) >= len(D) else "lp_below_D") if r.status == 0 else "lp_fail"
    out["seconds"] = round(time.time() - t0, 1)
    if r.status == 0:
        y = r.x
        out["support_orbits"] = [(int(o), int(osize[o]), round(float(y[o]), 4)) for o in np.nonzero(y > 1e-7)[0]][:40]
    log("  " + json.dumps(out))
    return out


def sat_check(H):
    """non-2-colourability by two SAT solvers"""
    from pysat.solvers import Cadical153, Glucose4
    cl = [[x + 1 for x in e] for e in H] + [[-(x + 1) for x in e] for e in H]
    return all(not S(bootstrap_with=cl).solve() for S in (Cadical153, Glucose4))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--file", required=True)
    ap.add_argument("--window", required=True)
    ap.add_argument("--time", type=float, default=800)
    ap.add_argument("--blocks", help="product blocks (ranges, as in blockwin.py): exact product oracle instead of SAT")
    a = ap.parse_args()
    H = read_edges(a.file); W = sorted(int(x) for x in a.window.split(","))
    ext = None
    if a.blocks:
        from blockwin import parse_blocks
        from prodext import make_oracle
        ext = make_oracle(H, parse_blocks(a.blocks), W)
    run(H, W, len(H[0]), a.time, ext=ext)
