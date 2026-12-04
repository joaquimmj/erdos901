#!/usr/bin/env python3
"""Window LP for windows too large to enumerate 2^(w-1) patterns (w up to ~40).

Same LP as symwin.py, reduced by a smaller group: G = product of the groups G_b, where the
window is split into blocks b and G_b = automorphisms of rest = H - D that fix every vertex
outside b.  Any subgroup of the symmetry group gives an exact LP reduction (average an optimal
solution over G).  A pattern orbit is a tuple of per-block subset classes, a candidate orbit
is a tuple of per-block subset classes of total size n, and the number of candidates of
orbit K monochromatic in pattern P is  prod_b red_b[P_b, K_b] + prod_b blue_b[P_b, K_b].

Usage: blockwin.py --file H.txt --blocks 41-47,48-54,55-61,62,63 [--time 800]
"""
import argparse, json, sys, time
from itertools import product
import numpy as np
import igraph
from scipy.optimize import linprog
from scipy.sparse import csr_matrix

sys.path.insert(0, __import__("os").path.dirname(__import__("os").path.abspath(__file__)))
from symwin import orbits, read_edges


def block_classes(rest, v, b, fix=()):
    """subset classes of block b under Aut(rest) fixing V - b and the vertices in fix pointwise"""
    g = igraph.Graph(v + len(rest))
    g.add_edges([(x, v + j) for j, e in enumerate(rest) for x in e])
    bs = set(b)
    col = [0 if x in bs and x not in fix else x + 1 for x in range(v)] + [v + 1] * len(rest)
    pos = {x: i for i, x in enumerate(b)}
    gens = [[pos[p[x]] for x in b] for p in g.automorphism_group(color=col)]
    gens = [q for q in gens if q != list(range(len(b)))]
    masks = np.arange(1 << len(b), dtype=np.int64)
    cls, k = orbits(masks, gens)
    reps = np.full(k, -1);
    for m in masks[::-1]: reps[cls[m]] = m
    pop = np.array([bin(int(r)).count("1") for r in reps])
    size = np.bincount(cls, minlength=k)
    full = (1 << len(b)) - 1
    red = np.array([np.bincount(cls[(masks & ~r & full) == 0], minlength=k) for r in reps])
    blue = np.array([np.bincount(cls[(masks & r) == 0], minlength=k) for r in reps])
    comp = cls[reps ^ full]
    return dict(cls=cls, reps=reps, pop=pop, size=size, red=red, blue=blue, comp=comp, k=k, order_gens=len(gens))


def run(H, blocks, tl=800, log=print, ext=None, fix=()):
    t0 = time.time(); n = len(H[0])
    v = max(map(max, H)) + 1
    W = sorted(x for b in blocks for x in b); Ws = set(W); assert len(W) == len(Ws)
    D = [e for e in H if e <= Ws]; rest = [e for e in H if not e <= Ws]
    B = [block_classes(rest, v, b, set(fix)) for b in blocks]
    log(f"  w={len(W)} |D|={len(D)} classes per block {[c['k'] for c in B]} ({time.time()-t0:.1f}s)")
    # candidate orbits: class tuples of total size n
    K = [()]
    for i, c in enumerate(B):
        left = sum(len(b) for b in blocks[i + 1:])
        K = [t + (j,) for t in K for j in range(c["k"])
             if n - left <= sum(B[a]["pop"][t[a]] for a in range(i)) + c["pop"][j] <= n]
    K = np.array(K)
    osize = np.prod([B[b]["size"][K[:, b]] for b in range(len(B))], axis=0).astype(float)
    # pattern orbits (one of each complementary pair), extendable ones only
    wpos = {x: i for i, x in enumerate(W)}
    if ext is None:
        from pysat.solvers import Cadical153
        s = Cadical153()
        for e in rest:
            s.add_clause([x + 1 for x in e]); s.add_clause([-(x + 1) for x in e])
        ext = lambda p: s.solve(assumptions=[(W[b] + 1) if p >> b & 1 else -(W[b] + 1) for b in range(len(W))])
    P, npat = [], 0
    for t in product(*[range(c["k"]) for c in B]):
        if tuple(c["comp"][j] for c, j in zip(B, t)) < t: continue
        npat += 1
        if ext(sum(1 << wpos[x] for i, (b, j) in enumerate(zip(blocks, t)) for q, x in enumerate(b)
                   if B[i]["reps"][j] >> q & 1)): P.append(t)
    P = np.array(P)
    out = {"w": len(W), "D": len(D), "cand_orbits": len(K), "pattern_orbits": npat, "ext_orbits": len(P)}
    log(f"  cand orbits {len(K)} ({int(osize.sum())} cands) pattern orbits {npat} extendable {len(P)} ({time.time()-t0:.1f}s)")
    if len(P) == 0: out.update(status="rest_suffices"); return out
    ri, ci, vals = [], [], []
    for r, t in enumerate(P):
        red = np.prod([B[b]["red"][t[b]][K[:, b]] for b in range(len(B))], axis=0)
        blue = np.prod([B[b]["blue"][t[b]][K[:, b]] for b in range(len(B))], axis=0)
        a = red + blue; nz = np.nonzero(a)[0]
        if len(nz) == 0: out.update(status="impossible"); return out
        ri.append(np.full(len(nz), r)); ci.append(nz); vals.append(a[nz])
    A = csr_matrix((np.concatenate(vals).astype(float), (np.concatenate(ri), np.concatenate(ci))), shape=(len(P), len(K)))
    log(f"  LP {A.shape} nnz {A.nnz} ({time.time()-t0:.1f}s)")
    if fix:   # the LP value does not depend on the subgroup: go straight to the invariant ILP
        res = None; out["status"] = "lp_below_D"
    else:
        res = linprog(osize, A_ub=-A, b_ub=-np.ones(len(P)), bounds=(0, 1), method="highs",
                      options={"time_limit": max(5, tl - (time.time() - t0))})
        out["lp"] = res.fun if res.status == 0 else None
        out["status"] = ("lp_proves_no_gain" if np.ceil(res.fun - 1e-6) >= len(D) else "lp_below_D") if res.status == 0 else "lp_fail"
    out["seconds"] = round(time.time() - t0, 1)
    if res is not None and res.status == 0:
        sup = np.nonzero(res.x > 1e-7)[0]
        out["support"] = [(K[o].tolist(), int(osize[o]), round(float(res.x[o]), 4)) for o in sup][:40]
    if out["status"] == "lp_below_D":
        # best G-invariant replacement (whole orbits): an upper bound, exact only among invariant sets
        from scipy.optimize import milp, LinearConstraint, Bounds
        r = milp(osize, constraints=[LinearConstraint(A, lb=1, ub=np.inf)], integrality=np.ones(len(K)),
                 bounds=Bounds(0, 1), options={"time_limit": max(5, tl - (time.time() - t0)), "disp": False})
        if r.x is not None:
            sel = np.nonzero(r.x > .5)[0]
            out["sym_ilp"] = int(round(r.fun)); out["sym_ilp_optimal"] = r.status == 0
            out["sym_ilp_orbits"] = [(K[o].tolist(), int(osize[o])) for o in sel]
            if r.fun < len(D) - .5:
                out["status"] = "IMPROVED"; out["new"] = expand(B, blocks, K[sel])
        out["seconds"] = round(time.time() - t0, 1)
    log("  " + json.dumps({k: v for k, v in out.items() if k != "new"}))
    return out


def expand(B, blocks, Ks):
    """explicit edges of a union of candidate orbits"""
    mem = [[np.nonzero(c["cls"] == j)[0] for j in range(c["k"])] for c in B]
    edges = []
    for t in Ks:
        for parts in product(*[mem[b][j] for b, j in enumerate(t)]):
            edges.append(sorted(x for b, m in enumerate(parts) for q, x in enumerate(blocks[b]) if int(m) >> q & 1))
    return edges


def parse_blocks(s):
    out = []
    for part in s.split(","):
        a, _, b = part.partition("-")
        out.append(list(range(int(a), int(b or a) + 1)))
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--file", required=True)
    ap.add_argument("--blocks", required=True, help="comma-separated ranges, e.g. 17-23,24-30,31,32")
    ap.add_argument("--time", type=float, default=800)
    ap.add_argument("--fix", default="", help="vertices to fix (smaller group: more orbits, freer ILP)")
    ap.add_argument("--prod", help="product blocks of the whole H: exact oracle (prodext.py) instead of SAT")
    a = ap.parse_args()
    H = read_edges(a.file); blocks = parse_blocks(a.blocks); ext = None
    if a.prod:
        from prodext import make_oracle
        ext = make_oracle(H, parse_blocks(a.prod), sorted(x for b in blocks for x in b))
    rep = run(H, blocks, a.time, ext=ext, fix=[int(x) for x in a.fix.split(',') if x])
    if rep["status"] == "IMPROVED":
        from symwin import sat_check
        Ws = set(x for b in blocks for x in b)
        H2 = [e for e in H if not e <= Ws] + [frozenset(e) for e in rep["new"]]
        print("NEW", len(H2), "edges; non-2-colourable by SAT:", sat_check(H2))
