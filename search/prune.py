#!/usr/bin/env python3
"""Shrink a non-2-colourable hypergraph by deleting edges, with a SAT oracle.

Each edge e gets a selector s_e and the clauses (-s_e or e not all red), (-s_e or e not all blue).
Solving under the selectors of kept edges is UNSAT iff the kept edges are non-2-colourable;
the UNSAT core is a subset of edges that is already non-2-colourable, so it is kept and the
rest is dropped at once.  Then every core edge is tried for deletion, in a random order per seed.
Before that, pairs of vertices that never share an edge are merged (Agarwal's reduction):
colourings of the merged hypergraph are colourings of the original, and edges that become equal
collapse into one.
Usage: python3 search/prune.py edges.txt --seeds 4 --out out/prune
"""
import argparse, os, random, sys, time
from pysat.solvers import Cadical153
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import hg

def merge_pairs(E):
    E = [frozenset(e) for e in E]
    while True:
        V = sorted(set().union(*E)); together = {(u, v) for e in E for u in e for v in e if u < v}
        free = [(u, v) for i, u in enumerate(V) for v in V[i + 1:] if (u, v) not in together]
        if not free: return E
        u, v = free[0]
        E = list({frozenset(v if x == u else x for x in e) for e in E})   # u becomes v

def prune(E, seed, budget):
    V = sorted(set().union(*E)); idx = {x: i + 1 for i, x in enumerate(V)}; nv = len(V)
    s = Cadical153(); sel = {}
    for j, e in enumerate(E):
        a = nv + 1 + j; sel[a] = e
        s.add_clause([-a] + [-idx[x] for x in e]); s.add_clause([-a] + [idx[x] for x in e])
    s.add_clause([1])                                       # first vertex red: colour symmetry
    keep = set(sel)
    assert not s.solve(assumptions=sorted(keep)), "input is 2-colourable"
    keep = set(s.get_core()) & keep
    order = sorted(keep); random.Random(seed).shuffle(order); t0 = time.time()
    for a in order:
        if time.time() - t0 > budget: break
        if a not in keep: continue
        if not s.solve(assumptions=sorted(keep - {a})):
            keep = set(s.get_core()) & (keep - {a})
    return [sel[a] for a in keep]

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("edges"); ap.add_argument("--seeds", type=int, default=1)
    ap.add_argument("--time", type=float, default=3600, help="seconds per seed")
    ap.add_argument("--out", default="out/prune")
    a = ap.parse_args()
    E0 = hg.read_edges(a.edges); n = len(next(iter(E0)))
    E = merge_pairs(E0)
    print(f"{a.edges}: {len(E0)} edges, {len(set().union(*E0))} vertices; after merging free pairs: "
          f"{len(E)} edges, {len(set().union(*E))} vertices", flush=True)
    best = E
    for sd in range(a.seeds):
        P = prune(E, sd, a.time)
        print(f"seed {sd}: {len(P)} edges", flush=True)
        if len(P) < len(best): best = P
    if len(best) < len(E0):
        os.makedirs(a.out, exist_ok=True)
        path = os.path.join(a.out, f"prune_n{n}_E{len(best)}.txt"); hg.write_edges(hg.relabel(best), path)
        print("smaller hypergraph ->", path, "(certify before believing it)")
