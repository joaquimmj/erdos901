#!/usr/bin/env python3
"""Weighted products with OVERLAPPING components, checked explicitly.

A design: components = lists of edges on a common vertex labelling (they may share vertices),
skeleton = list of component index sets.  Candidate edges: for each skeleton set and each tuple of
component edges, the union U; |U| < n -> dropped (counted), |U| = n -> candidate, |U| > n -> all
n-subsets of U are candidates (a subset of a monochromatic set is monochromatic, any of them will do).
Then SAT (Cadical) + core pruning keeps a non-2-colourable subfamily; the result is re-checked.
"""
import random
from itertools import combinations, product
from merge_repad import core_prune, non2col

FANO = [(0, 1, 3), (1, 2, 4), (2, 3, 5), (3, 4, 6), (4, 5, 0), (5, 6, 1), (6, 0, 2)]

def place(edges, vmap):
    return [frozenset(vmap[x] for x in e) for e in edges]

def candidates(n, comps, skel, maxslack=1):
    cand, short = set(), 0
    for S in skel:
        for t in product(*(comps[i] for i in S)):
            U = frozenset().union(*t)
            if len(U) < n: short += 1
            elif len(U) == n: cand.add(U)
            elif len(U) - n <= maxslack: cand.update(map(frozenset, combinations(sorted(U), n)))
            else: cand.add(frozenset(sorted(U)[:n]))
    return sorted(cand, key=sorted), short

def run(name, n, comps, skel, seeds=3, budget=120, maxslack=1, out=None):
    C, short = candidates(n, comps, skel, maxslack)
    ok = non2col(C)
    print(f"[{name}] vertices {len(set().union(*C))}, candidates {len(C)}, short tuples dropped {short}, "
          f"non-2-colourable {ok}", flush=True)
    if not ok: return None
    best = None
    for sd in range(seeds):
        P = core_prune(C, sd, budget)
        if best is None or len(P) < len(best): best = P
    assert non2col(best) and all(len(e) == n for e in best)
    print(f"[{name}] pruned to {len(best)} edges", flush=True)
    if out:
        with open(out, "w") as f:
            for e in sorted(best, key=sorted): f.write(" ".join(map(str, sorted(e))) + "\n")
    return best
