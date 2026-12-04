#!/usr/bin/env python3
"""Identify vertices of an explicit non-2-colourable n-uniform hypergraph, re-pad the edges that shrink.

Merging u,v (v -> u) maps every proper 2-colouring of the image back to a proper colouring of H with
chi(u)=chi(v), so the image is non-2-colourable; edges that become equal collapse.  Edges containing
both u and v shrink to n-1 vertices B; each B is offered all re-pads B+w and a SAT core minimisation
(Cadical, selectors) keeps a non-2-colourable subfamily.  Everything kept is re-checked from scratch.
Usage: merge_repad.py edges.txt u:v[,u:v...] [--seeds 2] [--time 300] [--out f]
"""
import argparse, random, time
from pysat.solvers import Cadical153

def read(p): return [frozenset(map(int, l.split())) for l in open(p) if l.strip() and not l.startswith("#")]

def non2col(E):
    V = sorted(set().union(*E)); ix = {x: i + 1 for i, x in enumerate(V)}
    with Cadical153() as s:
        for e in E: s.add_clause([ix[x] for x in e]); s.add_clause([-ix[x] for x in e])
        return not s.solve()

def core_prune(E, seed, budget, first=()):
    """E: list of edges; returns a non-2-colourable sublist (inclusion-minimal if budget allows).
    Edges in `first` are tried for deletion before the others."""
    V = sorted(set().union(*E)); ix = {x: i + 1 for i, x in enumerate(V)}; nv = len(V)
    s = Cadical153(); sel = {}
    for j, e in enumerate(E):
        a = nv + 1 + j; sel[a] = e
        s.add_clause([-a] + [-ix[x] for x in e]); s.add_clause([-a] + [ix[x] for x in e])
    s.add_clause([1])
    keep = set(sel)
    if s.solve(assumptions=sorted(keep)): return None
    keep = set(s.get_core()) & keep
    rnd = random.Random(seed); first = set(first)
    order = sorted(keep); rnd.shuffle(order); order.sort(key=lambda a: sel[a] not in first)
    t0 = time.time()
    for a in order:
        if time.time() - t0 > budget: break
        if a in keep and not s.solve(assumptions=sorted(keep - {a})):
            keep = set(s.get_core()) & (keep - {a})
    return [sel[a] for a in sorted(keep)]

def merge(E, pairs):
    f = {}
    for u, v in pairs: f[v] = u
    def g(x):
        while x in f: x = f[x]
        return x
    n = len(E[0]); full, short = set(), set()
    for e in E:
        b = frozenset(map(g, e))
        (full if len(b) == n else short).add(b)
    return n, sorted(full, key=sorted), sorted(short, key=sorted)

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("edges"); ap.add_argument("pairs")
    ap.add_argument("--seeds", type=int, default=1); ap.add_argument("--time", type=float, default=300)
    ap.add_argument("--out")
    a = ap.parse_args()
    E = read(a.edges); pairs = [tuple(map(int, p.split(":"))) for p in a.pairs.split(",")]
    n, full, short = merge(E, pairs)
    V = sorted(set().union(*E) - {v for _, v in pairs})
    if any(len(b) < n - 1 for b in short): print("some edge lost >1 vertex; re-pads of size n only from n-1")
    short = [b for b in short if len(b) == n - 1]
    pads = sorted({b | {w} for b in short for w in V if w not in b} - set(full), key=sorted)
    print(f"{len(E)} edges -> {len(full)} full after merge, {len(short)} shrunk, {len(pads)} candidate re-pads", flush=True)
    print("merged full edges alone non-2-colourable:", non2col(full), flush=True)
    best = None
    for sd in range(a.seeds):
        P = core_prune(full + pads, sd, a.time, first=pads)
        if P is None: print("even with all re-pads: 2-colourable"); break
        npad = sum(e in set(pads) for e in P)
        print(f"seed {sd}: {len(P)} edges ({npad} re-pads)  original {len(E)}", flush=True)
        if best is None or len(P) < len(best): best = P
    if best:
        assert all(len(e) == n for e in best) and non2col(best)
        if a.out:
            with open(a.out, "w") as f:
                for e in best: f.write(" ".join(map(str, sorted(e))) + "\n")
