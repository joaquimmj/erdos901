#!/usr/bin/env python3
"""Exact repair search around a non-2-colourable hypergraph (Agarwal's radius, generalised).

Radius k: delete k+1 edges of H and add k new n-sets on the same vertices; is the result
(|H| - 1 edges) still non-2-colourable?  Deleted sets are taken up to the automorphism group of H.
For each deleted set: P = proper colourings of what is left (vertex 0 red, by brute force);
then an exact cover search: pick the colouring of P with the fewest n-sets monochromatic in it,
branch on those n-sets, depth k.  Colourings are bits of Python integers.
Usage: repair.py constructions/aht51.txt --group groups/aht51_aut.json --radius 2
"""
import argparse, json, os, sys, time
from itertools import combinations
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import hg

ap = argparse.ArgumentParser()
ap.add_argument("edges"); ap.add_argument("--group", required=True)
ap.add_argument("--radius", type=int, default=1, help="number of n-sets added")
ap.add_argument("--delete", type=int, help="number of edges deleted (default radius + 1); also for 2-colourable states")
ap.add_argument("--part", default="0/1", help="i/N: only orbits j with j mod N = i (to split over machines)")
a = ap.parse_args(); part, parts = map(int, a.part.split("/"))
E = sorted(tuple(sorted(e)) for e in hg.read_edges(a.edges)); n = len(E[0]); m = len(E)
v = 1 + max(map(max, E)); idx = {e: i for i, e in enumerate(E)}
gens = json.load(open(a.group))["generators"]
eperm = [[idx[tuple(sorted(p[x] for x in e))] for e in E] for p in gens]
k = a.radius; d = a.delete if a.delete is not None else k + 1
seen, reps = set(), []                         # orbits of (k+1)-sets of edges, by closure
for D in combinations(range(m), d):
    if D in seen: continue
    reps.append(D); stack = [D]; seen.add(D)
    while stack:
        X = stack.pop()
        for q in eperm:
            Y = tuple(sorted(q[i] for i in X))
            if Y not in seen: seen.add(Y); stack.append(Y)
print(f"{a.edges}: n={n}, {m} edges, {v} vertices; radius {k}: {len(reps)} orbits of {d} deleted edges", flush=True)

col = np.arange(1 << (v - 1), dtype=np.int64) << 1        # vertex 0 red (bit 0 = 0 means red? no: 0 = red)
mask = lambda s: sum(1 << x for x in s)
cand = [s for s in combinations(range(v), n)]
cm = np.array([mask(s) for s in cand], dtype=np.int64); full = (1 << v) - 1

def mono_bits(colours, masks):
    """for each n-set, the colourings in which it is monochromatic (as int bitsets),
    and for each colouring the n-sets monochromatic in it"""
    out, B = [], np.zeros((len(masks), len(colours)), bool)
    for i, x in enumerate(masks):
        B[i] = ((colours & x) == 0) | ((colours & x) == x)
        out.append(int.from_bytes(np.packbits(B[i], bitorder="little").tobytes(), "little"))
    return out, [np.flatnonzero(B[:, c]).tolist() for c in range(len(colours))]

def cover(P, sets, depth, opts):
    """can `depth` n-sets (bit masks over P) cover every colouring of P?  returns the choice or None"""
    if P == 0: return []
    if depth == 0: return None
    best = None
    for c in iter_bits(P, 200):                # most constrained colouring among a sample
        if best is None or len(opts[c]) < len(best): best = opts[c]
        if len(best) <= 1: break
    if depth == 1:
        return next(([i] for i in best if sets[i] & P == P), None)
    for i in best:
        r = cover(P & ~sets[i], sets, depth - 1, opts)
        if r is not None: return [i] + r
    return None

def iter_bits(x, limit):
    c = 0
    while x and c < limit:
        low = x & -x; yield low.bit_length() - 1; x ^= low; c += 1

t0 = time.time(); found = 0
for j, D in enumerate(reps):
    if j % parts != part: continue
    keep = [E[i] for i in range(m) if i not in D]
    bad = np.zeros(len(col), bool)
    for e in keep:
        x = mask(e); bad |= ((col & x) == 0) | ((col & x) == x)
    colours = col[~bad]                                # proper colourings of the kept edges
    sets, opts = mono_bits(colours, cm)
    P = (1 << len(colours)) - 1
    r = cover(P, sets, k, opts)
    if r is not None:
        found += 1; new = [cand[i] for i in r]
        H = [frozenset(e) for e in keep] + [frozenset(s) for s in new]
        assert hg.proper_coloring(H) is None
        print(f"REPAIR FOUND: delete {[E[i] for i in D]}, add {new} -> {len(H)} edges", flush=True)
    if j % 20 == 0 or r is not None:
        print(f"[{time.time()-t0:.0f}s] orbit {j+1}/{len(reps)}: {len(colours)} proper colourings, "
              f"{'repaired' if r is not None else 'no repair'}", flush=True)
print(f"done: {len(reps)} orbits, {found} repairs", flush=True)
