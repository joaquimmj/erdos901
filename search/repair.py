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
a = ap.parse_args()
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
    """for each n-set, the colourings (indices into colours) in which it is monochromatic, as ints"""
    out = []
    for x in masks:
        b = ((colours & x) == 0) | ((colours & x) == x)
        out.append(int.from_bytes(np.packbits(b, bitorder="little").tobytes(), "little"))
    return out

def cover(P, sets, depth):
    """can `depth` n-sets (bit masks over P) cover every colouring of P?  returns the choice or None"""
    if P == 0: return []
    if depth == 0: return None
    best = None
    for c in iter_bits(P, 40):                 # most constrained colouring among a sample
        opts = [i for i, b in enumerate(sets) if b >> c & 1]
        if best is None or len(opts) < len(best): best = opts
        if len(best) <= 1: break
    for i in best:
        r = cover(P & ~sets[i], sets, depth - 1)
        if r is not None: return [i] + r
    return None

def iter_bits(x, limit):
    c = 0
    while x and c < limit:
        low = x & -x; yield low.bit_length() - 1; x ^= low; c += 1

t0 = time.time(); found = 0
for j, D in enumerate(reps):
    keep = [E[i] for i in range(m) if i not in D]
    bad = np.zeros(len(col), bool)
    for e in keep:
        x = mask(e); bad |= ((col & x) == 0) | ((col & x) == x)
    colours = col[~bad]                                # proper colourings of the kept edges
    sets = mono_bits(colours, cm)
    P = (1 << len(colours)) - 1
    r = cover(P, sets, k)
    if r is not None:
        found += 1; new = [cand[i] for i in r]
        H = [frozenset(e) for e in keep] + [frozenset(s) for s in new]
        assert hg.proper_coloring(H) is None
        print(f"REPAIR FOUND: delete {[E[i] for i in D]}, add {new} -> {len(H)} edges", flush=True)
    if j % 20 == 0 or r is not None:
        print(f"[{time.time()-t0:.0f}s] orbit {j+1}/{len(reps)}: {len(colours)} proper colourings, "
              f"{'repaired' if r is not None else 'no repair'}", flush=True)
print(f"done: {len(reps)} orbits, {found} repairs", flush=True)
