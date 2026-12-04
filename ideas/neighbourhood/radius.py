#!/usr/bin/env python3
"""Covering-LP repair test around a non-2-colourable H, by deletion orbits.

For every set D of k edges of H (up to Aut(H)), C = H \\ D: any G = C + A non-2-colourable
on V(H) (+ `--extra`) needs |A| >= tau(C) >= ceil(LP).  If |C| + ceil(LP) > K, no G with
<= K edges contains C.  Orbits the LP does not close go to the ILP (tau.py), exact.
Over all k-sets this decides: is there a non-2-colourable G with <= K edges and |H \\ G| = k
(new edges on V)?  If |H \\ G| = j <= k, G contains H \\ D for every k-set D containing H \\ G,
so the k-test also covers every j <= k.

Orbits of k-sets: canonical form = lexicographic minimum of the sorted images under the whole
group (enumerated as edge permutations), built by augmentation from the (k-1)-orbits.

Usage: radius.py H.txt --group G.json --k 6 [--K 50] [--extra 0] [--part i/N]
"""
import argparse, json, os, sys, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
import hg
from tau import tau

ap = argparse.ArgumentParser()
ap.add_argument("file"); ap.add_argument("--group", required=True); ap.add_argument("--k", type=int, required=True)
ap.add_argument("--K", type=int, default=50); ap.add_argument("--extra", type=int, default=0)
ap.add_argument("--part", default="0/1"); ap.add_argument("--ilp", type=float, default=120)
a = ap.parse_args(); part, parts = map(int, a.part.split("/"))
E = sorted(tuple(sorted(e)) for e in hg.read_edges(a.file)); m = len(E); idx = {e: i for i, e in enumerate(E)}
gens = [np.array([idx[tuple(sorted(p[x] for x in e))] for e in E]) for p in json.load(open(a.group))["generators"]]
seen = {tuple(range(m))}; frontier = [np.arange(m)]
while frontier:                                       # whole group as permutations of the edges
    nxt = []
    for g in frontier:
        for q in gens:
            h = q[g]; t = tuple(h)
            if t not in seen: seen.add(t); nxt.append(h)
    frontier = nxt
G = np.array(sorted(seen)); del seen
t0 = time.time(); print(f"|Aut| = {len(G)} [{time.time()-t0:.0f}s]", flush=True)


def canon(S):
    im = np.sort(G[:, list(S)], axis=1)
    return tuple(im[np.lexsort(im.T[::-1])[0]])


reps = {()}
for j in range(1, a.k + 1):
    reps = {canon(R + (e,)) for R in reps for e in range(m) if e not in R}
    print(f"orbits of {j}-sets of edges: {len(reps)} [{time.time()-t0:.0f}s]", flush=True)
reps = sorted(reps); worst = None; bad = 0
for j, D in enumerate(reps):
    if j % parts != part: continue
    C = [E[i] for i in range(m) if i not in D]
    r = tau(C, 1 + max(map(max, E)) + a.extra - 1 - max(map(max, C)), a.ilp)
    if worst is None or r['lp'] < worst[0]: worst = (r['lp'], D)
    if len(C) + r['lb'] <= a.K:
        bad += 1
        msg = "FOUND" if r['ub'] is not None and len(C) + r['ub'] <= a.K else "OPEN"
        if msg == "FOUND":
            Gh = [frozenset(e) for e in C] + [frozenset(s) for s in r['cover']]
            assert hg.proper_coloring(Gh) is None
            hg.write_edges(Gh, f"{a.file}.radius_found_k{a.k}_{j}.txt")
        print(f"{msg}: orbit {j} D={D} LP={r['lp']:.3f} tau in [{r['lb']},{r['ub']}]", flush=True)
    if j % 50 == 0:
        print(f"[{time.time()-t0:.0f}s] orbit {j+1}/{len(reps)}: LP={r['lp']:.3f} proper={r['proper']}", flush=True)
print(f"RESULT {a.file} k={a.k} K={a.K} extra={a.extra} part {a.part}: {len(reps)} orbits, min LP {worst[0]:.3f} "
      f"at D={worst[1]}, {bad} not closed by the covering bound", flush=True)
