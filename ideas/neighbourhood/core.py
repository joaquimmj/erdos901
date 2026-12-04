#!/usr/bin/env python3
"""Core descent: shrink H to a core C, keeping |C| + tau(C) small, where tau(C) is the
minimum number of n-subsets of [V] killing every proper colouring of C (tau.py).
C plus an optimal cover is non-2-colourable with |C| + tau(C) edges, so any core with
|C| + tau(C) <= K is an example.  Greedy: at each step try the `--try` edges whose removal
creates the fewest new proper colourings, remove the one with the smallest LP tau.

Usage: core.py H.txt [--K 50] [--steps 20] [--try 8] [--extra 0] [--ilp 30]
"""
import argparse, os, sys, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
import hg
from tau import tau

ap = argparse.ArgumentParser()
ap.add_argument("file"); ap.add_argument("--K", type=int, default=50); ap.add_argument("--steps", type=int, default=20)
ap.add_argument("--try", dest="ntry", type=int, default=8); ap.add_argument("--extra", type=int, default=0)
ap.add_argument("--ilp", type=float, default=30)
a = ap.parse_args()
C = [tuple(sorted(e)) for e in hg.read_edges(a.file)]
V = 1 + max(map(max, C)) + a.extra
cols = np.arange(1 << (V - 1), dtype=np.int64) << 1
t0 = time.time()
for step in range(a.steps + 1):
    r = tau(C, V - 1 - max(map(max, C)), a.ilp)
    print(f"step {step}: |C|={len(C)} proper={r['proper']} LP={r['lp']:.2f} tau in [{r['lb']},{r['ub']}] "
          f"-> |C|+tau >= {len(C)+r['lb']} (<= {len(C)+r['ub'] if r['ub'] is not None else '?'}) [{time.time()-t0:.0f}s]", flush=True)
    if r['ub'] is not None and len(C) + r['ub'] <= a.K:
        G = [frozenset(e) for e in C] + [frozenset(s) for s in r['cover']]
        assert hg.proper_coloring(G) is None
        hg.write_edges(G, a.file + ".core_found.txt"); print(f"FOUND {len(G)} edges", flush=True); break
    if step == a.steps: break
    t = np.zeros(len(cols), np.int32); ms = []
    for e in C:
        x = sum(1 << i for i in e); m = ((cols & x) == 0) | ((cols & x) == x); t += m; ms.append(m)
    new = [int((m & (t == 1)).sum()) for m in ms]              # colourings freed by removing e
    best = None
    for i in np.argsort(new, kind="stable")[:a.ntry]:
        D = C[:i] + C[i + 1:]
        lp = tau(D, V - 1 - max(map(max, D)), 0.01)['lp']
        if best is None or lp < best[0]: best = (lp, i)
    C = C[:best[1]] + C[best[1] + 1:]
