#!/usr/bin/env python3
"""For every vertex pair: is (merged full edges + every re-pad of every shrunk edge) non-2-colourable?
If not, no choice of re-pads can work for that merge.  Prints pairs that survive with edge counts."""
import sys
from itertools import combinations
from merge_repad import read, merge, non2col

E = read(sys.argv[1]); V = sorted(set().union(*E)); ok = 0
for u, v in combinations(V, 2):
    n, full, short = merge(E, [(u, v)])
    Vm = [x for x in V if x != v]
    pads = {b | {w} for b in short for w in Vm if w not in b} - set(full)
    if non2col(full + sorted(pads, key=sorted)):
        ok += 1; print(f"pair {u}:{v} survives: full {len(full)} shrunk {len(short)} (original {len(E)})", flush=True)
print(f"{sys.argv[1]}: {ok} of {len(V)*(len(V)-1)//2} pairs survive")
