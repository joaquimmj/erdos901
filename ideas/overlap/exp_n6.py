#!/usr/bin/env python3
"""n=6: three Fano copies with overlapping vertex sets, skeleton = triangle + the triple."""
import random, sys
from odesign import FANO, place, run

skel = [(0, 1), (0, 2), (1, 2), (0, 1, 2)]
def three(maps): return [place(FANO, m) for m in maps]
D = [list(range(0, 7)), list(range(7, 14)), list(range(14, 21))]
run("disjoint", 6, three(D), skel[:3], seeds=1)
run("disjoint+triple", 6, three(D), skel, seeds=1)
X = [[0] + list(range(1, 7)), [0] + list(range(7, 13)), [0] + list(range(13, 19))]
run("all share vertex 0", 6, three(X), skel, out="n6_share1.txt")
run("F1,F2 share vertex 0", 6, three([X[0], X[1], list(range(13, 20))]), skel)
# random overlaps: each copy is an injective map of the 7 Fano points into v vertices
rnd = random.Random(int(sys.argv[1]) if len(sys.argv) > 1 else 0); best = 147
for trial in range(int(sys.argv[2]) if len(sys.argv) > 2 else 30):
    v = rnd.randint(14, 20)
    maps = [rnd.sample(range(v), 7) for _ in range(3)]
    P = run(f"random v={v} #{trial}", 6, three(maps), skel, seeds=1, budget=30)
    if P and len(P) < best: best = len(P); print("IMPROVED", len(P), maps)
