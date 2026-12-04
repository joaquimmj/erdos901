#!/usr/bin/env python3
"""Component identification in recorded skeletons.

Two components i,j of equal weight that never share a skeleton set can be put on the SAME vertices
(same edges): no edge shrinks, every 2-colouring of the image lifts, and sets S, S' with S-i = S'-j
give identical edges (saving prod m over S-i).  If they share edges only partially, the saving is
(#common edges) * prod m(S-i), never more.  This script lists, for every recorded skeleton, the pairs
that never co-occur and the saving full identification would give."""
import re, ast, sys
from itertools import combinations
m = {1: 1, 2: 3, 3: 7, 4: 23, 5: 51, 6: 147, 7: 421, 8: 1163, 9: 2401, 10: 7803, 11: 21568,
     12: 55223, 13: 158061, 14: 426775, 15: 857157, 16: 3076791, 17: 8614403}
seen = set()
for path in sys.argv[1:]:
    for line in open(path):
        g = re.search(r"n=(\d+) best (\d+) .*?weights (\(.*?\)) sets (\[.*\])", line)
        if not g or (g[1], g[2], g[3]) in seen: continue
        seen.add((g[1], g[2], g[3]))
        n, c, u, sets = int(g[1]), int(g[2]), ast.literal_eval(g[3]), [frozenset(s) for s in ast.literal_eval(g[4])]
        free = [(i, j) for i, j in combinations(range(len(u)), 2)
                if u[i] == u[j] and not any(i in s and j in s for s in sets)]
        best = 0
        for i, j in free:
            sav = 0
            for S in sets:
                if i in S and (S - {i}) | {j} in sets:
                    t = 1
                    for k in S - {i}: t *= m[u[k]]
                    sav += t
            best = max(best, sav)
        print(f"n={n} cost {c} comps {len(u)} sets {len(sets)}: never-co-occurring equal-weight pairs {len(free)}, "
              f"max saving by identification {best}")
