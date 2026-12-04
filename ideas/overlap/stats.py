"""Per vertex pair (u,v): shrink = #edges containing both, coll = #edge pairs that become equal when v -> u."""
import sys
from itertools import combinations
E = [frozenset(map(int, l.split())) for l in open(sys.argv[1]) if l.strip()]
V = sorted(set().union(*E)); rows = []
for u, v in combinations(V, 2):
    s = sum(1 for e in E if u in e and v in e)
    a = {e - {v} for e in E if v in e and u not in e}; b = {e - {u} for e in E if u in e and v not in e}
    rows.append((len(a & b), s, u, v))
rows.sort(key=lambda r: (-(r[0] - r[1]), r))
print(len(E), "edges", len(V), "vertices; best pairs (coll, shrink, u, v):")
for r in rows[:8]: print(r)
print("pairs with coll>0:", sum(r[0] > 0 for r in rows), " max coll:", max(r[0] for r in rows),
      " pairs with shrink=0:", sum(r[1] == 0 for r in rows))
