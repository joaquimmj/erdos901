#!/usr/bin/env python3
"""Independent recomputation of the n=16 weighted product (does not use verify/check_wprod.py).
Backtracking instead of enumeration for the skeleton; component values m(1), m(3), m(5) = 1, 7, 51."""
import os, re, ast
R = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
l = open(os.path.join(R, "ideas/manycomp/found_n16.txt")).read().strip().split("\n")[-1]
g = re.search(r"best (\d+) .*?weights (\(.*?\)) sets (\[.*\])", l)
u = ast.literal_eval(g[2]); S = [frozenset(s) for s in ast.literal_eval(g[3])]
m = {1: 1, 3: 7, 5: 51}; cost = 0
for s in S:
    t = 1
    for i in s: t *= m[u[i]]
    cost += t
def col(i, c):
    """True if the partial colouring c of 0..i-1 extends to a proper one"""
    for s in S:
        if max(s) == i - 1 and len({c[j] for j in s}) == 1: return False
    return i == len(u) or any(col(i + 1, c + [x]) for x in ((0,) if i == 0 else (0, 1)))
print("weights", u, "sets", len(S), "distinct", len(set(S)), "min weight", min(sum(u[i] for i in s) for s in S),
      "cost", cost, "claimed", g[1], "2-colourable:", col(0, []))
