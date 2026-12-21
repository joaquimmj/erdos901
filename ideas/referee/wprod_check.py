#!/usr/bin/env python3
"""Independent check of Table 1 of paper/main.tex and of a few small claims (no import from the repository).
The table rows are read from the TeX source; the skeletons from results/wprod/merged.txt.  Non-2-colourability of a
skeleton is decided by backtracking with propagation on the components (verify/check_wprod.py enumerates 2^p)."""
import re, os, sys, ast
from itertools import combinations, product
from math import prod, comb
H = os.path.dirname(os.path.abspath(__file__))+"/../../"
def colourable(p, sets):
    """a proper 2-colouring of {0..p-1} or None"""
    sets = [tuple(s) for s in sets]; col = [None]*p; inc = [[s for s in sets if i in s] for i in range(p)]
    def assign(i, c, trail):
        todo = [(i, c)]
        while todo:
            i, c = todo.pop()
            if col[i] is not None:
                if col[i] != c: return False
                continue
            col[i] = c; trail.append(i)
            for s in inc[i]:
                seen = {col[j] for j in s if col[j] is not None}; free = [j for j in s if col[j] is None]
                if len(seen) == 1:
                    if not free: return False
                    if len(free) == 1: todo.append((free[0], 1-c))
        return True
    def rec():
        i = max((j for j in range(p) if col[j] is None), key=lambda j: len(inc[j]), default=None)
        if i is None: return True
        for c in ((0, 1) if any(x is not None for x in col) else (0,)):
            trail = []
            if assign(i, c, trail) and rec(): return True
            for j in trail: col[j] = None
        return False
    return list(col) if rec() else None
def weights(s):
    out = []
    for w in s.replace("$", "").split(","):
        g = re.fullmatch(r"(\d+)(?:\^\{?(\d+)\}?)?", w.strip()); out += [int(g[1])]*int(g[2] or 1)
    return sorted(out, reverse=True)
tex = open(H+"paper/main.tex").read(); m = {1: 1, 2: 3, 3: 7, 4: 23, 5: 51, 6: 147, 7: 421, 9: 2401, 10: 7803, 12: 55223, 15: 857157}
skel = {}
for l in open(H+"results/wprod/merged.txt"):
    g = re.search(r"n=(\d+) best (\d+) .*?weights (\(.*?\)) sets (\[.*\])", l)
    if g: skel[int(g[1]), int(g[2])] = (ast.literal_eval(g[3]), ast.literal_eval(g[4]))
bad = 0
for g in re.finditer(r"^(\d+)\s*&\s*\(?(\d+)\)?\s*&\s*(\d+)\s*&\s*(.*?)\\\\$", tex, re.M):
    n, pub, ours = int(g[1]), int(g[2]), int(g[3])
    if "Abbott--Moser" in g[4]: ok = ours == m[8]*m[3]**8 and 3*8 == n; info = "Abbott-Moser m(8) m(3)^8"
    else:
        u, S = skel[n, ours]; cost = sum(prod(m[u[i]] for i in s) for s in S)
        used = {i for s in S for i in s}                # components in no set are omitted from the table
        t = [sorted((u[i] for i in used), reverse=True) == weights(g[4]), all(len(set(s)) == len(s) and sum(u[i] for i in s) >= n for s in S), colourable(len(u), S) is None, cost == ours]
        ok = all(t); info = f"weights match the text {t[0]}, sets heavy enough {t[1]}, skeleton not 2-colourable {t[2]}, cost {cost}"
    ok &= ours < pub; bad += not ok; m[n] = min(ours, m.get(n, ours)); print("OK  " if ok else "FAIL", n, ours, info)
# the explicit 8-uniform example, from the text of the paper
A = [frozenset(map(int, l.split())) for l in open(H+"constructions/aht51.txt")]; fano = [{i, (i+1) % 7, (i+3) % 7} for i in range(7)]
F1 = [frozenset(17+x for x in e) for e in fano]; F2 = [frozenset(24+x for x in e) for e in fano]; a = lambda *s: frozenset(30+i for i in s)
E = {e | f for e in A for f in F1+F2} | {e | t for e in A for t in (a(1, 2, 5), a(1, 2, 6), a(3, 4, 5), a(3, 4, 6))}
E |= {f | g | q for f in F1 for g in F2 for q in (a(1, 3), a(1, 4), a(2, 3), a(2, 4), a(5, 6))}
print("n=8 from the text: edges", len(E), "uniform", {len(e) for e in E}, "vertices", len(frozenset().union(*E)))
print("51-edge hypergraph: edges", len(set(A)), "not 2-colourable", colourable(17, A) is None, "edge-critical", all(colourable(17, A[:i]+A[i+1:]) for i in range(51)))
# text skeleton: components A,F1,F2,a1..a6
sk = [(0, 1), (0, 2), (0, 3, 4, 7), (0, 3, 4, 8), (0, 5, 6, 7), (0, 5, 6, 8)]+[(1, 2, 2+i, 2+j) for i, j in ((1, 3), (1, 4), (2, 3), (2, 4), (5, 6))]
print("skeleton of the text not 2-colourable:", colourable(9, sk) is None, "cost", sum(prod([51, 7, 7][i] for i in s if i < 3) for s in sk))
# S(4,5,11) from the ternary/QR construction: orbit of one block under PSL(2,11) acting on 11 points is avoided: use exact cover
pts = range(11); used = set(); B = []
def steiner():
    q = next((q for q in combinations(pts, 4) if q not in used), None)
    if q is None: return True
    for x in pts:
        if x in q: continue
        b = tuple(sorted(q+(x,))); f = list(combinations(b, 4))
        if any(z in used for z in f): continue
        used.update(f); B.append(b)
        if steiner(): return True
        B.pop(); used.difference_update(f)
    return False
print("S(4,5,11) built:", steiner(), "blocks", len(B), "not 2-colourable", colourable(11, B) is None)
f4 = list(combinations(range(1, 8), 4)); print("m(4,8)<=35: 4-subsets of 7 points, edges", len(f4), "not 2-colourable", colourable(8, f4) is None)
print("counting bounds: m(5,12)>=", -(-comb(12, 6)//(2*comb(7, 1))), " m(4,8)>=", -(-comb(8, 4)//2)); sys.exit(bad > 0)
