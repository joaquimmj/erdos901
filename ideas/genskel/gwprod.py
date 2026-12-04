#!/usr/bin/env python3
"""Generalised weighted products: components with several piece classes ("gadgets").

Component i: own vertex set V_i, classes F_{i,1..K_i}; class k is a uniform family of pieces of size
s_{i,k} (|F_{i,k}| = c_{i,k}).  A colouring chi of V_i has outcome (R_i, B_i): R_i = classes with a red
monochromatic piece, B_i = classes with a blue one.  Profile Omega_i = inclusion-minimal achievable
outcomes (pairs ordered componentwise).
Skeleton G: partial assignments sigma: S -> classes with sum_{i in S} s_{i,sigma(i)} >= n.
H = { first n vertices of U_{i in S} P_i : sigma in G, P_i in F_{i,sigma(i)} },
|H| <= sum_sigma prod_i c_{i,sigma(i)}.
Lemma: if every (w_1..w_p) in Omega_1 x .. x Omega_p has sigma in G and a colour c with
sigma(i) in w_i^c for all i in S, then H is not 2-colourable.
Proof: restrict a colouring of H's vertices to each V_i; its outcome contains some w_i in Omega_i
(componentwise); take sigma, c from the hypothesis; each i in S has a c-monochromatic piece of class
sigma(i); their union is c-monochromatic of size >= n, so its n-truncation is a c-monochromatic edge.
A plain weighted product is the case K_i = 1, Omega_i = {({0},{}), ({},{0})}.
A component with one class that is 2-colourable has the outcome ({},{}) and is useless (any sigma
using it is dead in the combination where it is chosen); so classes must be at least two, or the
component non-2-colourable, for anything new to happen.
"""
import itertools, math, os, sys
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import csr_matrix

HERE = os.path.dirname(os.path.abspath(__file__))
M = {1: 1, 2: 3, 3: 7, 4: 23, 5: 51, 6: 147, 7: 421, 8: 1163, 9: 2401, 10: 7803, 11: 21568,
     12: 55223, 13: 158061, 14: 426775, 15: 857157, 16: 3076791, 17: 8614403}   # project bounds


def read_edges(path):
    return [frozenset(map(int, l.split())) for l in open(path) if l.strip() and not l.startswith("#")]


def base_edges(u):
    if u == 1: return [frozenset([0])]
    if u == 2: return [frozenset(e) for e in itertools.combinations(range(3), 2)]
    if u == 3: return [frozenset({i % 7, (i + 1) % 7, (i + 3) % 7}) for i in range(7)]
    if u in (4, 5): return read_edges(os.path.join(HERE, "data", {4: "seymour_toft.txt", 5: "aht51.txt"}[u]))
    return None


class Comp:
    def __init__(self, name, sizes, costs, prof, pieces=None):
        self.name, self.sizes, self.costs, self.prof, self.pieces = name, sizes, costs, prof, pieces

    def __repr__(self): return self.name


def uniform(u):
    """non-2-colourable u-uniform component with m(u) edges (explicit when u <= 5)"""
    e = base_edges(u)
    return Comp(f"u{u}", [u], [M[u]], [(1, 0), (0, 1)], [e] if e else None)


def minimal(pairs):
    pairs = set(pairs)
    return sorted(p for p in pairs if not any(q != p and q[0] & p[0] == q[0] and q[1] & p[1] == q[1] for q in pairs))


def gadget(name, classes):
    """component from explicit piece classes (local vertices 0..v-1), profile by enumerating colourings"""
    v = max(max(map(max, c)) for c in classes) + 1
    assert v <= 24
    col = np.arange(1 << v, dtype=np.int64)
    R = np.zeros(1 << v, np.int64); B = np.zeros(1 << v, np.int64)
    for k, cl in enumerate(classes):
        assert len({len(p) for p in cl}) == 1, "classes must be uniform"
        r = np.zeros(1 << v, bool); b = np.zeros(1 << v, bool)
        for p in cl:
            m = sum(1 << x for x in p); r |= (col & m) == m; b |= (col & m) == 0
        R |= r.astype(np.int64) << k; B |= b.astype(np.int64) << k
    prof = minimal(set(zip(R.tolist(), B.tolist())))
    return Comp(name, [len(c[0]) for c in classes], [len(c) for c in classes], prof, classes)


def columns(n, comps, target=None):
    """minimal partial assignments: tuple of class index or -1 per component"""
    out, p = [], len(comps)

    def rec(i, cur, tot, cost):
        if tot >= n:
            ch = [comps[j].sizes[k] for j, k in enumerate(cur) if k >= 0]
            if tot - min(ch) < n: out.append((tuple(cur) + (-1,) * (p - i), cost))
            return
        if i == p or (target and cost > target): return
        rec(i + 1, cur + [-1], tot, cost)
        for k, s in enumerate(comps[i].sizes):
            rec(i + 1, cur + [k], tot + s, cost * comps[i].costs[k])
    rec(0, [], 0, 1)
    return [c for c in out if not target or c[1] <= target]


def solve(n, comps, target=None, tl=60, maxrows=300000):
    """exact min cost skeleton (HiGHS); returns (cost or None, proved, chosen assignments)"""
    cols = columns(n, comps, target)
    if not cols: return None, True, []
    cls = np.array([c[0] for c in cols]); cost = np.array([c[1] for c in cols], float)
    nrows = math.prod(len(c.prof) for c in comps)
    assert nrows <= maxrows, nrows
    idx = np.array(list(itertools.product(*[range(len(c.prof)) for c in comps])))
    okR = np.ones((nrows, len(cols)), bool); okB = okR.copy()
    for i, c in enumerate(comps):
        K = len(c.sizes)
        TR = np.array([[True] + [bool(r >> k & 1) for k in range(K)] for r, _ in c.prof])
        TB = np.array([[True] + [bool(b >> k & 1) for k in range(K)] for _, b in c.prof])
        okR &= TR[idx[:, i]][:, cls[:, i] + 1]; okB &= TB[idx[:, i]][:, cls[:, i] + 1]
    A = okR | okB
    if not A.any(axis=1).all(): return None, True, []
    cons = [LinearConstraint(csr_matrix(A.astype(float)), lb=1, ub=np.inf)]
    if target: cons.append(LinearConstraint(cost.reshape(1, -1), lb=0, ub=target))
    r = milp(cost, constraints=cons, integrality=np.ones(len(cols)), bounds=Bounds(0, 1),
             options={"time_limit": tl, "disp": False})
    if r.x is None: return None, r.status == 2, []
    x = r.x > .5
    return int(round(cost[x].sum())), r.status == 0, [tuple(map(int, c)) for c in cls[x]]


def build(n, comps, sol):
    """explicit hypergraph (all components must carry pieces)"""
    off, shifted = 0, []
    for c in comps:
        shifted.append([[frozenset(x + off for x in p) for p in cl] for cl in c.pieces])
        off += max(max(map(max, cl)) for cl in c.pieces) + 1
    H = set()
    for a in sol:
        fams = [shifted[i][k] for i, k in enumerate(a) if k >= 0]
        for t in itertools.product(*fams):
            H.add(frozenset(sorted(frozenset().union(*t))[:n]))
    assert all(len(e) == n for e in H)
    vs = sorted(set().union(*H)); m = {x: i for i, x in enumerate(vs)}
    return sorted((frozenset(m[x] for x in e) for e in H), key=sorted)


def non2col(H):
    """True iff no proper 2-colouring (two SAT solvers must agree)"""
    from pysat.solvers import Cadical153, Glucose4
    cl = [[x + 1 for x in e] for e in H] + [[-(x + 1) for x in e] for e in H]
    res = []
    for S in (Cadical153, Glucose4):
        with S(bootstrap_with=cl) as s: res.append(not s.solve())
    assert res[0] == res[1]
    return res[0]


def check_skeleton(n, comps, sol):
    """independent re-check of the lemma's hypothesis by brute force over profile combinations"""
    for a in sol: assert sum(comps[i].sizes[k] for i, k in enumerate(a) if k >= 0) >= n
    for w in itertools.product(*[c.prof for c in comps]):
        if not any(all(k < 0 or w[i][col] >> k & 1 for i, k in enumerate(a)) for a in sol for col in (0, 1)):
            return False
    return True


def cost_of(comps, sol): return sum(math.prod(comps[i].costs[k] for i, k in enumerate(a) if k >= 0) for a in sol)


def write(H, path):
    with open(path, "w") as f:
        for e in H: f.write(" ".join(map(str, sorted(e))) + "\n")


def seymour_gadget():
    """the 8-vertex part of the 23 (vertices 0-3, 7-10 of seymour_toft.txt): ports = 4 pairs, Q = 11 4-sets"""
    E = read_edges(os.path.join(HERE, "data", "seymour_toft.txt"))
    V = [0, 1, 2, 3, 7, 8, 9, 10]; loc = {x: i for i, x in enumerate(V)}
    Q = [frozenset(loc[x] for x in e) for e in E if e <= set(V)]
    P = [frozenset(loc[x] for x in e - {4, 5, 6}) for e in E if len(e & {4, 5, 6}) == 2]
    return gadget("ST8", [sorted(set(P), key=sorted), Q])


if __name__ == "__main__":     # reproduce 23, 51, 1163 and verify each explicitly
    tests = [(4, [uniform(2), seymour_gadget()], 23),
             (4, [uniform(2)] + [uniform(1)] * 8, 23),
             (5, [uniform(3)] + [uniform(1)] * 10, 51),
             (8, [uniform(5), uniform(3), uniform(3)] + [uniform(1)] * 6, 1163)]
    for n, comps, want in tests:
        c, ok, sol = solve(n, comps, target=want, tl=300)
        H = build(n, comps, sol)
        good = c == want and check_skeleton(n, comps, sol) and cost_of(comps, sol) == c
        print(f"n={n} comps={comps} cost={c} proved_opt={ok} |H|={len(H)} skeleton_ok={good} "
              f"non2col={non2col(H)}", flush=True)
        print("   profiles:", [c.prof for c in comps if len(c.sizes) > 1], "skeleton:", sol, flush=True)
