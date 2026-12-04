#!/usr/bin/env python3
"""Weighted products with many components, solved exactly under a chosen symmetry group.

Start from a skeleton (weights u, family of sets G, as in results/wprod/merged.txt), optionally
"flatten" components (replace component i of weight w by the record skeleton of m(w): every set
through i is replaced by its unions with the sets of that skeleton; same cost, more components).
Take Gamma = a subgroup of the weighted automorphism group of the (flattened) skeleton, and solve
min cost over all Gamma-invariant non-2-colourable families of minimal heavy sets, exactly:
one 0/1 variable per orbit of sets, one covering row per orbit of colourings (rows are
Gamma-invariant once the family is).  The starting skeleton is feasible, so the optimum is at most
its cost; any strictly cheaper family is re-checked from the definition (all 2^p colourings).

Usage: symflat.py --line 1 --flat 0 --sub 2 --seed 3       (line of merged.txt, flatten comp. 0)
       symflat.py --weights 5,3,3,1,1,1,1,1,1 --gens "1 2" --n 8   (group from transpositions/cycles)
"""
import argparse, ast, os, re, sys, time, math
import numpy as np, numba, igraph as ig
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import csr_matrix, coo_matrix
from scipy.sparse.csgraph import connected_components

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
M = {1: 1, 2: 3, 3: 7, 4: 23, 5: 51, 6: 147, 7: 421, 8: 1163, 9: 2401, 10: 7803, 11: 21568,
     12: 55223, 13: 158061, 14: 426775, 15: 857157, 16: 3076791, 17: 8614403}   # current bounds here

def ah(core, k):   # Abbott-Hanson: core weight `core`, k pairs, sets {core,a_i,b_i} + even transversals
    u = (core,) + (1,) * (2 * k)
    S = [(0, 1 + 2 * i, 2 + 2 * i) for i in range(k)]
    S += [tuple(1 + 2 * i + (t >> i & 1) for i in range(k)) for t in range(1 << k) if bin(t).count("1") % 2 == 0]
    return u, S
FANO = [(0, 1, 2), (0, 3, 4), (0, 5, 6), (1, 3, 5), (1, 4, 6), (2, 3, 6), (2, 4, 5)]
SKEL = {2: ((1, 1, 1), [(0, 1), (0, 2), (1, 2)]), 3: ((1,) * 7, FANO), 5: ah(3, 5),
        6: ((3, 3, 3), [(0, 1), (0, 2), (1, 2)]), 7: ah(5, 7)}

def parse(line):
    g = re.search(r"n=(\d+) best (\d+) .*?weights (\(.*?\)) sets (\[.*\])", line)
    return int(g[1]), int(g[2]), list(ast.literal_eval(g[3])), [tuple(s) for s in ast.literal_eval(g[4])]

def flatten(u, sets, i):
    su, ss = SKEL[u[i]]
    off = len(u); nu = u[:i] + [0] + u[i + 1:] + list(su)      # weight 0 placeholder, removed below
    out = []
    for s in sets:
        if i not in s: out.append(tuple(s)); continue
        for t in ss: out.append(tuple(sorted([x for x in s if x != i] + [off + y for y in t])))
    keep = [j for j in range(len(nu)) if j != i]; ren = {j: k for k, j in enumerate(keep)}
    return [nu[j] for j in keep], [tuple(sorted(ren[x] for x in s)) for s in out]

def cost(u, s): return math.prod(M[u[i]] for i in s)

def automorphisms(u, sets):
    p = len(u); g = ig.Graph(p + len(sets), [(i, p + k) for k, s in enumerate(sets) for i in s])
    gens = g.automorphism_group(color=list(u) + [max(u) + 1] * len(sets))
    return [tuple(x[:p]) for x in gens]

def img(masks, perm):
    out = np.zeros_like(masks)
    for i, j in enumerate(perm): out |= ((masks >> i) & 1) << j
    return out

def word(gens, rng, L=40):
    p = len(gens[0]); g = np.arange(p)
    for _ in range(L): g = np.array(gens[rng.integers(len(gens))])[g]
    return tuple(int(x) for x in g)

def orbit_ids(masks, gens, extra=None):
    """connected components of masks (sorted int64 array) under gens (and the map `extra`)"""
    N = len(masks); a, b = [], []
    maps = [lambda x, g=g: img(x, g) for g in gens] + ([extra] if extra else [])
    for f in maps:
        j = np.searchsorted(masks, f(masks)); assert (masks[j] == f(masks)).all()
        a.append(np.arange(N)); b.append(j)
    if not a: return N, np.arange(N)
    G = coo_matrix((np.ones(N * len(a), np.int8), (np.concatenate(a), np.concatenate(b))), shape=(N, N))
    return connected_components(G, directed=True, connection="weak")

@numba.njit(cache=True)
def fill(reps, p, rowid, out_r, out_c):
    k = 0
    full = (1 << p) - 1
    for c in range(len(reps)):
        S = reps[c]; free = full ^ S
        # colourings sigma (as red sets) with S in sigma or S disjoint from sigma: enumerate subsets of free
        sub = free
        while True:
            for sig in (sub | S, sub):
                out_r[k] = rowid[sig]; out_c[k] = c; k += 1
            if sub == 0: break
            sub = (sub - 1) & free
    return k

def solve(n, u, gens, target, tl, start=None):
    p = len(u); u = np.array(u); full = (1 << p) - 1
    allm = np.arange(1, 1 << p, dtype=np.int64)
    bits = (allm[:, None] >> np.arange(p)) & 1
    tot = bits @ u; mn = np.where(bits == 1, u, 99).min(axis=1)
    cand = allm[(tot >= n) & (tot - mn < n)]
    cst = np.array([cost(u, [i for i in range(p) if s >> i & 1]) for s in cand], dtype=np.int64)
    cand, cst = cand[cst <= target], cst[cst <= target]
    nc, cid = orbit_ids(cand, gens)
    first = np.full(nc, -1); first[cid[::-1]] = np.arange(len(cand))[::-1]
    reps = cand[first]; ocost = np.bincount(cid, weights=cst).astype(np.int64)
    sigs = np.arange(1 << p, dtype=np.int64)
    nr, rid = orbit_ids(sigs, gens, extra=lambda x: x ^ full)
    tot_nz = int(sum(2 << (p - bin(int(s)).count("1")) for s in reps))
    r_, c_ = np.empty(tot_nz, np.int64), np.empty(tot_nz, np.int64)
    k = fill(reps, p, rid.astype(np.int64), r_, c_)
    A = csr_matrix((np.ones(k), (r_[:k], c_[:k])), shape=(nr, nc)); A.data[:] = 1
    A.sum_duplicates(); A.data[:] = 1
    if (A.getnnz(axis=1) == 0).any(): return None, True, [], (nr, nc)
    cons = [LinearConstraint(A, lb=1, ub=np.inf), LinearConstraint(ocost.reshape(1, -1).astype(float), lb=0, ub=target)]
    r = milp(ocost.astype(float), constraints=cons, integrality=np.ones(nc), bounds=Bounds(0, 1),
             options={"time_limit": tl, "disp": False})
    if r.x is None: return None, r.status == 2, [], (nr, nc)
    x = r.x > .5
    fam = sorted(tuple(i for i in range(p) if s >> i & 1) for s in cand[x[cid]])
    return int(ocost[x].sum()), r.status == 0, fam, (nr, nc)

def check(n, u, fam):
    """independent check from the definition: weights, non-2-colourability (all colourings), cost"""
    p = len(u); masks = np.array([sum(1 << i for i in s) for s in fam], dtype=np.int64)
    assert all(sum(u[i] for i in s) >= n for s in fam)
    full = (1 << p) - 1
    for lo in range(0, 1 << p, 1 << 20):
        sig = np.arange(lo, min(lo + (1 << 20), 1 << p), dtype=np.int64); hit = np.zeros(len(sig), bool)
        for m in masks: hit |= ((sig & m) == m) | (((sig ^ full) & m) == m)
        if not hit.all(): return None
    return sum(cost(u, s) for s in fam)

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--line", type=int, help="1-based line of --file")
    ap.add_argument("--file", default=os.path.join(ROOT, "results/wprod/merged.txt"))
    ap.add_argument("--flat", default="", help="components to flatten in turn, e.g. 0,9 (indices in the current list; new ones go last)")
    ap.add_argument("--sub", type=int, default=0, help="subgroup generated by this many random elements (0: full Aut)")
    ap.add_argument("--seed", type=int, default=0); ap.add_argument("--time", type=float, default=600)
    ap.add_argument("--target", type=int, help="look for cost <= target (default: start cost - 1)")
    a = ap.parse_args()
    n, c0, u, sets = parse(open(a.file).readlines()[a.line - 1])
    assert check(n, u, sets) == c0, "start skeleton does not check"
    for i in (int(x) for x in a.flat.split(",") if x): u, sets = flatten(u, sets, i)
    assert check(n, u, sets) == c0, "flattened skeleton does not check"
    gens = automorphisms(u, sets); rng = np.random.default_rng(a.seed)
    if a.sub: gens = [word(gens, rng) for _ in range(a.sub)] if a.sub > 0 else []   # -1: trivial group
    tgt = a.target or c0 - 1; t0 = time.time()
    c, ok, fam, (nr, nc) = solve(n, u, gens, tgt, a.time)
    msg = f"n={n} start {c0} p={len(u)} rows {nr} cols {nc} target {tgt}: "
    if c is None: print(msg + ("infeasible (proved)" if ok else "no answer"), f"{time.time()-t0:.0f}s", flush=True); sys.exit(0)
    assert check(n, u, fam) == c
    print(msg + f"found {c} proved={ok} {time.time()-t0:.0f}s", flush=True)
    print(f"[symflat] n={n} best {c} (published None) weights {tuple(u)} sets {fam} proved=?", flush=True)
