#!/usr/bin/env python3
"""Block-pool gadgets for gwprod: k disjoint blocks of a vertices, one class per orbit of the
group S_k wr S_a.  Class (n_1..n_a): all sets meeting n_j blocks in exactly j vertices (and no other
block).  Up to symmetry a colouring of the pool is t = (t_0..t_a), t_r = blocks with r red vertices; a
class has a red monochromatic piece iff the demands j (n_j times) can be given distinct blocks with
>= j red vertices (greedy: largest demand to largest supply).  The profile is computed from these
vectors; pieces are generated only to build the explicit hypergraph, which is then SAT-checked.

Usage: pools.py --n 6 --heavy 3,3 --pools 2:6,1:3 [--target 146] [--out file]
       pools.py --scan 6-12 --minutes 30      (library scan against the project bounds)
"""
import argparse, itertools, math, sys, time, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gwprod as G


def comps_of(k, parts):
    for c in itertools.combinations(range(k + parts - 1), parts - 1):
        b = (-1,) + c + (k + parts - 1,)
        yield tuple(b[i + 1] - b[i] - 1 for i in range(parts))


def fits(dem, sup):
    dem, sup = sorted(dem, reverse=True), sorted(sup, reverse=True)
    return len(dem) <= len(sup) and all(d <= s for d, s in zip(dem, sup))


def blockpool(a, k, n):
    pats = [p for p in itertools.product(*[range(k + 1)] * a)
            if 0 < sum(p) <= k and 1 <= sum((j + 1) * x for j, x in enumerate(p)) <= n]
    sizes = [sum((j + 1) * x for j, x in enumerate(p)) for p in pats]
    costs = [math.factorial(k) // (math.prod(math.factorial(x) for x in p) * math.factorial(k - sum(p)))
             * math.prod(math.comb(a, j + 1) ** x for j, x in enumerate(p)) for p in pats]
    outs = set()
    for t in comps_of(k, a + 1):
        red = [r for r in range(a + 1) for _ in range(t[r])]; blue = [a - r for r in red]
        R = B = 0
        for c, p in enumerate(pats):
            dem = [j + 1 for j, x in enumerate(p) for _ in range(x)]
            if fits(dem, red): R |= 1 << c
            if fits(dem, blue): B |= 1 << c
        outs.add((R, B))
    comp = G.Comp(f"pool{a}x{k}", sizes, costs, G.minimal(outs))
    comp.pats, comp.a, comp.k = pats, a, k
    return comp


def pool_pieces(comp):
    a, k, out = comp.a, comp.k, []
    for p in comp.pats:
        dem = [j + 1 for j, x in enumerate(p) for _ in range(x)]
        cl = set()
        for blocks in itertools.permutations(range(k), len(dem)):
            for subs in itertools.product(*[itertools.combinations(range(a), d) for d in dem]):
                cl.add(frozenset(b * a + x for b, s in zip(blocks, subs) for x in s))
        out.append(sorted(cl, key=sorted))
    return out


def run(n, heavy, pools, target=None, tl=60, out=None):
    comps = [G.uniform(u) for u in heavy] + [blockpool(a, k, n) for a, k in pools]
    c, ok, sol = G.solve(n, comps, target, tl)
    res = dict(n=n, heavy=heavy, pools=pools, cost=c, proved=ok, sol=sol)
    if c is not None:
        assert G.check_skeleton(n, comps, sol) and G.cost_of(comps, sol) == c
        res["skeleton_checked"] = True
        res["used"] = [{"cols": [comps[i].name + ":" + (str(comps[i].pats[k]) if hasattr(comps[i], "pats") else "e")
                        for i, k in enumerate(s) if k >= 0]} for s in sol]
        if out:
            for cp in comps:
                if cp.pieces is None and hasattr(cp, "pats"): cp.pieces = pool_pieces(cp)
            H = G.build(n, comps, sol); G.write(H, out)
            res.update(explicit=len(H), vertices=len(set().union(*H)), non2col=G.non2col(H))
    return res


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int); ap.add_argument("--heavy", default=""); ap.add_argument("--pools", default="")
    ap.add_argument("--target", type=int); ap.add_argument("--time", type=float, default=60); ap.add_argument("--out")
    ap.add_argument("--scan"); ap.add_argument("--minutes", type=float, default=30)
    A = ap.parse_args()
    if not A.scan:
        h = [int(x) for x in A.heavy.split(",") if x]
        p = [tuple(map(int, x.split(":"))) for x in A.pools.split(",") if x]
        print(run(A.n, h, p, A.target, A.time, A.out)); sys.exit(0)
    lo, hi = map(int, A.scan.split("-")); t0 = time.time()
    for n in range(lo, hi + 1):
        best = G.M[n]; tried = 0
        shapes = []
        for h in range(0, 4):
            for heavy in itertools.combinations_with_replacement(range(n - 1, 1, -1), h):
                for a in range(1, 5):
                    for k in range(2, 2 * n + 1):
                        if a * k + sum(heavy) >= n and a * k <= 24: shapes.append((heavy, ((a, k),)))
                for (a1, k1), (a2, k2) in itertools.combinations([(a, k) for a in (1, 2, 3) for k in range(2, n + 2)], 2):
                    if a1 < a2 and a1 * k1 + a2 * k2 <= 24: shapes.append((heavy, ((a1, k1), (a2, k2))))
        for heavy, pools in shapes:
            if time.time() - t0 > A.minutes * 60 * (n - lo + 1) / (hi - lo + 1): break
            try:
                comps = [G.uniform(u) for u in heavy] + [blockpool(a, k, n) for a, k in pools]
                if math.prod(len(c.prof) for c in comps) > 60000: continue
                c, ok, sol = G.solve(n, comps, best, A.time)
            except AssertionError:
                continue
            tried += 1
            if c is not None and c <= best:
                print(f"n={n} cost {c} ({'RECORD' if c < G.M[n] else 'tie'}) heavy {heavy} pools {pools} proved={ok}", flush=True)
                best = min(best, c)
        print(f"[{time.time()-t0:.0f}s] n={n} shapes tried {tried}/{len(shapes)} best {best} (bound {G.M[n]})", flush=True)
