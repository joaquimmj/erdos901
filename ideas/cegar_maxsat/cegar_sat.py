#!/usr/bin/env python3
"""CEGAR with an incremental SAT master (replaces the HiGHS ILP master of search/cegar.py).

Question: is there a G-invariant non-2-colourable n-uniform hypergraph on v vertices
with <= target edges?
Master: CaDiCaL, one variable per G-orbit of n-sets; one clause per colouring seen
        (some chosen orbit is monochromatic); weighted cardinality "sum |orbit| <= target"
        as a sequential counter over each orbit repeated |orbit|/g times (g = gcd of orbit
        sizes). Clauses are only added, so the solver stays incremental.
Oracle: brute force (search/oracle) lists proper 2-colourings of the master's hypergraph.
UNSAT master  => no such hypergraph (the master is a relaxation): status infeasible_at_target.
No colouring  => explicit non-2-colourable hypergraph with <= target edges: status FOUND.

Usage (from the repo root):
  python3 ideas/cegar_maxsat/cegar_sat.py --n 6 --v 21 --group-file ideas/symgroups/groups/X.json \
      --target 146 --time 600 --out ideas/cegar_maxsat/out
"""
import argparse, json, os, sys, threading, time
from math import gcd
from functools import reduce
import numpy as np

ROOT = os.environ.get("ERDOS_ROOT") or os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, ROOT); sys.path.insert(0, os.path.join(ROOT, "search"))
from hg import write_edges
from orbits import load_group, builtin, orbits, elements
from cegar import many_colorings
from pysat.card import CardEnc, EncType
from pysat.solvers import Solver


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, required=True)
    ap.add_argument("--v", type=int, required=True)
    ap.add_argument("--group", default="cyclic", choices=["cyclic", "none"])
    ap.add_argument("--group-file")
    ap.add_argument("--target", type=int, required=True, help="max number of edges")
    ap.add_argument("--time", type=float, default=600)
    ap.add_argument("--init", type=int, default=300)
    ap.add_argument("--per-iter", type=int, default=50)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--master", default="sat", choices=["sat", "cpsat"],
                    help="sat: incremental pysat solver + counter; cpsat: OR-tools CP-SAT, 1 worker, target as a hard linear constraint")
    ap.add_argument("--solver", default="cd19", help="pysat solver name (cadical: no time limit inside a call, use an outer timeout)")
    ap.add_argument("--out", default="ideas/cegar_maxsat/out")
    a = ap.parse_args()
    t0 = time.time()
    log = lambda *x: print(f"[{time.time()-t0:7.1f}s]", *x, flush=True)
    rng = np.random.default_rng(a.seed)
    n, v = a.n, a.v
    if a.group_file:
        gv, gens = load_group(a.group_file); assert gv == v
        a.group = os.path.splitext(os.path.basename(a.group_file))[0]
    else:
        gens = builtin(a.group, v)
    orbs = orbits(v, n, gens)
    group = elements(v, gens)
    sizes = [len(o) for o in orbs]
    g = reduce(gcd, sizes)
    K = a.target // g
    allm = np.array([sum(1 << x for x in e) for o in orbs for e in o], dtype=np.uint64)
    owner = np.concatenate([np.full(len(o), i) for i, o in enumerate(orbs)])
    log(f"n={n} v={v} group={a.group} orbits={len(orbs)} |G|>={len(group)} gcd={g} K={K}")

    if a.master == "sat":
        S = Solver(name=a.solver)
        lits = [i + 1 for i, s in enumerate(sizes) for _ in range(s // g)]
        for c in CardEnc.atmost(lits=lits, bound=K, top_id=len(orbs), encoding=EncType.seqcounter).clauses:
            S.add_clause(c)
        addc = S.add_clause
    else:
        from ortools.sat.python import cp_model
        M = cp_model.CpModel()
        X = [M.NewBoolVar(f"x{i}") for i in range(len(orbs))]
        M.Add(sum(s * x for s, x in zip(sizes, X)) <= a.target)
        addc = lambda cl: M.AddBoolOr([X[l - 1] for l in cl])
    seen = set(); nrows = [0]; dead = [False]

    def add_coloring(c):
        bits = [i for i in range(v) if c >> i & 1]
        for p in group:
            r = sum(1 << p[i] for i in bits)
            if r in seen or ((1 << v) - 1 - r) in seen:
                continue
            seen.add(r)
            x = allm & np.uint64(r)
            hit = np.unique(owner[(x == 0) | (x == allm)])
            if len(hit) == 0:
                dead[0] = True; return
            addc([int(i) + 1 for i in hit]); nrows[0] += 1

    for _ in range(a.init):
        k = v // 2 + int(rng.integers(0, 2))
        add_coloring(int(sum(1 << int(s) for s in rng.choice(v, size=k, replace=False))))
    status, it, found = "timeout", 0, None
    while not dead[0]:
        left = a.time - (time.time() - t0)
        if left <= 0:
            break
        it += 1
        if a.master == "cpsat":
            cp = cp_model.CpSolver(); cp.parameters.num_workers = 1; cp.parameters.max_time_in_seconds = left
            st = cp.Solve(M)
            r = {cp_model.INFEASIBLE: False, cp_model.UNKNOWN: None}.get(st, True)
            if r:
                m = [1 if cp.Value(x) else -1 for x in X]
                M.ClearHints()
                for x, b in zip(X, m):
                    M.AddHint(x, b > 0)
        elif a.solver.startswith("c"):
            r = S.solve()
        else:
            timer = threading.Timer(left, S.interrupt); timer.start()
            r = S.solve_limited(expect_interrupt=True); timer.cancel(); S.clear_interrupt()
        if r is None:
            break
        if r is False:
            status = "infeasible_at_target"; break
        if a.master == "sat":
            m = S.get_model()
        edges = [e for i in range(len(orbs)) if m[i] > 0 for e in orbs[i]]
        cs = many_colorings(edges, a.per_iter)
        if it % 20 == 0:
            log(f"it={it} rows={nrows[0]} master_edges={len(edges)}")
        if not cs:
            status, found = "FOUND", edges; break
        for c in cs:
            add_coloring(c)
    if dead[0]:
        status = "infeasible_at_target"   # a colouring with no monochromatic n-set at all
    os.makedirs(a.out, exist_ok=True)
    tag = f"n{n}_v{v}_{a.group}_t{a.target}"
    rep = {"n": n, "v": v, "group": a.group, "target": a.target, "status": status,
           "iterations": it, "constraints": nrows[0], "seconds": round(time.time() - t0, 1)}
    if found:
        rep["edges"] = len(found)
        write_edges(found, os.path.join(a.out, f"{tag}_E{len(found)}.txt"))
    json.dump(rep, open(os.path.join(a.out, f"{tag}.json"), "w"), indent=1)
    log(json.dumps(rep))


if __name__ == "__main__":
    main()
