"""Benchmark master solvers on a dumped master (dump_master.py).
Usage: python3 bench_master.py MASTER.json TARGET METHOD TIME
METHOD: lp | highs | rc2 | cpsat
Reductions applied first (both preserve feasibility of the master at the target):
  row subsumption (drop rows containing another row) and column dominance
  (drop orbit i if some j with size_j <= size_i lies in every row i lies in)."""
import sys, json, time
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds, linprog
from scipy.sparse import csr_matrix


def reduce_master(sizes, rows):
    rows = sorted({tuple(r) for r in rows}, key=len)
    for _ in range(3):
        keep = []
        sets = []
        for r in rows:                                   # row subsumption, shortest first
            s = frozenset(r)
            if not any(t <= s for t in sets if len(t) <= len(s)):
                sets.append(s); keep.append(r)
        rows = keep
        cols = sorted({c for r in rows for c in r})
        inc = {c: set() for c in cols}
        for k, r in enumerate(rows):
            for c in r:
                inc[c].add(k)
        dead = set()
        for i in cols:                                   # column dominance
            for j in cols:
                if j != i and j not in dead and sizes[j] <= sizes[i] and inc[i] <= inc[j] \
                        and (inc[i] != inc[j] or sizes[j] < sizes[i] or j < i):
                    dead.add(i); break
        rows = [tuple(c for c in r if c not in dead) for r in rows]
    cols = sorted({c for r in rows for c in r})
    return rows, cols


def main():
    m = json.load(open(sys.argv[1])); T = int(sys.argv[2]); meth = sys.argv[3]; tl = float(sys.argv[4])
    sizes = m["sizes"]; t0 = time.time()
    rows, cols = reduce_master(sizes, m["rows"])
    ix = {c: k for k, c in enumerate(cols)}
    w = np.array([sizes[c] for c in cols], float)
    print(f"reduced: {len(m['rows'])}x{len(sizes)} -> {len(rows)}x{len(cols)} in {time.time()-t0:.1f}s", flush=True)
    A = csr_matrix((np.ones(sum(map(len, rows))),
                    (np.concatenate([[k] * len(r) for k, r in enumerate(rows)]),
                     [ix[c] for r in rows for c in r])), shape=(len(rows), len(cols)))
    t0 = time.time()
    if meth == "lp":
        r = linprog(w, A_ub=-A, b_ub=-np.ones(len(rows)), bounds=(0, 1), method="highs")
        print("LP bound", r.fun)
    elif meth == "highs":
        r = milp(w, constraints=[LinearConstraint(A, lb=1), LinearConstraint(w.reshape(1, -1), ub=T)],
                 integrality=np.ones(len(cols)), bounds=Bounds(0, 1), options={"time_limit": tl})
        print("highs", r.status, r.message, r.fun)
    elif meth == "rc2":
        from pysat.formula import WCNF
        from pysat.examples.rc2 import RC2Stratified
        W = WCNF()
        for r in rows:
            W.append([ix[c] + 1 for c in r])
        for k, c in enumerate(cols):
            W.append([-(k + 1)], weight=sizes[c])
        with RC2Stratified(W, solver="cd19") as rc:
            sol = rc.compute(); print("rc2 optimum", rc.cost)
    elif meth == "cpsat":
        from ortools.sat.python import cp_model
        M = cp_model.CpModel(); X = [M.NewBoolVar("") for _ in cols]
        M.Add(sum(int(s) * x for s, x in zip(w, X)) <= T)
        for r in rows:
            M.AddBoolOr([X[ix[c]] for c in r])
        S = cp_model.CpSolver(); S.parameters.num_workers = 1; S.parameters.max_time_in_seconds = tl
        S.parameters.linearization_level = 2
        print("cpsat", S.StatusName(S.Solve(M)))
    print(f"{meth} {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
