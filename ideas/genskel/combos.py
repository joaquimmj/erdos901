#!/usr/bin/env python3
"""Skeleton ILP over small libraries: <= 3 heavy uniform components + <= 2 gadgets (any repeats).
Gadgets: ST8 (the 23's 8-vertex part, classes ports/Q4), X5 (the 51's 10-vertex part, ports/Q5),
each also in a variant with an extra class of single vertices, plus any port gadgets saved by
portgadget.py runs (gadgets/*.json).  Prints every cost <= the project bound.
Usage: combos.py --n 6-12 [--time 20] [--hmax 3] [--gmax 2]
"""
import argparse, itertools, json, glob, os, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gwprod as G
import portgadget as PG


def library():
    st = G.seymour_gadget(); P, Q = st.pieces
    lib = [st, G.gadget("ST8+v", [P, Q, [frozenset([i]) for i in range(8)]])]
    x5, _ = PG.port_gadget(5, 2, 5, 0, 120); P5, Q5 = x5.pieces
    lib += [x5, G.gadget("X5+v", [P5, Q5, [frozenset([i]) for i in range(10)]])]
    for f in sorted(glob.glob(os.path.join(G.HERE, "gadgets", "*.json"))):
        d = json.load(open(f)); lib.append(G.gadget(d["name"], [[frozenset(p) for p in c] for c in d["classes"]]))
    return lib


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--n", default="6-12"); ap.add_argument("--time", type=float, default=20)
    ap.add_argument("--hmax", type=int, default=3); ap.add_argument("--gmax", type=int, default=2)
    A = ap.parse_args(); lo, hi = map(int, A.n.split("-")); lib = library(); t0 = time.time()
    print("library:", [(g.name, g.sizes, g.costs, len(g.prof)) for g in lib], flush=True)
    for n in range(lo, hi + 1):
        best, tried = G.M[n], 0
        for ng in range(1, A.gmax + 1):
            for gs in itertools.combinations_with_replacement(lib, ng):
                for h in range(0, A.hmax + 1):
                    for heavy in itertools.combinations_with_replacement(range(n - 1, 0, -1), h):
                        comps = [G.uniform(u) for u in heavy] + list(gs)
                        c, ok, sol = G.solve(n, comps, best, A.time); tried += 1
                        if c is not None and c <= best:
                            print(f"n={n} cost {c} ({'RECORD' if c < G.M[n] else 'tie'}) {comps} proved={ok} {sol}", flush=True)
                            best = c
        print(f"[{time.time()-t0:.0f}s] n={n} combos {tried} best {best} (bound {G.M[n]})", flush=True)
