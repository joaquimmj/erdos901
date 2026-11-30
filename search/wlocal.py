#!/usr/bin/env python3
"""Local search over the component weights of a weighted product (search/wprod.py).

State: a multiset of weights u (at most --pmax components).  Moves: change one weight by +-1 or
+-2, add a component, remove one, split one into two.  Each state is scored by the exact skeleton
ILP (wprod.solve); a move is kept when the cost does not increase (or by chance, --temp).
n runs from --n to --to; every bound found is used for the following n.
Usage: wlocal.py --n 9 --to 24 --known 8:1163,11:21568 --seconds 300 --seed 0
"""
import argparse, math, random, sys, time, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import wprod, recur

ap = argparse.ArgumentParser()
ap.add_argument("--n", type=int, required=True); ap.add_argument("--to", type=int, required=True)
ap.add_argument("--known", default=""); ap.add_argument("--seconds", type=float, default=300)
ap.add_argument("--pmax", type=int, default=13); ap.add_argument("--seed", type=int, default=0)
ap.add_argument("--temp", type=float, default=0.02, help="accept a worse state with this relative slack")
ap.add_argument("--ilp", type=float, default=10, help="seconds per skeleton ILP")
a = ap.parse_args(); rng = random.Random(a.seed)
wprod.M.update({int(k): int(v) for k, v in (x.split(":") for x in a.known.split(",") if x)})
t0 = time.time()
for q in range(5, a.n):          # bounds below n not given: the published recurrences
    recur.m.update(wprod.M if 'wprod' in globals() else M)
    (wprod.M if 'wprod' in globals() else M).setdefault(q, min(recur.candidates(q))[0])
for n in range(a.n, a.to + 1):
    recur.m.update(wprod.M); pub = wprod.M.get(n)
    best, how = min(recur.candidates(n)); best = min(best, pub or best)
    cache = {}
    def score(u):
        if u not in cache:
            c, ok, sets = wprod.solve(n, list(u), None, a.ilp)
            cache[u] = (c if c is not None else math.inf, sets)
        return cache[u][0]
    cur = tuple(sorted([max(2, n // 3)] * 3 + [1] * 2, reverse=True)); cs = score(cur)
    found = None; end = time.time() + a.seconds
    while time.time() < end:
        u = list(cur); k = rng.randrange(5)
        if k == 0 and u: i = rng.randrange(len(u)); u[i] = max(1, min(n - 1, u[i] + rng.choice([-2, -1, 1, 2])))
        elif k == 1 and len(u) < a.pmax: u.append(rng.choice([1, 1, 1, rng.randrange(2, n)]))
        elif k == 2 and len(u) > 2: u.pop(rng.randrange(len(u)))
        elif k == 3 and u and len(u) < a.pmax:
            i = rng.randrange(len(u))
            if u[i] >= 2: x = rng.randrange(1, u[i]); u[i] -= x; u.append(x)
        else:
            i = rng.randrange(len(u)); u[i] = rng.randrange(1, n)
        u = tuple(sorted(u, reverse=True))
        if len(u) < 3 or sum(u) < n or any(x not in wprod.M for x in u): continue
        s = score(u)
        if s <= cs * (1 + a.temp * rng.random()):
            cur, cs = u, s
            if s < best:
                best, found = s, u
                print(f"   [{time.time()-t0:.0f}s] n={n} -> {s}  weights {u}", flush=True)
    if found:
        wprod.M[n] = best
        print(f"[{time.time()-t0:.0f}s] n={n} best {best} (published {recur.TABLE2.get(n)}) weights {found} "
              f"sets {sorted(map(tuple, cache[found][1]))} proved=?", flush=True)
    else:
        wprod.M[n] = best
        print(f"[{time.time()-t0:.0f}s] n={n} best {best} (published {recur.TABLE2.get(n)}) known", flush=True)
