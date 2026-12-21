"""Exact check of a certificate [v, m, rows] with the independent checker ../veille/check41.py (integers and fractions only).
usage: check_cert.py CERT [part parts]      EDGES=m' : same multipliers with another number of edges (control)"""
import sys, os, json, time
from collections import defaultdict
from fractions import Fraction
H = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [H, H + '/../veille']
from check41 import Checker, ordered_patterns, key4
from math import factorial, prod, comb
v, m, E = json.load(open(sys.argv[1])); part, parts = map(int, sys.argv[2:4]) if len(sys.argv) > 3 else (0, 1); m = int(os.environ.get('EDGES', m)); t0 = time.time()
E = [(tuple(k), w) for k, w in E]; ck = Checker(v, m, E); T = defaultdict(list); mass = 0
for c, a in ordered_patterns(v):
    u = tuple(x - y for x, y in zip(c, a)) + a; T[key4(u)].append((c, a)); mass += factorial(v) // prod(map(factorial, u))
assert mass == prod(comb(v, 5) - i for i in range(4)) and len(T) == 966
top = None; done = 0
for x, k in enumerate(sorted(T)):
    if x % parts != part: continue
    s = Fraction(sum(ck.score(c, a) for c, a in T[k])) * (24 // len(T[k])); done += 1; top = s if top is None or s > top else top
print(f'v={v} m={m} rows={len(E)} types={done}/966 max={float(top):.6e} strictly_negative={top < 0} {time.time()-t0:.0f}s', flush=True)
