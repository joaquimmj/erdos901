"""Falsification test: on a REAL non-2-colourable 5-graph every single test must have a nonnegative total.

usage: test_covers.py CERT_DIR n [control]
The 51-edge hypergraph on 17 vertices is extended to n vertices (n = 21: isolated vertices; n >= 22: greedy
extra edges until all pairs are covered), so the total number of edges m differs from 40; the checker takes m
as a parameter. 'control' replaces it by a sparse 2-colourable 5-graph (12 edges): tests must go negative.
EXTRA=k adds k random edges first (breaks the symmetry of the 51).
"""
import json, os, random, sys, time
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations
sys.path.append(os.path.dirname(os.path.abspath(__file__)))
from check41 import Checker

d, n = sys.argv[1], int(sys.argv[2]); control = sys.argv[3:4] == ['control']; extra = int(os.environ.get('EXTRA', 0))
rng = random.Random(n)
here = os.path.dirname(os.path.abspath(__file__))
H = [frozenset(map(int, l.split())) for l in open(here + '/../../constructions/aht51.txt') if l.strip() and l[0].isdigit()]
assert len(set(H)) == 51 and all(len(e) == 5 for e in H)
if control:                                   # every edge meets both sides of a balanced cut
    H = set()
    while len(H) < 12:
        e = frozenset(rng.sample(range(n), 5))
        if 0 < sum(x < n//2 for x in e) < 5: H.add(e)
    H = list(H)
while extra:
    e = frozenset(rng.sample(range(n), 5))
    if e not in H: H.append(e); extra -= 1
if n >= 22 and not control:
    left = {p for p in combinations(range(n), 2) if not any(set(p) <= e for e in H)}
    while left:
        best = max((frozenset(list(rng.choice(sorted(left))) + rng.sample(range(n), 3)) for _ in range(300)),
                   key=lambda e: (len(e) == 5) * sum(p in left for p in combinations(sorted(e), 2)))
        if len(best) < 5 or best in H: continue
        H.append(best); left -= set(combinations(sorted(best), 2))
m = len(H); t0 = time.time()
# distribution of ordered quadruples by (cells of E,F,G ; occupancy of H)
masks = [sum(1 << x for x in e) for e in H]; full = (1 << n) - 1; pop = int.bit_count; pat = Counter()
memo = {}
for i, E in enumerate(masks):
    for j, F in enumerate(masks):
        if i == j: continue
        cells2 = (full & ~(E | F), E & ~F, F & ~E, E & F)
        for k, G in enumerate(masks):
            if k in (i, j): continue
            cl = tuple(x & ~G for x in cells2) + tuple(x & G for x in cells2)
            c = tuple(map(pop, cl))
            a0 = Counter(tuple([pop(x & M) for x in cl]) for M in masks if M not in (E, F, G))
            for a, w in a0.items(): pat[c, a] += w
print(f'n={n} m={m} {"CONTROL (2-colourable)" if control else "cover"} patterns={len(pat)} {time.time()-t0:.0f}s', flush=True)
_, _, entries = json.load(open(f'{d}/cert-{n}-40.json'))
byk = defaultdict(list); limit = float(os.environ.get('LIMIT', 75))
rng.shuffle(entries); tested = Counter(); neg = Counter(); zero = Counter()
for key, w in entries:
    if time.time()-t0 > limit: break
    ck = Checker(n, m, [(key, 1)])
    tot = sum(q*ck.score(c, a) for (c, a), q in pat.items())
    tested[key[0]] += 1; neg[key[0]] += tot < 0; zero[key[0]] += tot == 0
print(f'tested {sum(tested.values())}/{len(entries)} {dict(tested)}\nnegative {dict(+neg)}\nzero {dict(+zero)}', flush=True)
