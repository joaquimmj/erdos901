"""Our floating rows against the independent exact scores of check41, key by key (random z)."""
import sys, random, numpy as np; sys.path.insert(0, '../veille')
from run import *; from cert import *; from check41 import Checker, ordered_patterns, key4
from collections import defaultdict
v, m = int(sys.argv[1]), 41; rng = random.Random(v); ty, B, Gr, M = build(5, v, m, aziz, 'PLOGH' if v > 21 else 'PLOH', '/tmp/claude-0/s/395482134853/scratchpad/f4/s', paths=[(4, (3, 0, 1, 2), (0, 0, 1, 3)), (0, (5, 1, 1, 0), (0, 1, 2, 0))]); idx = {t: i for i, t in enumerate(ty)}
P = defaultdict(list)
from model import P4
for c, a in ordered_patterns(v):
    g = tuple(x - y for x, y in zip(c, a)) + a; P[idx[max(tuple(g[p.index(q)] for q in range(16)) for p in P4)]].append((c, a))
items = []; 
for ks, sc, (co, A) in zip(M.keys, M.sc, M.rows):
    for j in rng.sample(range(len(ks)), min(2, len(ks))):
        k = ks[j]; r = np.zeros(len(ty)); r[co] = A[j] * sc[j] / M.w[co]; TR = triples(5, v)
        if k[0] == 'path': items.append((('path', k[1], *k[2], *k[3]), r * (m-2) * (m-3) * prod(map(factorial, Gr.D[k[1]]))))
        else: items.append((linkey(5, v, k, TR), r * (m-3) * (prod(map(comb, k[1], k[2])) if k[0] == 'c' else 1)))
for b in B:
    if not aziz(b.key) and b.key[0] != 'P': continue
    z = np.array([rng.randint(-9, 9) for _ in range(b.N)]); k, f = sqkey(5, v, m, b.key, b.ix, z)
    if k[0] != 'X' and (b.key[0] != 'H' or True): items.append((k, b.value(z.astype(float)) * f))
items = [i for i in items if len(sys.argv) < 3 or i[0][0] == sys.argv[2]]; rng.shuffle(items); t0 = time.time(); bad = 0; n_ = {}
for k, r in items:
    if time.time() - t0 > 70: break
    ck = Checker(v, m, [(k, 1)]); mx = np.abs(r).max()
    for t in rng.sample(range(len(ty)), 12) + rng.choices(sorted(np.nonzero(r)[0]) or [0], k=6):
        s = float(sum(ck.score(c, a) for c, a in P[t])) * (24 // len(P[t]))
        if abs(s - r[t]) > 1e-9 * mx: bad += 1; print('BAD', k[:6], t, s, r[t]); break
    n_[k[0]] = n_.get(k[0], 0) + 1
print(v, 'keys compared', n_, 'bad', bad)
