"""Cross-check: the plain option of greedy4 reproduces the manuscript's path test as evaluated by our own
checker ../veille/check41.py (independent code, written earlier from the text)."""
import sys, os, random
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)) + '/../veille')
from check41 import Checker
from greedy4 import zscore, norm_key, cells_of
from types4 import ordered_patterns, permute
n, v, K = 5, 21, 41
P = ordered_patterns(n, v); rng = random.Random(1); bad = 0; tested = 0
for trial in range(6):
    i = rng.randrange(5); D = cells_of(2, n, v, i)
    while True:
        word = tuple(rng.randrange(4) for _ in range(rng.randrange(1, 5)))
        b = tuple(rng.randrange(D[c] - word.count(c) + 1) if D[c] >= word.count(c) else -1 for c in range(4))
        if min(b) >= 0: break
    key = norm_key('w2', 2, i, b, word, {})
    ck = Checker(v, K, [(['path', i, *b, *word], 1)])
    for g in rng.sample([g for g in P if g[3] + g[7] + g[11] + g[15] == i], 60):
        c = tuple(g[m] + g[m | 8] for m in range(8)); a = tuple(g[m | 8] for m in range(8))
        g2 = permute(g, (0, 1, 3, 2))               # the two orientations of the (G,H) term differ: compare G<->H sums
        c2 = tuple(g2[m] + g2[m | 8] for m in range(8)); a2 = tuple(g2[m | 8] for m in range(8))
        x = ck.score(c, a) + ck.score(c2, a2); y = zscore(g, key, K) + zscore(g2, key, K); tested += 1
        if x != y: bad += 1; print("MISMATCH", key, g, x, y)
print("tested", tested, "mismatches", bad)
