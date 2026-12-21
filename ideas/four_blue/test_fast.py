"""fast4.zvec (floats) against greedy4.zscore (exact integers) on random keys and patterns, n=5, v=21."""
import sys, os, random, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from math import factorial, prod
from itertools import combinations
from fast4 import Pat, zvec
from greedy4 import zscore, norm_key, cells_of, random_choice
P = Pat(5, int(sys.argv[1]) if len(sys.argv) > 1 else 21); rng = random.Random(3); K = 41; worst = 0
for trial in range(12):
    f = trial % 3; i = rng.randrange(5) if f == 2 else None; D = cells_of(f, 5, P.v, i)
    h = rng.randrange(1, 6)
    while True:
        word = tuple(rng.randrange(len(D)) for _ in range(h))
        if all(word.count(c) <= D[c] for c in range(len(D))): break
    b = tuple(rng.randrange(D[c] - word.count(c) + 1) for c in range(len(D)))
    fam = ['w2', 'w3'][trial % 2]
    key = norm_key(fam, f, i, b, word, random_choice(fam, f, h, rng)); t0 = time.time()
    z, sub = zvec(P, key, K); t1 = time.time() - t0
    for q in rng.sample(range(len(sub)), 25):
        g = tuple(int(x) for x in P.G[sub[q]]); ex = zscore(g, key, K) / prod(factorial(d) for d in D)
        worst = max(worst, abs(ex - z[q]) / max(1, abs(ex)))
    print(key[:5], "terms", "fast %.2fs" % t1, "rel err %.1e" % worst, flush=True)
