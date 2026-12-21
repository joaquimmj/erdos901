"""Exactness of the quadruple decomposition: for small hypergraphs (any edge size), the sum of the ordered-pattern
scores of greedy4.zscore over all ordered quadruples of distinct edges equals (K-f)_(4-f) times the exhaustive
sum, over the fixed tuples and all within-cell permutations, of errors + sum phi - 1 computed by brute.py."""
import sys, os, random
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from itertools import permutations, combinations
from greedy4 import zscore, norm_key, fall, random_choice
from brute import exhaustive, cells
rng = random.Random(int(sys.argv[1]) if len(sys.argv) > 1 else 0)
def pattern(H, q, v):
    g = [0] * 16
    for x in range(v): g[sum(1 << k for k, r in enumerate(q) if x in H[r])] += 1
    return tuple(g)
ok = bad = 0
for trial in range(int(sys.argv[2]) if len(sys.argv) > 2 else 12):
    n = 3; v = rng.choice([7, 8]); K = rng.randrange(5, 9)
    H = []
    while len(H) < K:
        e = frozenset(rng.sample(range(v), n))
        if e not in H: H.append(e)
    f = rng.randrange(3)
    if f == 2:
        E, F = rng.sample(range(K), 2); i = len(H[E] & H[F]); D = (v - 2 * n + i, n - i, n - i, i)
    else: i = None; D = (v,) if f == 0 else (v - n, n)
    h = rng.randrange(1, 5)
    while True:
        word = tuple(rng.randrange(len(D)) for _ in range(h))
        if all(word.count(c) <= D[c] for c in range(len(D))): break
    b = tuple(rng.randrange(D[c] - word.count(c) + 1) for c in range(len(D)))
    fam = rng.choice(['w2', 'w3'])
    key = norm_key(fam, f, i, b, word, random_choice(fam, f, h, rng))
    lhs = sum(zscore(pattern(H, q, v), key, K) for q in permutations(range(K), 4))
    rhs = 0
    for fx in permutations(range(K), f):
        if f == 2 and len(H[fx[0]] & H[fx[1]]) != i: continue
        rhs += exhaustive(H, list(fx), key, v)
    rhs *= fall(K - f, 4 - f)
    print(key[:5], K, v, lhs == rhs, lhs, rhs, flush=True)
    ok += lhs == rhs; bad += lhs != rhs
print("ok", ok, "bad", bad)
