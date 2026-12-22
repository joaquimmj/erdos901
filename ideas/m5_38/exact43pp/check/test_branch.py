"""Rows 3.8 and the case split 1.5 of SPEC43.md, tested from the definition: random hypergraphs with K edges, T counted directly, every row evaluated with the generator of check43.py and compared with (L-a)(b-L), (L-a)N_j, (b-L)N_j; then the test that the intervals cover 0..10K^2."""
import itertools, os, random, sys
from fractions import Fraction as F
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import check43 as C
rng = random.Random(2); n = 0
for v, K in ((9, 5), (11, 7), (13, 8)):
    X = C.Ctx(v, K)
    for _ in range(3):
        E = rng.sample(list(itertools.combinations(range(v), 5)), K); T = {}
        for r in (1, 2, 3, 4):
            for t in itertools.product(E, repeat=r):
                m = [0] * (1 << r)
                for x in range(v): m[sum(1 << i for i in range(r) if x in t[i])] += 1
                T[tuple(m)] = T.get(tuple(m), 0) + 1
        orb = [0] * X.n
        for m, x in T.items():
            if len(m) == 16: orb[X.index[m]] = x
        cod = {}
        for e in E:
            for p in itertools.combinations(e, 2): cod[p] = cod.get(p, 0) + 1
        L = sum(x * x for x in cod.values()); N = [sum(len(set(e) & set(f)) == j for e in E for f in E) for j in range(6)]; assert L <= 10 * K * K
        for _ in range(4):
            a = rng.randint(0, 2 * L); b = rng.randint(a, 3 * L)
            for t in (0, 1, 2):
                for j in range(-1, 6 if t else 0):
                    want = (L - a) * (b - L) if t == 0 else ((L - a) if t == 1 else (b - L)) * (N[j] if j >= 0 else 1); g = list(C.row_br(X, t, j, a, b))
                    assert sum(x * (T.get(m, 0) if m else 1) for m, x in g) == want                       # on ordered types
                    c = [F(0)] * X.n; C.fold_rows(X, [(F(1), g)], c); assert sum(x * y for x, y in zip(c, orb)) == want; n += 1   # folded on orbits
top = 10 * C.EDGES ** 2
for iv, w in (([(0, top)], None), ([(0, 5), (6, top)], None), ([(6, top), (0, 5)], None), ([(0, 5), (7, top)], 6), ([(1, top)], 0), ([(0, top - 1)], top), ([], 0), ([(0, 9), (3, 5), (10, top)], None)): assert C.gap(iv) == w, (iv, w, C.gap(iv))
print("case-split rows: %d values equal the definition; interval test fine" % n)
