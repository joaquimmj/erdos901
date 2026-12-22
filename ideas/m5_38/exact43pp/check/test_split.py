"""Second case split 1.5 and rows 3.9 of SPEC43.md from the definition: random hypergraphs with T counted directly, every row sp (p,q) against g_p g_q; then the covering test of the rectangles against brute force on a small range."""
import itertools, os, random, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import check43 as C
rng = random.Random(4); n = 0
for v, K in ((8, 6), (9, 7), (12, 6)):
    X = C.Ctx(v, K)
    for _ in range(3):
        E = [set(e) for e in rng.sample(list(itertools.combinations(range(v), 5)), K)]; T = [0] * X.n
        for q in itertools.product(E, repeat=4):
            r = [sum(1 << i for i, e in enumerate(q) if x in e) for x in range(v)]; T[X.orb[tuple(r.count(u) for u in range(16))]] += 1
        T = [C.F(t, k) for t, k in zip(T, X.size)]
        L = sum(sum({x, y} <= e for e in E) ** 2 for x, y in itertools.combinations(range(v), 2)); N = [sum(len(e & f) == j for e in E for f in E) for j in range(6)]
        for _ in range(3):
            a, c = rng.randint(0, 2 * L), rng.randint(0, 40); b, d = rng.randint(a, 3 * L), rng.randint(c, 60); g = [L - a, b - L, N[4] - c, d - N[4]] + N
            for p in range(4):
                for q in range(p + 1, 10):
                    c_ = [C.F(0)] * X.n; y, form = C.read_row(X, {"f": "sp", "p": p, "q": q, "y": 1}, True, (a, b, c, d), "t"); C.fold_rows(X, [(y, form)], c_)
                    assert sum(s * t for s, t in zip(c_, T)) == g[p] * g[q], (v, p, q); n += 1
for bad, br in (({"f": "sp", "p": 2, "q": 2, "y": 1}, (0, 1, 0, 1)), ({"f": "sp", "p": 4, "q": 5, "y": 1}, (0, 1, 0, 1)), ({"f": "sp", "p": 0, "q": 1, "y": 1}, (0, 1)), ({"f": "sp", "p": 0, "q": 1, "y": -1}, (0, 1, 0, 1)), ({"f": "sp", "p": 0, "q": 1, "y": 1}, None)):
    try: C.read_row(X, bad, True, br, "t")
    except C.Reject: continue
    raise AssertionError(bad)
topL, topN = 10 * C.EDGES ** 2, C.EDGES ** 2; holes = 0
for _ in range(3000):                                              # rectangles on a coarse grid that includes both ends of the range
    xs, ys = [0, 5, 6, 9, topL + 1], [0, 3, 4, topN + 1]; cells = []
    for _ in range(rng.randint(1, 9)):
        i, j = sorted(rng.sample(range(5), 2)); k, l = sorted(rng.sample(range(4), 2)); cells.append((xs[i], xs[j] - 1, ys[k], ys[l] - 1))
    left = {(x, y) for x in xs[:-1] for y in ys[:-1]} - {(x, y) for x in xs[:-1] for y in ys[:-1] for r in cells if r[0] <= x <= r[1] and r[2] <= y <= r[3]}
    h = C.hole(cells); assert (h is None) == (not left) and (h is None or h in left), (cells, h, left); holes += h is not None
assert C.hole([]) == (0, 0) and C.hole([(0, topL, 0, topN - 1)]) == (0, topN) and C.hole([(0, topL - 1, 0, topN)]) == (topL, 0)
print("%d row values equal the definition; 3000 sets of rectangles, %d with a hole, all judged correctly" % (n, holes))
