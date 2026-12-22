"""Condition (iv) of SPEC43.md 3.6: random 5-uniform hypergraphs with every pair covered satisfy it for random weights and all their images under G,
and cover43 with weights agrees with brute force (h = 1)."""
import itertools, os, random, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import check43 as C

rng = random.Random(2); tests = 0; tight = 0


def weights(h, big=6):
    return [rng.randint(0, big) if rng.random() < .4 else 0 for _ in range(3 * h + 1 + h * (h - 1) // 2 + 4)]


for _ in range(60):
    v = rng.randint(9, 13); E = set(); P = set(itertools.combinations(range(v), 2))
    while P:
        p = rng.choice(sorted(P)); e = max((tuple(sorted(p + tuple(rng.sample([x for x in range(v) if x not in p], 3)))) for _ in range(20)), key=lambda e: sum(q in P for q in itertools.combinations(e, 2)))
        E.add(e); P -= set(itertools.combinations(e, 2))
    for _ in range(40):
        h = rng.randint(1, 3); s = rng.randint(1, v - h - 1); o = rng.sample(range(v), v); F, S, B = o[:h], set(o[h:h + s]), set(o[h + s:]); X = [0] * (2 << h)
        for e in E:
            U = sum(1 << i for i in range(h) if F[i] in e)
            if not B & set(e): X[U] += 1
            elif not S & set(e): X[(1 << h) + U] += 1
        for z in C.weight_images(h, s == len(B), weights(h)):
            g, r = C.weighted_pairs(h, s, len(B), len(E), -(-(v - 1) // 4), z); t = r - sum(a * x for a, x in zip(g, X))
            assert min(g) >= 0 and t >= 0; tests += 1; tight += t == 0
print("hypergraphs: %d inequalities hold, %d with equality" % (tests, tight))

# the conditions of the images are the images of the conditions
for _ in range(200):
    h, s = rng.randint(1, 3), rng.randint(2, 6); w = weights(h); G = C.cov_group(h, True)
    rows = {(tuple(g), r) for z in C.weight_images(h, True, w) for g, r in [C.weighted_pairs(h, s, s, 30, 3, z)]}
    assert rows == {(tuple(g[p[c]] for c in range(2 << h)), r) for g, r in rows for p in G}
print("images: ok")

n = bad = saved = 0
while n < 80 or saved < 5:
    s, b, K = rng.randint(2, 5), rng.randint(2, 5), rng.randint(9, 13); N = K + (-s * b // 6)
    if N < 1: continue
    a, c = rng.sample(range(4), 2); x, y = rng.randint(0, N), rng.randint(0, N); W = [weights(1) for _ in range(60)]
    p = [[(a, a), 2], [(a,), -4 * x], [(c, c), 2], [(c,), -4 * y], [(), 2 * x * x + 2 * y * y - 1]]          # negative only where X_a = x, X_c = y
    con = [C.weighted_pairs(1, s, b, K, -(-(s + b) // 4), z) for z in W]
    con += [([6 - (5 - u + (u & A)) * (u & B) for u in (0, 1)] + [6 - (u & A) * (5 - u + (u & B)) for u in (0, 1)], 6 * K - (s + A) * (b + B)) for A, B in ((0, 0), (1, 0), (0, 1))]
    want = any(sum(X) <= N and X[a] == x and X[c] == y and (X[0] or X[2] or X[3]) and (X[2] or X[0] or X[1]) and all(sum(g * z for g, z in zip(G, X)) <= r for G, r in con) for X in itertools.product(range(N + 1), repeat=4))
    got = C.cov_test(1, N, False, p, K, s, b, W) is not None; assert got == want, (s, b, K, a, x, c, y, W, got, want)
    n += 1; bad += got; saved += (C.cov_test(1, N, False, p, K, s, b) is not None) and not got
print("cover43 against brute force: %d agree, %d refused, %d accepted only thanks to the weights" % (n, bad, saved))
