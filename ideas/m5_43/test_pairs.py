"""Condition (iii) of SPEC42.md 3.6, tested from its definition: random 5-uniform hypergraphs with every pair covered, random placements, every partial colouring; and the same numbers as cover42.cpp uses (a cover row that is negative exactly at a forbidden X is accepted, and refused when the bound allows it)."""
import itertools, os, random, subprocess, sys, tempfile
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import check42 as C

def rows(h, s, b, K):
    H = 1 << h; n = lambda x: bin(x).count("1")
    return [([6 - (5 - n(U) + n(U & A)) * n(U & B) for U in range(H)] + [6 - n(U & A) * (5 - n(U) + n(U & B)) for U in range(H)], 6 * K - (s + n(A)) * (b + n(B))) for A in range(H) for B in range(H) if not A & B]

rng = random.Random(1); tests = tight = 0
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
        for w, r in rows(h, s, len(B), len(E)):
            t = r - sum(a * x for a, x in zip(w, X)); assert t >= 0; tests += 1; tight += t == 0
print("hypergraphs: %d inequalities hold, %d with equality" % (tests, tight))

# p = (X_a - x)^2 + (X_b - y)^2 - 1/2 is negative only where X_a = x, X_b = y: refused iff some such X satisfies (i), (ii), (iii)   (h = 1)
def brute(s, b, K, a, x, c, y):
    N = K + (-s * b // 6)
    for X in itertools.product(range(N + 1), repeat=4):
        if sum(X) <= N and X[a] == x and X[c] == y and (X[0] or X[2] or X[3]) and (X[2] or X[0] or X[1]) and all(sum(p * q for p, q in zip(w, X)) <= r for w, r in rows(1, s, b, K)):
            if (X[0] or X[2] or X[3]) and (X[0] or X[1] or X[2]): return True
    return False
n = bad = 0
for _ in range(60):
    s, b, K = rng.randint(2, 5), rng.randint(2, 5), rng.randint(9, 13); N = K + (-s * b // 6)
    if N < 1: continue
    a, c = rng.sample(range(4), 2); x, y = rng.randint(0, N), rng.randint(0, N)
    p = [[(a, a), 2], [(a,), -4 * x], [(c, c), 2], [(c,), -4 * y], [(), 2 * x * x + 2 * y * y - 1]]
    got = C.cov_test(1, N, False, p, K, s, b) is not None; want = brute(s, b, K, a, x, c, y); assert got == want, (s, b, K, a, x, c, y, got, want); n += 1; bad += got
print("cover42 against brute force: %d agree, %d refused" % (n, bad))
