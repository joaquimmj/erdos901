"""Blocks 4.7 (pp) of SPEC43.md against the definition: on random 5-uniform hypergraphs the form of a random vector z, evaluated at the exact
numbers T[o] of ordered quadruples of edges, equals  sum over x of (sum_p z_p N_p(x))^2  computed directly."""
import itertools, os, random, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import check43 as C

rng = random.Random(3)
for v, K in ((9, 6), (10, 7), (11, 5), (12, 6)):
    X = C.Ctx(v, K); E = [set(e) for e in rng.sample(list(itertools.combinations(range(v), 5)), K)]; T = [0] * X.n
    reg = [[sum(1 << i for i, e in enumerate(q) if x in e) for x in range(v)] for q in itertools.product(E, repeat=4)]
    for r in reg:
        T[X.orb[tuple(r.count(u) for u in range(16))]] += 1
    assert sum(T) == K ** 4
    T = [C.F(t, n) for t, n in zip(T, X.size)]                     # section 2: T[o] = number of quadruples of ONE ordered type of the orbit
    z = [rng.randint(-9, 9) for _ in range(6)]; c = [0] * X.n      # control of this normalisation with the older block B0
    C.fold_blocks(X, [C.read_block(X, {"f": "B0", "Y": [[1, [[i, a] for i, a in enumerate(z)]]]}, False, "control")], c)
    assert sum(a * t for a, t in zip(c, T)) == sum(z[len(e & f)] for e in E for f in E) ** 2, "control B0"
    for k in (1, 2, 3, 4) if v < 11 else (1, 2, 3):
        N = {}                                                     # x -> {pattern: number of ordered pairs of edges}
        for x in itertools.permutations(range(v), k):
            n = N[x] = {}
            for e, f in itertools.product(E, repeat=2):
                p = (len(e & f), tuple((y in e) + 2 * (y in f) for y in x)); n[p] = n.get(p, 0) + 1
        seen = sorted({p for n in N.values() for p in n}); one = {}
        for p in seen:
            one.setdefault(C.pair_code(p), p)                      # one key of each pair [i,d], [i,d*]
        z = {p: rng.randint(-9, 9) for p in one.values() if rng.random() < .8}
        block = {"f": "pp", "k": k, "Y": [[3, [[[p[0], list(p[1])], c] for p, c in z.items()]]]}
        c = [0] * X.n; C.fold_blocks(X, [C.read_block(X, block, False, "test")], c)
        want = 3 * sum(sum(c_ * n.get(p, 0) for p, c_ in z.items()) ** 2 for n in N.values()); got = sum(a * t for a, t in zip(c, T))
        assert got == want, (v, K, k, got, want)
        print("v=%d K=%d k=%d: %d keys, form = sum of squares = %d" % (v, K, k, len(z), want))
