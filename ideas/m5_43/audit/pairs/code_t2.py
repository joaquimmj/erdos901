# end to end through read_row with the real v, K: a row negative only at one orbit; + rows of the stored certificates; + classes of row_cov = classes of (iii) on real hypergraphs
from ref import *
import json
rng = random.Random(5); CTX = {}
class Fake:           # read_row needs only v, K before the form is generated
    def __init__(s, v, K): s.v, s.K = v, K
def inv(h, exch):
    G = group(h, exch); n = 2 << h
    return [[(c,) for c in o] for o in {frozenset(g[c] for g in G) for c in range(n)}] + [list(o) for o in {frozenset(tuple(sorted((g[a], g[b]))) for g in G) for a in range(n) for b in range(a, n)}]
C._helper[:] = [ORIG, None]
def accepted(v, K, h, s, p, th=2):
    C.THREADS = th
    try: C.read_row(Fake(v, K), {"f": "cov", "h": h, "s": s, "p": [[list(k), str(c)] for k, c in p], "y": 1}, True, "t"); return True
    except C.Reject as e: assert "polynomial negative" in str(e), e; return False
n = collections.Counter(); t0 = time.time()
while time.time() - t0 < 200:
    K = rng.choice([42, 43]); v = rng.randint(18, 29); h = rng.choice([1, 1, 2]); s = rng.randint(3, v - h - 3); b = v - h - s; N = bigN(K, s, b)
    if N > (36 if h == 1 else 17): continue
    exch = s == b; X = compositions(2 << h, N); cov, iii = conditions(h, K, s, b, X); adm = cov & np.logical_and.reduce(list(iii.values()))
    c2, i2 = conditions(h, K, b, s, X); adm2 = c2 & np.logical_and.reduce(list(i2.values()))        # colours swapped
    c3, i3 = conditions(h, 85 - K, s, b, X); adm3 = c3 & np.logical_and.reduce(list(i3.values()))   # the other K
    what, sel = rng.choice([("adm, not if s,b swapped", adm & ~adm2), ("not adm, but if s,b swapped", adm2 & ~adm), ("adm, not for the other K", adm & ~adm3), ("not adm, but for the other K", adm3 & ~adm), ("excluded by (iii)", cov & ~adm), ("adm", adm)])
    idx = np.flatnonzero(sel)
    if not len(idx): continue
    x = X[rng.choice(idx)]; d = collections.Counter(); val = np.zeros(len(X), np.int64)
    for m in inv(h, exch):
        t = sum(int(np.prod([x[c] for c in k])) for k in m); u = sum(np.prod(X[:, list(k)], axis=1) for k in m) - t; val += 2 * u * u
        for k in m:
            d[tuple(sorted(k))] -= 4 * t
            for l in m: d[tuple(sorted(k + l))] += 2
        d[()] += 2 * t * t
    val -= 1; d[()] -= 1; want = not (val[adm] < 0).any()
    got = {accepted(v, K, h, s, list(d.items()), th) for th in (1, 2, 5)}; assert got == {want}, (K, v, h, s, x, got, want)
    n[what, "s=b" if exch else "s!=b", "ACCEPT" if want else "refuse"] += 1
for k in sorted(n): print(k, n[k])
M = os.path.abspath("../..")
for f, K in (("exact42/certs/c_26_42.json", 42), ("exact43/certs/c_28_43.json", 43), ("exact43/certs/c_18_43.json", 43)):
    c = json.load(open(M + "/" + f)); v = c["v"]
    for r in c["rows"]:
        if r["f"] != "cov": continue
        h, s = r["h"], r["s"]; b = v - h - s; N = bigN(K, s, b)
        if N > (31 if h == 1 else 18): continue
        X = compositions(2 << h, N); cov, iii = conditions(h, K, s, b, X); adm = cov & np.logical_and.reduce(list(iii.values()))
        p = [(tuple(k), F(z)) for k, z in r["p"]]; q = C.lcm; den = 1
        for _, z in p: den = q(den, z.denominator)
        p = [(k, int(z * den)) for k, z in p]; val = values(h, s == b, p, X)
        print(f, "h=%d s=%d b=%d N=%d" % (h, s, b, N), "min on admissible", min(val[adm]), "| negative at", int((val[cov] < 0).sum()), "X that only (iii) excludes; checker accepts:", accepted(v, K, h, s, p), flush=True)
# hypergraphs: E[X^k] by placements = row_cov; all placements satisfy the reference conditions
for v, h in ((9, 1), (9, 2), (10, 1)):
    for rep in range(2):
        P = set(itertools.combinations(range(v), 2)); E = set()
        while P:
            e = max((tuple(sorted(rng.sample(range(v), 5))) for _ in range(30)), key=lambda e: sum(z in P for z in itertools.combinations(e, 2))); E.add(e); P -= set(itertools.combinations(e, 2))
        E = [set(e) for e in E]; K = len(E); ctx = C.Ctx(v, K); T = [collections.Counter() for _ in range(4)]
        for r in (1, 2, 3):
            for t in itertools.product(E, repeat=r):
                m = [0] * (1 << r)
                for x in range(v): m[sum(1 << i for i in range(r) if x in t[i])] += 1
                T[r][tuple(m)] += 1
        for s in (2, 3, v - h - 2):
            b = v - h - s; Xs = []
            for fr in itertools.permutations(range(v), h):
                rest = [x for x in range(v) if x not in fr]
                for red in itertools.combinations(rest, s):
                    bl = set(rest) - set(red); x = [0] * (2 << h)
                    for e in E:
                        U = sum(1 << t for t in range(h) if fr[t] in e)
                        if not e & bl: x[U] += 1
                        elif not e & set(red): x[(1 << h) + U] += 1
                    Xs.append(x)
            Xs = np.array(Xs); _, iii = conditions(h, K, s, b, Xs); assert all(m.all() for m in iii.values())
            for _ in range(12):
                k = tuple(rng.choices(range(2 << h), k=rng.randint(1, 3))); direct = F(int(np.prod(Xs[:, list(k)], axis=1).sum()), len(Xs))
                form = sum((c * T[len(k)][m] for m, c in C.row_cov(ctx, h, s, [(k, 1)]) if m), F(0)); assert direct == form, (v, h, s, k)
        print("hypergraph v=%d K=%d h=%d: (iii) holds at all placements, 36 moments E[X^k] = row_cov exactly" % (v, K, h), flush=True)
