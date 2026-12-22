"""Every row and every block of the actual certificates, one by one, on REAL non-2-colourable pair-covering hypergraphs (K != 41).
Rows/blocks do not contain K except the equalities (rebuilt with K=|H|) and N in cov (tested on real placements). Usage: gold41.py v..."""
import json, time
from fractions import Fraction as F
from common import *
def examples(v):
    out = []
    for name, F3, n, l in (("toft", FANO, 7, lift), ("K53", K53, 5, lift), ("AG9", AG9, 9, lift), ("fano6", FANO, 7, lift6)):
        H, w = l(F3, n)
        if w <= v:
            for seed in ((1, 2) if name == "toft" else (1,)):
                G = cover(H, w, v, seed)
                if len(G) <= 135: out.append((name + "/%d" % seed, sorted(G, key=sorted)))
    return out
def cov_real(H, v, o, seed, reps=20000):
    """cover rows on real placements: covering property, total <= K'-ceil(sb/6), and p >= 0 whenever total <= N(41)"""
    h, s = o["h"], o["s"]; b = v - h - s; K = len(H); N1 = K + (-s * b // 6); N41 = 41 + (-s * b // 6); rng = np.random.default_rng(seed)
    A = np.zeros((K, v), np.int64)
    for i, e in enumerate(H): A[i, list(e)] = 1
    q = K41.cov_symmetrised(h, 2 * s == v - h, [(tuple(k), K41.num(c, "")) for k, c in o["p"]]); nc = 2 << h; H_ = 1 << h
    worst, mt, used = None, 0, 0
    for _ in range(reps):
        p = rng.permutation(v); fr, red, bl = p[:h], p[h:h + s], p[h + s:]
        U = A[:, fr] @ (1 << np.arange(h)); r = A[:, red].sum(1); bb = A[:, bl].sum(1); rel = (r == 0) | (bb == 0)
        x = [int(t) for t in np.bincount(np.where(bb == 0, U, U + H_)[rel], minlength=nc)]
        assert all(any((u & ~a) == 0 and x[u] or (u & a) == 0 and x[u + H_] for u in range(H_)) for a in range(H_)), "NOT COVERING"
        t = sum(x); assert t <= N1, "TOTAL"; mt = max(mt, t)
        if t <= N41:
            used += 1; val = 0
            for k, c in q.items():
                for i in k: c *= x[i]
                val += c
            assert val >= 0, ("p<0", x); worst = val if worst is None else min(worst, val)
    return "cov(h=%d,s=%d): %d placements covering, max total %d <= %d, p>=0 on the %d with total<=%d, min p %.3e" % (h, s, reps, mt, N1, used, N41, worst if used else float("nan"))
for v in map(int, sys.argv[1:]):
    t0 = time.time(); X = K41.Ctx(v, 41); ex = []
    for name, H in examples(v):
        assert covering(H, v) and noncol(H, v) and min(sum(x in e for e in H) for x in range(v)) >= X.dmin
        T = Tvec(X, H); K = len(H); X.K = K
        assert all(t <= K41.perm(K, d) for t, d in zip(T, X.d)) and T[X.one] == K, "Tmax"
        assert all(sum(c * T[X.index[m]] for m, c in K41.eq(X, s)) == 0 for s in X.types[3]), "EQ"; X.K = 41
        ex.append((name, H, T))
    cert = json.load(open(os.path.join(HERE, "../certs/c_%d_41.json" % v))); low = {}
    def put(fam, vals):
        for (name, H, T), z in zip(ex, vals):
            r = low.setdefault((fam, name), [0, z, 0]); r[0] += 1; r[1] = min(r[1], z); r[2] += z < 0
    real = K41.cov_test; K41.cov_test = lambda *a: None                # its positivity is tested elsewhere
    for i, o in enumerate(cert["rows"]):
        if o["f"] == "cov":
            for j, (name, H, T) in enumerate(ex): print("  v=%d %s K=%d %s" % (v, name, len(H), cov_real(H, v, o, 7 * i + j, 4000)), flush=True)
            continue
        y, form = K41.read_row(X, o, cert["covering"], str(i)); form = list(form)
        put(o["f"], [float(sum(c * T[X.index[m]] for m, c in form)) for _, _, T in ex])
    B = [K41.read_block(X, o, cert["covering"], str(i)) for i, o in enumerate(cert["blocks"])]
    res = []
    class Rec(list):                                                   # capture each block's vector: fold_blocks adds acc/den orbit by orbit
        pass
    for f, par, den, Z in B:
        if f == "loc": continue
        c = [F(0)] * X.n; K41.fold_blocks(X, [(f, par, den, Z)], c); put(f, [float(sum(a * b for a, b in zip(c, T) if a)) for _, _, T in ex])
    for mode in (0, 1):
        jobs = [(par[0], par[1], par[2], X.dmin if mode and par[0] == 1 else 1, Z, [0] * X.n) for f, par, den, Z in B if f == "loc" and par[3] == mode]
        dens = [den * K41.den_loc(X, *par[:3]) for f, par, den, Z in B if f == "loc" and par[3] == mode]
        if jobs: K41.loc_run(X, mode, jobs)
        for j, dn in zip(jobs, dens): put("loc%d" % mode, [float(F(sum(a * b for a, b in zip(j[5], T)), dn)) for _, _, T in ex])
    K41.cov_test = real
    for (fam, name), (n, mn, neg) in sorted(low.items()): print("  v=%d %-5s on %-8s K=%d: %4d tested, min %.3e, negative %d" % (v, fam, name, [len(H) for a, H, _ in ex if a == name][0], n, mn, neg))
    print("v=%d done %.0fs, negatives: %d" % (v, time.time() - t0, sum(x[2] for x in low.values())), flush=True)
