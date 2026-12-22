#!/usr/bin/env python3
"""Tests of check41.py (standard library only):  python3 test_check41.py [seed]
1 test vectors of SPEC41 section 10 and type counts; 2 every family against its definition on random small hypergraphs, exact equality;
3 the inequalities of the order rows; 4 every family is >= 0 on a real non-2-colourable hypergraph (51 edges, all pairs covered);
5 the enumeration helper against a plain Python enumeration; 6 malformed or wrong certificates are rejected."""
import copy, json, math, os, random, subprocess, sys, tempfile, time
from collections import Counter
from decimal import Decimal, getcontext
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, permutations, product
import check41 as K41
from check41 import Ctx, Reject

rnd = random.Random(int(sys.argv[1]) if len(sys.argv) > 1 else 1)
HERE = os.path.dirname(os.path.abspath(__file__))
TOY = os.path.join(HERE, "..", "toy_10_41.json")
t00 = time.time()


def say(*a):
    print("[%5.0fs]" % (time.time() - t00), *a, flush=True)


nonzero = Counter()                       # comparisons with a nonzero common value, by family


def eq(a, b, what):
    nonzero[what] += a != 0
    if a != b:
        sys.exit("FAILED %s: %s != %s" % (what, a, b))


def ok(cond, what):
    if not cond:
        sys.exit("FAILED " + what)


def mean(l):
    l = list(l)
    return sum(l, F(0)) / len(l)


def typ(v, edges):
    m = [0] * (1 << len(edges))
    for x in range(v):
        m[sum(1 << i for i, e in enumerate(edges) if x in e)] += 1
    return tuple(m)


def Tvector(X, H):
    tot = [0] * X.n
    for q in combinations_with_replacement(H, 4):
        n = 24
        for c in Counter(q).values():
            n //= math.factorial(c)
        tot[X.orb[typ(X.v, q)]] += n
    for t, s in zip(tot, X.size):
        eq(t % s, 0, "orbit size")
    return [t // s for t, s in zip(tot, X.size)]


def dot(X, T, rows=(), blocks=()):
    c = [F(0)] * X.n
    K41.fold_rows(X, rows, c)
    K41.fold_blocks(X, blocks, c)
    return sum(a * b for a, b in zip(c, T))


def rand_Z(keys, rank=2):
    ts = [(rnd.randint(1, 5), {k: rnd.randint(-3, 3) for k in keys}) for _ in range(rank)]
    Z = {(p, q): sum(w * z[p] * z[q] for w, z in ts) for p in keys for q in keys}
    return ts, Z


OCC = [x for x in product(range(6), repeat=4) if sum(x) == 5]


# ------------------------------------------------------------------------------------------------ 1
def entries(X, gen, den, m):
    return {(p, q): F(n, den) for mm, n, p, q in gen if mm == m}


def vectors():
    X = Ctx(23, 41)
    for v in K41.COUNTS:
        eq(Ctx(v, 41).counts(), K41.COUNTS[v], "counts")
    m = (11, 1, 1, 1, 2, 1, 1, 0, 1, 1, 1, 1, 1, 0, 0, 0)
    a = (12, 2, 2, 2, 3, 1, 1, 0)
    o = X.orb[m]
    eq((X.size[o], X.d[o]), (4, 4), "orbit")
    row = lambda g, t: sum(c for mm, c in g if mm == t)
    eq(row(K41.row_P(X, a, (5, 1, 1, 1, 1, 1, 1, 0)), m), F(19, 288), "P")
    eq(row(K41.row_D(X, a, 0), m), F(1, 12), "D")
    eq(row(K41.row_C(X, a, 0, 1), m), F(1, 24), "C")
    eq(row(K41.row_dist(X, m), a), 288, "dist")
    eq(row(K41.row_path(X, 2, (6, 1, 1, 0), (0, 0, 1)), m), F(89, 49140), "path 4")
    eq(row(K41.row_path(X, 2, (6, 1, 1, 0), (0, 0, 1)), a), F(2, 91), "path 3")
    for k, t, w in (((1, 5), (14, 4, 4, 1), F(1, 7429)), ((0, 1, 2), a, F(3, 7436429)), ((0, 1, 2, 3), m, F(1, 178474296))):
        eq(row(K41.row_cov(X, 2, 10, [(k, F(1))]), t), w, "cov")
    d = (15, 3, 3, 2)
    e = ((3, 1, 1, 0), (2, 1, 1, 1))
    eq(entries(X, K41.block_A(X, d, (0, 1)), K41.den_A(X, d, (0, 1)), m), {e: F(-1, 5)}, "A")
    eq(entries(X, K41.block_G1(X, d, (2, 1, 0, 0)), K41.den_G1(X, d, (2, 1, 0, 0)), m), {e: F(11, 49140)}, "G1")
    b = entries(X, K41.block_B1(X), 23, m)
    eq((b[(2, 0), (1, 0)], b[(2, 0), (1, 1)], b[(2, 1), (1, 0)], sum(b.values())), (F(-2, 23), F(-8, 23), F(-3, 23), F(-2, 23)), "B1")
    g = {}
    for mm, n, p, q in K41.block_panel(X, 2, 10):
        if mm == m:
            g[p, q] = g.get((p, q), 0) + F(n, K41.den_panel(X, 2, 10))
    eq((len(g), sum(g.values()), g[(0, 1), (1, 0)]), (46, F(43, 104006), F(5, 2704156)), "panel")

    class Rec(dict):                      # records the keys asked for; loc through its real entry point, restricted to m
        def get(self, k, d=None):
            return 1 if k == self.k else 0

    def loc(s, e, R, mode):
        Y = copy.copy(X)
        Y.types = [[], [], [], [], [m]]
        out = {}
        for k in ((x, y) for x in OCC for y in OCC):
            Z = Rec()
            Z.k = k
            acc = [0] * X.n
            K41.loc_run(Y, mode, [(s, e, R, 1, Z, acc)])
            if acc[o]:
                out[k] = F(acc[o], K41.den_loc(X, s, e, R))
        return out
    l = loc(11, 2, (1,), 0)
    # the 34 of the specification counts the entries reached, some of them with factor 0: count them with R = {}
    eq((len(loc(11, 2, (), 0)), sum(l.values()), l[(0, 1, 3, 1), (0, 1, 4, 0)]), (34, F(-7, 1020), F(-1, 26520)), "loc mode 0")
    l = loc(2, 1, (), 1)
    eq((len(l), sum(l.values()), l[(2, 1, 1, 1), (4, 1, 0, 0)]), (6, F(1, 15), F(1, 90)), "loc mode 1")
    say("test vectors of the specification: ok")


# ------------------------------------------------------------------------------------------------ 2: definitions, from section 3 and 4
def f_of(H, S):
    return sum(e <= S or not e & S for e in H)


def regions(v, edges):
    r = [[] for _ in range(1 << len(edges))]
    for x in range(v):
        r[sum(1 << i for i, e in enumerate(edges) if x in e)].append(x)
    return r


def tensor(J, cells):
    """tensor product of the centred indicators of J in the cells, as a list"""
    out = [F(1)]
    for c in cells:
        mu = F(sum(x in J for x in c), len(c))
        out = [a * ((x in J) - mu) for a in out for x in c]
    return out


def norm2(H, cells, R, ts):
    """sum_l omega_l | sum_J z_l[occupancy of J] tensor(J) |^2"""
    data = [(tuple(sum(x in J for x in c) for c in cells), tensor(J, [cells[q] for q in R])) for J in H]
    tot = F(0)
    for w, z in ts:
        tot += w * sum(sum(z[k] * t[i] for k, t in data) ** 2 for i in range(len(data[0][1])))
    return tot


def placements(v, h, s):
    for fr in permutations(range(v), h):
        rest = [x for x in range(v) if x not in fr]
        for red in combinations(rest, s):
            yield fr, frozenset(red), frozenset(rest) - set(red)


def cov_X(H, h, fr, red, blue):
    X = [0] * (2 << h)
    for e in H:
        U = sum(1 << t for t in range(h) if fr[t] in e)
        out = e - set(fr)
        if out <= red:
            X[U] += 1
        elif out <= blue:
            X[(1 << h) + U] += 1
    return X


def chain_count(H, red, blue, x):
    """left side of the chain lemma for the ordered free vertices x"""
    n = sum(e <= red for e in H) + sum(e <= blue for e in H)
    for j, xj in enumerate(x):
        lo, hi = red | set(x[:j]), blue | set(x[j + 1:])
        As = [e for e in H if xj in e and e - {xj} <= lo]
        Gs = [e for e in H if xj in e and e - {xj} <= hi]
        n += sum(A & G == {xj} for A in As for G in Gs)
    return n


def ord_value(X, H, k, G, L1, L2, kind):
    """upper bound of 3.7 minus 1, summed over e0, straight from the text (exact cell weights by integration)"""
    def integral(poly, a, b):             # poly in t: coefficient list
        return sum(c * (F(b) ** (i + 1) - F(a) ** (i + 1)) / (i + 1) for i, c in enumerate(poly))

    def W(j, a, b):
        p = [F((-1) ** i * math.comb(3 - j, i)) for i in range(4 - j)]      # (1-t2)^(3-j)
        lo, hi = F(b, G), F(b + 1, G)
        if a < b:
            return integral(p, lo, hi) / G
        return integral([F(0)] + p, lo, hi) - lo * integral(p, lo, hi)      # weight t2 - a/G
    tan = lambda L, t: (lambda A, B: (F(A, K41.ONE_), [F(x, K41.ONE_) for x in B]))(*K41.tangent(L, t))
    tot = F(0)
    for e0 in H:
        part = []
        for P in map(frozenset, combinations(sorted(e0), k)):
            s = F(-1)
            for f in H:
                if f & P or f == e0:
                    continue
                j, free = len(f & e0), sorted(f - e0)
                E = {y: [e for e in H if e & f == {y} and e & e0 <= P] for y in free}
                lin = lambda A, B, Es, zs: A + sum(max(B[4 - len(e & e0) - z], B[4 - len(e & e0)]) for e, z in zip(Es, zs))
                zero = lambda Es: [0] * len(Es)
                if j == 4:
                    for a in range(G):
                        s += lin(*tan(L1[4][a], F(a + 1, G)), E[free[0]], zero(E[free[0]])) / G
                    continue
                for y1, y2 in permutations(free, 2):
                    for a in range(G):
                        for b in range(a, G):
                            t1 = F(a + 1, G)
                            kd = kind[j][a][b - a]
                            if kd == "0":
                                bd = F(1)
                            else:
                                u1 = bd = lin(*tan(L1[j][a], t1), E[y1], zero(E[y1]))
                                if kd == "2":
                                    A2, B2 = tan(L2[j][b], F(b + 1, G))
                                    g0 = lin(A2, B2, E[y2], zero(E[y2]))
                                    bd = u1 * g0
                                    for e in E[y1]:
                                        q = F(K41.up(t1 ** (4 - len(e & e0))), K41.ONE_)
                                        bd += q * (lin(A2, B2, E[y2], [len((e & e2) - e0) for e2 in E[y2]]) - g0)
                            s += W(j, a, b) * bd
            part.append(s)
        tot += mean(part)
    return tot


def brute(v, K, rounds):
    X = Ctx(v, K)
    nonzero.clear()
    all5 = list(map(frozenset, combinations(range(v), 5)))
    V = frozenset(range(v))
    for _ in range(rounds):
        H = rnd.sample(all5, K)
        T = Tvector(X, H)
        E = lambda rows: dot(X, T, [(F(1), rows)])
        y = lambda f, par, Z, den=1: dot(X, T, (), [(f, par, den, Z)])
        triples = list(product(H, repeat=3))
        for s in rnd.sample(X.types[3], 5) + [typ(v, t) for t in rnd.sample(triples, 5)]:
            eq(E(K41.eq(X, s)), 0, "eq")
        for _ in range(4):
            a = typ(v, rnd.choice(triples))
            c = tuple(rnd.randint(0, z) for z in a)
            r, t = rnd.choice([(r, t) for r in range(8) for t in range(8) if a[r] * (a[t] - (r == t)) > 0])
            P = D = Cc = F(0)
            for tr in triples:
                if typ(v, tr) == a:
                    R = regions(v, tr)
                    P += mean(f_of(H, frozenset(sum(S, ()))) - 1 for S in product(*(combinations(R[q], c[q]) for q in range(8))))
                    D += mean(sum(x in e for e in H) - X.dmin for x in R[r])
                    Cc += mean(sum(x in e and z in e for e in H) - 1 for x in R[r] for z in R[t] if x != z)
            eq(E(K41.row_P(X, a, c)), P, "P")
            eq(E(K41.row_D(X, a, r)), D, "D")
            eq(E(K41.row_C(X, a, r, t)), Cc, "C")
            q = tr[:0] + tuple(rnd.choice(H) for _ in range(4))
            m = typ(v, q)
            s3 = tuple(m[i] + m[i + 8] for i in range(8))
            tot = 0
            for tr in triples:             # W counted by enumeration of the 5-sets
                if typ(v, tr) == s3:
                    good = [e for e in all5 if typ(v, tr + (e,)) == m]
                    tot += sum(e not in H for e in good)
            eq(E(K41.row_dist(X, m)), tot, "dist")
        # path
        for i in range(max(0, 10 - v), 6):
            D4 = (v - 10 + i, 5 - i, 5 - i, i)
            if math.prod(map(math.factorial, D4)) > 3000:
                continue
            z = [rnd.randint(0, d) for d in D4]
            b = tuple(rnd.randint(0, q) for q in z)
            w = [q for q in range(4) for _ in range(z[q] - b[q])]
            rnd.shuffle(w)
            tot = F(0)
            for A in H:
                for B in H:
                    if len(A & B) == i:
                        R = regions(v, (A, B))
                        n = 0
                        cnt = 0
                        for order in product(*(permutations(r) for r in R)):
                            pos = list(b)
                            x = []
                            for c in w:
                                x.append(order[c][pos[c]])
                                pos[c] += 1
                            red = frozenset(u for q in range(4) for u in order[q][:b[q]])
                            blue = frozenset(u for q in range(4) for u in order[q][z[q]:])
                            n += chain_count(H, red, blue, x) - 1
                            cnt += 1
                        tot += F(n, cnt)
            eq(E(K41.row_path(X, i, b, tuple(w))), tot, "path")
        # cov
        for h in (1, 2, 3):
            for s in {rnd.randint(1, v - h - 1), (v - h) // 2}:
                p = [(tuple(rnd.randrange(2 << h) for _ in range(rnd.randint(0, 4))), F(rnd.randint(-9, 9), rnd.randint(1, 5))) for _ in range(12)]
                p.append(((), F(3, 7)))
                val = lambda x, p: sum(c * math.prod(x[i] for i in k) for k, c in p)
                pl = [cov_X(H, h, *q) for q in placements(v, h, s)]
                want = mean(val(x, p) for x in pl)
                eq(E(K41.row_cov(X, h, s, p)), want, "cov")
                sym = K41.cov_symmetrised(h, 2 * s == v - h, p)
                eq(mean(val(x, sym.items()) for x in pl) * val([1] * 16, p), want * val([1] * 16, sym.items()), "cov symmetrised")
        # A, G1
        pairs = list(product(H, repeat=2))
        for _ in range(3):
            d = typ(v, rnd.choice(pairs))
            R = tuple(q for q in range(4) if d[q] and rnd.random() < .5)
            ts, Z = rand_Z(OCC)
            same = [regions(v, p) for p in pairs if typ(v, p) == d]
            eq(y("A", (d, R), Z), sum(norm2(H, c, R, ts) for c in same), "A")
            while True:
                n = tuple(rnd.randint(0, min(2, d[q] // 2)) for q in range(4))
                if math.prod(math.perm(d[q], 2 * n[q]) for q in range(4)) <= 3000:
                    break
            tot = F(0)
            for c in same:
                keys = [tuple(len(J & set(r)) for r in c) for J in H]
                acc = cnt = 0
                for pts in product(*(permutations(c[q], 2 * n[q]) for q in range(4))):
                    g = [math.prod((u in J) - (w in J) for z in pts for u, w in zip(z[::2], z[1::2])) for J in H]
                    acc += sum(w * sum(z[k] * x for k, x in zip(keys, g)) ** 2 for w, z in ts)
                    cnt += 1
                tot += F(acc, cnt * 2 ** sum(n))
            eq(y("G1", (d, n), Z), tot, "G1")
        # B0, B1
        ts, Z = rand_Z(range(6))
        eq(y("B0", (), Z), sum(w * sum(z[len(a & b)] for a, b in pairs) ** 2 for w, z in ts), "B0")
        ts, Z = rand_Z([(i, p) for i in range(6) for p in (0, 1)])
        tot = F(0)
        for w, z in ts:
            vec = [F(0)] * v
            for a, b in pairs:
                for p, I in ((0, a & b), (1, a - b)):
                    for x in range(v):
                        vec[x] += z[len(a & b), p] * ((x in I) - F(len(I), v))
            tot += w * sum(x * x for x in vec)
        eq(y("B1", (), Z), tot, "B1")
        # loc, several blocks at once as in the checker
        for mode in (0, 1):
            blocks, tot = [], F(0)
            for _ in range(3):
                while True:
                    s, e = (rnd.randint(0, v) if mode == 0 else rnd.randint(1, 2)), rnd.randint(0, 5)
                    size = K41.loc_sizes(v, s, e)
                    if min(size) >= 0:
                        break
                R = tuple(q for q in range(4) if size[q] and rnd.random() < .5)
                ts, Z = rand_Z(OCC, 1)
                blocks.append(("loc", (s, e, R, mode), 7, Z))
                for E0 in H:
                    l = []
                    for S in map(frozenset, combinations(range(v), s)):
                        if len(S & E0) == e:
                            if mode == 0:
                                w = f_of(H, S) - 1
                            else:
                                w = sum(S <= g for g in H) - (X.dmin if s == 1 else 1)
                            l.append(w * norm2(H, [sorted(V - E0 - S), sorted(E0 - S), sorted(S - E0), sorted(E0 & S)], R, ts) if w else F(0))
                    tot += mean(l) / 7
            eq(dot(X, T, (), blocks), tot, "loc mode %d" % mode)
        # panel
        for h in (1, 2, 3):
            s = rnd.randint(0, v - h)
            ts, Z = rand_Z([(a, k) for a in range(6) for k in range(1 << h)])
            tot = cnt = 0
            for fr, red, blue in placements(v, h, s):
                cnt += 1
                B = chain_count(H, red, blue, fr) - 1
                if B:
                    keys = [(len(J & red), sum(1 << j for j in range(h) if fr[j] in J)) for J in H]
                    tot += B * sum(w * sum(z[k] for k in keys) ** 2 for w, z in ts)
            eq(y("panel", (h, s), Z), F(tot, cnt), "panel")
        # ord
        k, G = rnd.randint(1, 4), rnd.randint(1, 3)
        par = rand_ord(G)
        eq(E(K41.row_ord(X, k, G, *par)), ord_value(X, H, k, G, *par), "ord")
    say("definitions, v=%d K=%d, %d hypergraphs: every family equal; nonzero comparisons" % (v, K, rounds), dict(nonzero))


def brute_ord(v, K, rounds):
    """hypergraphs containing a planted quadruple (e0, f, e1, e2) of the kind counted by phi_4 of the order rows"""
    X = Ctx(v, K)
    plant = [m for m in X.types[4] if m[6] == m[10] == 1 and m[7] == m[11] == m[14] == m[15] == 0 and m[3] <= 3]
    seen = set()
    for _ in range(rounds):
        m = rnd.choice(plant)
        x = [u for u in range(16) for _ in range(m[u])]
        H = [frozenset(i for i in range(v) if x[i] >> e & 1) for e in range(4)]
        while len(H) < K:
            e = frozenset(rnd.sample(range(v), 5))
            if e not in H:
                H.append(e)
        T = Tvector(X, H)
        k, G = rnd.randint(min(4, max(1, m[5] + m[9] + m[13])), 4), rnd.randint(1, 3)
        par = rand_ord(G)
        for kinds in (par[2], [["2" * (G - a) for a in range(G)]] * 4):
            c = [F(0)] * X.n
            K41.fold_rows(X, [(F(1), K41.row_ord(X, k, G, par[0], par[1], kinds))], c)
            eq(sum(a * b for a, b in zip(c, T)), ord_value(X, H, k, G, par[0], par[1], kinds), "ord planted")
        seen |= {(m[3], m[5] + m[13], m[9] + m[13], m[12]) for m in plant if T[X.orb[m]]}
    say("order rows with planted pairs of forcing edges, v=%d: equal; %d different (j,i,i2,z) met, %d possible" % (v, len(seen), len({(m[3], m[5] + m[13], m[9] + m[13], m[12]) for m in plant})))


def rand_ord(G, top=30):
    L = lambda n: [[F(rnd.randint(0, top), 10) for _ in range(G)] for _ in range(n)]
    return L(5), L(4), [["".join(rnd.choice("012") for _ in range(G - a)) for a in range(G)] for _ in range(4)]


# ------------------------------------------------------------------------------------------------ 3
def order_bounds():
    getcontext().prec = 80
    for _ in range(300):
        L, t = F(rnd.randint(0, 400), rnd.randint(10, 40)), F(rnd.randint(1, 40), 40)
        x = Decimal(L.numerator) / L.denominator
        k = K41.kappa(L)
        k = Decimal(k.numerator) / k.denominator
        ok(0 <= (-x).exp() - k < Decimal(10) ** -55, "kappa")
        q = 1 / (1 - t) if t < 1 else F(41)
        l = K41.ln_up(q)
        l = Decimal(l.numerator) / l.denominator
        ok(0 <= l - (Decimal(q.numerator) / q.denominator).ln() < Decimal(10) ** -55, "ln")
        A, B = K41.tangent(L, t)
        n = [rnd.choice([0, 0, 1, 2, 7]) for _ in range(5)]
        ok(1 - math.prod((1 - t ** e) ** n[e] for e in range(5)) <= F(A + sum(b * c for b, c in zip(B, n)), K41.ONE_), "tangent")
    c0 = K41.ord_coeffs(5, *rand_ord(5)[:2], [["0" * (5 - a) for a in range(5)]] * 4)[0]
    for j in range(4):
        eq(c0[j], F(1, (4 - j) * (5 - j)), "total cell weight")
    # kinds 1 and 2 bound the exact probability that y1 and y2 are both forced, times t1 < t2 given (free vertices: before t1, between, after)
    v, all5 = 11, list(map(frozenset, combinations(range(11), 5)))
    done = 0
    while done < 60:
        H = rnd.sample(all5, rnd.randint(10, 60))
        e0, f = rnd.sample(H, 2)
        P = frozenset(rnd.sample(sorted(e0), rnd.randint(1, 4)))
        if f & P or len(f - e0) < 2:
            continue
        y1, y2 = rnd.sample(sorted(f - e0), 2)
        E1, E2 = ([e for e in H if e & f == {y} and e & e0 <= P] for y in (y1, y2))
        if not E1 or not E2:
            continue
        t1, t2 = sorted(F(rnd.randint(1, 10), 10) for _ in range(2))
        others = sorted(set(range(v)) - e0 - f)
        pr = F(0)
        for st in product(range(3), repeat=len(others)):
            B1 = P | {x for x, q in zip(others, st) if q == 0}
            B2 = P | {x for x, q in zip(others, st) if q <= 1}
            if any(e - {y1} <= B1 for e in E1) and any(e - {y2} <= B2 for e in E2):
                pr += math.prod((t1, t2 - t1, 1 - t2)[q] for q in st)
        (A1, b1), (A2, b2) = K41.tangent(F(rnd.randint(0, 20), 10), t1), K41.tangent(F(rnd.randint(0, 20), 10), t2)
        i = lambda e: len(e & e0)
        u1, g0 = A1 + sum(b1[4 - i(e)] for e in E1), A2 + sum(b2[4 - i(e)] for e in E2)
        k2 = F(u1 * g0, K41.ONE_ ** 2) + sum(t1 ** (4 - i(e)) * F(max(b2[4 - i(g) - len((e & g) - e0)] - b2[4 - i(g)], 0), K41.ONE_) for e in E1 for g in E2)
        ok(pr <= F(u1, K41.ONE_) and pr <= k2, "kind 1 / kind 2 bound")
        done += 1
    say("order rows: kappa, lambda, tangents, cell weights, kind 1 and 2 bounds: ok")


# ------------------------------------------------------------------------------------------------ 4
def real_example():
    """Abbott-Hanson: Fano plane x 5 pairs (35 edges) + transversals with an even number of a's (16): 51 edges, 17 vertices, not 2-colourable"""
    fano = [{i, (i + 1) % 7, (i + 3) % 7} for i in range(7)]
    H = [frozenset(S | {7 + i, 12 + i}) for S in fano for i in range(5)]
    H += [frozenset(7 + i if i in A else 12 + i for i in range(5)) for n in (0, 2, 4) for A in map(set, combinations(range(5), n))]
    eq((len(set(H)), all(len(e) == 5 for e in H)), (51, True), "example")
    bits = [sum(1 << x for x in e) for e in H]
    ok(all(any(b & S == b or not b & S for b in bits) for S in range(1 << 16)), "example is not 2-colourable")
    ok(all(any(x in e and y in e for e in H) for x, y in combinations(range(17), 2)), "example covers pairs")
    for v, cov in ((17, True), (19, False)):       # 19: two isolated vertices, only the families without covering
        X = Ctx(v, 51)
        T = Tvector(X, H)
        ok(all(t <= math.perm(51, d) for t, d in zip(T, X.d)) and T[X.one] == 51, "Tmax")
        n = Counter()
        low = {}

        def pos(fam, val):
            n[fam] += 1
            low[fam] = min(low.get(fam, val), val)
            ok(val >= 0, "%s negative on a non-2-colourable hypergraph: %s" % (fam, val))
        E = lambda r: dot(X, T, [(F(1), r)])
        seen = sorted({typ(v, [rnd.choice(H) for _ in range(3)]) for _ in range(150)})
        for a in seen:
            eq(E(K41.eq(X, a)), 0, "eq")
            for _ in range(4):
                pos("P", E(K41.row_P(X, a, tuple(rnd.choice((z // 2, (z + 1) // 2, rnd.randint(0, z))) for z in a))))
            if cov:
                for r in range(8):
                    if a[r]:
                        pos("D", E(K41.row_D(X, a, r)))
                    t = rnd.randrange(8)
                    if a[r] * (a[t] - (r == t)) > 0:
                        pos("C", E(K41.row_C(X, a, r, t)))
        for m in rnd.sample(X.types[4], 150):
            pos("dist", E(K41.row_dist(X, m)))
        for _ in range(60):
            i = rnd.randint(0, 5)
            D = (v - 10 + i, 5 - i, 5 - i, i)
            b = tuple(rnd.randint(0, (d + 1) // 2) for d in D)
            w = [q for q in range(4) for _ in range(rnd.randint(0, D[q] - b[q]))]
            rnd.shuffle(w)
            pos("path", E(K41.row_path(X, i, b, tuple(w))))
        for k in (1, 2, 3, 4, 1, 1):
            pos("ord", E(K41.row_ord(X, k, 6, *rand_ord(6, 15))))
        if cov:
            for h, s in ((1, 8), (2, 7), (2, 8), (3, 7)):
                N = K41.cov_N(X, h, s)
                C = range(2 << h)
                p = [((), F(-N))] + [((c,), F(N + 1)) for c in C] + [((c, d), F(-1)) for c in C for d in C]      # (t-1)(N-t)
                eq(K41.cov_test(h, N, 2 * s == v - h, p) if h < 3 else None, None, "cov test")
                pos("cov", E(K41.row_cov(X, h, s, p)))
                for _ in range(300):
                    q = rnd.sample(range(v), v)
                    x = cov_X(H, h, q[:h], frozenset(q[h:h + s]), frozenset(q[h + s:]))
                    ok(covers(h, x) and sum(x) <= N, "cov (i), (ii)")
        bl = lambda f, par, keys: pos(f + (str(par[3]) if f == "loc" else ""), dot(X, T, (), [(f, par, 1, rand_Z(keys, 1)[1])]))
        for d in sorted({typ(v, [a, b]) for a in H for b in H}):
            for _ in range(3):
                bl("A", (d, tuple(q for q in range(4) if d[q] and rnd.random() < .5)), OCC)
                bl("G1", (d, tuple(rnd.randint(0, d[q] // 2) for q in range(4))), OCC)
        bl("B0", (), range(6))
        bl("B1", (), [(i, p) for i in range(6) for p in (0, 1)])
        for s, e, R, mode in ((8, 2, (), 0), (8, 3, (1, 2), 0), (7, 1, (0,), 0), (6, 5, (0,), 0)) + (((1, 0, (0,), 1), (1, 1, (), 1), (2, 1, (0, 1), 1), (2, 2, (3,), 1), (2, 0, (2,), 1)) if cov else ()):
            bl("loc", (s, e, R, mode), OCC)
        for h, s in ((1, 8), (2, 8), (2, 5), (3, 7)):
            bl("panel", (h, s), [(a, k) for a in range(6) for k in range(1 << h)])
        say("51-edge example on %d vertices, all values >= 0:" % v, dict(n), " smallest:", {k: "%.2g" % x for k, x in low.items()})


# ------------------------------------------------------------------------------------------------ 5
def covers(h, X):
    H = 1 << h
    return all(any(X[U] and U & ~A == 0 for U in range(H)) or any(X[H + U] and U & A == 0 for U in range(H)) for A in range(H))


def vectors_upto(n, N):
    if n == 0:
        yield ()
        return
    for x in range(N + 1):
        for r in vectors_upto(n - 1, N - x):
            yield (x,) + r


def helper():
    n = [0, 0]
    for h, N, cnt in ((1, 9, 60), (1, 4, 60), (2, 5, 60), (2, 3, 40), (3, 3, 30), (3, 2, 20)):
        xs = [x for x in vectors_upto(2 << h, N) if covers(h, x)]
        for it in range(cnt):
            exch = rnd.random() < .5
            C = 2 << h
            big = rnd.choice([1, 10 ** 9, 10 ** 20])          # the last two force the floored coefficients / the 128-bit path
            p = [(tuple(rnd.randrange(C) for _ in range(rnd.randint(1, 4))), F(rnd.randint(-10 * big, 10 * big), rnd.randint(1, 6))) for _ in range(rnd.randint(1, 15))]
            q = K41.cov_symmetrised(h, exch, p)
            val = lambda x: sum(c * math.prod(x[i] for i in k) for k, c in q.items())
            low = min(map(val, xs))
            for shift, good in ((-low, True), (-low - 1, False)):           # minimum exactly 0, then exactly -1
                g = [(k, F(c)) for k, c in q.items()] + [((), F(shift))]
                bad = K41.cov_test(h, N, exch, g)
                eq(bad is None, good, "helper h=%d N=%d" % (h, N))
                if bad is not None:
                    ok(covers(h, bad) and sum(bad) <= N and val(bad) + shift < 0, "helper counterexample")
                n[good] += 1
    try:
        K41.cov_test(2, 26, False, [((0, 0, 0, 0), F(2 ** 110)), ((), F(1))])
        ok(False, "overflow guard")
    except Reject:
        pass
    # one single bad X at a realistic size: N - 1/2 - X_c is negative only at X_c = N; that X covers iff c is one of the classes of the empty set
    for h, N in ((2, 26), (3, 15)):
        H = 1 << h
        for c, want in ((0, True), (H, True), (H - 1, False), (2 * H - 1, False)):
            bad = K41.cov_test(h, N, False, [((), F(2 * N - 1, 2)), ((c,), F(-1))])
            eq(bad, tuple(N * (i == c) for i in range(2 * H)) if want else None, "single bad X")
    # visit counts: independent formula of the checker against plain enumeration
    for h, N, exch in ((1, 6, 0), (1, 6, 1), (2, 5, 0), (2, 5, 1), (3, 3, 0), (3, 3, 1)):
        H = 1 << h
        c = sum(all(x[1 << t] >= x[2 << t] for t in range(h - 1)) and (not exch or x[0] >= x[H]) for x in vectors_upto(2 * H, N))
        eq(c, K41.cov_visits(h, N, exch), "visit count")
    say("enumeration helper: %d polynomials with minimum 0 accepted, %d with minimum -1 refused" % (n[1], n[0]))


# ------------------------------------------------------------------------------------------------ 6
def base():
    X = Ctx(18, 41)
    a = next(x for x in X.types[3] if min(x[:7]) >= 1)
    m = next(x for x in X.types[4] if x[0] == 6 and min(x[1:5]) >= 1)
    return {"format": "m5-41/1", "v": 18, "K": 41, "covering": True,
            "eq": [[list(a), "-3/7"]],
            "rows": [{"f": "P", "a": list(a), "c": [x // 2 for x in a], "y": "1.25"}, {"f": "D", "a": list(a), "r": [0], "y": 1},
                     {"f": "C", "a": list(a), "r": [0, 1], "y": "1/3"}, {"f": "dist", "m": list(m), "y": 2},
                     {"f": "path", "i": 2, "b": [3, 1, 1, 0], "w": [0, 1, 0], "y": 1},
                     {"f": "cov", "h": 1, "s": 8, "p": [[[], 1], [[0, 0], "1/2"]], "y": 1},
                     {"f": "ord", "k": 1, "G": 2, "L1": [["1/2", 1]] * 5, "L2": [[0, 1]] * 4, "kind": [["12", "0"]] * 4, "y": "1/9"}],
            "blocks": [{"f": "A", "d": [11, 2, 2, 3], "R": [0, 1], "Y": [["1/2", [[[2, 1, 1, 1], 3], [[1, 2, 2, 0], -1]]]]},
                       {"f": "B0", "Y": [[1, [[0, 1], [1, -2]]]]}, {"f": "B1", "Y": [[1, [[[1, 0], 1]]]]},
                       {"f": "loc", "s": 2, "e": 1, "R": [0], "mode": 1, "Y": [[1, [[[3, 1, 1, 0], 1]]]]},
                       {"f": "loc", "s": 8, "e": 2, "R": [], "mode": 0, "Y": [[1, [[[3, 1, 1, 0], 1]]]]},
                       {"f": "G1", "d": [11, 2, 2, 3], "n": [1, 1, 0, 0], "Y": [[1, [[[2, 1, 1, 1], 1]]]]},
                       {"f": "panel", "h": 1, "s": 8, "Y": [[1, [[[2, 1], 1]]]]}]}


def corrupted():
    K41.Ctx = lru_cache(None)(Ctx)        # the same tables again and again: only for speed
    tmp = tempfile.mkdtemp()
    path = os.path.join(tmp, "c.json")

    def run(cert):
        with open(path, "w") as fh:
            fh.write(cert if isinstance(cert, str) else json.dumps(cert))
        return K41.check(path)

    good = base()
    v, cov, val = run(good)
    ok((v, cov) == (18, True) and val > 0, "base certificate must be well formed")
    # additivity: VALUE without the max is linear; here simply check that each part changes the value
    n = 0

    def bad(change, why, text=False):
        nonlocal n
        c = copy.deepcopy(good)
        r = change(c)
        try:
            run(r if text else c)
        except Reject as e:
            ok(why in str(e), "wrong reason: %s (expected %s)" % (e, why))
            n += 1
            return
        sys.exit("FAILED corrupted certificate accepted as well formed: expected '%s'" % why)
    R = lambda i, k, x: (lambda c: c["rows"][i].__setitem__(k, x))
    B = lambda i, k, x: (lambda c: c["blocks"][i].__setitem__(k, x))
    top = lambda k, x: (lambda c: c.__setitem__(k, x))
    bad(top("K", 40), "K must"); bad(top("K", True), "K must"); bad(top("v", 30), "v"); bad(top("v", "18"), "v"); bad(top("format", "x"), "format")
    bad(top("covering", 1), "covering"); bad(top("covering", False), "needs covering"); bad(top("extra", 1), "fields"); bad(lambda c: c.pop("eq"), "fields")
    bad(top("rows", {}), "lists"); bad(top("v", 17), "covering must be false"); bad(top("v", 19), "not a 3-type")
    for i in range(7):
        bad(R(i, "y", -1), "negative multiplier"); bad(R(i, "y", 0.5), "float"); bad(R(i, "zz", 1), "fields"); bad(R(i, "y", "1/0"), "zero denominator")
        bad(R(i, "y", "1e3"), "exact"); bad(R(i, "y", None), "exact"); bad(R(i, "y", True), "exact"); bad(R(i, "f", "Q"), "unknown row")
    for i in range(7):
        bad(B(i, "Y", [[-1, []]]), "negative weight"); bad(B(i, "Y", [[1, [[good["blocks"][i]["Y"][0][1][0][0], "1"]]]]), "bad vector"); bad(B(i, "zz", 1), "fields")
        bad(B(i, "Y", [[1, [good["blocks"][i]["Y"][0][1][0]] * 2]]), "repeated key"); bad(B(i, "Y", [[1, [[[9], 1]]]]), "expected"); bad(B(i, "f", "Z"), "unknown block")
    a = good["rows"][0]["a"]
    bad(R(0, "a", a[:7]), "8 integers"); bad(R(0, "a", [a[0] + 1] + a[1:]), "not a 3-type"); bad(R(0, "c", [x + 1 for x in a]), "c out of range"); bad(R(0, "c", [-1] + [0] * 7), "c out")
    bad(R(1, "r", [7 if a[7] == 0 else 8]), "" if a[7] == 0 else "range"); bad(R(1, "r", [-1]), "range"); bad(R(2, "r", [0]), "2 integers")
    one = a.index(1)
    bad(R(2, "r", [one, one]), "empty region")
    bad(R(3, "m", good["rows"][3]["m"][::-1]), "not a 4-type"); bad(R(4, "b", [20, 0, 0, 0]), "too many"); bad(R(4, "b", [-1, 0, 0, 0]), "range"); bad(R(4, "w", [4]), "range"); bad(R(4, "i", 6), "expected")
    bad(R(5, "h", 4), "expected"); bad(R(5, "h", 0), "expected"); bad(R(5, "s", 17), "expected"); bad(R(5, "s", 0), "expected"); bad(R(5, "p", [[[4], 1]]), "range"); bad(R(5, "p", [[[0] * 5, 1]]), "degree")
    bad(R(5, "p", [[[], -1], [[0], 1]]), "negative at X"); bad(R(5, "p", [[[], 28]] + [[[c], -1] for c in range(4)]), "negative at X")    # t = 29 = N is allowed
    c = copy.deepcopy(good); c["rows"][5]["p"] = [[[], 29]] + [[[c_], -1] for c_ in range(4)]; run(c)
    bad(R(6, "k", 0), "expected"); bad(R(6, "k", 5), "expected"); bad(R(6, "L1", [["-1/2", 1]] * 5), "L outside"); bad(R(6, "L2", [[0, 1]] * 5), "bad table"); bad(R(6, "kind", [["13", "0"]] * 4), "bad kind"); bad(R(6, "kind", [["1", "0"]] * 4), "bad kind")
    bad(B(0, "R", [1, 1]), "repeated region"); bad(B(0, "R", [4]), "range"); bad(B(0, "d", [12, 2, 2, 3]), "not a 2-type")
    c0 = [8, 5, 5, 0]
    bad(lambda c: c["blocks"][0].update(d=c0, R=[3]), "empty region in R"); bad(B(5, "n", [6, 0, 0, 0]), "2n > d"); bad(B(5, "n", [-1, 0, 0, 0]), "range")
    bad(B(3, "s", 3), "expected"); bad(B(3, "e", 3), "bad cell"); bad(B(3, "mode", 2), "expected"); bad(B(4, "s", 1), "bad cell"); bad(B(6, "h", 0), "expected"); bad(B(6, "s", 18), "expected")
    s = json.dumps(good)
    bad(lambda c: s.replace('"K": 41', '"K": 41, "K": 41'), "repeated JSON", True); bad(lambda c: s[:-5], "JSON", True); bad(lambda c: s.replace('"y": 2', '"y": NaN'), "float", True); bad(lambda c: "[]", "fields", True)
    bad(lambda c: s.replace('"y": 2', '"y": 2.0'), "float", True)
    say("%d malformed certificates refused, each for the expected reason" % n)

    # wrong but well formed: exit code and verdict of the command line
    cli = lambda *f: subprocess.run([sys.executable, os.path.join(HERE, "check41.py")] + list(f), capture_output=True, text=True)
    toy = json.load(open(TOY))
    r = cli(TOY)
    ok(r.returncode == 3 and "VALUE=-5858285/126=" in r.stdout and "ACCEPTED" in r.stdout and "NOT PROVED" in r.stdout, "toy")

    def verdict(change):
        c = copy.deepcopy(toy)
        change(c)
        json.dump(c, open(path, "w"))
        return cli(path)
    for ch in (lambda c: c.update(eq=[]), lambda c: c.update(blocks=[b for b in c["blocks"] if b["e"] != 2]), lambda c: c.update(blocks=[], rows=[], eq=[]), lambda c: [b.update(s=4) for b in c["blocks"]],
               lambda c: [e.__setitem__(1, str(-F(str(e[1])))) for e in c["eq"]], lambda c: c.update(v=11), lambda c: c.update(K=51)):
        r = verdict(ch)
        ok(r.returncode == 1 and r.stdout.startswith("REJECTED") and "NOT PROVED" in r.stdout, "wrong toy accepted: " + r.stdout)
    ok(cli().returncode == 2 and cli(os.path.join(tmp, "none.json")).returncode == 1, "usage / missing file")
    say("wrong certificates: verdict REJECTED and exit code 1")


vectors()
corrupted()
helper()
order_bounds()
brute(8, 5, 3)
brute(9, 6, 3)
brute(10, 6, 2)
brute(11, 6, 2)
for v_ in (10, 12, 14):
    brute_ord(v_, 7, 15)
real_example()
print("ALL TESTS PASSED")
