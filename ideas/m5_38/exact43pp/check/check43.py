#!/usr/bin/env python3
"""Independent exact checker of the certificates of SPEC43.md  (goal: every 5-uniform hypergraph with 43 edges is 2-colourable).

    python3 check43.py [--threads n] cert_17.json ... cert_29.json

One verdict line per file, then one line about the theorem. Exit code 0 iff every file is accepted AND v = 17..29 are all present;
3 iff every file is accepted but the set of v is incomplete; 1 if a file is rejected; 2 on bad usage.
Written from SPEC43.md alone. All arithmetic is in Python integers and Fractions; cover43.cpp (compiled on each run) only does the
finite positivity test of section 6 and pair43.cpp only sums the integers of 4.7. Section numbers in comments are those of SPEC43.md.
"""
import json, os, re, struct, subprocess, sys, tempfile
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, permutations, product
from math import comb, gcd, perm

if hasattr(sys, "set_int_max_str_digits"):
    sys.set_int_max_str_digits(0)

CELLS = range(4)
COUNTS = {17: (1, 6, 150, 15759, 1056), 18: (1, 6, 150, 15784, 1060), 19: (1, 6, 150, 15790, 1061)}
COUNTS.update({v: (1, 6, 150, 15791, 1062) for v in range(20, 30)})


EDGES = 43      # the statement checked: every 5-uniform hypergraph with EDGES edges is 2-colourable


class Reject(Exception):
    pass


def need(cond, msg):
    if not cond:
        raise Reject(msg)


def C(n, k):
    return comb(n, k) if 0 <= k <= n else 0


def lcm(a, b):
    return a // gcd(a, b) * b


# ------------------------------------------------------------------------------------------------ section 2: types, orbits, folding
def perm_map(pi, r):
    """index of the region u after renaming edge i to pi[i]"""
    return [sum(1 << pi[i] for i in range(r) if u >> i & 1) for u in range(1 << r)]


class Ctx:
    def __init__(self, v, K):
        self.v, self.K = v, K
        self.dmin = -(-(v - 1) // 4)
        types = [[(v,)]]
        for r in range(4):
            new = []
            for m in types[-1]:
                for h in product(*(range(min(x, 5) + 1) for x in m[1:])):
                    h0 = 5 - sum(h)
                    if 0 <= h0 <= m[0]:
                        h = (h0,) + h
                        new.append(tuple(a - b for a, b in zip(m, h)) + h)
            types.append(new)
        self.types = types
        self.orb, self.size, self.d = {}, [], []
        maps = [perm_map(pi, 4) for pi in permutations(range(4))]
        for m in types[4]:
            if m not in self.orb:
                o = len(self.size)
                img = {tuple(m[j] for j in mp) for mp in maps}
                for x in img:
                    self.orb[x] = o
                self.size.append(len(img))
                same = lambda i, j: all(m[u] == 0 for u in range(16) if (u >> i ^ u >> j) & 1)
                self.d.append(sum(all(not same(i, j) for i in range(j)) for j in range(4)))
        self.n = len(self.size)
        self.index = {}
        for r in range(1, 5):
            for m in types[r]:
                self.index[m] = self.orb[self.lift(m, r)]
        self.one = self.index[types[1][0]]
        need(self.d.count(1) == 1 and self.d[self.one] == 1, "internal: orbit ONE")
        self.ext3, self.ext2 = {a: [] for a in types[3]}, {d: [] for d in types[2]}
        for m in types[4]:
            self.ext3[tuple(m[q] + m[q + 8] for q in range(8))].append(m)
            self.ext2[tuple(m[q] + m[q + 4] + m[q + 8] + m[q + 12] for q in CELLS)].append(m)
        self._with = {}

    def counts(self):
        return tuple(len(self.types[r]) for r in range(1, 5)) + (self.n,)

    @staticmethod
    def lift(m, r):
        while r < 4:                       # repeat the last edge: bit r copies bit r-1
            top = 1 << (r - 1)
            m = tuple(0 if u & top else x for u, x in enumerate(m)) + tuple(x if u & top else 0 for u, x in enumerate(m))
            r += 1
        return m

    def having(self, r, us):
        """r-types with at least as many vertices in each region as the list us asks for"""
        key = (r, tuple(sorted(us)))
        if key not in self._with:
            want = [(u, us.count(u)) for u in set(us)]
            self._with[key] = [m for m in self.types[r] if all(m[u] >= c for u, c in want)]
        return self._with[key]

    def value(self, c):                    # section 5
        return self.K * c[self.one] + sum(max(x, 0) * perm(self.K, d) for o, (x, d) in enumerate(zip(c, self.d)) if o != self.one)


# ------------------------------------------------------------------------------------------------ section 3: rows
# Each generator yields (ordered type, coefficient); the type () stands for the constant phi_0.
def eq(X, s):
    yield s, -X.K
    for m in X.ext3[s]:
        yield m, 1


def row_P(X, a, c):
    yield a, -1
    den = 1
    for x, y in zip(a, c):
        den *= comb(x, y)
    for m in X.ext3[a]:
        inside = outside = 1
        for q in range(8):
            h = m[q + 8]
            inside *= C(a[q] - h, c[q] - h)
            outside *= C(a[q] - h, c[q])
        yield m, F(inside + outside, den)


def row_D(X, a, r):
    yield a, -X.dmin
    for m in X.ext3[a]:
        yield m, F(m[r + 8], a[r])


def row_C(X, a, r, t):
    yield a, -1
    e = int(r == t)
    for m in X.ext3[a]:
        yield m, F(m[r + 8] * (m[t + 8] - e), a[r] * (a[t] - e))


def row_dist(X, m):
    s = tuple(m[q] + m[q + 8] for q in range(8))
    W = 1
    for q in range(8):
        W *= comb(s[q], m[q + 8])
    yield s, W
    yield m, -1


def row_path(X, i, b, w):
    D = (X.v - 10 + i, 5 - i, 5 - i, i)
    z = [b[q] + w.count(q) for q in CELLS]
    y, steps = list(b), []                 # steps: (cell, positions used before the letter)
    for c in w:
        steps.append((c, tuple(y)))
        y[c] += 1
    for m in X.types[2]:
        if m[3] == i:
            yield m, -1
    for m in X.types[3]:
        if m[3] + m[7] == i:
            red = blue = den = 1
            for q in CELLS:
                g = m[4 + q]
                red *= perm(b[q], g)
                blue *= perm(D[q] - z[q], g)
                den *= perm(D[q], g)
            yield m, F(red + blue, den)
    for m in X.types[4]:
        if m[3] + m[7] + m[11] + m[15] == i and sum(m[12:]) == 1:
            c = m.index(1, 12) - 12
            num, den = 0, D[c]
            for q in CELLS:
                den *= perm(D[q] - (q == c), m[4 + q] + m[8 + q])
            for cell, y in steps:
                if cell == c:
                    t = 1
                    for q in CELLS:
                        t *= perm(y[q], m[4 + q]) * perm(D[q] - (q == c) - y[q], m[8 + q])
                    num += t
            yield m, F(num, den)


def row_br(X, t, j, a, b):
    """3.8: (L-a)(b-L), (L-a) N_j, (b-L) N_j   (j = -1: without the factor N_j)"""
    c2 = lambda i: i * (i - 1) // 2
    if t == 0:
        yield (), -a * b
        for m in X.types[2]:
            yield m, (a + b) * c2(m[3])
        for m in X.types[4]:
            yield m, -c2(m[3] + m[7] + m[11] + m[15]) * c2(sum(m[12:]))
        return
    sg, end = (1, a) if t == 1 else (-1, b)
    if j < 0:
        yield (), -sg * end
        for m in X.types[2]:
            yield m, sg * c2(m[3])
        return
    for m in X.types[2]:
        if m[3] == j:
            yield m, -sg * end
    for m in X.types[4]:
        if sum(m[12:]) == j:
            yield m, sg * c2(m[3] + m[7] + m[11] + m[15])


def cov_N(X, h, s):
    return X.K - -(-s * (X.v - h - s) // 6)


def row_cov(X, h, s, p):
    v, H = X.v, 1 << h
    base = perm(v, h) * comb(v - h, s)
    for k, coef in p:
        r = len(k)
        if r == 0:
            yield (), coef
            continue
        us = [sum(1 << i for i in range(r) if k[i] >> t & 1) for t in range(h)]
        blue = sum(1 << i for i in range(r) if k[i] >= H)
        mixed = [u for u in range(1, 1 << r) if u & blue and u & ~blue]
        reds = [u for u in range(1, 1 << r) if not u & blue]
        for m in X.having(r, us):
            m1, w = list(m), 1
            for u in us:
                w *= m1[u]
                m1[u] -= 1
            if any(m1[u] for u in mixed):
                continue
            w *= C(m1[0], s - sum(m1[u] for u in reds))
            if w:
                yield m, coef * F(w, base)


def cov_group(h, exch):
    out = []
    for pi in permutations(range(h)):
        mp = perm_map(pi, h)
        g = mp + [u + (1 << h) for u in mp]
        out.append(g)
        if exch:
            out.append([c ^ (1 << h) for c in g])
    return out


def cov_symmetrised(h, exch, p):
    """(positive integer multiple of) the G-average of p, as {sorted class monomial: int}"""
    G, q = cov_group(h, exch), {}
    for k, coef in p:
        for g in G:
            key = tuple(sorted(g[c] for c in k))
            q[key] = q.get(key, 0) + F(coef) / len(G)
    den = 1
    for x in q.values():
        den = lcm(den, x.denominator)
    q = {k: int(x * den) for k, x in q.items() if x}
    g = 0
    for x in q.values():
        g = gcd(g, x)
    return {k: x // g for k, x in q.items()}


def cov_visits(h, N, exch):
    """number of X that cover43 must visit, computed independently of it"""
    n = (2 << h) - h - 2
    tot = 0
    for x in product(range(N + 1), repeat=h):
        if all(x[i] >= x[i + 1] for i in range(h - 1)):
            rem = N - sum(x)
            if rem >= 0 and not exch:
                tot += comb(rem + n + 2, n + 2)
            elif rem >= 0:
                tot += sum(comb(rem - a - b + n, n) for a in range(rem + 1) for b in range(min(a, rem - a) + 1))
    return tot


def weighted_pairs(h, s, b, K, dmin, w):
    """3.6 (iv) for the weight vector w: (coefficients of X_0..X_{2^{h+1}-1}, bound), computed from the definition of q and need"""
    H, two = 1 << h, [(t, u) for t, u in ((0, 1), (0, 2), (1, 2)) if u < h]

    def q(U, i, j):
        f = [U >> t & 1 for t in range(h)]
        return [i * j] + [z for t in f for z in (t * i, t * j, t)] + [f[t] * f[u] for t, u in two] + [comb(i, 2), comb(j, 2), i, j]
    low = [s * b] + [s, b, dmin] * h + [1] * len(two) + [comb(s, 2), comb(b, 2), dmin * s, dmin * b]
    val = lambda U, i, j: sum(x * y for x, y in zip(w, q(U, i, j)))
    out = [5 - bin(U).count("1") for U in range(H)]
    M = max(val(U, i, out[U] - i) for U in range(H) for i in range(out[U] + 1))
    return [M - val(U, out[U], 0) for U in range(H)] + [M - val(U, 0, out[U]) for U in range(H)], K * M - sum(x * y for x, y in zip(w, low))


def weight_images(h, exch, w):
    """the images of w under G: permutations of the free vertices and, if exch, the exchange of colours"""
    two, res = [(t, u) for t, u in ((0, 1), (0, 2), (1, 2)) if u < h], set()
    for pi in permutations(range(h)):
        t3 = [w[1 + 3 * pi[t]:4 + 3 * pi[t]] for t in range(h)]
        tu = [w[1 + 3 * h + two.index(tuple(sorted((pi[t], pi[u]))))] for t, u in two]
        for sw in (False, True) if exch else (False,):
            ends = list(w[-4:])
            if sw:
                ends = [ends[1], ends[0], ends[3], ends[2]]
            res.add(tuple([w[0]] + [z for a in t3 for z in ((a[1], a[0], a[2]) if sw else a)] + tu + ends))
    return sorted(res)


THREADS = 2
_helper = {}


def pair_code(k):
    """4.7: number of the pattern [i, d], the smaller one of [i, d] and [i, d*]"""
    a = b = 0
    for d in k[1]:
        a, b = 4 * a + d, 4 * b + (0, 2, 1, 3)[d]
    return k[0] + 6 * min(a, b)


def pair_table(X, k, keys):
    """4.7: (p, q, orbit, integer), p <= q in keys, summed over the ordered 4-types of the orbit"""
    keys = sorted(keys)
    text = "%d %d %d\n%s\n" % (k, len(X.types[4]), len(keys), " ".join(map(str, keys)))
    text += "".join("%s %d\n" % (" ".join(map(str, m)), X.orb[m]) for m in X.types[4])
    r = subprocess.run([helper("pair43")], input=text.encode(), capture_output=True)
    need(r.returncode == 0 and len(r.stdout) % 32 == 0, "pp: helper failed")
    return struct.iter_unpack("=4q", r.stdout)


def helper(name="cover43"):
    if name not in _helper:
        tmp = tempfile.TemporaryDirectory()
        exe = os.path.join(tmp.name, name)
        src = os.path.join(os.path.dirname(os.path.abspath(__file__)), name + ".cpp")
        r = subprocess.run([os.environ.get("CXX", "c++"), "-O3", "-march=native", "-std=c++17", "-pthread", src, "-o", exe], capture_output=True, text=True)
        need(r.returncode == 0, "cannot compile " + name + ".cpp: " + r.stderr[-300:])
        _helper[name] = exe, tmp
    return _helper[name][0]


def cov_test(h, N, exch, p, K, s, b, weights=()):
    """section 6; returns None if p >= 0 on all X with (i), (ii) total <= N, (iii) and (iv) for the given weights, else a counterexample X"""
    need(N >= 1, "cov: N < 1")
    q = cov_symmetrised(h, exch, p)
    size = lambda f: sum(abs(f(x)) * N ** len(k) for k, x in q.items())
    need(size(lambda x: x) < 2 ** 126, "cov: coefficients too large for the 128-bit evaluation")
    e = 0
    while size(lambda x: x >> e) >= 2 ** 62:
        e += 1
    lines = ["%d %d %d %d %d %d %d %d" % (h, N, exch, len(q), THREADS, K, s, b)]
    lines += [" ".join(map(str, (len(k),) + k + (x, x >> e))) for k, x in q.items()]
    v = h + s + b
    extra = [weighted_pairs(h, s, b, K, -(-(v - 1) // 4), z) for w in weights for z in weight_images(h, exch, w)]
    need(all(0 <= x < 2 ** 40 for g, _ in extra for x in g) and all(abs(x) < 2 ** 40 for _, x in extra), "cov: weights too large")
    lines += [str(len(extra))] + [" ".join(map(str, g + [x])) for g, x in extra]
    r = subprocess.run([helper()], input="\n".join(lines) + "\n", capture_output=True, text=True)
    out = r.stdout.split()
    need(r.returncode == 0 and out and out[0] in ("OK", "NEG"), "cov: helper failed")
    if out[0] == "NEG":
        return tuple(map(int, out[1:]))
    need(len(out) == 2 and int(out[1]) == cov_visits(h, N, exch), "cov: helper visited a wrong number of X")
    return None


# 3.7: numbers with denominator ONE_, always rounded up
ONE_ = 1 << 200


def up(x):
    return -(-x.numerator * ONE_ // x.denominator)


def kappa(L):
    """rational <= exp(-L), L >= 0: an odd Taylor partial sum of exp(-L) is a lower bound (Lagrange remainder)"""
    n = 2 * (60 + 2 * int(L)) + 1
    s = t = F(1)
    for i in range(1, n + 1):
        t *= -L / i
        s += t
    return F(s.numerator * ONE_ // s.denominator, ONE_)


def ln_up(q):
    """rational >= ln q, q >= 1: q = 2^m r, 1 <= r < 2, ln r = 2 atanh((r-1)/(r+1)), series + geometric tail, rounded up"""
    m = 0
    while q >= 2:
        q, m = q / 2, m + 1

    def ln1(r):
        z = (r - 1) / (r + 1)
        z2, pw, s = z * z, z, F(0)
        for j in range(70):
            s += pw / (2 * j + 1)
            pw *= z2
        return 2 * (s + pw / (141 * (1 - z2)))
    return F(up(ln1(q) + (m * ln1(F(2)) if m else 0)), ONE_)


@lru_cache(None)
def tangent(L, t):
    """(A, [B_0..B_4]) scaled by ONE_, rounded up:  1 - prod_e (1-t^e)^{n_e} <= A + sum B_e n_e"""
    k = kappa(L)
    need(k > 0, "ord: L too large")
    A = 1 - k * (1 + L)
    return up(A), [up(1 - A) if t ** e == 1 else up(k * ln_up(1 / (1 - t ** e))) for e in range(5)]


def ord_coeffs(G, L1, L2, kind):
    """c0[j], c1[j][i], c2[j][i,i2,z] as Fractions"""
    c0, c1, c2 = [], [], []
    for j in range(5):
        a0, a1, a2 = 0, [0] * 5, {}
        if j == 4:
            for a in range(G):
                A, B = tangent(L1[4][a], F(a + 1, G))
                a0 += A
                for i in range(5):
                    a1[i] += B[4 - i]
            d1 = d2 = G * ONE_
        else:
            e = 4 - j                      # W = integer / (e (e+1) G^(e+1))
            for a in range(G):
                A1, B1 = tangent(L1[j][a], F(a + 1, G))
                q = [up(F(a + 1, G) ** (4 - i)) for i in range(5)]
                for b in range(a, G):
                    S, R = G - b, G - b - 1
                    if a < b:
                        W = (S ** e - R ** e) * (e + 1)
                    else:
                        W = S * (S ** e - R ** e) * (e + 1) - (S ** (e + 1) - R ** (e + 1)) * e
                    kd = kind[j][a][b - a]
                    if kd == "0":
                        a0 += W * ONE_ * ONE_
                    elif kd == "1":
                        a0 += W * A1 * ONE_
                        for i in range(5):
                            a1[i] += W * B1[4 - i] * ONE_
                    else:
                        A2, B2 = tangent(L2[j][b], F(b + 1, G))
                        a0 += W * A1 * A2
                        for i in range(5):
                            a1[i] += W * (B1[4 - i] * A2 + A1 * B2[4 - i])
                            for i2 in range(5):
                                b20 = B2[4 - i2]
                                for z in range(5 - i2):
                                    a2[i, i2, z] = a2.get((i, i2, z), 0) + W * (B1[4 - i] * b20 + q[i] * max(B2[4 - i2 - z] - b20, 0))
            d1 = d2 = e * (e + 1) * G ** (e + 1) * ONE_ * ONE_
        c0.append(F(a0, d1))
        c1.append([F(x, d1) for x in a1])
        c2.append({k: F(x, d2) for k, x in a2.items()})
    return c0, c1, c2


def row_ord(X, k, G, L1, L2, kind):
    c0, c1, c2 = ord_coeffs(G, L1, L2, kind)
    pr = lambda u, j: F(comb(5 - u - j, k - u), comb(5, k)) if u <= k and u + j <= 5 else 0
    yield X.types[1][0], -1
    for m in X.types[2]:
        j = m[3]
        if j <= 4:
            yield m, pr(0, j) * ((5 - j) * (4 - j) if j <= 3 else 1) * c0[j]
    for m in X.types[3]:
        j, i = m[3] + m[7], m[5]
        if j <= 4 and m[6] == 1 and m[7] == 0:
            yield m, pr(i, j) * (4 - j if j <= 3 else 1) * c1[j][i]
    for m in X.types[4]:
        j = m[3] + m[7] + m[11] + m[15]
        if j <= 3 and m[6] == m[10] == 1 and m[7] == m[11] == m[14] == m[15] == 0:
            yield m, pr(m[5] + m[9] + m[13], j) * c2[j].get((m[5] + m[13], m[9] + m[13], m[12]), 0)


# ------------------------------------------------------------------------------------------------ section 4: blocks
# A block generator yields (ordered type, integer numerator, key p, key q); its denominator is given by the matching *_den function.
def occ(m):
    """x, y, t of the edges e_2, e_3 in the regions of (e_0, e_1)"""
    return tuple(m[4 + q] + m[12 + q] for q in CELLS), tuple(m[8 + q] + m[12 + q] for q in CELLS), m[12:]


def den_A(X, d, R):
    r = 1
    for q in R:
        r *= d[q]
    return r


def block_A(X, d, R):
    for m in X.ext2[d]:
        x, y, t = occ(m)
        n = 1
        for q in R:
            n *= t[q] * d[q] - x[q] * y[q]
        if n:
            yield m, n, x, y


def den_G1(X, d, n):
    r = 1
    for q in CELLS:
        r *= perm(d[q], 2 * n[q])
    return r


@lru_cache(None)
def Knum(n, d, x, y, t):
    return sum((-1) ** (n - a) * comb(n, a) * perm(t, a) * perm(d - x - y + t, a) * perm(x - t, n - a) * perm(y - t, n - a) for a in range(n + 1))


def block_G1(X, d, n):
    for m in X.ext2[d]:
        x, y, t = occ(m)
        r = 1
        for q in CELLS:
            r *= Knum(n[q], d[q], x[q], y[q], t[q])
        if r:
            yield m, r, x, y


def den_B0(X):
    return 1


def block_B0(X):
    for m in X.types[4]:
        yield m, 1, m[3] + m[7] + m[11] + m[15], m[12] + m[13] + m[14] + m[15]


def den_B1(X):
    return X.v


def block_B1(X):
    for m in X.types[4]:
        i, j = m[3] + m[7] + m[11] + m[15], m[12] + m[13] + m[14] + m[15]
        # regions as bit sets of edges: I_0 = {0,1}, I_1 = {0 not 1}; J_0 = {2,3}, J_1 = {2 not 3}
        for p, Ip, eI in ((0, 3, i), (1, 1, 5 - i)):
            for q, Jq, eJ in ((0, 12, j), (1, 4, 5 - j)):
                n = m[Ip + Jq] * X.v - eI * eJ
                if n:
                    yield m, n, (i, p), (j, q)


def loc_sizes(v, s, e):
    return (v - 5 - s + e, 5 - e, s - e, e)


def loc_states(m, r, mode, smax):
    """{packed (s, e, x2, y2, t2, x3, y3, t3): weight} over the choices k_u, one dict per admissible position of G = e_3 (r = 4)"""
    J, L = 2, 4
    unit = []
    for u in range(1 << r):
        w = 1 + ((u & 1) << 8)
        sh = 16 + 24 * (u & 1)
        w += (1 << sh if u & J else 0) + (1 << sh + 8 if u & L else 0) + (1 << sh + 16 if u & J and u & L else 0)
        unit.append(w)
    G = [u for u in range(1 << r) if r == 4 and u & 8]
    rest = [u for u in range(1 << r) if u not in G]
    if r == 3:
        cases = [(rest, [])]
    elif mode == 0:
        cases = [(rest, G), (rest, [])]    # G inside S; G disjoint from S
    else:
        cases = [(G, [])]                  # S inside G
    for free, forced in cases:
        st = {sum(m[u] * unit[u] for u in forced): 1}
        for u in free:
            if m[u]:
                new = {}
                for key, w in st.items():
                    for k in range(min(m[u], smax - (key & 255)) + 1):
                        kk = key + k * unit[u]
                        new[kk] = new.get(kk, 0) + w * comb(m[u], k)
                st = new
        yield st


def loc_run(X, mode, jobs):
    """jobs: list of (s, e, R, kappa, Z, acc). Adds sum over entries of numerator*Z to acc; denominator den_loc."""
    by = {}
    for job in jobs:
        by.setdefault(job[0] | job[1] << 8, []).append(job + (loc_sizes(X.v, job[0], job[1]),))
    smax = max(j[0] for j in jobs)
    bt = lambda k, i: k >> 16 + 8 * i & 255
    for r in (3, 4):
        for m in X.types[r]:
            o = X.index[m]
            xe = sum(m[u] for u in range(1 << r) if u & 3 == 3)          # |J n E|
            ye = sum(m[u] for u in range(1 << r) if u & 5 == 5)
            te = sum(m[u] for u in range(1 << r) if u & 7 == 7)
            to = sum(m[u] for u in range(1 << r) if u & 7 == 6)
            for st in loc_states(m, r, mode, smax):
                for key, w in st.items():
                    todo = by.get(key & 0xFFFF)
                    if not todo:
                        continue
                    x2, y2, t2, x3, y3, t3 = (bt(key, i) for i in range(6))
                    x = (5 - xe - x2, xe - x3, x2, x3)
                    y = (5 - ye - y2, ye - y3, y2, y3)
                    t = (to - t2, te - t3, t2, t3)
                    for s, e, R, kap, Z, acc, size in todo:
                        z = Z.get((x, y))
                        if z:
                            n = w * z
                            for q in R:
                                n *= t[q] * size[q] - x[q] * y[q]
                            acc[o] += n if r == 4 else -kap * n


def den_loc(X, s, e, R):
    r = comb(5, e) * comb(X.v - 5, s - e)
    for q in R:
        r *= loc_sizes(X.v, s, e)[q]
    return r


@lru_cache(None)
def split4(n0, n1, n2, n3, s):
    """choices a_u of s red vertices in the regions 0..3 of (e_0, e_1): {(red in e_0, red in e_1): number}"""
    out = {}
    for a1 in range(min(n1, s) + 1):
        for a2 in range(min(n2, s - a1) + 1):
            for a3 in range(min(n3, s - a1 - a2) + 1):
                w = C(n0, s - a1 - a2 - a3) * comb(n1, a1) * comb(n2, a2) * comb(n3, a3)
                if w:
                    k = (a1 + a3, a2 + a3)
                    out[k] = out.get(k, 0) + w
    return tuple(out.items())


def den_panel(X, h, s):
    return perm(X.v, h) * comb(X.v - h, s)


def block_panel(X, h, s):
    def event(m, r, forb, pivot, Red, Blue, sign):
        words = {(m, 0, 0): 1}                                         # (remaining counts, mask_J, mask_L): weight
        for k in range(h):
            if k == pivot:
                ok = [u for u in range(1 << r) if u >> 2 & 1 and u >> 3 & 1]
            else:
                ok = [u for u in range(1 << r) if not any(u >> f & 1 for f in forb[k])]
            new = {}
            for (mm, mj, ml), w in words.items():
                for u in ok:
                    if mm[u]:
                        key = (mm[:u] + (mm[u] - 1,) + mm[u + 1:], mj | (u & 1) << k, ml | (u >> 1 & 1) << k)
                        new[key] = new.get(key, 0) + w * mm[u]
            words = new
        red = [u for u in range(1 << r) if any(u >> f & 1 for f in Red)]
        for (mm, mj, ml), w in words.items():
            rj = sum(mm[u] for u in red if u & 1)
            rl = sum(mm[u] for u in red if u & 2)
            left = s - sum(mm[u] for u in red)
            if left >= 0:
                for (aj, al), w2 in split4(*mm[:4], left):
                    yield m, sign * w * w2, (rj + aj, mj), (rl + al, ml)
    for m in X.types[2]:
        yield from event(m, 2, [()] * h, None, (), (), -1)
    for m in X.types[3]:
        yield from event(m, 3, [(2,)] * h, None, (2,), (), 1)
        yield from event(m, 3, [(2,)] * h, None, (), (2,), 1)
    for m in X.types[4]:
        if sum(m[12:]) == 1:
            for j in range(h):
                yield from event(m, 4, [(3,) if k < j else (2,) for k in range(h)], j, (2,), (3,), 1)


# ------------------------------------------------------------------------------------------------ reading a certificate (section 5)
NUM = re.compile(r"-?[0-9]+(/[0-9]+|\.[0-9]+)?\Z")


def is_int(x):
    return type(x) is int


def num(x, what):
    if is_int(x):
        return F(x)
    need(type(x) is str and NUM.match(x), "%s: not an exact number" % what)
    if "/" in x:
        need(int(x.split("/")[1]) != 0, "%s: zero denominator" % what)
    return F(x)


def ints(x, n, what, lo=None, hi=None):
    need(type(x) is list and (n is None or len(x) == n) and all(map(is_int, x)), "%s: list of %s integers expected" % (what, n or ""))
    need(all((lo is None or a >= lo) and (hi is None or a <= hi) for a in x), "%s: out of range" % what)
    return tuple(x)


def integer(x, what, lo, hi):
    need(is_int(x) and lo <= x <= hi, "%s: integer in %d..%d expected" % (what, lo, hi))
    return x


def fields(o, names, what):
    need(type(o) is dict and set(o) == set(names), "%s: fields must be exactly %s" % (what, sorted(names)))


def region_set(x, what):
    R = ints(x, None, what, 0, 3)
    need(len(set(R)) == len(R), "%s: repeated region" % what)
    return tuple(sorted(R))


ROW_FIELDS = {"P": "a c", "D": "a r", "C": "a r", "dist": "m", "path": "i b w", "cov": "h s p", "ord": "k G L1 L2 kind", "br": "t j", "sp": "p q"}
BLOCK_FIELDS = {"A": "d R", "B0": "", "B1": "", "loc": "s e R mode", "G1": "d n", "panel": "h s", "pp": "k"}


def read_row(X, o, cov, branch, what):
    """-> (y, generator of the form)"""
    need(type(o) is dict and type(o.get("f")) is str and o["f"] in ROW_FIELDS, what + ": unknown row family")
    f = o["f"]
    what += " (" + f + ")"
    fields(o, ["f", "y"] + ROW_FIELDS[f].split() + (["w"] if f == "cov" and "w" in o else []), what)
    y = num(o["y"], what)
    need(y >= 0, what + ": negative multiplier")
    need(cov or f not in ("C", "D", "cov"), what + ": needs covering")
    if f in "PDC":
        a = ints(o["a"], 8, what)
        need(a in X.ext3, what + ": a is not a 3-type")
        if f == "P":
            c = ints(o["c"], 8, what)
            need(all(0 <= q <= p for p, q in zip(a, c)), what + ": c out of range")
            return y, row_P(X, a, c)
        if f == "D":
            r, = ints(o["r"], 1, what, 0, 7)
            need(a[r] >= 1, what + ": empty region")
            return y, row_D(X, a, r)
        r, t = ints(o["r"], 2, what, 0, 7)
        need(a[r] * (a[t] - (r == t)) > 0, what + ": empty region")
        return y, row_C(X, a, r, t)
    if f == "dist":
        m = ints(o["m"], 16, what)
        need(m in X.orb, what + ": m is not a 4-type")
        return y, row_dist(X, m)
    if f == "path":
        i = integer(o["i"], what, max(0, 10 - X.v), 5)
        b, w = ints(o["b"], 4, what, 0), ints(o["w"], None, what, 0, 3)
        D = (X.v - 10 + i, 5 - i, 5 - i, i)
        need(all(b[q] + w.count(q) <= D[q] for q in CELLS), what + ": too many positions in a cell")
        return y, row_path(X, i, b, w)
    if f == "cov":
        h = integer(o["h"], what, 1, 3)
        s = integer(o["s"], what, 1, X.v - h - 1)
        need(type(o["p"]) is list, what + ": p must be a list")
        p = []
        for z in o["p"]:
            need(type(z) is list and len(z) == 2, what + ": bad monomial")
            k = ints(z[0], None, what, 0, (2 << h) - 1)
            need(len(k) <= 4, what + ": degree > 4")
            p.append((k, num(z[1], what)))
        W = o.get("w", [])
        need(type(W) is list and len(W) <= 1000, what + ": bad weights")
        W = [ints(z, 3 * h + 1 + h * (h - 1) // 2 + 4, what, 0, 10 ** 6) for z in W]
        if y > 0:
            bad = cov_test(h, cov_N(X, h, s), 2 * s == X.v - h, p, X.K, s, X.v - h - s, W)
            need(bad is None, what + ": polynomial negative at X = %s" % (bad,))
        return y, row_cov(X, h, s, p)
    if f == "br":
        need(branch is not None, what + ": the certificate has no branch")
        t = integer(o["t"], what, 0, 2)
        return y, row_br(X, t, integer(o["j"], what, -1, 5 if t else -1), *branch[:2])
    if f == "sp":
        need(branch is not None and len(branch) == 4, what + ": the certificate has no branch4")
        p = integer(o["p"], what, 0, 3)
        return y, row_sp(X, p, integer(o["q"], what, p + 1, 9), branch)
    k = integer(o["k"], what, 1, 4)
    G = integer(o["G"], what, 1, 10 ** 4)

    def table(x, n):
        need(type(x) is list and len(x) == n and all(type(z) is list and len(z) == G for z in x), what + ": bad table")
        t = [[num(z, what) for z in l] for l in x]
        need(all(0 <= z <= 100 for l in t for z in l), what + ": L outside 0..100")
        return t
    L1, L2, kd = table(o["L1"], 5), table(o["L2"], 4), o["kind"]
    need(type(kd) is list and len(kd) == 4, what + ": bad kind")
    for l in kd:
        need(type(l) is list and len(l) == G and all(type(z) is str and len(z) == G - a and set(z) <= set("012") for a, z in enumerate(l)), what + ": bad kind")
    return y, row_ord(X, k, G, L1, L2, kd)


def read_key(f, k, what):
    if f == "B0":
        return integer(k, what, 0, 5)
    if f in ("A", "loc", "G1"):
        return ints(k, 4, what, 0, 5)
    if f[:2] == "pp":
        need(type(k) is list and len(k) == 2, what + ": bad key")
        return pair_code((integer(k[0], what, 0, 5), ints(k[1], int(f[2:]), what, 0, 3)))
    k = ints(k, 2, what, 0)
    need(f != "B1" or (k[0] <= 5 and k[1] <= 1), what + ": bad key")
    return k


def read_Y(f, Y, what):
    """-> (den, {(p, q): integer})  with  Z = sum omega z z^T = integer / den"""
    need(type(Y) is list, what + ": Y must be a list")
    terms, den = [], 1
    for t in Y:
        need(type(t) is list and len(t) == 2 and type(t[1]) is list, what + ": bad term of Y")
        w = num(t[0], what)
        need(w >= 0, what + ": negative weight")
        z = {}
        for e in t[1]:
            need(type(e) is list and len(e) == 2 and is_int(e[1]), what + ": bad vector entry")
            k = read_key(f, e[0], what)
            need(k not in z, what + ": repeated key")
            z[k] = e[1]
        terms.append((w, z))
        den = lcm(den, w.denominator)
    Z = {}
    for w, z in terms:
        w = int(w * den)
        for p, a in z.items():
            wa = w * a
            for q, b in z.items():
                Z[p, q] = Z.get((p, q), 0) + wa * b
    return den, Z


def read_block(X, o, cov, what):
    """-> (family, parameters, Z denominator, Z)"""
    need(type(o) is dict and type(o.get("f")) is str and o["f"] in BLOCK_FIELDS, what + ": unknown block family")
    f = o["f"]
    what += " (" + f + ")"
    fields(o, ["f", "Y"] + BLOCK_FIELDS[f].split(), what)
    if f in ("A", "G1"):
        d = ints(o["d"], 4, what)
        need(d in X.ext2, what + ": d is not a 2-type")
        if f == "A":
            R = region_set(o["R"], what)
            need(all(d[q] >= 1 for q in R), what + ": empty region in R")
            par = (d, R)
        else:
            n = ints(o["n"], 4, what, 0)
            need(all(2 * n[q] <= d[q] for q in CELLS), what + ": 2n > d")
            par = (d, n)
    elif f in ("B0", "B1"):
        par = ()
    elif f == "loc":
        mode = integer(o["mode"], what, 0, 1)
        need(cov or mode == 0, what + ": mode 1 needs covering")
        s = integer(o["s"], what, 1 if mode else 0, 2 if mode else X.v)
        e, R = integer(o["e"], what, 0, 5), region_set(o["R"], what)
        size = loc_sizes(X.v, s, e)
        need(min(size) >= 0 and all(size[q] >= 1 for q in R), what + ": bad cell sizes")
        par = (s, e, R, mode)
    elif f == "pp":
        par = (integer(o["k"], what, 1, 4),)
    else:
        h = integer(o["h"], what, 1, X.v)
        par = (h, integer(o["s"], what, 0, X.v - h))
    den, Z = read_Y(f if f != "pp" else "pp%d" % par, o["Y"], what)
    return f, par, den, Z


def split_form(k, branch):
    """3.9: g_k as (constant, [coefficients of N_0..N_5])"""
    a, b, c, d = branch
    L, unit = [i * (i - 1) // 2 for i in range(6)], lambda j: [int(i == j) for i in range(6)]
    return [(-a, L), (b, [-x for x in L]), (-c, unit(4)), (d, [-x for x in unit(4)])][k] if k < 4 else (0, unit(k - 4))


def row_sp(X, p, q, branch):
    """3.9: g_p g_q"""
    (a, A), (b, B) = split_form(p, branch), split_form(q, branch)
    yield (), a * b
    for m in X.types[2]:
        yield m, a * B[m[3]] + b * A[m[3]]
    for m in X.types[4]:
        yield m, A[m[3] + m[7] + m[11] + m[15]] * B[sum(m[12:])]


def fold_rows(X, rows, c):
    for y, form in rows:
        for m, coef in form:
            if m == ():
                c[X.one] += y * coef / X.K
            else:
                c[X.index[m]] += y * coef


def fold_blocks(X, blocks, c):
    GEN = {"A": (block_A, den_A), "G1": (block_G1, den_G1), "B0": (block_B0, den_B0), "B1": (block_B1, den_B1), "panel": (block_panel, den_panel)}
    out, loc = [], {0: [], 1: []}
    for f, par, den, Z in blocks:
        acc = [0] * X.n
        if f == "loc":
            s, e, R, mode = par
            loc[mode].append((s, e, R, X.dmin if mode and s == 1 else 1, Z, acc))
            out.append((acc, den * den_loc(X, s, e, R)))
        elif f == "pp":
            for p, q, o, n in pair_table(X, par[0], {p for p, _ in Z}):
                z = Z.get((p, q))
                if z:
                    acc[o] += n * z * (1 if p == q else 2)
            out.append((acc, den))
        else:
            gen, d = GEN[f]
            for m, n, p, q in gen(X, *par):
                z = Z.get((p, q))
                if z:
                    acc[X.index[m]] += n * z
            out.append((acc, den * d(X, *par)))
    for mode, jobs in loc.items():
        if jobs:
            loc_run(X, mode, jobs)
    for acc, den in out:
        for o, a in enumerate(acc):
            if a:
                c[o] += F(a, den)


def no_float(s):
    raise Reject("JSON float or special number %r" % s)


def no_dup(pairs):
    d = dict(pairs)
    need(len(d) == len(pairs), "repeated JSON field")
    return d


def evaluate(X, cert, cov, branch=None):
    """VALUE of section 5 for the parsed eq / rows / blocks"""
    need(all(type(cert[k]) is list for k in ("eq", "rows", "blocks")), "eq, rows, blocks must be lists")
    c = [F(0)] * X.n
    rows = []
    for i, t in enumerate(cert["eq"]):
        what = "eq[%d]" % i
        need(type(t) is list and len(t) == 2, what + ": pair expected")
        s = ints(t[0], 8, what)
        need(s in X.ext3, what + ": not a 3-type")
        rows.append((num(t[1], what), eq(X, s)))
    rows += [read_row(X, o, cov, branch, "rows[%d]" % i) for i, o in enumerate(cert["rows"])]
    blocks = [read_block(X, o, cov, "blocks[%d]" % i) for i, o in enumerate(cert["blocks"])]
    fold_rows(X, rows, c)
    fold_blocks(X, blocks, c)
    return X.value(c)


def check(path):
    """-> (v, covering, branch, VALUE) of a well formed certificate; raises Reject. The certificate is accepted iff VALUE < 0."""
    with open(path, encoding="utf-8") as fh:
        try:
            cert = json.load(fh, parse_float=no_float, parse_constant=no_float, object_pairs_hook=no_dup)
        except (ValueError, RecursionError) as e:
            raise Reject("not valid JSON: %s" % e)
    branch = None
    if type(cert) is dict and "branch" in cert:
        branch = ints(cert.pop("branch"), 2, "branch", 0)
        need(branch[0] <= branch[1], "branch: empty interval")
        if "branch4" in cert:
            branch += ints(cert.pop("branch4"), 2, "branch4", 0)
            need(branch[2] <= branch[3], "branch4: empty interval")
    fields(cert, ["format", "v", "K", "covering", "eq", "rows", "blocks"], "certificate")
    need(is_int(cert["K"]) and cert["K"] == EDGES, "K must be %d" % EDGES)
    need(cert["format"] == "m5-%d/1" % EDGES, "unknown format")
    v = integer(cert["v"], "v", 9, 29)
    cov = cert["covering"]
    need(type(cov) is bool, "covering must be true or false")
    need(not cov or v >= 18, "covering must be false for v <= 17")
    X = Ctx(v, EDGES)
    need(v not in COUNTS or X.counts() == COUNTS[v], "internal: wrong number of types")
    return v, cov, branch, evaluate(X, cert, cov, branch)


def gap(iv, top=10 * EDGES ** 2):
    """smallest integer of 0..top outside the union of the intervals, or None"""
    x = 0
    for a, b in sorted(iv):
        if a > x:
            break
        x = max(x, b + 1)
    return x if x <= top else None


def hole(cells):
    """a pair (L, N_4) of [0, 10 K^2] x [0, K^2] outside all rectangles (a, b, c, d), or None; the set of rectangles that meet a line L = x changes only at the points x tried here"""
    for x in sorted({0} | {r[0] for r in cells} | {r[1] + 1 for r in cells}):
        if x <= 10 * EDGES ** 2:
            y = gap([r[2:] for r in cells if r[0] <= x <= r[1]], EDGES ** 2)
            if y is not None:
                return x, y
    return None


def main(argv):
    global THREADS
    if argv[:1] == ["--threads"] and len(argv) > 1 and argv[1].isdigit() and int(argv[1]) > 0:
        THREADS, argv = int(argv[1]), argv[2:]
    if not argv or argv[0].startswith("-"):
        print(__doc__, file=sys.stderr)
        return 2
    done, bad = {}, 0
    for path in argv:
        name = os.path.basename(path)
        try:
            v, cov, branch, val = check(path)
            head = "v=%d covering=%s%s VALUE%s=%.6e" % (v, str(cov).lower(), "" if branch is None else " %d<=L<=%d" % branch[:2] + (" %d<=N4<=%d" % branch[2:] if branch[2:] else ""), "" if val.denominator > 10 ** 12 else "=%s" % val, val)
            if val < 0:
                done.setdefault(v, []).append((branch or (0, 10 * EDGES ** 2)) + (() if branch and branch[2:] else (0, EDGES ** 2)))
                print("ACCEPTED %s: %s < 0" % (name, head), flush=True)
                continue
            why = head + " is not negative"
        except Reject as e:
            why = str(e)
        except Exception as e:                       # fail closed
            why = "%s: %s" % (type(e).__name__, e)
        bad += 1
        print("REJECTED %s: %s" % (name, why), flush=True)
    missing = [v for v in range(17, 30) if hole(done.get(v, [])) is not None]
    if missing:
        print("THEOREM NOT PROVED: v not (or not completely) excluded: %s" % ", ".join("%d (L = %d, N4 = %d)" % ((v,) + hole(done[v])) if v in done else str(v) for v in missing))
    elif bad:
        print("THEOREM: v = 17..29 all accepted, but %d file(s) rejected" % bad)
    else:
        print("THEOREM PROVED: v = 17..29 all accepted, hence m(5) >= %d (SPEC43.md, section 1)" % (EDGES + 1))
    return 1 if bad else 3 if missing else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
