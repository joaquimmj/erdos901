#!/usr/bin/env python3
"""Exact checker for the m(5) >= 38 certificates described in SPEC.md.

Usage: check_m5_38.py cert_19.json cert_20.json ...

Written from SPEC.md only.  From a file it uses the multipliers, the tangent points, the kinds, the choice
useV and the grid size; every row is recomputed from its definition.  Standard library only.

Rounding.  The certificate shows  0 <= c.T  with T >= 0, T[ONE] = K, T[m] <= K^d(m).  Every row satisfies
row.T >= 0 and every equality EQ.T = 0, so for multipliers y >= 0 and mu, c.T >= 0; replacing any coefficient of
c by a LARGER number keeps c.T >= 0, because T >= 0.  Hence it is sound to work with integers in units of 2^-N as
long as each coefficient is rounded UP (function `up`).  The multipliers themselves may be rounded in any
direction: the rounded y' >= 0 and mu' are legal multipliers too.  In the order rows the numbers A, B, b, q, w
are upper bounds of nonnegative quantities that enter only through sums and products (the one difference,
b[i2,z]-b[i2,0], is taken between the rounded numbers, which is what the inequality of kind 2 asks for),
so rounding them up is sound as well.  The final test is an exact comparison of integers.
"""
import json
import re
import sys
import time
from collections import Counter, defaultdict
from decimal import Context, Decimal, ROUND_CEILING
from fractions import Fraction
from functools import lru_cache
from itertools import permutations
from math import ceil, comb, floor, prod

N = 256
UNIT = 1 << N


def up(num, den):
    """ceil(num/den), den > 0."""
    return -(-num // den)


# ---------------------------------------------------------------- types
# A type of r ordered edges is the tuple of its 2^r region sizes, index = bitmask (bit 0 = first edge), entry 0 =
# vertices in no edge, total = v.

def extend(r):
    """All types obtained from r by adding one more 5-edge (its bit is the highest)."""
    out = []

    def rec(s, left, ks):
        if s == len(r) - 1:
            if left <= r[s]:
                ks += (left,)
                out.append(tuple(a - b for a, b in zip(r, ks)) + ks)
            return
        for x in range(min(left, r[s]) + 1):
            rec(s + 1, left - x, ks + (x,))
    rec(0, 5, ())
    return out


PERMS = [[sum(1 << p[i] for i in range(4) if s >> i & 1) for s in range(16)] for p in permutations(range(4))]


class Space:
    """Orbits of 4-types on v vertices, and the linear forms built from them (dict orbit -> coefficient, where
    the coefficient is the sum over the ordered types of the orbit)."""

    def __init__(self, v, K):
        self.v, self.K = v, K
        types = [(v,)]
        for _ in range(4):
            types = [m for r in types for m in extend(r)]
        self.orbit, self.size, self.distinct = {}, [], []
        for m in types:
            if m not in self.orbit:
                images = {tuple(m[s] for s in p) for p in PERMS}
                self.orbit.update((x, len(self.size)) for x in images)
                self.size.append(len(images))
                self.distinct.append(sum(not any(all(m[s] == 0 for s in range(16) if (s >> i ^ s >> j) & 1)
                                                 for j in range(i)) for i in range(4)))
        self.one = self.orbit[(v - 5,) + (0,) * 14 + (5,)]
        self._ext, self._mono, self._order = {}, {}, None

    def orb(self, r):
        """Orbit of a type of 1..4 edges, the last edge being repeated up to 4."""
        while len(r) < 16:
            h = len(r) // 2
            r = r[:h] + (0,) * (2 * h) + r[h:]
        return self.orbit[r]

    def ext(self, r, d):
        """All types extending r by d edges."""
        if (r, d) not in self._ext:
            self._ext[r, d] = [r] if d == 0 else [m for x in self.ext(r, d - 1) for m in extend(x)]
        return self._ext[r, d]

    # ------------------------------------------------------------ base rows
    def check_type(self, r, nf):
        if len(r) != 1 << nf or min(r) < 0 or sum(r) != self.v:
            raise ValueError('bad region sizes %s' % (r,))
        if any(sum(x for s, x in enumerate(r) if s >> i & 1) != 5 for i in range(nf)):
            raise ValueError('fixed edges are not 5-sets in %s' % (r,))

    def mono(self, r, d):
        """Sum over d extra edges of [all d monochromatic], grouped: list of (profile, [(orbit, count)]), where
        profile[s] = (A, B): A given vertices of region s must lie in S and B other given ones outside S."""
        if (r, d) not in self._mono:
            n, groups = len(r), defaultdict(Counter)
            for m in self.ext(r, d):
                o = self.orb(m)
                for inside in range(1 << d):        # the extra edges that lie in S; the others lie in V\S
                    A, B, ok = [0] * n, [0] * n, True
                    for idx in range(n, len(m)):
                        if m[idx]:
                            t, s = divmod(idx, n)   # t = set of extra edges, s = region of the fixed edges
                            if t & inside and t & ~inside:
                                ok = False
                                break
                            (A if t & inside else B)[s] += m[idx]
                    if ok:
                        groups[tuple(zip(A, B))][o] += 1
            self._mono[r, d] = [(p, list(c.items())) for p, c in groups.items()]
        return self._mono[r, d]

    def mono_row(self, r, c, poly):
        """E sum_d poly[d] f(S)^d, S uniform with c[s] vertices in region s, as (numerators, denominator)."""
        if len(c) != len(r) or any(not 0 <= y <= x for x, y in zip(r, c)):
            raise ValueError('bad shape %s for S in %s' % (c, r))
        row, den = defaultdict(int), prod(map(comb, r, c))
        for d, p in enumerate(poly):
            if p and (d or len(r) > 1):
                for profile, orbits in self.mono(r, d):
                    q = p
                    for x, y, (A, B) in zip(r, c, profile):
                        q *= comb(x - A - B, y - A) if y >= A else 0
                    if q:
                        for o, count in orbits:
                            row[o] += q * count
        if len(r) == 1:                             # nf = 0: the constant 1 is T[ONE]/K
            row = defaultdict(int, {o: q * self.K for o, q in row.items()})
            row[self.one] += poly[0] * den
            den *= self.K
        return row, den

    def point_row(self, r, pts, poly):
        """E sum_d poly[d] X^d, X = number of edges containing the random point(s) x (,y) in the regions pts."""
        if any(not 0 <= a < len(r) for a in pts):
            raise ValueError('no region %s' % (pts,))

        def ways(q):                                # ordered choices of distinct points among q[a] (and q[b])
            if len(pts) == 1:
                return q[pts[0]]
            a, b = pts
            return q[a] * (q[b] - (a == b))
        den = ways(r)
        if den <= 0:
            raise ValueError('no point(s) in regions %s of %s' % (pts, r))
        row, n = defaultdict(int), len(r)
        for d, p in enumerate(poly):
            for m in self.ext(r, d):
                q = ways(m[-n:])                    # last n entries: vertices lying in all d extra edges
                if q:
                    row[self.orb(m)] += p * q
        return row, den

    def base_row(self, tag):
        """(numerators by orbit, common denominator) of the base row `tag`."""
        g = re.fullmatch(r'(?:(P|D|C)|(I|T|DD|CC)(-?\d+)):([\d,]+)\|([\d,]+)|F:(\d+),(-?\d+),(-?\d+)', tag)
        if not g:
            raise ValueError('malformed tag')
        if g[6]:
            k, l = int(g[7]), int(g[8])
            return self.mono_row((self.v,), (int(g[6]),), poly_from_roots(k, k + 1, l, l + 1))
        fam, k = g[1] or g[2], int(g[3] or 0)
        roots = {'P': (1,), 'D': (-(-(self.v - 1) // 4),), 'C': (1,), 'T': (1, k, k + 1)}.get(fam, (k, k + 1))
        r, c = (tuple(int(x) for x in s.split(',')) for s in (g[4], g[5]))
        self.check_type(r, 4 - len(roots))
        if fam in 'PIT':
            return self.mono_row(r, c, poly_from_roots(*roots))
        if len(c) != (1 if fam[0] == 'D' else 2):
            raise ValueError('wrong number of points')
        return self.point_row(r, c, poly_from_roots(*roots))

    def eq_row(self, m):
        """Sum of T over the extensions of the 3-type (m_1..m_7), minus K T[sigma, e4 = e3]."""
        if len(m) != 7 or any(type(x) is not int for x in m):
            raise ValueError('malformed 3-type')
        r = (self.v - sum(m),) + tuple(m)
        self.check_type(r, 3)
        row = Counter(self.orb(x) for x in self.ext(r, 1))
        row[self.orb(r)] -= self.K
        return row

    # ------------------------------------------------------------ order rows
    def order_lists(self):
        """Incidence data of the tuples (e0,f), (e0,f,e), (e0,f,e1,e2) used by the rows k >= 1."""
        if self._order is None:
            r = (self.v - 5, 5)                                     # bits: e0 = 1, f = 2, e or e1 = 4, e2 = 8
            pairs = [(self.orb(m), m[3]) for m in self.ext(r, 1) if m[3] < 5]
            # (orbit, i = |e & e0|, j = |f & e0|, |(e & f) \ e0|) when e & f & e0 is empty and e & f is not
            triples = [(self.orb(m), m[5], m[3], m[6]) for m in self.ext(r, 2) if m[7] == 0 < m[6]]
            quads = Counter((self.orb(m), m[3], m[5] + m[13], m[9] + m[13], m[12], m[5] + m[9] + m[13])
                            for m in self.ext(r, 3)
                            if m[6] == 1 == m[10] and m[7] == m[11] == m[14] == m[15] == 0)
            self._order = pairs, triples, quads
        return self._order

    def order_row(self, o):
        """Row of section 4 in units of 2^-N, every coefficient rounded up."""
        k, G, useV = o['k'], o['G'], o['useV']
        if type(k) is not int or not 0 <= k <= 4 or type(G) is not int or G < 1:
            raise ValueError('bad k or G')
        if len(useV) != G or any(x not in (0, 1) for x in useV):
            raise ValueError('bad useV')
        free = range(5) if k else range(1)          # possible |e & e0|

        # --- cells bounded by the vertex count V_a: X at (a+1)/G, Y at 1-a/G, cell length 1/G
        V0, VX, VY, VXY = 0, [0] * 5, [0] * 5, [[0] * 5 for _ in range(5)]
        for a in range(G):
            if useV[a]:
                AX, BX = tangent(number(o['LX'][a]), a + 1, G)
                AY, BY = tangent(number(o['LY'][a]), G - a, G)
                V0 += AX * AY
                for i in free:
                    VX[i] += BX[4 - i] * AY
                    VY[i] += AX * BY[4 - i]
                    for j in free:
                        VXY[i][j] += BX[4 - i] * BY[4 - j]
        scale = G << N
        V0, VX, VY = up(V0, scale), [up(x, scale) for x in VX], [up(x, scale) for x in VY]
        VXY = [[up(x, scale) for x in line] for line in VXY]

        # --- cells bounded by the edge count F_a, separately for each j = |f & e0|; j <= 5-k since f avoids P
        F = {}
        for j in (range(min(4, 5 - k) + 1) if k else range(1)):
            F[j] = self.edge_cells(o, j, free)

        row = defaultdict(int)
        if k == 0:
            # no e0; a sum over nothing is T[ONE]/K, a sum over f is T[ONE]
            W0, Wn, WC, Wq = F[0]
            row[self.one] += up(self.v * V0 - UNIT, self.K) + 20 * W0 + 5 * (VX[0] + VY[0])
            for m in self.ext((self.v - 5, 5), 1):
                row[self.orb(m)] += m[3] * VXY[0][0] + (4 * (Wn[0] + WC[0]) if m[3] == 1 else 0)
            for m in self.ext((self.v - 5, 5), 2):  # bits: f = 1, e1 = 2, e2 = 4
                if m[3] == 1 == m[5] and m[7] == 0:
                    row[self.orb(m)] += Wq[0][0][m[6]]
            return row

        def pr(i, j):                               # numerator over C(5,k)
            return comb(5 - i - j, k - i) if i <= k and i + j <= 5 else 0
        den = comb(5, k)
        pairs, triples, quads = self.order_lists()
        row[self.one] += (self.v - 5) * V0 - UNIT
        for t, j in pairs:
            # for j = 4 there is a single free vertex y1 and no y2: one choice instead of (5-j)(4-j)
            row[t] += up((5 - j) * (pr(j, 0) * VX[j] + pr(0, j) * VY[j]), den)
            if pr(0, j):
                row[t] += up(pr(0, j) * ((5 - j) * (4 - j) or 1) * F[j][0], den)
        for t, i, j, x in triples:
            if pr(i, j):
                row[t] += up(pr(i, j) * x * VXY[i][j], den)
                if x == 1:
                    row[t] += up(pr(i, j) * ((4 - j) or 1) * (F[j][1][i] + F[j][2][i]), den)
        for (t, j, i, i2, z, u), count in quads.items():
            if pr(u, j):
                row[t] += up(count * pr(u, j) * F[j][3][i][i2][z], den)
        return row

    def edge_cells(self, o, j, free):
        """Weights, summed over the cells with useV = 0, of 1, n_i, C_i2 and of the quadruples (i,i2,z)."""
        G, useV, L1 = o['G'], o['useV'], o['L1'][j]
        W0, Wn, WC = 0, [0] * 5, [0] * 5
        Wq = [[[0] * (5 - i2) for i2 in range(5)] for _ in range(5)]
        if j == 4:                                  # one free vertex: density 1, kind 1
            for a in range(G):
                if not useV[a]:
                    A1, B1 = tangent(number(L1[a]), a + 1, G)
                    W0 += A1
                    for i in free:
                        Wn[i] += B1[4 - i]
            return up(W0, G), [up(x, G) for x in Wn], WC, Wq
        kind, L2, second = o['kind'][j], o['L2'][j], {}
        pairs2 = [(i2, z) for i2 in free for z in range(5 - i2)]
        for a in range(G):
            if useV[a]:
                continue
            if len(kind[a]) != G - a or set(kind[a]) - set('012'):
                raise ValueError('illegal kinds for j=%d a=%d' % (j, a))
            s1 = s2 = 0
            S = dict.fromkeys(pairs2, 0)
            for b, ch in enumerate(kind[a], a):
                w = weight(G, 3 - j, b, a == b)
                if ch == '0':
                    W0 += w << N
                elif ch == '1':
                    s1 += w
                else:
                    if b not in second:
                        A2, B2 = tangent(number(L2[b]), b + 1, G)
                        second[b] = A2, {(i2, z): max(B2[4 - i2 - z], B2[4 - i2]) for i2, z in pairs2}
                    A2, b2 = second[b]
                    s2 += w * A2
                    for key in pairs2:
                        S[key] += w * b2[key]
            s2 = up(s2, UNIT)
            A1, B1 = tangent(number(L1[a]), a + 1, G) if s1 or s2 or any(S.values()) else (0, [0] * 5)
            W0 += A1 * (s1 + s2)
            for i in free:
                Wn[i] += B1[4 - i] * (s1 + s2)
                WC[i] += A1 * up(S[i, 0], UNIT)
                q = up((a + 1) ** (4 - i) << N, G ** (4 - i))
                for i2, z in pairs2:
                    Wq[i][i2][z] += B1[4 - i] * up(S[i2, 0], UNIT) + q * up(S[i2, z] - S[i2, 0], UNIT)
        return (up(W0, UNIT), [up(x, UNIT) for x in Wn], [up(x, UNIT) for x in WC],
                [[[up(x, UNIT) for x in c] for c in line] for line in Wq])


def poly_from_roots(*roots):
    """Coefficients (constant first) of prod (X - root)."""
    p = [1]
    for r in roots:
        p = [a - r * b for a, b in zip([0] + p, p + [0])]
    return p


# ---------------------------------------------------------------- numbers, tangents, weights
def number(x):
    """Exact value of a number of the file: int, "p/q" or decimal string (JSON decimals arrive as Fraction)."""
    if type(x) not in (int, str, Fraction):
        raise ValueError('not a number: %r' % (x,))
    return Fraction(x)


# decimal's exp and ln are correctly rounded (half even), so the neighbour on the right side is a true bound.
CTX = Context(prec=110, rounding=ROUND_CEILING)


def dec_up(num, den):
    return CTX.divide(Decimal(num), Decimal(den))


def exp_low(L):
    """kappa in units of 2^-N, 0 <= kappa <= exp(-L)."""
    if L > N:                                       # exp(-N) < 2^-N
        return 0
    return floor(Fraction(CTX.exp(dec_up(L.numerator, L.denominator).copy_negate()).next_minus(CTX)) * UNIT)


@lru_cache(None)
def lam_up(n, G, e):
    """lambda >= -ln(1-(n/G)^e) in units of 2^-N; None if the probability is 1."""
    p, q = n ** e, G ** e
    return None if p == q else ceil(Fraction(CTX.ln(dec_up(q, q - p)).next_plus(CTX)) * UNIT)


@lru_cache(None)
def tangent(L, n, G):
    """(A, [B_e for e = 0..4]) in units of 2^-N with 1-prod_e (1-p_e)^(n_e) <= A + sum_e B_e n_e for all integers
    n_e >= 0, where p_e = (n/G)^e: A = 1-kappa(1+L), B_e = kappa lambda_e, or 1-A if p_e = 1."""
    if L < -1:
        raise ValueError('tangent point < -1')      # then 1-A < 0; for L >= -1 both A and 1-A are >= 0
    kappa = exp_low(L)
    u, d = (kappa * (1 + L)).as_integer_ratio()     # 1-A = u/d
    lam = [lam_up(n, G, e) for e in range(5)]
    return up(UNIT * d - u, d), [up(u, d) if x is None else up(kappa * x, UNIT) for x in lam]


@lru_cache(None)
def weight(G, p, b, diagonal):
    """Integral of (1-t2)^p over t2 in cell b and t1 in cell a, t1 < t2 (a = b if diagonal, else any a < b)."""
    x, y = G - b, G - b - 1                         # with u = 1-t2: u runs from y/G to x/G
    if diagonal:                                    # t2 - b/G = x/G - u
        num = (p + 2) * x * (x ** (p + 1) - y ** (p + 1)) - (p + 1) * (x ** (p + 2) - y ** (p + 2))
        return up(num << N, (p + 1) * (p + 2) * G ** (p + 2))
    return up((x ** (p + 1) - y ** (p + 1)) << N, (p + 1) * G ** (p + 2))


# ---------------------------------------------------------------- certificate
space = lru_cache(1)(Space)


def check(cert):
    """Value of the acceptance criterion of section 5 (certificate valid iff < 0); ValueError if malformed."""
    v, K = cert['v'], cert['K']
    if type(v) is not int or type(K) is not int or v < 9 or K < 1:
        raise ValueError('bad v or K')
    if cert['dmin'] != -(-(v - 1) // 4):
        raise ValueError('dmin is not ceil((v-1)/4)')
    sp = space(v, K)
    c = [0] * len(sp.size)

    def add(row, den, y):
        for o, q in row.items():
            c[o] += up(y * q, den)

    def multiplier(y):
        y = number(y)
        if y < 0:
            raise ValueError('negative multiplier')
        return floor(y * UNIT)

    for tag, y in cert['base']:
        try:
            add(*sp.base_row(tag), multiplier(y))
        except ValueError as e:
            raise ValueError('base row %r: %s' % (tag, e))
    for sigma, mu in cert['eq']:
        add(sp.eq_row(sigma), 1, floor(number(mu) * UNIT))
    for o in cert['order']:
        add(sp.order_row(o), UNIT, multiplier(o['y']))
    value = c[sp.one] * K + sum(x * K ** d for o, (x, d) in enumerate(zip(c, sp.distinct)) if x > 0 and o != sp.one)
    return Fraction(value, UNIT)


def bad_constant(x):
    raise ValueError('illegal number %s' % x)


def main(files):
    done = []
    for name in files:
        t = time.time()
        try:
            with open(name) as fh:
                cert = json.load(fh, parse_float=Fraction, parse_constant=bad_constant)
            value = check(cert)
        except (ValueError, KeyError, IndexError, TypeError, ZeroDivisionError, OSError) as e:
            print('%s: REJECT (%s: %s)' % (name, type(e).__name__, e), flush=True)
            continue
        head = 'v=%d K=%d, %d base, %d eq, %d order rows' % (cert['v'], cert['K'], len(cert['base']),
                                                            len(cert['eq']), len(cert['order']))
        print('%s: %s  value %.12g  (%s, %.1f s)' % (name, 'ACCEPT' if value < 0 else 'REJECT', value, head,
                                                    time.time() - t), flush=True)
        if value < 0:
            done.append((cert['v'], cert['K']))
    print('%d of %d files accepted; accepted (v,K): %s' % (len(done), len(files), sorted(done)))
    if set(done) >= {(v, 37) for v in range(19, 27)}:
        print('all of v = 19..26 with K = 37 accepted')
    return 0 if files and len(done) == len(files) else 1


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
