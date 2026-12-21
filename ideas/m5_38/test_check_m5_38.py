#!/usr/bin/env python3
"""Tests of check_m5_38.py: every row against a brute-force evaluation of its definition on small hypergraphs, the
probability bounds of section 4 against exact probabilities, and the 51-edge non-2-colourable hypergraph.
Run: python3 test_check_m5_38.py [name of a test ...]"""
import json
import os
import random
import sys
import tempfile
import time
from collections import Counter
from decimal import Decimal, getcontext
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, permutations, product
from math import comb, factorial

import check_m5_38 as C

getcontext().prec = 70
TOL = Decimal(10) ** -50


# ---------------------------------------------------------------- helpers, independent of the checker
def random_hypergraph(rng, v, K):
    E = set()
    while len(E) < K:
        E.add(frozenset(rng.sample(range(v), 5)))
    return sorted(E, key=sorted)


def regions(v, tup):
    """Vertices split by the set of edges of tup that contain them (bitmask, bit 0 = first edge)."""
    out = [[] for _ in range(1 << len(tup))]
    for x in range(v):
        out[sum(1 << i for i, e in enumerate(tup) if x in e)].append(x)
    return out


def sizes(v, tup):
    return tuple(map(len, regions(v, tup)))


def T_of(sp, E):
    """T by orbit (the common value over the ordered types of the orbit)."""
    total = [0] * len(sp.size)
    inc = [[x in e for e in E] for x in range(sp.v)]
    for q in combinations_with_replacement(range(len(E)), 4):
        m = [0] * 16
        a, b, c, d = q
        for r in inc:
            m[r[a] + 2 * r[b] + 4 * r[c] + 8 * r[d]] += 1
        orderings = factorial(4)
        for n in Counter(q).values():
            orderings //= factorial(n)
        total[sp.orbit[tuple(m)]] += orderings
    assert sum(total) == len(E) ** 4 and all(t % s == 0 for t, s in zip(total, sp.size))
    return [t // s for t, s in zip(total, sp.size)]


def dot(row, T):
    return sum(q * T[o] for o, q in row.items())


def f(E, S):
    return sum(e <= S or not e & S for e in E)


FAMILIES = {'P': 3, 'I': 2, 'T': 1, 'F': 0, 'D': 3, 'DD': 2, 'C': 3, 'CC': 2}


def random_row(rng, v, E, fam):
    """(tag, function giving the row value by brute force) for a type that occurs in E."""
    nf, k, l = FAMILIES[fam], rng.randint(0, 4), rng.randint(0, 4)
    dmin = (v + 2) // 4                                             # ceil((v-1)/4)
    assert dmin - 1 < Fraction(v - 1, 4) <= dmin
    r = sizes(v, [rng.choice(E) for _ in range(nf)])
    if fam in 'PITF':
        c = tuple(rng.randint(0, x) for x in r)
        g = {'P': lambda n: n - 1, 'I': lambda n: (n - k) * (n - k - 1),
             'T': lambda n: (n - 1) * (n - k) * (n - k - 1),
             'F': lambda n: (n - k) * (n - k - 1) * (n - l) * (n - l - 1)}[fam]

        def values(R):
            for parts in product(*(combinations(x, y) for x, y in zip(R, c))):
                yield g(f(E, frozenset(sum(parts, ()))))
    elif fam in ('D', 'DD'):
        c = (rng.choice([s for s, x in enumerate(r) if x]),)

        def values(R):
            for x in R[c[0]]:
                deg = sum(x in e for e in E)
                yield deg - dmin if fam == 'D' else (deg - k) * (deg - k - 1)
    else:
        c = rng.choice([(a, b) for a in range(len(r)) for b in range(len(r)) if r[a] and r[b] - (a == b) > 0])

        def values(R):
            for x in R[c[0]]:
                for y in R[c[1]]:
                    if x != y:
                        cod = sum(x in e and y in e for e in E)
                        yield cod - 1 if fam == 'C' else (cod - k) * (cod - k - 1)

    def direct():
        total = Fraction(0)
        for tup in product(E, repeat=nf):
            if sizes(v, tup) == r:
                val = list(values(regions(v, tup)))
                total += Fraction(sum(val), len(val))
        return total
    if fam == 'F':
        return 'F:%d,%d,%d' % (c[0], k, l), direct
    return '%s%s:%s|%s' % (fam, k if fam in ('I', 'T', 'DD', 'CC') else '', ','.join(map(str, r)),
                           ','.join(map(str, c))), direct


# --- section 4, evaluated edge by edge
def tangent(L, t):
    """A and p -> B for 1-prod(1-p) <= A + sum B(p), with 60+ digits."""
    kappa = (-Decimal(L)).exp()
    A = 1 - kappa * (1 + Decimal(L))
    return A, lambda e: 1 - A if t ** e == 1 else -kappa * (1 - t ** e).ln()


def second_order_bound(kind, E1, E2, t1, t2, L1, L2):
    """Bound for P(some edge of E1 has its other vertices before t1 and some edge of E2 before t2 | t1 < t2).
    An edge is (i, R): i vertices of e0 (all in P), R = set of its other free vertices, |R| = 4-i."""
    if kind == '0':
        return Decimal(1)
    A1, B1 = tangent(L1, t1)
    Q = A1 + sum(B1(4 - i) for i, _ in E1)
    if kind == '1':
        return Q
    A2, B2 = tangent(L2, t2)

    def b(i, z):
        return max(B2(4 - i - z), B2(4 - i))
    return (Q * (A2 + sum(b(i, 0) for i, _ in E2))
            + sum(t1 ** (4 - i) * sum(b(i2, len(R & R2)) - b(i2, 0) for i2, R2 in E2) for i, R in E1))


def cell_weight(G, p, a, b):
    """Integral of (1-t2)^p over t1 in cell a, t2 in cell b, t1 < t2, by Boole's rule (exact up to degree 5)."""
    def h(t):
        return (t - Fraction(a, G) if a == b else Fraction(1, G)) * (1 - t) ** p
    x = Fraction(sum(c * h(Fraction(4 * b + n, 4 * G)) for n, c in enumerate((7, 32, 12, 32, 7))), 90 * G)
    return Decimal(x.numerator) / x.denominator


def direct_order(v, E, o):
    k, G, total = o['k'], o['G'], Decimal(0)
    cases = [(e0, frozenset(P)) for e0 in E for P in combinations(sorted(e0), k)] if k else [(frozenset(), frozenset())]
    w = {(p, a, b): cell_weight(G, p, a, b) for p in range(4) for a in range(G) for b in range(a, G)}
    for e0, P in cases:
        free, late = [x for x in range(v) if x not in e0], e0 - P
        blue = [e for e in E if not e & late]                       # may force a free vertex
        red = [e for e in E if not e & P and e != e0]               # may be the f of (*)
        for a in range(G):
            t1 = Decimal(a + 1) / G
            if o['useV'][a]:
                s = Decimal(G - a) / G
                (AX, BX), (AY, BY) = tangent(o['LX'][a], t1), tangent(o['LY'][a], s)
                for x in free:
                    total += ((AX + sum(BX(4 - len(e & e0)) for e in blue if x in e))
                              * (AY + sum(BY(4 - len(e & e0)) for e in red if x in e)) / G)
                continue
            for g in red:
                j = len(g & e0)
                force = {y: [(len(e & e0), e - e0 - {y}) for e in blue if e & g == {y}] for y in g - e0}
                if j == 4:
                    (y, E1), = force.items()
                    total += second_order_bound('1', E1, None, t1, None, o['L1'][4][a], None) / G
                    continue
                for y1, y2 in permutations(sorted(g - e0), 2):
                    for b in range(a, G):
                        total += w[3 - j, a, b] * second_order_bound(
                            o['kind'][j][a][b - a], force[y1], force[y2], t1, Decimal(b + 1) / G,
                            o['L1'][j][a], o['L2'][j][b])
    return total / comb(5, k) - (len(E) if k else 1)


def random_order(rng, k, G, top=2.5, useV=None):
    def L():
        return '%.6f' % rng.uniform(0, top)
    js = 5 if k else 1
    return {'k': k, 'G': G, 'y': '1', 'useV': useV or [rng.randint(0, 1) for _ in range(G)],
            'LX': [L() for _ in range(G)], 'LY': [L() for _ in range(G)],
            'L1': [[L() for _ in range(G)] for _ in range(js)],
            'L2': [[L() for _ in range(G)] for _ in range(min(js, 4))],
            'kind': [[''.join(rng.choice('012') for _ in range(a, G)) for a in range(G)] for _ in range(min(js, 4))]}


def to_decimal(n):
    return Decimal(n) / C.UNIT


# ---------------------------------------------------------------- tests
def test_types():
    for v, n, orbits in ((19, 15790, 1061), (20, 15791, 1062), (26, 15791, 1062)):
        sp = C.Space(v, 37)
        assert (len(sp.orbit), len(sp.size)) == (n, orbits)
    # d(m) and the invariance under permutations, on random 4-tuples with repetitions
    rng = random.Random(1)
    E = random_hypergraph(rng, 20, 6)
    for _ in range(300):
        q = [rng.choice(E) for _ in range(4)]
        o = sp.orbit[sizes(26, q)]
        assert sp.distinct[o] == len(set(q))
        assert all(sp.orbit[sizes(26, p)] == o for p in permutations(q))


def test_base_rows():
    rng, n = random.Random(2), Counter()
    for v, K, rep in ((9, 5, 5), (10, 6, 5), (11, 7, 5), (12, 5, 4), (9, 9, 3)):
        E, sp = random_hypergraph(rng, v, K), C.Space(v, K)
        T = T_of(sp, E)
        for fam in FAMILIES:
            for _ in range(rep):
                tag, direct = random_row(rng, v, E, fam)
                row, den = sp.base_row(tag)
                want = direct()
                assert Fraction(dot(row, T), den) == want, (tag, want)
                n[fam] += 1
                n['nonzero'] += want != 0
    print('   ', dict(n))


def test_eq_rows():
    rng = random.Random(3)
    E, sp = random_hypergraph(rng, 11, 7), C.Space(11, 7)
    T = T_of(sp, E)
    for tup in combinations_with_replacement(E, 3):
        row = sp.eq_row(list(sizes(11, tup)[1:]))
        assert dot(row, T) == 0 and T[sp.orb(sizes(11, tup))] > 0


def test_order_rows():
    rng = random.Random(4)
    # the first two lists make rare incidences occur: |f & e0| = 3, 4; and |e2 & e0| = 3 with e2 meeting e1 outside e0
    for v, E in ((9, ((0, 1, 2, 3, 4), (0, 1, 2, 3, 5), (0, 1, 2, 5, 6), (0, 5, 6, 7, 8), (3, 4, 6, 7, 8), (1, 4, 5, 7, 8))),
                 (12, ((0, 1, 2, 3, 4), (5, 6, 7, 8, 9), (0, 1, 2, 5, 10), (0, 1, 2, 6, 10), (0, 1, 7, 10, 11))),
                 (11, random_hypergraph(rng, 11, 7))):
        E, sp = [frozenset(e) for e in E], C.Space(v, len(E))
        T = T_of(sp, E)
        for k in range(5):
            for useV in (None, [0, 0, 0], [1, 1, 1]):
                for top in (0.05, 2.5):                             # with a small L, kappa lambda > 1-A occurs
                    o = random_order(rng, k, 3, top, useV)
                    got, want = to_decimal(dot(sp.order_row(o), T)), direct_order(v, E, o)
                    assert abs(got - want) < TOL, (v, k, got, want)
    print('    last value %.6f' % want)


def test_probability_bounds():
    """Kinds 1, 2 and X*Y against the exact probabilities, random edge sets on 6 free vertices outside f."""
    rng, worst = random.Random(5), {}
    pool = range(6)

    def edges(n):
        return [(i, frozenset(rng.sample(pool, 4 - i))) for i in (rng.choice((0, 0, 1, 1, 2, 3)) for _ in range(n))]
    for _ in range(120):
        E1, E2 = edges(rng.randint(1, 6)), edges(rng.randint(1, 6))
        t1, t2 = sorted(rng.sample(range(1, 20), 2))
        L1, L2 = rng.uniform(0, 2), rng.uniform(0, 2)
        p1 = p12 = pxy = 0
        for state in product(((0, t1), (1, t2 - t1), (2, 20 - t2)), repeat=6):  # before t1, between, after t2
            weight = 1
            for _, x in state:
                weight *= x
            early, before2 = ({x for x in pool if state[x][0] <= s} for s in (0, 1))
            one = any(R <= early for _, R in E1)
            p1 += weight * one
            p12 += weight * (one and any(R <= before2 for _, R in E2))
            pxy += weight * (one and any(not R & early for _, R in E2))
        s1, s2 = Decimal(t1) / 20, Decimal(t2) / 20
        for kind, p in (('1', p1), ('2', p12)):
            bound = second_order_bound(kind, E1, E2, s1, s2, L1, L2)
            assert Decimal(p) / 20 ** 6 <= bound + TOL
            worst[kind] = max(worst.get(kind, 0), Decimal(p) / 20 ** 6 / bound)
        (AX, BX), (AY, BY) = tangent(L1, s1), tangent(L2, 1 - s1)
        bound = (AX + sum(BX(4 - i) for i, _ in E1)) * (AY + sum(BY(4 - i) for i, _ in E2))
        assert Decimal(pxy) / 20 ** 6 <= bound + TOL
        worst['XY'] = max(worst.get('XY', 0), Decimal(pxy) / 20 ** 6 / bound)
    print('    largest probability/bound: ' + ', '.join('%s %.3f' % x for x in worst.items()))


def test_exp_ln():
    """kappa and lambda against partial sums of the exponential series (rational arithmetic, no decimal)."""
    def exp_between(x):                                             # x >= 0: lower and upper bound of exp(x)
        s = term = Fraction(1)
        n = 0
        while term > Fraction(1, 10 ** 90) or n < 2 * x:
            n += 1
            term *= x / n
            s += term
        return s, s + 2 * term
    rng = random.Random(6)
    for _ in range(12):
        L = Fraction('%.9f' % rng.uniform(0, 9))
        lo, hi = exp_between(L)
        kappa = Fraction(C.exp_low(L), C.UNIT)
        assert 1 / hi - Fraction(1, 10 ** 70) < kappa <= 1 / lo
        G, e = rng.randint(2, 120), rng.randint(1, 4)
        n = rng.randint(1, G - 1)
        lam, target = Fraction(C.lam_up(n, G, e), C.UNIT), 1 - Fraction(n, G) ** e  # exp(-lam) <= target
        assert 1 / exp_between(lam)[0] <= target * (1 + Fraction(1, 10 ** 80))
        assert 1 / exp_between(lam - Fraction(1, 10 ** 70))[1] > target
    assert C.exp_low(Fraction(0)) <= C.UNIT and C.exp_low(Fraction(10 ** 9)) == 0


def fano51():
    fano = [(0, 1, 2), (0, 3, 4), (0, 5, 6), (1, 3, 5), (1, 4, 6), (2, 3, 6), (2, 4, 5)]
    E = [frozenset(F + (7 + i, 12 + i)) for F in fano for i in range(5)]
    E += [frozenset(t) for t in product(*((7 + i, 12 + i) for i in range(5))) if sum(x < 12 for x in t) % 2]
    return E


def test_fano51():
    E, v = fano51(), 17
    assert len(set(E)) == 51
    masks, full = [sum(1 << x for x in e) for e in E], (1 << v) - 1
    assert all(any(S & m in (0, m) for m in masks) for S in range(full // 2 + 1))       # not 2-colourable
    assert all(any(x in e and y in e for e in E) for x, y in combinations(range(v), 2))
    sp = C.Space(v, 51)
    T = T_of(sp, E)
    assert T[sp.one] == 51 and all(t <= 51 ** d for t, d in zip(T, sp.distinct))
    rng, low, zero = random.Random(7), {}, Counter()
    for fam in FAMILIES:
        for _ in range(60):
            tag = random_row(rng, v, E, fam)[0]
            row, den = sp.base_row(tag)
            x = Fraction(dot(row, T), den)
            assert x >= 0, tag
            zero[fam] += x == 0
            low[fam] = min(low.get(fam, x), x)
    for tup in combinations_with_replacement(rng.sample(E, 12), 3):
        assert dot(sp.eq_row(list(sizes(v, tup)[1:])), T) == 0
    print('    smallest base rows: ' + ', '.join('%s %.4g' % x for x in low.items()), '; zero rows:', dict(zero))
    for k in range(5):
        vals = []
        for top in (0.3, 1, 3):
            for useV in (None, [0] * 12, [1] * 12):
                vals.append(to_decimal(dot(sp.order_row(random_order(rng, k, 12, top, useV)), T)))
        assert min(vals) >= 0
        print('    order rows k=%d: smallest %.4f, largest %.4f' % (k, min(vals), max(vals)))


def test_accept_reject():
    one = '14,0,0,0,0,0,0,5'                                        # e1 = e2 = e3
    good = {'v': 19, 'K': 2, 'dmin': 5, 'base': [['P:%s|7,0,0,0,0,0,0,2' % one, '1']], 'eq': [], 'order': []}
    # by hand: -K + K^2 sum_i Pr(an edge meeting e1 in i <= 4 points is monochromatic)
    p = sum(Fraction(comb(9 + i - 0, 2 + i) * comb(5 - i, 2 - i) if i <= 2 else 0, comb(14, 7) * comb(5, 2))
            + Fraction(comb(9 + i, 7) * comb(5 - i, 2), comb(14, 7) * comb(5, 2)) for i in range(5))
    assert abs(C.check(good) - (-2 + 4 * p)) < Fraction(1, 2 ** 200) and C.check(good) < 0
    assert C.check(dict(good, K=37)) > 0
    sigma = [0, 0, 0, 0, 0, 0, 5]
    assert C.check(dict(good, eq=[[sigma, '0.01']])) != C.check(good)
    assert C.check(dict(good, order=[dict(random_order(random.Random(8), 2, 5), y='1/1000')])) > C.check(good) - 1
    o = random_order(random.Random(9), 1, 4, useV=[0, 1, 0, 0])
    bad = [dict(good, dmin=4), dict(good, base=[[good['base'][0][0], '-1/7']]), dict(good, v=18, dmin=5),
           dict(good, eq=[[[0, 0, 0, 0, 0, 0, 4], 1]]), dict(good, eq=[[sigma, 'x']]),
           dict(good, order=[dict(o, y='-1')]), dict(good, order=[dict(o, k=5)]),
           dict(good, order=[dict(o, kind=[['0123'] + o['kind'][0][1:]] + o['kind'][1:])]),
           dict(good, order=[dict(o, kind=[['012'] + o['kind'][0][1:]] + o['kind'][1:])]),
           dict(good, order=[dict(o, L1=[['-1.5'] * 4] * 5)]), dict(good, order=[dict(o, useV=[0, 2, 0, 0])])]
    bad += [dict(good, base=[[tag, '1']]) for tag in (
        'P:14,0,0,0,0,0,0,5|7,0,0,0,0,0,0,6', 'P:14,0,0,0,0,0,1,4|7,0,0,0,0,0,0,2', 'P1:' + one + '|0,0,0,0,0,0,0,0',
        'P:14,0,0,5|7,0,0,2', 'I:14,0,0,5|7,0,0,2', 'D:%s|1' % one, 'D:%s|8' % one, 'C:%s|0' % one, 'F:20,1,1',
        'T1:14,5|7,2,0', 'C:%s|1,7' % one, 'X:1|1', 'I1:15,-1,0,5|7,0,0,2', 'I1.5:14,0,0,5|7,0,0,2')]
    for cert in bad:
        try:
            C.check(cert)
        except ValueError:
            continue
        raise AssertionError('accepted malformed %r' % cert)
    with tempfile.TemporaryDirectory(dir=os.path.dirname(os.path.abspath(__file__))) as tmp:
        names = []
        for n, text in enumerate((json.dumps(good), json.dumps(dict(good, K=37)),
                                  json.dumps(good).replace('"1"', 'NaN'), json.dumps(good)[:-3])):
            names.append(os.path.join(tmp, 'cert_%d.json' % n))
            with open(names[-1], 'w') as fh:
                fh.write(text)
        assert C.main(names[:1]) == 0 and [C.main([x]) for x in names[1:]] == [1, 1, 1]


if __name__ == '__main__':
    chosen = sys.argv[1:] or [x for x in dir() if x.startswith('test_')]
    for name in chosen:
        t = time.time()
        globals()[name]()
        print('ok  %-24s %.1f s' % (name, time.time() - t), flush=True)
