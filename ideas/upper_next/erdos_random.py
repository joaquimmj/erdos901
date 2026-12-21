#!/usr/bin/env python3
"""Rigorous numeric values of Erdos' random upper bound on m(n), and of a random skeleton over
heavy components, to compare with the product records of results/wprod/merged.txt.

Plain random bound.  v vertices, m random n-subsets drawn independently and uniformly.  For a fixed
colouring with a red vertices the probability that one draw is not monochromatic is
q_a = 1 - (C(a,n) + C(v-a,n)) / C(v,n).  A colouring and its complement are proper together, so
    P(some proper colouring) <= (1/2) * sum_a C(v,a) * q_a^m.
If this is < 1, some choice of the m draws has no proper colouring; it has at most m distinct edges,
and adding edges keeps it non-2-colourable, so m(n) <= m.  (Erdos 1964; nothing new.)

Random skeleton.  p components, each u-uniform non-2-colourable with c = m(u) edges (u*k >= n),
draw N random k-subsets of the components.  A colouring of H gives each component a colour in which
it has a monochromatic edge (weighted-product lemma), so H is non-2-colourable as soon as the
skeleton is non-2-colourable on the p components: same union bound with (p, k) instead of (v, n).
Cost N * c^k (edges cut down to n vertices; distinct count is at most this).

The final m is certified with exact fractions and the decimal module (see fails()); the search over v
and the skeleton variant are floating point.
Usage: erdos_random.py 17 32          (n range)
"""
import sys
from math import comb, log, log1p, exp
from fractions import Fraction
from decimal import Decimal, getcontext

getcontext().prec = 60


def fails(v, n, m):
    """certified test that P(random m-edge hypergraph is 2-colourable) < 1.
    Uses q^m <= exp(-m p) (exact inequality), x = m p computed exactly as a fraction, exp(-x) by
    decimal at 60 digits (correctly rounded), each term inflated by 1e-30 relative as a safety margin."""
    tot = comb(v, n); s = Decimal(0)
    for a in range(0, v + 1):
        num = comb(a, n) + comb(v - a, n)
        if num == tot: continue                   # q = 0: the term vanishes
        x = Fraction(m * num, tot)
        e = (-(Decimal(x.numerator) / Decimal(x.denominator))).exp()
        s += Decimal(comb(v, a)) * e * (1 + Decimal(10) ** -30)
    return s < 2


def ffails(v, n, m):
    """floating version of fails (search only)"""
    tot = comb(v, n); s = 0.0
    for a in range(v + 1):
        p = (comb(a, n) + comb(v - a, n)) / tot
        if p >= 1: continue
        t = log(comb(v, a)) + m * log1p(-p) - log(2)
        if t > 50: return False
        s += exp(t)
    return s < 1


def best_m(v, n, certify=False):
    """smallest m (up to 0.01 %) with failure probability < 1 (floating search, optional certification)"""
    tot = comb(v, n)
    pmin = min((comb(a, n) + comb(v - a, n)) / tot for a in range(v + 1))
    m = int(v * log(2) / pmin)
    lo, hi = m // 4, m * 2
    while not ffails(v, n, hi): hi *= 2
    while hi - lo > max(1, hi // 10000):
        mid = (lo + hi) // 2
        if ffails(v, n, mid): hi = mid
        else: lo = mid
    if certify:
        while not fails(v, n, hi): hi += max(1, hi // 10000)
    return hi


def plain(n, vs):
    best = None
    for v in vs:
        m = best_m(v, n)
        if best is None or m < best[0]: best = (m, v)
    return best


if __name__ == "__main__":
    lo, hi = int(sys.argv[1]), int(sys.argv[2])
    M = {1: 1, 2: 3, 3: 7, 4: 23, 5: 51}
    for n in range(lo, hi + 1):
        # coarse scan of v then refine
        coarse = plain(n, range(max(2 * n, n * n // 8), n * n + 1, max(1, n // 2)))
        fine = plain(n, range(max(2 * n, coarse[1] - n), coarse[1] + n + 1))
        cert = best_m(fine[1], n, certify=True)
        out = f"n={n} random m(n) <= {cert} (v={fine[1]}, certified)"
        # random skeleton over components of weight u (u = 2..5), k = ceil(n/u) per set
        for u in (2, 3, 4, 5):
            k = -(-n // u)
            if k < 2: continue
            c = M[u] ** k
            r = plain(k, range(2 * k, max(2 * k + 1, 2 * k * k) + 1))
            out += f" | u={u}: {r[0] * c} (p={r[1]}, k={k}, float)"
        print(out, flush=True)


def expected_half(v, n, m):
    """certified upper bound (Decimal) on E/2, E = expected number of proper colourings"""
    tot = comb(v, n); s = Decimal(0)
    for a in range(0, v + 1):
        num = comb(a, n) + comb(v - a, n)
        if num == tot: continue
        x = Fraction(m * num, tot)
        s += Decimal(comb(v, a)) * (-(Decimal(x.numerator) / Decimal(x.denominator))).exp() * (1 + Decimal(10) ** -30)
    return s / 2


def fexp_half(v, n, m):
    tot = comb(v, n); s = 0.0
    for a in range(v + 1):
        p = (comb(a, n) + comb(v - a, n)) / tot
        if p >= 1: continue
        s += exp(log(comb(v, a)) + m * log1p(-p) - log(2))
    return s


def alteration(v, n):
    """Random m edges, then one extra edge per surviving complementary pair of proper colourings:
    some outcome has at most E/2 such pairs, so m(n) <= m + floor(E/2).  Minimise over m (float),
    then certify E/2 at the chosen m."""
    m1 = best_m(v, n)
    best = None
    lo = int(m1 * 0.8)
    step = max(1, m1 // 2000)
    for m in range(lo, m1 + 1, step):
        val = m + fexp_half(v, n, m)
        if best is None or val < best[0]: best = (val, m)
    m = best[1]; e = expected_half(v, n, m)
    return m + int(e), m, int(e)
