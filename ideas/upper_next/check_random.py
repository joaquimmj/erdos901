#!/usr/bin/env python3
"""Independent check of alteration.txt (does not import erdos_random.py).
For each line: m random n-subsets of v points, E/2 = (1/2) sum_a C(v,a) q_a^m, bound m + floor(E/2).
q_a^m is computed directly as exp(m ln q_a) with 90-digit Decimal logarithms (no q <= exp(-p) step).
Brute part: exact E on tiny cases against enumeration of all m-tuples and all colourings.
Usage: check_random.py            check every line of alteration.txt
       check_random.py brute      tiny brute-force test of the formula and of the alteration step"""
import os, re, sys
from decimal import Decimal as D, getcontext, ROUND_CEILING
from fractions import Fraction as F
from itertools import combinations, product
from math import comb
getcontext().prec = 90
HERE = os.path.dirname(os.path.abspath(__file__))

def half_E(v, n, m):
    T = comb(v, n); s = D(0)
    for a in range(v + 1):
        good = T - comb(a, n) - comb(v - a, n)          # n-sets that are not monochromatic
        if good <= 0: continue
        s += D(comb(v, a)) * (D(m) * (D(good) / D(T)).ln()).exp()
    return s / 2

def brute():
    for v, n, m in ((3, 2, 2), (4, 2, 3), (5, 3, 3), (5, 2, 3), (6, 3, 2)):
        sets = [sum(1 << i for i in c) for c in combinations(range(v), n)]; full = (1 << v) - 1
        tot = 0; best = None
        for es in product(sets, repeat=m):
            pr = [x for x in range(1 << v) if all(x & e and x & e != e for e in es)]
            assert len(pr) % 2 == 0
            tot += len(pr); best = len(pr) if best is None else min(best, len(pr))
        E = F(tot, len(sets) ** m)
        Ef = sum(comb(v, a) * F(comb(v, n) - comb(a, n) - comb(v - a, n), comb(v, n)) ** m for a in range(v + 1))
        print(v, n, m, "E brute == formula:", E == Ef, "min <= E:", best <= E, "float", float(2 * half_E(v, n, m)), float(E))

if __name__ == "__main__":
    if sys.argv[1:] == ["brute"]: brute(); sys.exit()
    ok = True
    for l in open(os.path.join(HERE, "alteration.txt")):
        n, B, m, add, v = map(int, re.match(r"n=(\d+) .*<= (\d+) = (\d+) random \+ (\d+) added \(v=(\d+)", l).groups())
        h = half_E(v, n, m); f = int(h * (1 + D(10) ** -40))
        good = m + f <= B and v >= 2 * n - 1; ok &= good
        print(f"n={n} v={v} m={m} floor(E/2)={f} (file {add}) bound {m + f} <= {B}: {'OK' if good else 'FAIL'}", flush=True)
    print("ALL OK" if ok else "FAILURE")
