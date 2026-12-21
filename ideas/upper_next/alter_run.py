#!/usr/bin/env python3
"""Erdos random bound with alteration, n range; v scanned around the plain optimum.
Usage: alter_run.py 13 32"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from erdos_random import alteration, plain
lo, hi = int(sys.argv[1]), int(sys.argv[2])
for n in range(lo, hi + 1):
    v0 = plain(n, range(max(2 * n, n * n // 8), n * n + 1, max(1, n // 2)))[1]
    best = None
    for v in range(max(2 * n, v0 - n), v0 + n + 1, max(1, n // 4)):
        r = alteration(v, n)
        if best is None or r[0] < best[0]: best = r + (v,)
    print(f"n={n} alteration m(n) <= {best[0]} = {best[1]} random + {best[2]} added (v={best[3]}, E/2 certified)", flush=True)
