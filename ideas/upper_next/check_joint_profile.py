#!/usr/bin/env python3
"""lp_profile.py only gives marginal ranges of N_i.  Joint test (floating): min of combinations of the N_i.
Exact elementary bound: sum_i i*N_i (i<=4) = sum_x d_x^2 - 5K >= ceil((5K)^2/v) - 5K.  Usage: v K"""
import sys, os
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lp_profile import LP, primal
v, K = map(int, sys.argv[1:3]); M = LP(5, v, 1, True)
print("elementary: N2+2N3+3N4-N0 >=", -(-(5 * K) ** 2 // v) - 5 * K - K * (K - 1))
for name, w in (("N2+2N3+3N4-N0", {0: -1, 2: 1, 3: 2, 4: 3}), ("N2+N3+N4", {2: 1, 3: 1, 4: 1}), ("N3+N4", {3: 1, 4: 1}), ("N1+N3", {1: 1, 3: 1}), ("N0+N4", {0: 1, 4: 1})):
    o = np.zeros(M.N)
    for i, c in w.items(): o[M.Nv(i)] += c
    a, b = primal(M, K, o), primal(M, K, -o)
    print(f"v={v} K={K} {name} in [{a:.1f}, {-b:.1f}] (float)", flush=True)
