"""Moments of local statistics of a random order, linear in the triple counts of the rooted LP (rlp.RLP).
The root x is placed first ('first') or last ('last'); the W = v-1 other vertices are in uniformly random order.
Kinds of edges relative to special positions s_0 < s_1 (< s_2):
  G : first vertex at s_0, second at s_1 (third at s_2), the rest after the last special position
  A : last at s_0        B : first at s_0        I : contains s_0 (any position)
  L : last at s_1        M : last at s_1 and avoids s_0       J : contains s_1      F : first at s_1, avoids s_0
  P : last at s_2 and avoids s_0, s_1
A query is a tuple of 3 kinds; mom(...) returns the row r (length N+1) with E[sum over ordered triples (e1,e2,e3) in the
pattern] = r @ (1, T).  Filters: 'ggg' e1=e2=e3, 'gee' e2=e3, 'all'."""
import os, sys, subprocess, hashlib, pickle
import numpy as np
H = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(H, "..", "triples_lp"))
from rlp import RLP, can

def spec(kind, k, root):
    """(must, mustnot, zone mask, root ok) for k special positions"""
    first = int(root == "first"); last = int(root == "last"); allz = (1 << (k + 1)) - 1
    if k == 1:
        return {"A": (1, 0, 1, first), "B": (1, 0, 2, last), "I": (1, 0, 3, 1)}[kind]
    if k == 2:
        return {"G": (3, 0, 4, last), "A": (1, 2, 1, first), "B": (1, 0, 6, last), "I": (1, 0, 7, 1),
                "L": (2, 0, 3, first), "M": (2, 1, 3, first), "J": (2, 0, 7, 1), "F": (2, 1, 4, last),
                "K": (2, 1, 7, 1)}[kind]          # K: contains s_1, avoids s_0
    if k == 3:
        return {"G": (7, 0, 8, last), "A": (1, 6, 1, first), "B": (1, 0, 14, last), "I": (1, 0, 15, 1),
                "L": (2, 4, 3, first), "M": (2, 5, 3, first), "P": (4, 3, 7, first)}[kind]
    raise ValueError

def filt(t, f, n):
    m, a, b, c, d = t; mb = (m >> 2 & 1, m >> 1 & 1, m & 1)
    if f == "all": return True
    if f == "gee": return mb[1] == mb[2] and b == 0 and c == 0 and d == n - mb[2] - a
    if f == "ggg": return mb[0] == mb[1] == mb[2] and b == c == d == 0 and a == n - mb[0]
    raise ValueError

class Place:
    def __init__(s, M, root="first"):
        s.M = M; s.root = root; s.n, s.W = M.n, M.W
        s.ot = list(M.ot); s.ix = np.array([M.id[can(t)] for t in s.ot])
    def run(s, queries):
        """queries: list of (caps, kinds(3 str), filter).  returns array (len(queries), N+1)"""
        n, W = s.n, s.W; key = hashlib.md5(repr((n, W, s.root, s.ot, queries)).encode()).hexdigest()
        p = os.path.join(H, "cache", key + ".npy")
        if os.path.exists(p): return np.load(p)
        lines = ["%d %d %d" % (n, W, len(s.ot))] + ["%d %d %d %d %d" % t for t in s.ot] + [str(len(queries))]
        for caps, kinds, f in queries:
            k = len(caps) - 1; sp = [spec(c, k, s.root) for c in kinds]
            lines.append("%d %s %s" % (k, " ".join(map(str, caps)), " ".join("%d %d %d %d" % x for x in sp)))
        out = subprocess.run([os.path.join(H, "place")], input="\n".join(lines).encode(), capture_output=True, check=True).stdout
        P = np.frombuffer(out, dtype=np.float64).reshape(len(queries), len(s.ot))
        R = np.zeros((len(queries), s.M.N + 1))
        for j, (caps, kinds, f) in enumerate(queries):
            msk = np.array([filt(t, f, n) for t in s.ot])
            np.add.at(R[j], 1 + s.ix[msk], P[j, msk])
        os.makedirs(os.path.dirname(p), exist_ok=True); np.save(p, R); return R

def monomials(vars_, deg):
    """exponent tuples of total degree <= deg"""
    out = [()]
    for dgr in range(1, deg + 1):
        def rec(start, cur):
            if len(cur) == dgr: out.append(tuple(cur)); return
            for j in range(start, len(vars_)): rec(j, cur + [vars_[j]])
        rec(0, [])
    return out
