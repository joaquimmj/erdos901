#!/usr/bin/env python3
"""Exact extendability oracle for weighted products (replaces SAT when SAT is slow, e.g. n=11).

H is a weighted product: vertex blocks V_1..V_p, component C_i = {e & V_i}, and for every
skeleton set S the edges touching exactly the blocks in S are all unions of one edge per C_i
(checked below).  A colouring is proper iff no S and colour c have every i in S with a
c-monochromatic edge of C_i.  So a pattern on a window W extends iff one can pick, for each
component, a colouring of V_i - W agreeing with the pattern, whose set M_i of monochromatic
colours is such that no (S, c) has c in M_i for all i in S.
"""
from itertools import product
import numpy as np


def mono_sets(Vb, Cb):
    """M[mask] for every colouring of block Vb (bit q <-> Vb[q] has colour 1): bit c set iff a C-edge is mono in c"""
    k = len(Vb); pos = {x: q for q, x in enumerate(Vb)}
    masks = np.arange(1 << k, dtype=np.int64); M = np.zeros(1 << k, dtype=np.int8)
    for e in Cb:
        em = sum(1 << pos[x] for x in e)
        M |= ((masks & em) == 0).astype(np.int8) | (((masks & em) == em).astype(np.int8) << 1)
    return M


def make_oracle(H, blocks, W):
    """returns ext(p) for patterns p on sorted W (bit i <-> W[i] has colour 1); D = edges inside W removed"""
    Ws = set(W)
    bid = {x: i for i, b in enumerate(blocks) for x in b}
    assert set(bid) == set().union(*H), "blocks must cover all vertices"
    comp = [set() for _ in blocks]; byS = {}
    for e in H:
        S = frozenset(bid[x] for x in e)
        byS.setdefault(S, []).append(e)
        for i in S: comp[i].add(frozenset(x for x in e if bid[x] == i))
    for S, es in byS.items():
        assert len(es) == np.prod([len(comp[i]) for i in S]), "not a full weighted product"
    M = [mono_sets(b, comp[i]) for i, b in enumerate(blocks)]
    assert all((m != 0).all() for m in M), "a component is 2-colourable"
    keep = [S for S, es in byS.items() if not all(x in Ws for e in es for x in e)]   # skeleton sets of rest
    # sets with every edge inside W are D; a set with some edges inside W and some outside cannot occur
    for S, es in byS.items():
        ins = sum(e <= Ws for e in es); assert ins in (0, len(es)), "window cuts a skeleton set"
    wpos = {x: i for i, x in enumerate(W)}

    cache = {}

    def ext(p):
        opts = []
        for i, b in enumerate(blocks):
            fixed = [(q, p >> wpos[x] & 1) for q, x in enumerate(b) if x in wpos]
            fm = sum(1 << q for q, _ in fixed); fv = sum(c << q for q, c in fixed)
            if (i, fm, fv) not in cache:
                masks = np.arange(1 << len(b), dtype=np.int64)
                ach = set(np.unique(M[i][(masks & fm) == fv]).tolist())
                cache[i, fm, fv] = [m for m in ach if not any(m2 != m and m2 & m == m2 for m2 in ach)]
            opts.append(cache[i, fm, fv])
        for choice in product(*opts):
            if all(not all(choice[i] >> c & 1 for i in S) for S in keep for c in (0, 1)):
                return True
        return False
    return ext


if __name__ == "__main__":      # self-check against SAT on the n=8 record
    import random, sys
    sys.path.insert(0, "/home/user/erdos901"); from hg import read_edges
    from pysat.solvers import Cadical153
    H = read_edges("/home/user/erdos901/constructions/wprod1163.txt")
    blocks = [list(range(17)), list(range(17, 24)), list(range(24, 31))] + [[x] for x in range(31, 37)]
    rng = random.Random(0)
    for W in [list(range(17, 37)), list(range(17)) + [31, 32, 33, 34], list(range(17, 37)) + [0, 5], list(range(24))]:
        ext = make_oracle(H, blocks, W)
        rest = [e for e in H if not e <= set(W)]
        with Cadical153(bootstrap_with=[[x + 1 for x in e] for e in rest] + [[-x - 1 for x in e] for e in rest]) as s:
            for _ in range(1500):
                p = rng.getrandbits(len(W))
                assert ext(p) == s.solve(assumptions=[(W[b] + 1) if p >> b & 1 else -(W[b] + 1) for b in range(len(W))])
    print("prodext agrees with SAT")
