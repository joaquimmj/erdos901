"""Brute-force definitions on a concrete hypergraph (independent of the counting formulas of greedy4.py).

Z(assignment) = errors + sum_B phi_B - 1 for a fixed tuple of rows and a prescription, computed from the
definitions; exhaustive sum over the within-cell permutations (grouped by the induced assignment of points to
red / free slot t / blue, each with multiplicity prod b_c! * blue_c!).
"""
from itertools import combinations, permutations, product
from math import factorial, prod
import random
from greedy4 import parse_key, fall


def cells(H, fixed, v):
    f = len(fixed); out = [[] for _ in range(1 << f)]
    for x in range(v):
        out[sum(1 << k for k, r in enumerate(fixed) if x in H[r])].append(x)
    return out


def Z_value(H, fixed, red, slot, word, choice, f, fam='w2', check_indicator=False):
    """errors + sum phi - 1 for one assignment, from the definitions.  slot: point -> free step."""
    free = set(slot); blue = lambda x: x not in red and x not in free
    err = sum(1 for e in H if all(x in red for x in e)) + sum(1 for e in H if all(blue(x) for x in e))
    tot = err; ind = err > 0
    for bi, B in enumerate(H):
        if any(x in red for x in B): continue
        fr = sorted((slot[x], x) for x in B if x in free)
        if not fr: continue
        def wit(j):
            t, x = fr[j - 1]; pf = ps = 0
            for ai, A in enumerate(H):
                if ai == bi or A & B != {x}: continue
                if all(y in red or (y in free and slot[y] < t) for y in A if y != x):
                    if ai in fixed: pf += 1
                    else: ps += 1
            return pf, ps
        bk = fixed.index(bi) if bi in fixed else -1
        J = 1 if len(fr) == 1 else (2 if fam == 'w2' or len(fr) == 2 else 3)
        exact = J == 1 or (fam == 'w3' and J == 2)
        cl = (bk, tuple(t for t, _ in fr[:J]), exact)
        val = {}
        for j in range(1, J + 1):
            pf, ps = wit(j); val[j, 'f'] = pf; val[j, 's'] = ps
        phi = sum(prod(val[x] for x in mon) for mon in choice[cl])
        if check_indicator: ind |= all(sum(wit(j + 1)) >= 1 for j in range(len(fr)))
        tot += phi
    return tot - 1, ind


def exhaustive(H, fixed, key, v):
    """sum over within-cell permutations of Z (exact integer)."""
    fam, f, i, b, word, choice = parse_key(key)
    cl = cells(H, fixed, v); h = len(word); tot = 0
    nfree = [word.count(c) for c in range(len(cl))]
    # per cell: choose red set (size b_c) and an ordered tuple of free points
    per = []
    for c, pts in enumerate(cl):
        opts = []
        for R in combinations(pts, b[c]):
            rest = [x for x in pts if x not in R]
            for Fr in permutations(rest, nfree[c]): opts.append((set(R), Fr))
        per.append(opts)
    mult = prod(factorial(b[c]) * factorial(len(cl[c]) - b[c] - nfree[c]) for c in range(len(cl)))
    steps = [[t for t in range(h) if word[t] == c] for c in range(len(cl))]
    for combo in product(*per):
        red = set().union(*[R for R, _ in combo]); slot = {}
        for c, (_, Fr) in enumerate(combo):
            for t, x in zip(steps[c], Fr): slot[x] = t
        tot += Z_value(H, fixed, red, slot, word, choice, f, fam)[0]
    return tot * mult


def random_assignment(H, fixed, key, v, rng):
    fam, f, i, b, word, choice = parse_key(key)
    cl = cells(H, fixed, v); h = len(word); red = set(); slot = {}
    for c, pts in enumerate(cl):
        p = list(pts); rng.shuffle(p); red |= set(p[:b[c]]); k = b[c]
        for t in range(h):
            if word[t] == c: slot[p[k]] = t; k += 1
    return red, slot, word, choice, f, fam
