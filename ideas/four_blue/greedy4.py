"""Greedy-colouring rows with several witnesses per all-blue edge (families 'w2', 'w3'), own derivation; NOTES.md.

Setting.  f in {0,1,2} rows of the ordered quadruple (R0,...,R3) are FIXED (R0 = E, R1 = F); the cells are the
membership classes of the points in the fixed rows (f=0: one cell; f=1: out of E, in E; f=2: neither, E only,
F only, both, as in the manuscript's path tests).  A prescription is (b, word): in every cell c the points are
randomly permuted; the first b[c] positions are permanently red, then come the free positions of the cell in the
order of the word (word[t] = cell of the t-th free point), the rest is permanently blue.

Fact (one permutation, H a cover).  Greedy colouring of the free points in order: red unless that completes a red
edge.  Either an edge is wholly permanently red or wholly permanently blue (endpoint error), or some edge B is all
blue; then B has no permanently red point, B has free points x_1 < x_2 < ..., and EVERY x_j was forced blue by a
witness A_j: A_j & B = {x_j} and A_j - x_j is permanently red or free before x_j (positional conditions only).
With p_j(B) = number of such A for the j-th free point of B:
      errors + sum_B phi_B >= 1   whenever phi_B >= prod_j [p_j(B) >= 1] for every B (no red point, >= 1 free).
phi_B: a sum of products of witness counts p_j split by source ('f': a fixed row other than B, 's': another row),
chosen per CLASS of B = (kind: which fixed row B is, or -1 for a non-fixed B ; ts: the tracked free steps of B ;
exact: B has no other free point / B may have further free points after ts[-1]).  An option is valid iff it is a
cover: for every assignment of a source to each tracked j, one monomial uses only those (j, source).  Since the
p_j are nonnegative integers, a cover dominates prod_j [p_j >= 1] (for the tracked j).

Families.  'w2': classes ((t1,), exact) [phi = p_1] and ((t1,t2), not exact).  'w3': ((t1,), exact) [p_1],
((t1,t2), exact) and ((t1,t2,t3), not exact).  Both partition the edges B with >= 1 free point and no red point.

Ordered-quadruple score z = sum over the permutations of the cells of
      sum_terms (K-f)_k * [event of the term] - 1 ,
k = number of non-fixed rows used by the term (they are R_f, R_f+1, ... in order of appearance).  For fixed rows
the sum of z over the ordered (4-f)-tuples of the other rows is (K-f)_(4-f) * sum_perm (errors + sum phi - 1) >= 0.
"""
from math import factorial, prod
from itertools import combinations, product
from functools import lru_cache


def fall(a, b):
    if b < 0 or a < b: return 0
    r = 1
    for x in range(a - b + 1, a + 1): r *= x
    return r


def cells_of(f, n, v, i=None):
    if f == 0: return (v,)
    if f == 1: return (v - n, n)
    return (v - 2 * n + i, n - i, n - i, i)


# ---------------------------------------------------------------- options
@lru_cache(None)
def sources(f, bfixed):
    return (('f',) if f - (1 if bfixed else 0) > 0 else ()) + ('s',)


def budget(f, bfixed):
    return (4 - f) - (0 if bfixed else 1)


@lru_cache(None)
def monomials(f, bfixed, J):
    out = []
    for a in product((None,) + sources(f, bfixed), repeat=J):
        m = tuple((j + 1, s) for j, s in enumerate(a) if s)
        if m and sum(s == 's' for _, s in m) <= budget(f, bfixed): out.append(m)
    return tuple(out)


@lru_cache(None)
def sigmas(f, bfixed, J):
    return tuple(product(sources(f, bfixed), repeat=J))


def covers_set(m, f, bfixed, J):
    """bit set of the source assignments sigma covered by the monomial m"""
    return sum(1 << k for k, sg in enumerate(sigmas(f, bfixed, J)) if all(sg[j - 1] == s for j, s in m))


def is_cover(opt, f, bfixed, J):
    S = sigmas(f, bfixed, J); full = (1 << len(S)) - 1; cov = 0
    for m in opt:
        assert m in monomials(f, bfixed, J), m
        cov |= covers_set(m, f, bfixed, J)
    return cov == full


def plain_option(f, bfixed):
    return tuple(((1, s),) for s in sources(f, bfixed))


def best_cover(costs, f, bfixed, J):
    """min-cost cover; costs: dict monomial -> expected value.  DP over covered sets."""
    S = sigmas(f, bfixed, J); full = (1 << len(S)) - 1
    best = {0: (0.0, ())}
    for m in monomials(f, bfixed, J):
        c = costs[m]; cs = covers_set(m, f, bfixed, J)
        for cov, (v, o) in list(best.items()):
            nc = cov | cs
            if nc != cov and (nc not in best or best[nc][0] > v + c): best[nc] = (v + c, o + (m,))
    return best[full]


# ---------------------------------------------------------------- classes and keys
def classes(fam, f, h):
    kinds = list(range(f)) + [-1]; out = []
    for t1 in range(h):
        for bk in kinds: out.append((bk, (t1,), True))
    for t1, t2 in combinations(range(h), 2):
        for bk in kinds: out.append((bk, (t1, t2), fam == 'w3'))
    if fam == 'w3':
        for ts in combinations(range(h), 3):
            for bk in kinds: out.append((bk, ts, False))
    return out


def tracked(cl):
    bk, ts, exact = cl
    return len(ts)


def norm_key(fam, f, i, b, word, choice):
    """choice: dict class -> option (tuple of monomials); missing classes: plain p_1.  Classes with one tracked
    point always use p_1 (stored anyway).  Checks validity."""
    h = len(word); ch = []
    for cl in classes(fam, f, h):
        bk, ts, ex = cl; J = len(ts)
        o = plain_option(f, bk >= 0) if J == 1 else choice.get(cl, plain_option(f, bk >= 0))
        o = tuple(sorted(tuple(tuple(x) for x in m) for m in o))
        assert is_cover(o, f, bk >= 0, J), (cl, o)
        ch.append(o)
    return (fam, f, -1 if f < 2 else i, tuple(b), tuple(word), tuple(ch))


def parse_key(key):
    fam, f, i, b, word, ch = key; assert fam in ('w2', 'w3')
    h = len(word); cl = classes(fam, f, h); assert len(cl) == len(ch)
    choice = {}
    for c, o in zip(cl, ch):
        o = tuple(tuple((int(j), str(s)) for j, s in m) for m in o)
        assert is_cover(o, f, c[0] >= 0, len(c[1])); choice[c] = o
    return fam, f, (None if i < 0 else i), tuple(b), tuple(word), choice


def terms(fam, f, word, choice):
    """list of (k, Brow, witnesses ((row, j),...), ts, exact): k = number of non-fixed rows used."""
    out = []
    for (bk, ts, ex), opt in choice.items():
        brow = bk if bk >= 0 else f; nxt = f + (0 if bk >= 0 else 1)
        for mon in opt:
            opts = [[(r, j, False) for r in range(f) if r != brow] if s == 'f' else [(None, j, True)] for j, s in mon]
            for combo in product(*opts):
                wl = []; r = nxt
                for row, j, samp in combo:
                    if samp: wl.append((r, j)); r += 1
                    else: wl.append((row, j))
                out.append((r - f, brow, tuple(wl), ts, ex))
    return out


# ---------------------------------------------------------------- exact counting on one ordered pattern
def count_event(g, f, D, b, word, brow, wit, ts, exact):
    """number of within-cell permutations realising the event (exact integer)."""
    fm = (1 << f) - 1; cell = lambda m: m & fm
    g = list(g); tj = {j + 1: t for j, t in enumerate(ts)}
    xs = {}
    for row, j in wit:
        regs = [m for m in range(16) if (m >> brow) & 1 and (m >> row) & 1 and g[m]]
        if sum(g[m] for m in regs) != 1: return 0
        if j in xs or j not in tj: return 0
        xs[j] = regs[0]
    if len(set(xs.values())) < len(xs): return 0       # one point cannot be two of the x_j
    for j, m in xs.items():
        if cell(m) != word[tj[j]]: return 0
        g[m] -= 1
    wrows = [row for row, _ in wit]
    free_js = [j for j in tj if j not in xs]
    def rec(k, g, xs, mul):
        if k == len(free_js): return mul * _place(g, D, b, word, cell, brow, wit, xs, tj, ts, exact)
        j = free_js[k]; tot = 0
        for m in range(16):
            if (m >> brow) & 1 and g[m] and cell(m) == word[tj[j]] and not any((m >> r) & 1 for r in wrows):
                g2 = list(g); g2[m] -= 1; x2 = dict(xs); x2[j] = m
                tot += rec(k + 1, g2, x2, mul * g[m])
        return tot
    return rec(0, g, xs, 1)


def _place(g, D, b, word, cell, brow, wit, xs, tj, ts, exact):
    h = len(word); T = ts[-1]
    tau = {row: tj[j] for row, j in wit}
    n_late = [0] * len(D); n_e = [dict() for _ in D]
    for m in range(16):
        if not g[m]: continue
        c = cell(m)
        if (m >> brow) & 1: n_late[c] += g[m]; continue
        tt = [tau[row] for row in tau if (m >> row) & 1]
        if tt: n_e[c][min(tt)] = n_e[c].get(min(tt), 0) + g[m]
    tot = 1
    for c, d in enumerate(D):
        fs = [t for t in range(h) if word[t] == c]
        blue = d - b[c] - len(fs)
        late = blue + (0 if exact else sum(1 for t in fs if t > T))
        r = fall(late, n_late[c]); early = 0
        xin = [j for j, m in xs.items() if cell(m) == c]
        for tt in sorted(n_e[c]):
            avail = b[c] + sum(1 for t in fs if t < tt) - sum(1 for j in xin if tj[j] < tt)
            k = n_e[c][tt]; r *= fall(avail - early, k); early += k
        tot *= r * factorial(d - n_late[c] - early - len(xin))
        if not tot: return 0
    return tot


def count_error(g, f, D, b, word, row):
    fm = (1 << f) - 1; nc = [0] * len(D)
    for m in range(16):
        if (m >> row) & 1: nc[m & fm] += g[m]
    red = prod(fall(b[c], nc[c]) * factorial(D[c] - nc[c]) for c in range(len(D)))
    blue = prod(fall(D[c] - b[c] - word.count(c), nc[c]) * factorial(D[c] - nc[c]) for c in range(len(D)))
    return red + blue


def cell_sizes(g, f):
    fm = (1 << f) - 1; D = [0] * (1 << f)
    for m in range(16): D[m & fm] += g[m]
    return tuple(D)


def zscore(g, key, K, terms_cache={}):
    """exact score (integer: sum over the within-cell permutations) of the ordered pattern g for the key."""
    fam, f, i, b, word, choice = parse_key(key)
    D = cell_sizes(g, f)
    if f == 2 and D[3] != i: return 0
    if any(b[c] + word.count(c) > D[c] for c in range(len(D))): raise ValueError("overdrawn")
    if key not in terms_cache: terms_cache[key] = terms(fam, f, word, choice)
    out = -prod(factorial(d) for d in D)
    for r in range(f): out += count_error(g, f, D, b, word, r)
    out += (K - f) * count_error(g, f, D, b, word, f)
    for k, brow, wit, ts, ex in terms_cache[key]:
        c = count_event(g, f, D, b, word, brow, wit, ts, ex)
        if c: out += fall(K - f, k) * c
    return out


def random_choice(fam, f, h, rng):
    """random valid options (min covers for random costs), for the tests"""
    ch = {}
    for cl in classes(fam, f, h):
        bk, ts, ex = cl
        if len(ts) > 1:
            costs = {m: rng.random() ** 3 for m in monomials(f, bk >= 0, len(ts))}
            ch[cl] = best_cover(costs, f, bk >= 0, len(ts))[1]
    return ch
