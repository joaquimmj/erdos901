"""Adversarial test of check41.py: for each test family, the total of the 4-edge scores over all ordered
quadruples of a random 5-graph must EQUAL the closed form whose sign is obvious (square * (R(S)-1), etc.).

This is an identity valid for every hypergraph (2-colourable or not) and for every weight vector, so a wrong
score formula is detected at once. The closed forms are brute-forced over sets / orders from the definition.
usage: python3 -I check_identity.py [seed]
"""
import os, random, sys, time
from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations, product
from math import comb, factorial, prod
sys.path.append(os.path.dirname(os.path.abspath(__file__)))
from check41 import Checker, occ, ccells, W

rng = random.Random(int(sys.argv[1]) if len(sys.argv) > 1 else 1)
pop = int.bit_count


def graph(n, m, core):
    """Random 5-graph; vertices of a small core are favoured so that all intersection sizes occur."""
    H = set()
    while len(H) < m:
        e = set(rng.sample(range(core), rng.randint(2, 4)))
        while len(e) < 5: e.add(rng.randrange(n))
        H.add(sum(1 << x for x in e))
    return sorted(H)


def patterns(H, n):
    full = (1 << n)-1; pat = Counter()
    for E, F, G in permutations(H, 3):
        cl = [full & (E if r & 1 else ~E) & (F if r & 2 else ~F) & (G if r & 4 else ~G) for r in range(8)]
        c = tuple(map(pop, cl))
        for M in H:
            if M not in (E, F, G): pat[c, tuple(pop(x & M) for x in cl)] += 1
    return pat


def cells(n, sets):
    full = (1 << n)-1; out = []
    for r in range(1 << len(sets)):
        x = full
        for k, s in enumerate(sets): x &= s if r >> k & 1 else ~s
        out.append(x)
    return out


pts = lambda x: [i for i in range(x.bit_length()) if x >> i & 1]
mono = lambda J, S: J & S == J or J & S == 0
subsets = lambda n, s: (sum(1 << x for x in q) for q in combinations(range(n), s))


def pivots(H, red, free, blue):
    """Endpoint errors + ordered pivots, straight from the statement."""
    out = sum(J & red == J or J & blue == J for J in H); before = red
    for k, x in enumerate(free):
        b = 1 << x; after = blue | sum(1 << y for y in free[k+1:])
        out += sum(1 for A in H if A & b and A & ~b & ~before == 0) * sum(1 for B in H if B & b and B & ~b & ~after == 0)
        # A = B is impossible for |A| > 1, so the product counts ordered pairs of distinct rows
        before |= b
    return out


def run(n, m, core, keys):
    H = graph(n, m, core); pat = patterns(H, n); full = (1 << n)-1
    T = [t for t in product(range(5), repeat=4) if t[0] <= t[1] <= t[2] and t[3] <= t[0] and min(ccells(n, t)) >= 0]
    L = -((1-n)//4)
    for name, make in keys:
        key = make(n, H, T); ck = Checker(n, m, [(key, 1)])
        got = sum(q*ck.score(c, a) for (c, a), q in pat.items()); tag, *k = key; want = 0
        if tag in ('c', 'b', 'point', 'both'):
            c = ccells(n, T[k[0]]); b = tuple(k[1:])
            for E, F, G in permutations(H, 3):
                cl = cells(n, (E, F, G))
                if tuple(map(pop, cl)) != c: continue
                R = [J for J in H if J not in (E, F, G)]
                if tag == 'c':          # enumerate the class of cuts itself
                    for q in product(*[list(combinations(pts(x), y)) for x, y in zip(cl, b)]):
                        S = sum(1 << x for u in q for x in u); want += (m-3)*(sum(mono(J, S) for J in R)-1)
                elif tag == 'b': want += (m-3)*(prod(map(comb, c, b)) - sum(tuple(pop(x & J) for x in cl) == b for J in R))
                elif tag == 'point': want += (m-3)*sum(sum(J >> u & 1 for J in H)-L for u in pts(cl[b[0]]))
                else: want += (m-3)*sum(sum(J >> u & J >> v & 1 for J in H)-1 for u in pts(cl[b[0]]) for v in pts(cl[b[1]]) if u != v)
        elif tag in ('pair', 'higher'):
            i, *q = k; r, z = q[:4], q[4:]; D = (i, 5-i, 5-i, n-10+i); rows = ((i, 5-i, 0, 0), (i, 0, 5-i, 0))
            X = [x for x in occ(D, 5) if x not in rows and all(min(x[j], D[j]-x[j]) >= r[j] for j in range(4))]; z = dict(zip(X, z))
            for E, F in permutations(H, 2):
                if pop(E & F) != i: continue
                cl = (E & F, E & ~F, F & ~E, full & ~(E | F))
                R = [(J, z.get(tuple(pop(J & x) for x in cl), 0)) for J in H if J not in (E, F)]
                N = 0; tot = 0
                for tup in product(*[list(permutations(pts(x), 2*y)) for x, y in zip(cl, r)]):
                    ps = [(p[2*a], p[2*a+1]) for p in tup for a in range(len(p)//2)]
                    N += 1; tot += sum(w*prod((J >> u & 1)-(J >> v & 1) for u, v in ps) for J, w in R)**2
                # 'pair' sums over unordered point pairs, 'higher' averages and divides by 2^r
                want += (m-3)*(Fraction(tot, 2**sum(r)) if tag == 'pair' else Fraction(tot, N*2**sum(r)))
        elif tag in ('local', 'v1', 'guest'):
            s, e, *z = k; D = (e, 5-e, s-e, n-5-s+e); z = dict(zip([x for x in occ(D, 5) if x != (e, 5-e, 0, 0)], z))
            for S in subsets(n, s):
                val = (sum(mono(J, S) for J in H)-1 if tag != 'guest' else sum(J & S == S for J in H)-(L if s == 1 else 1))
                if not val: continue
                for E in H:
                    if pop(E & S) != e: continue
                    R = [(J, z[pop(J & E & S), pop(J & E & ~S), pop(J & S & ~E), pop(J & ~S & ~E)]) for J in H if J != E]
                    if tag == 'v1':
                        sq = sum(sum(w*((J >> u & 1)-(J >> v & 1)) for J, w in R)**2 for u, v in combinations(pts(E & ~S), 2))
                    else: sq = sum(w for _, w in R)**2
                    want += (m-2)*(m-3)*sq*val
        elif tag == 'old':
            z = k[3:]
            for S in subsets(n, n//2):
                want += (m-3)*sum(z[pop(J & S)] for J in H)**2*(sum(mono(J, S) for J in H)-1)
        elif tag == 'path':
            i, *q = k; b, word = q[:4], q[4:]; D = (n-10+i, 5-i, 5-i, i)
            for E, F in permutations(H, 2):
                if pop(E & F) != i: continue
                cl = (full & ~(E | F), E & ~F, F & ~E, E & F)
                mult = prod(factorial(b[j])*factorial(D[j]-b[j]-word.count(j)) for j in range(4))
                for pre in product(*[list(combinations(pts(x), y)) for x, y in zip(cl, b)]):
                    red = sum(1 << x for u in pre for x in u)
                    for fr in product(*[list(permutations(pts(cl[j] & ~red), word.count(j))) for j in range(4)]):
                        its = [iter(f) for f in fr]; free = [next(its[j]) for j in word]
                        want += (m-2)*(m-3)*mult*(pivots(H, red, free, full & ~red & ~sum(1 << x for x in free))-1)
        elif tag == 'panel':
            s, h, *z = k
            I = [(a, b) for a in range(6) for b in range(1 << h) if 0 <= 5-a-pop(b) <= s]; z = dict(zip(I, z))
            for free in permutations(range(n), h):
                fm = sum(1 << x for x in free); rest = pts(full & ~fm)
                bits = {J: sum(1 << a for a, x in enumerate(free) if J >> x & 1) for J in H}
                for q in combinations(rest, s):
                    red = sum(1 << x for x in q); sq = sum(z[pop(J & red), bits[J]] for J in H)**2
                    if sq: want += (m-1)*(m-2)*(m-3)*factorial(s)**2*sq*(pivots(H, red, free, full & ~fm & ~red)-1)
        ok = got == want
        print(f'n={n} m={m} {name:22s} total={float(got):.4g} {"zero!" if got == 0 else ""} {"OK" if ok else "MISMATCH want %s" % float(want)}', flush=True)
        assert ok


R = lambda: rng.randint(-5, 5)
def tkey(n, H, T, need=lambda c: True):
    """Index of a triple type that really occurs in H."""
    while 1:
        cl = tuple(map(pop, cells(n, rng.sample(H, 3)))); t = (cl[3]+cl[7], cl[5]+cl[7], cl[6]+cl[7], cl[7])
        if t in T and need(cl): return T.index(t), cl
def k_c(n, H, T):
    while 1:
        i, c = tkey(n, H, T); b = [rng.randint(0, x) for x in c]
        if all(0 < sum(b[r] for r in range(8) if r & v) < 5 for v in (1, 2, 4)): return ['c', i, *b]
def k_b(n, H, T):
    while 1:
        i, c = tkey(n, H, T); b = rng.choice(occ(c, 5))
        if all(sum(b[r] for r in range(8) if r & v) < 5 for v in (1, 2, 4)): return ['b', i, *b]
def k_point(n, H, T):
    i, c = tkey(n, H, T); return ['point', i, rng.choice([r for r in range(8) if c[r]])]
def k_both(n, H, T):
    i, c = tkey(n, H, T); r = rng.choice([(0, 0), (0, 1), (1, 2), (2, 1), (4, 3), (0, 7)]); return ['both', i, *r]
def k_sq(tag, r):
    def f(n, H, T):
        i = rng.choice([pop(a & b) for a, b in combinations(H, 2) if all(x >= 2*y for x, y in zip((pop(a & b), 5-pop(a & b), 5-pop(a & b)), r))])
        D = (i, 5-i, 5-i, n-10+i); rows = ((i, 5-i, 0, 0), (i, 0, 5-i, 0))
        X = [x for x in occ(D, 5) if x not in rows and all(min(x[j], D[j]-x[j]) >= r[j] for j in range(4))]
        return [tag, i, *r, *[R() for _ in X]]
    return f
def k_loc(tag, s=None):
    def f(n, H, T):
        q = s or n//2; e = rng.randint(1, 4) if s is None else rng.randint(0, s); D = (e, 5-e, q-e, n-5-q+e)
        return [tag, q, e, *[R() for x in occ(D, 5) if x != (e, 5-e, 0, 0)]]
    return f
def k_old(n, H, T): return ['old', n//2, 0, 0, *[R() for _ in range(6)]]
def k_path(h):
    def f(n, H, T):
        while 1:
            i = pop(H[0] & H[-1]); D = (n-10+i, 5-i, 5-i, i)
            if i > 4: continue
            word = [rng.randrange(4) for _ in range(h)]; room = [D[j]-word.count(j) for j in range(4)]
            if min(room) >= 0: return ['path', i, *[rng.randint(x//3, x-x//3) for x in room], *word]
    return f
def k_panel(h):
    def f(n, H, T):
        s = (n-h)//2; return ['panel', s, h, *[R() for a in range(6) for b in range(1 << h) if 0 <= 5-a-pop(b) <= s]]
    return f


t0 = time.time()
for rep in range(2):
    run(15, 7, 9, [('c', k_c), ('c', k_c), ('b', k_b), ('pair scalar', k_sq('pair', (0, 0, 0, 0))), ('pair cell3', k_sq('pair', (0, 0, 0, 1))),
        ('pair cell1', k_sq('pair', (0, 1, 0, 0))), ('higher 0101', k_sq('higher', (0, 1, 0, 1))), ('higher 0110', k_sq('higher', (0, 1, 1, 0))),
        ('higher 0002', k_sq('higher', (0, 0, 0, 2))), ('local', k_loc('local')), ('v1', k_loc('v1')), ('old', k_old),
        ('path 1', k_path(1)), ('path 2', k_path(2)), ('path 3', k_path(3)), ('panel h=1', k_panel(1))])
    run(22, 8, 9, [('c', k_c), ('point', k_point), ('both', k_both), ('both', k_both), ('both', k_both), ('guest 1', k_loc('guest', 1)), ('guest 2', k_loc('guest', 2)), ('guest 2', k_loc('guest', 2))])
    print(f'{time.time()-t0:.0f}s', flush=True)
if len(sys.argv) > 2: run(16, 5, 9, [('panel h=2', k_panel(2))])
