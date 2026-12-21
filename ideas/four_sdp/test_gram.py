"""Identity test: z'Mz summed over the quadruples of a random hypergraph = explicit sum of (multiplier)*(square), from the definitions.
usage: test_gram.py n v m seed fams      (small v: every cut, point pair and order is enumerated)"""
import sys, random, itertools, numpy as np
from math import comb, prod, factorial
from collections import Counter
from model import *
n, v, m, seed = map(int, sys.argv[1:5]); fams = sys.argv[5]; rng = random.Random(seed); nr = np.random.default_rng(seed)
H = [frozenset(e) for e in rng.sample(list(itertools.combinations(range(v), n)), m)]; L = 2; V = range(v)
types, B, G = gram(n, v, m, L, fams, '/tmp/claude-0/s/395482134853/scratchpad/f4/t', hmax=3); idx = {t: i for i, t in enumerate(types)}
def typ(q):
    g = Counter(sum(1 << i for i in range(4) if x in q[i]) for x in V); g = [g[i] for i in range(16)]; c = []
    for p in P4:
        u = [0] * 16
        for a in range(16): u[p[a]] = g[a]
        c.append(tuple(u))
    return idx[max(c)]
x = np.zeros(len(types))
for q in itertools.combinations(H, 4): x[typ(q)] += 1
def diffs(cells, r):
    """all choices of 2r_c distinct ordered points per cell; yields list of pairs, uniform"""
    for ch in itertools.product(*(itertools.permutations(sorted(c), 2 * k) for c, k in zip(cells, r))):
        yield [(p[2*i], p[2*i+1]) for p in ch for i in range(len(p)//2)]
def phi2(z, ix, Js, occf, cells, r):
    w = {}; 
    for J in Js:
        o = ix.get(occf(J)); 
        if o is not None and z[o]: w[J] = z[o]
    s = k = 0
    for D in diffs(cells, r):
        k += 1; s += sum(y * prod((a in J) - (b in J) for a, b in D) for J, y in w.items()) ** 2
    return s / k / 2 ** sum(r)
mono = lambda S: sum(1 for J in H if J <= S or not (J & S)); bad = 0; cnt = Counter()
sets = lambda s: [frozenset(c) for c in itertools.combinations(V, s)]
def greedyB(pi, s, h):
    pos = {x: i for i, x in enumerate(pi)}; red, free = set(pi[:s]), pi[s:s+h]; blue = set(pi[s+h:]); t = sum(1 for J in H if J <= red or J <= blue)
    for A in H:
        for C in H:
            c = A & C
            if len(c) == 1 and A != C:
                y, = c
                if y in free and all(pos[u] < pos[y] for u in A - c) and all(pos[u] > pos[y] for u in C - c): t += 1
    return t - 1
for b in B:
    k = b.key.split(); f = k[0]; k = list(map(int, k[1:])); z = np.array([rng.choice([-2, -1, 0, 1, 2, 3]) for _ in range(b.N)]); ix = {y: i for i, y in enumerate(b.ix)}
    r = tuple(k[-4:]) if f in 'PLG' else (0,)*4 if f == 'B' else (k[-2], 0, 0, k[-1]); d = 0
    if sum(r) > 2 and rng.random() < .5: continue
    if f == 'P':
        for E in H:
            for F in H:
                if E != F and len(E & F) == k[0]:
                    c = (E & F, E - F, F - E, frozenset(V) - E - F); d += phi2(z, ix, [J for J in H if J not in (E, F)], lambda J: tuple(len(J & y) for y in c), c, r)
    elif f in 'LG':
        S_ = sets(k[0])
        for S in S_:
            mult = mono(S) - 1 if f == 'L' else sum(S <= J for J in H) - (L if k[0] == 1 else 1)
            if mult == 0: continue
            for E in H:
                if len(E & S) == k[1]: c = (E & S, E - S, S - E, frozenset(V) - E - S); d += mult * phi2(z, ix, [J for J in H if J != E], lambda J: tuple(len(J & y) for y in c), c, r)
        d /= len(S_)
    elif f in 'OQIJ':
        S_ = sets(k[0])
        for S in S_:
            Y = mono(S) if f in 'OQ' else sum(S <= J for J in H); q = {'O': (1,), 'Q': (k[1], k[1]+1), 'I': (k[1],), 'J': (k[1], k[1]+1)}[f]; mult = prod(Y - a for a in q)
            if mult: c = (S, (), (), frozenset(V) - S); d += mult * phi2(z, ix, H, lambda J: (len(J & S), 0, 0, len(J - S)), c, r)
        d /= len(S_)
    elif f == 'B':
        for S in sets(k[0]):
            y = 0
            for E in H:
                for F in H:
                    if E != F: a, c = sorted((len(E & S), len(F & S))); y += z[ix[a, c, len(E & F & S), len((E & F) - S)]]
            d += y * y
        d /= comb(v, k[0])
    elif f == 'H':
        s, h = k[:2]
        if v > 7 or (sum(r) and v > 6): continue
        for pi in itertools.permutations(V):
            mult = greedyB(pi, s, h)
            if mult: d += mult * phi2(z, ix, H, lambda J: (sum(a in J for a in pi[:s]), sum(1 << i for i in range(h) if pi[s+i] in J), 0, 0), (pi[:s], (), (), pi[s+h:]), r)
        d /= factorial(v)
    g = x @ b.value(z) * (1.01 if len(sys.argv) > 6 else 1); cnt[f, d != 0] += 1
    if abs(g - d) > 1e-8 * max(1, abs(d)): bad += 1; print('MISMATCH', b.key, g, d)
print(n, v, m, 'blocks tested', dict(cnt), 'bad', bad)
if G and v <= 8:            # greedy rows against all orders inside the cells
    Gr = Greedy(n, v, G); w = 0
    for _ in range(12):
        i = rng.choice([a for a in Gr.D]); D = Gr.D[i]; b = tuple(rng.randint(0, y) for y in D); word = []; c = list(b)
        for _ in range(rng.randint(0, 4)):
            q = [a for a in range(4) if c[a] < D[a]]
            if q: a = rng.choice(q); word.append(a); c[a] += 1
        d = 0
        for E in H:
            for F in H:
                if E != F and len(E & F) == i:
                    cells = [sorted(set(V) - E - F), sorted(E - F), sorted(F - E), sorted(E & F)]; t = N = 0
                    for ch in itertools.product(*(itertools.permutations(y) for y in cells)):
                        red = [y for p, q in zip(ch, b) for y in p[:q]]; at = list(b); fr = []
                        for q in word: fr.append(ch[q][at[q]]); at[q] += 1
                        blue = [y for p, q in zip(ch, at) for y in p[q:]]; t += greedyB(red + fr + blue, len(red), len(fr)); N += 1
                    d += t / N
        g = x @ Gr.row(i, b, word); w += abs(g - d) > 1e-8 * max(1, abs(d))
    print('greedy rows tested 12 bad', w)
