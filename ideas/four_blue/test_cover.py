"""Pointwise test of the new greedy inequality on REAL non-2-colourable hypergraphs: for random fixed rows,
prescriptions, option choices and permutations, errors + sum phi - 1 >= 0 must always hold, and the stronger
fact (an error, or an edge B with no red point, >= 1 free point, and a witness at EVERY free point) as well.
Controls: 2-colourable hypergraphs (one edge removed from each cover) must give violations for some draws."""
import sys, os, random, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from itertools import combinations
from greedy4 import norm_key, random_choice
from brute import Z_value, random_assignment, cells
here = os.path.dirname(os.path.abspath(__file__)) + '/../../constructions/'
def load(fn): return [frozenset(map(int, l.split())) for l in open(here + fn) if l.strip() and l[0].isdigit()]
fano = [frozenset({i % 7, (i + 1) % 7, (i + 3) % 7}) for i in range(7)]
covers = [('fano', fano, 3, 7), ('st23', load('seymour_toft.txt'), 4, 11), ('aht51+4', load('aht51.txt'), 5, 21)]
def run(name, H, n, v, draws, rng, limit):
    neg = negind = 0; t0 = time.time(); d = 0
    while d < draws and time.time() - t0 < limit:
        K = len(H); f = rng.randrange(3); fixed = rng.sample(range(K), f)
        cl = cells(H, fixed, v); D = [len(c) for c in cl]
        h = rng.randrange(1, min(6, v) + 1)
        word = tuple(rng.randrange(len(D)) for _ in range(h))
        if any(word.count(c) > D[c] for c in range(len(D))): continue
        b = tuple(rng.randrange(D[c] - word.count(c) + 1) for c in range(len(D)))
        fam = rng.choice(['w2', 'w3'])
        key = norm_key(fam, f, len(H[fixed[0]] & H[fixed[1]]) if f == 2 else None, b, word, random_choice(fam, f, h, rng))
        for _ in range(5):
            z, ind = Z_value(H, fixed, *random_assignment(H, fixed, key, v, rng), check_indicator=True)
            neg += z < 0; negind += not ind; d += 1
    return d, neg, negind
rng = random.Random(7)
for name, H, n, v in covers:
    print(name, "cover", "draws %d  negative %d  indicator-fails %d" % run(name, H, n, v, 4000, rng, 20), flush=True)
    H2 = H[:-1] if name != 'aht51+4' else H[:-6]
    print(name, "minus edges (2-colourable)", "draws %d  negative %d  indicator-fails %d" % run(name, H2, n, v, 4000, rng, 8), flush=True)
