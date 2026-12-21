"""Exact small checks (integers / rationals).
1. iid uniform edges, n=5: least k with E[#proper] < 1 and < 2, summed over ALL 2-colourings, v odd and even.
2. Lemma 1/2 and Prop. 3 (p=1, i.e. no truncation window) against exact greedy failure probability, all weight orders.
3. Sunflower gadget: exact failure probability versus the full ordered pair sum of the CK bound.
"""
import itertools, random
from fractions import Fraction as F
from math import comb, factorial
def E(n, v, k): return sum(comb(v, r)*(1-F(comb(r, n)+comb(v-r, n), comb(v, n)))**k for r in range(v+1))
def part1(n=5):
    for thr in (1, 2):
        best = None
        for v in range(2*n-1, 30):
            lo, hi = 1, 2000
            while lo < hi:
                m = (lo+hi)//2
                if E(n, v, m) < thr: hi = m
                else: lo = m+1
            if best is None or lo < best[0]: best = (lo, v)
        print(f"1. n={n}: least k with E[#proper]<{thr}: {best[0]} at v={best[1]} (exact rationals)")
def greedy(H, order):
    pos = {u: i for i, u in enumerate(order)}; col = {}
    for u in order:
        col[u] = 1 if any(u in e and all(col.get(w) == 0 for w in e if w != u) for e in H) else 0
    return pos, col
def fail_prob(H, v, lemma=True):
    bad = 0
    for order in itertools.permutations(range(v)):
        pos, col = greedy(H, order)
        assert not any(all(col[u] == 0 for u in e) for e in H)
        blue = [g for g in H if all(col[u] == 1 for u in g)]
        bad += bool(blue)
        if lemma:
            for g in blue:
                s = sorted(g, key=pos.get); u1, u2 = s[0], s[1]
                e1 = [e for e in H if set(e) & set(g) == {u1} and max(e, key=pos.get) == u1]
                e2 = [e for e in H if set(e) & set(g) == {u2} and max(e, key=pos.get) == u2 and u1 not in e]
                assert e1 and e2 and all(u2 not in e for e in e1)
    return F(bad, factorial(v))
def prop3(H, n, two=True, N=300):
    # float midpoint rule, window (0,1): bound without the 2k a^n term
    tot = 0.
    xs = [(i+.5)/N for i in range(N)]
    for g in H:
        for e1 in H:
            i = set(g) & set(e1)
            if len(i) != 1: continue
            u1 = next(iter(i))
            if not two: tot += factorial(n-1)**2/factorial(2*n-1); continue
            for u in set(g)-{u1}:
                js = [len(set(e1) & set(e2)) for e2 in H if set(e2) & set(g) == {u} and u1 not in e2]
                if not js: continue
                q = [(1-y)**(n-2)*min(1, sum(y**(n-1-j) for j in js))/N for y in xs]
                acc = 0.
                for t in range(N-1, -1, -1):
                    tot += xs[t]**(n-1)*(acc+q[t]/2)/N; acc += q[t]
    return tot
part1()
random.seed(1)
for n, v, ks in ((2, 6, (6, 9)), (3, 7, (7, 12, 20)), (3, 8, (15,))):
    for k in ks:
        H = random.sample(list(itertools.combinations(range(v), n)), k)
        p = fail_prob(H, v); b2 = prop3(H, n); b1 = prop3(H, n, False)
        print(f"2. n={n} v={v} k={k}: P(fail)={float(p):.5f} two-witness={b2:.5f} CK pairs={b1:.5f} ok={float(p)<=b2+1e-3}", flush=True)
for n in (2, 3, 4):
    S = tuple(range(n-1)); g = tuple(range(n-1, 2*n-1)); H = [S+(u,) for u in g]+[g]
    p = fail_prob(H, 2*n-1, False)
    P1 = sum(len(set(a) & set(b)) == 1 for a in H for b in H)
    print(f"3. sunflower n={n}: P(fail)={p}; n pair terms={F(n*factorial(n-1)**2, factorial(2*n-1))}; ordered P1={P1}, full pair sum={F(P1*factorial(n-1)**2, factorial(2*n-1))}")
