"""chain lemma (3.5) and order lemma with a forced edge e0 (3.7), checked placement by placement; control: 2-colourable H must fail sometimes"""
import random
from common import *
rng = random.Random(3)
def chain(H, v):
    p = rng.sample(range(v), v); n = rng.randint(0, v); r = rng.randint(0, v - n); R, x, B = p[:r], p[r:r + n], p[r + n:]
    pos = {u: -1 for u in R}; pos.update({u: i for i, u in enumerate(x)}); pos.update({u: v for u in B})
    c = sum(all(pos[u] == -1 for u in e) for e in H) + sum(all(pos[u] == v for u in e) for e in H)
    A, G = {}, {}
    for e in H:
        q = sorted(pos[u] for u in e)
        if 0 <= q[4] < v and q[3] < q[4]: A.setdefault(x[q[4]], []).append(e)
        if 0 <= q[0] < v and q[1] > q[0]: G.setdefault(x[q[0]], []).append(e)
    return c + sum(a & g == {u} for u in A for a in A[u] for g in G.get(u, []))
def order(H, v):
    e0 = rng.choice(H); k = rng.randint(1, 4); q = rng.sample(sorted(e0), 5); P, last = q[:k], q[k:]
    mid = rng.sample([u for u in range(v) if u not in e0], v - 5); o = {u: i for i, u in enumerate(P + mid + last)}; P = set(P); n = 0
    for f in H:
        if f & P: continue
        j = len(f & e0)
        if j == 5: continue
        ys = sorted(f - e0, key=o.get)[:1 if j == 4 else 2]
        n += all(any(e & f == {y} and e & e0 <= P and all(o[u] < o[y] for u in e if u != y) for e in H) for y in ys)
    return n
F0, v0 = lift(FANO, 7); F0 = sorted(F0, key=sorted)
for name, H, v in [("toft", F0, 17), ("toft+3 isolated", F0, 20), ("toft cover 23", sorted(cover(F0, 17, 23, 1), key=sorted), 23), ("K53", sorted(lift(K53, 5)[0], key=sorted), 15), ("AG9", sorted(lift(AG9, 9)[0], key=sorted), 19), ("CONTROL toft-1 edge", F0[1:], 17), ("CONTROL random 41", rng.sample(list(map(frozenset, combinations(range(17), 5))), 41), 17)]:
    a = [chain(H, v) for _ in range(30000)]; b = [order(H, v) for _ in range(6000)]
    print("%-20s K=%d non2col=%s chain min %d (zeros %d/30000) order min %d (zeros %d/6000)" % (name, len(H), noncol(H, v), min(a), a.count(0), min(b), b.count(0)), flush=True)
