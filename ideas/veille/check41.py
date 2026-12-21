"""Independent checker for the four-edge certificates of m(5) >= 41 (J. Aziz, 14/12/2026).

Written from the mathematical statement (review/proof.md). No third-party code is imported or executed:
the certificate JSON files are read as data only. Exact integers / fractions, standard library only.

usage: check41.py CERT_DIR n [part parts]    check one order (optionally one slice of the 966 types)
Every test is a score on an ordered quadruple (E,F,G,H) of distinct edges with nonnegative mean on any
non-2-colourable 5-graph with m edges (for n >= 22: and with every pair covered). If the weighted sum,
summed over the 24 orders, is < 0 for all 966 types, there is no such hypergraph.
"""
import json, os, sys, time
from math import comb, factorial, prod
from fractions import Fraction
from itertools import product, permutations
from functools import lru_cache
from collections import defaultdict


def C(a, b): return comb(a, b) if 0 <= b <= a else 0
def fall(a, b): return factorial(b) * C(a, b)
def W(c, b): return prod(map(C, c, b))


@lru_cache(None)
def occ(D, s):
    """Vectors 0 <= x <= D of sum s, lexicographic."""
    if len(D) == 1: return [(s,)] if s <= D[0] else []
    return [(x,) + r for x in range(min(D[0], s) + 1) for r in occ(D[1:], s - x)]


def ccells(n, t):
    i, j, k, h = t
    return (n-15+i+j+k-h, 5-i-j+h, 5-i-k+h, i-h, 5-j-k+h, j-h, k-h, h)


def triple(c):
    return (c[3]+c[7], c[5]+c[7], c[6]+c[7], c[7])


def key4(u):
    """Canonical type of 16 cells under the 24 orders of the rows."""
    return min(tuple(u[p] for p in q) for q in PERM16)


PERM16 = [[sum(((i >> v) & 1) << j for j, v in enumerate(p)) for i in range(16)] for p in permutations(range(4))]


def ordered_patterns(n):
    for t in product(range(5), repeat=4):
        c = ccells(n, t)
        if min(c) < 0: continue
        for a in occ(c, 5):
            if any(sum(a[r] for r in range(8) if r & v) == 5 for v in (1, 2, 4)): continue
            yield c, a


class Checker:
    def __init__(self, n, m, entries):
        self.n, self.m = n, m
        self.L = -((1 - n) // 4)                      # ceil((n-1)/4)
        T = [t for t in product(range(5), repeat=4) if t[0] <= t[1] <= t[2] and t[3] <= t[0] and min(ccells(n, t)) >= 0]
        assert len(T) == 44
        self.tri = defaultdict(list); self.pair = defaultdict(list); self.high = defaultdict(list)
        self.loc = defaultdict(list); self.guest = defaultdict(list); self.old = []
        self.path = defaultdict(list); self.panel = []
        for (tag, *k), w in entries:
            assert type(w) is int and w > 0 and all(type(x) is int for x in k)
            if tag in ('c', 'b', 'point', 'both'):
                t = T[k[0]]; b = tuple(k[1:]); c = ccells(n, t)
                if tag == 'c':
                    assert len(b) == 8 and all(0 <= x <= y for x, y in zip(b, c))
                    assert all(0 < sum(b[r] for r in range(8) if r & v) < 5 for v in (1, 2, 4))
                elif tag == 'b': assert len(b) == 8 and sum(b) == 5 and min(b) >= 0
                elif tag == 'point': assert n >= 22 and len(b) == 1 and 0 <= b[0] < 8
                else: assert n >= 22 and len(b) == 2 and all(0 <= x < 8 for x in b) and b[0] & b[1] == 0
                self.tri[t].append((tag, b, w))
            elif tag in ('pair', 'higher'):
                i, *q = k; r, z = tuple(q[:4]), q[4:]
                D = (i, 5-i, 5-i, n-10+i); rows = ((i, 5-i, 0, 0), (i, 0, 5-i, 0))
                assert 0 <= i <= 4 and min(r) >= 0
                assert sum(r) <= 1 if tag == 'pair' else sum(r) >= 1
                X = [x for x in occ(D, 5) if x not in rows and all(min(x[j], D[j]-x[j]) >= r[j] for j in range(4))]
                assert len(X) == len(z)
                (self.pair if tag == 'pair' else self.high)[i].append((r, dict(zip(X, z)), w))
            elif tag in ('local', 'v1', 'guest'):
                s, e, *z = k
                if tag == 'guest': assert n >= 22 and s in (1, 2) and 0 <= e <= s
                else: assert s == n // 2 and 1 <= e <= 4
                D = (e, 5-e, s-e, n-5-s+e)
                X = [x for x in occ(D, 5) if x != (e, 5-e, 0, 0)]
                assert len(X) == len(z)
                (self.guest if tag == 'guest' else self.loc)[s, e].append((dict(zip(X, z)), w, tag == 'v1'))
            elif tag == 'old':
                assert k[:3] == [n//2, 0, 0] and len(k) == 9
                self.old.append((k[3:], w))
            elif tag == 'path':
                i, *q = k; D = (n-10+i, 5-i, 5-i, i); b, word = tuple(q[:4]), tuple(q[4:])
                assert 0 <= i <= 4 and min(b) >= 0 and set(word) <= {0, 1, 2, 3}
                assert all(b[j] + word.count(j) <= D[j] for j in range(4))
                self.path[i].append((b, word, w))
            elif tag == 'panel':
                s, h, *z = k; assert 2*s+h == n and h >= 1
                I = [(a, b) for a in range(6) for b in range(1 << h) if 0 <= 5-a-bin(b).count('1') <= s]
                assert len(I) == len(z)
                self.panel.append((s, h, dict(zip(I, z)), w))
            else: raise ValueError(tag)
        self.lin = lru_cache(None)(self._lin); self.table = lru_cache(None)(self._table)
        self.U = lru_cache(None)(self._U); self.P = lru_cache(None)(self._P)
        self.kern = lru_cache(None)(self._kern)

    # ---- tests that are linear in H once E,F,G are fixed
    def _lin(self, c):
        n, m = self.n, self.m; t = triple(c)
        const = 0; hits = defaultdict(int); inside = defaultdict(int); extra = []
        for tag, b, w in self.tri.get(t, ()):
            if tag == 'c': hits[b] += w*(m-3); const -= w*W(c, b)
            elif tag == 'b': const += w*W(c, b); extra.append((tag, b, w))
            elif tag == 'point':
                const -= w*c[b[0]]*(self.L - bin(b[0]).count('1')); extra.append((tag, b, w))
            else:
                i, j = b; const -= w*c[i]*(c[j]-(i == j)); extra.append((tag, b, w))

        def price(tests, b):
            # F and G occupancies in the cells (E&S, E-S, S-E, rest); b = red counts in the 8 cells
            z8 = [(b[r], c[r]-b[r]) for r in range(8)]
            occv = lambda v: tuple(sum(z8[r][o] for r in range(8) if r & v and bool(r & 1) == ein)
                                   for ein, o in ((True, 0), (True, 1), (False, 0), (False, 1)))
            x, y = occv(2), occv(4); p = 0
            for z, w, vec in tests:
                if not vec: p += w*z[x]*(z[x] + (m-2)*z[y])
                else:       # membership differences inside E - S
                    d = sum(z8[r][1] for r in (1, 3, 5, 7)); g = z8[7][1]
                    p += w*z[x]*(z[x]*x[1]*(d-x[1]) + (m-2)*z[y]*(d*g - x[1]*y[1]))
            return p
        cnt = lambda b, v: sum(b[r] for r in range(8) if r & v)
        if self.loc or self.old:
            for b in occ(c, n//2):
                e, f, g = cnt(b, 1), cnt(b, 2), cnt(b, 4); ways = W(c, b)
                mono = [int(x in (0, 5)) for x in (e, f, g)]
                T = self.loc.get((n//2, e))
                if T:
                    p = price(T, b)
                    if p: hits[b] += p*(m-3); const += p*ways*(mono[1]+mono[2]-1)
                for z, w in self.old:
                    const += w*ways*(z[e]*z[f] + Fraction(z[e]**2, m-1))*(mono[2] + Fraction(mono[0]+mono[1]-1, m-2))
        for (s, e), T in self.guest.items():
            l = self.L if s == 1 else 1
            for b in occ(c, s):
                if cnt(b, 1) != e: continue
                p = price(T, b)
                if p:
                    inside[b] += p*(m-3)
                    const += p*W(c, b)*(sum(cnt(b, v) == s for v in (1, 2, 4)) - l)
        return const, [x for x in hits.items() if x[1]], [x for x in inside.items() if x[1]], extra

    def linear(self, c, a):
        const, hits, inside, extra = self.lin(c); m = self.m
        rest = tuple(x-y for x, y in zip(c, a)); out = const
        for b, w in hits: out += w*(W(rest, b) + W(rest, tuple(x-y for x, y in zip(c, b))))
        for b, w in inside: out += w*W(a, b)
        for tag, b, w in extra:
            if tag == 'b': out -= w*(m-3)*(a == b)
            elif tag == 'point': out += w*(m-3)*a[b[0]]
            else: out += w*(m-3)*a[b[0]]*(a[b[1]]-(b[0] == b[1]))
        return out

    # ---- squares rooted at E,F
    def _kern(self, r, d, x, y, t):
        """Mean over 2r distinct ordered points of prod of differences, divided by 2^r."""
        if r == 0: return 1
        num = 0
        for a in range(r+1):
            num += (-1)**(r-a)*C(r, a)*fall(t, a)*fall(d-x-y+t, a)*fall(x-t, r-a)*fall(y-t, r-a)
        return Fraction(num, fall(d, 2*r))

    def squares(self, i, x, y, t):
        D = (i, 5-i, 5-i, self.n-10+i); out = 0
        for r, z, w in self.pair.get(i, ()):
            zx = z.get(x)
            if not zx: continue
            zy = z.get(y, 0)
            if 1 in r:
                j = r.index(1); out += w*zx*(zx*x[j]*(D[j]-x[j]) + (self.m-3)*zy*(D[j]*t[j]-x[j]*y[j]))
            else: out += w*zx*(zx + (self.m-3)*zy)
        for r, z, w in self.high.get(i, ()):
            zx = z.get(x)
            if not zx: continue
            zy = z.get(y, 0)
            K = prod(self.kern(*q) for q in zip(r, D, x, x, x))
            K2 = prod(self.kern(*q) for q in zip(r, D, x, y, t)) if zy else 0
            out += w*zx*(zx*K + (self.m-3)*zy*K2)
        return out

    # ---- greedy orders; a panel is a signed mixture of prescribed cell sequences
    def _table(self, i):
        D = (self.n-10+i, 5-i, 5-i, i); mix = [(b, wd, w) for b, wd, w in self.path.get(i, ())]
        for s, h, z, w in self.panel:
            for wd in product(range(4), repeat=h):
                room = tuple(D[j]-wd.count(j) for j in range(4))
                if min(room) < 0: continue
                be = sum(1 << k for k, q in enumerate(wd) if q in (1, 3))
                bf = sum(1 << k for k, q in enumerate(wd) if q in (2, 3))
                for b in occ(room, s):
                    end = tuple(x-y for x, y in zip(room, b))
                    ze, zf = z[b[1]+b[3], be], z[b[2]+b[3], bf]
                    p = w*ze*(ze+(self.m-1)*zf)
                    if p: mix.append((b, wd, p*(factorial(s)//prod(map(factorial, b)))*(factorial(s)//prod(map(factorial, end)))))
        total = 0; block = defaultdict(int); step = [defaultdict(int) for _ in range(4)]
        for b, wd, w in mix:
            total += w; block[b] += w; cur = list(b)
            for q in wd: step[q][tuple(cur)] += w; cur[q] += 1
            block[tuple(x-y for x, y in zip(D, cur))] += w
        return D, total, dict(block), [dict(x) for x in step]

    def _U(self, i, r):
        D, _, block, _ = self.table(i)
        f = prod(factorial(d-k) for d, k in zip(D, r))
        return f*sum(w*prod(map(fall, b, r)) for b, w in block.items())

    def _P(self, i, q, r, s):
        """Orders where the pivot is the unique common point (cell q), r before it and s after it."""
        D, _, _, step = self.table(i); dl = [int(j == q) for j in range(4)]
        u = [x-y for x, y in zip(r, dl)]; v = [x-y for x, y in zip(s, dl)]; e = [x-y for x, y in zip(D, dl)]
        f = prod(factorial(d-x-y) for d, x, y in zip(e, u, v)); out = 0
        for y, w in step[q].items():
            p = w
            for j in range(4):
                p *= fall(y[j], u[j])*fall(e[j]-y[j], v[j])
                if not p: break
            out += p
        return f*out

    def greedy(self, i, g, h, gh):
        if not (self.panel or self.path.get(i)): return 0
        m = self.m; D, total, _, _ = self.table(i); E = (0, 5-i, 0, i); F = (0, 0, 5-i, i)
        out = self.U(i, E)+self.U(i, F)+(m-2)*self.U(i, g)-total*prod(map(factorial, D))
        def Q(r, s, common, both=True):
            if sum(common) != 1: return 0
            q = common.index(1)
            return self.P(i, q, r, s) + (self.P(i, q, s, r) if both else 0)
        cut = lambda r: tuple(x if y else 0 for x, y in zip(g, r))
        return (out + Q(E, F, (0, 0, 0, i)) + (m-2)*(Q(E, g, cut((0, 1, 0, 1))) + Q(F, g, cut((0, 0, 1, 1))))
                + (m-2)*(m-3)*Q(g, h, gh, False))

    def score(self, c, a):
        i = c[3]+c[7]
        g = c[4:]                                        # G in (neither, E, F, both)
        h = tuple(a[r]+a[r+4] for r in range(4)); gh = a[4:]
        rev = lambda v: (v[3], v[1], v[2], v[0])
        return self.linear(c, a) + self.squares(i, rev(g), rev(h), rev(gh)) + self.greedy(i, g, h, gh)


def main():
    d, n = sys.argv[1], int(sys.argv[2]); part, parts = map(int, sys.argv[3:5]) if len(sys.argv) > 3 else (0, 1)
    N, m, entries = json.load(open(f'{d}/cert-{n}-40.json')); assert (N, m) == (n, 40)
    m = int(os.environ.get('EDGES', m))               # same multipliers, other number of edges: still a valid test
    t0 = time.time(); ck = Checker(n, m, entries)
    types = defaultdict(list); mass = 0; count = 0
    for c, a in ordered_patterns(n):
        u = tuple(x-y for x, y in zip(c, a)) + a
        types[key4(u)].append((c, a)); count += 1
        mass += factorial(n)//prod(map(factorial, u))
    # exhaustion: every ordered quadruple of distinct 5-sets is counted exactly once
    assert mass == prod(comb(n, 5)-i for i in range(4)) and len(types) == 966
    top = None; done = 0
    for x, k in enumerate(sorted(types)):
        if x % parts != part: continue
        v = types[k]; assert 24 % len(v) == 0
        s = Fraction(sum(ck.score(c, a) for c, a in v))*(24//len(v)); done += 1
        top = s if top is None or s > top else top
    print(f'n={n} m={m} tests={len(entries)} ordered={count} types={done}/966 max={top} negative={top < 0} {time.time()-t0:.0f}s', flush=True)
    assert top < 0


if __name__ == '__main__': main()
