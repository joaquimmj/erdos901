#!/usr/bin/env python3
"""Second exact checker for ideas/triples_lp/certs/*.json, written from the definition of the rows and sharing no
code with check_cert.py.  Standard library, integers and fractions only, no assert (safe under python -O).

Unknowns: T[t], t=(z,x12,x13,x23), number of ordered edge triples of exact Venn type t; N_i = T[(i,0,0,n-i)].
Counting is done on the opposite side from check_cert.py:
  P, Q, I : the cut is FIXED, the free edges are counted in its cells (check_cert.py recolours a fixed triple);
  C, D    : the triple is FIXED, the cuts are counted (check_cert.py counts edges in fixed cells);
  pairs   : closed forms.
Strict input: every tag must match a full grammar; cells must sum to n and v; duplicates and unknown keys are refused.
Usage: check2.py cert.json ...   exit status 0 iff all are verified."""
import json, re, sys
from fractions import Fraction as F
from math import comb, factorial, prod

class Bad(Exception): pass
def need(c, msg):
    if not c: raise Bad(msg)
def C(a, b): return comb(a, b) if 0 <= b <= a else 0
def multi(parts): return factorial(sum(parts)) // prod(map(factorial, parts))

class Rows:
    """Each method returns ({ordered type: coefficient}, constant); the row is sum coef*T + constant."""
    def __init__(s, n, v, K):
        s.n, s.v, s.K = n, v, K; s.types = []
        for z in range(n+1):
            for a in range(n+1-z):
                for b in range(n+1-z-a):
                    for c in range(n+1-z-max(a, b)):
                        if z+a+b+c+(n-z-a-b)+(n-z-a-c)+(n-z-b-c) <= v: s.types.append((z, a, b, c))
        s.pairs = [i for i in range(n+1) if 2*n-i <= v]
    def pt(s, i): return (i, 0, 0, s.n-i)
    # -- two fixed edges, one cut -------------------------------------------------------------------------------
    def P(s, i, size, a, b, g):
        n, v = s.n, s.v; u = size-a-b-g; whole = (i, n-i, n-i, v-2*n+i); inside = (a, b, g, u)
        need(i in s.pairs and all(0 <= x <= y for x, y in zip(inside, whole)), "P cells")
        outside = [y-x for x, y in zip(inside, whole)]; r = {}
        for z, a12, a13, a23 in s.types:
            if z+a12 != i: continue
            pick = (z, a13, a23, n-z-a13-a23)         # how e3 meets e1&e2, e1 only, e2 only, the rest
            good = sum(prod(C(m, k) for m, k in zip(cell, pick)) for cell in (inside, outside))
            r[z, a12, a13, a23] = F(good, prod(C(m, k) for m, k in zip(whole, pick)))
        r[s.pt(i)] = r.get(s.pt(i), 0)-1
        return r, 0
    # -- one fixed edge, two cuts; cells are indexed 2*[in S]+[in S'] ---------------------------------------------
    def quad(s, p, q):
        """coefficients of sum_{e1} E[f(S) f(S')]"""
        n = s.n; out = [y-x for x, y in zip(p, q)]; r = {}
        def ways(cell, S, U, x, y, z):                # x common, y only in e2 (side S), z only in e3 (side U)
            both, e2, e3 = cell[2*S+U], cell[2*S+1-U], cell[2*(1-S)+U]
            return C(both, x)*sum(C(both-x, j)*C(e2, y-j)*C(both-x-j+e3, z) for j in range(min(y, both-x)+1))
        for z, a, b, c in s.types:
            o1, o2, o3 = n-z-a-b, n-z-a-c, n-z-b-c; o0 = s.v-n-c-o2-o3
            good = sum(ways(p, S, U, z, a, b)*ways(out, S, U, c, o2, o3) for S in (0, 1) for U in (0, 1))
            r[z, a, b, c] = F(good, multi((z, a, b, o1))*multi((c, o2, o3, o0)))
        return r
    def lin(s, p, q, cls):
        """sum_{e1} E[#e2 contained in the union of the cells cls]; cut placed at random around fixed e1,e2"""
        n, v = s.n, s.v; a = sum(p[k] for k in cls); b = sum(q[k]-p[k] for k in cls)
        return {s.pt(i): F(C(n-i, a-i)*C(v-2*n+i, b-n+i), C(n, a)*C(v-n, b)) for i in s.pairs}
    def one(s, p, q):
        need(len(p) == len(q) == 4 and all(0 <= x <= y for x, y in zip(p, q)), "Q cells")
        need(sum(p) == s.n and sum(q) == s.v, "Q cells do not sum to n and v")
    def Q(s, *w):
        p, q = w[:4], w[4:]; s.one(p, q); r = s.quad(p, q)
        for cls in ((2, 3), (0, 1), (1, 3), (0, 2)):
            for t, x in s.lin(p, q, cls).items(): r[t] = r.get(t, 0)-x
        return r, s.K
    def I(s, k, *w):
        p, q = w[:4], w[4:]; s.one(p, q); need(q[1] == q[2] == 0, "I needs S=S'"); r = s.quad(p, q)
        for cls in ((2, 3), (0, 1)):
            for t, x in s.lin(p, q, cls).items(): r[t] = r.get(t, 0)-(2*k+1)*x
        return r, k*(k+1)*s.K
    # -- no fixed edge, three cuts; cells are indexed by bits 4,2,1 = [in S],[in S'],[in S''] ------------------
    def trip(s, c):
        n, v = s.n, s.v; total = multi(c); r = {}
        for t in s.types:
            z, a, b, d = t; o1, o2, o3 = n-z-a-b, n-z-a-d, n-z-b-d; o0 = v-z-a-b-d-o1-o2-o3; good = 0
            for g in range(8):                        # sides of e1,e2,e3
                st = {tuple(c): 1}                    # free places left in each cell -> number of colourings
                for size, mask in ((z, 7), (a, 6), (b, 5), (d, 3), (o1, 4), (o2, 2)):
                    left = {}
                    for key, w in st.items():
                        todo = [(key, size, w)]
                        for j in (j for j in range(8) if (j ^ g) & mask == 0):
                            todo = [(k[:j]+(k[j]-x,)+k[j+1:], m-x, y*comb(m, x)) for k, m, y in todo for x in range(min(m, k[j])+1)]
                        for k, m, y in todo:
                            if m == 0: left[k] = left.get(k, 0)+y
                    st = left
                for k, w in st.items():               # e3-only region then the uncovered vertices
                    A = sum(k[j] for j in range(8) if (j ^ g) & 1 == 0)
                    x = w*multi(k)*C(A, o3); y = comb(o3+o0, o3)
                    if x % y: raise Bad("internal: non-integer count")
                    good += x//y
            r[t] = F(good, total)
        return r
    def two(s, c, A, B):
        """sum over ordered pairs of Pr[e1 mono for cut A, e2 mono for cut B]"""
        n, v = s.n, s.v; r = {}
        for i in s.pairs:
            good = 0
            for g in (0, 1):
                for h in (0, 1):
                    a = sum(c[j] for j in range(8) if (j >> A & 1) == g); b = sum(c[j] for j in range(8) if (j >> B & 1) == h)
                    w = sum(c[j] for j in range(8) if (j >> A & 1) == g and (j >> B & 1) == h)
                    good += C(w, i)*sum(C(w-i, j)*C(a-w, n-i-j)*C(b-i-j, n-i) for j in range(n-i+1))
            r[s.pt(i)] = F(good, multi((i, n-i, n-i, v-2*n+i)))
        return r
    def single(s, c, A):
        a = sum(c[j] for j in range(8) if j >> A & 1); return s.K*F(C(a, s.n)+C(s.v-a, s.n), comb(s.v, s.n))
    def cells3(s, c): need(len(c) == 8 and min(c) >= 0 and sum(c) == s.v, "C/D cells do not partition v")
    def Cub(s, *c):
        s.cells3(c); r = s.trip(c)
        for A, B in ((2, 1), (2, 0), (1, 0)):
            for t, x in s.two(c, A, B).items(): r[t] = r.get(t, 0)-x
        return r, s.single(c, 2)+s.single(c, 1)+s.single(c, 0)-1
    def D(s, k, *c):
        s.cells3(c); need(c[2] == c[3] == c[4] == c[5] == 0, "D needs S=S'"); r = s.trip(c)
        for t, x in s.two(c, 2, 1).items(): r[t] = r.get(t, 0)-x
        for t, x in s.two(c, 2, 0).items(): r[t] = r.get(t, 0)-(2*k+1)*x
        return r, (2*k+1)*s.single(c, 2)+k*(k+1)*s.single(c, 0)-k*(k+1)
    # -- counting rows -------------------------------------------------------------------------------------------
    def U(s, *t):
        need(t in s.types, "U type"); z, a, b, c = t; i = z+a; n = s.n
        r = {t: -1}; pos = C(i, z)*C(n-i, b)*C(n-i, c)*C(s.v-2*n+i, n-z-b-c); r[s.pt(i)] = r.get(s.pt(i), 0)+pos; return r, 0
    def E1(s): return {s.pt(s.n): 1}, -s.K
    def E2(s): return {s.pt(i): F(1, s.K) for i in s.pairs}, -s.K
    def L(s, i):
        need(i in s.pairs, "L index"); r = {t: F(1, s.K**2) for t in s.types if t[0]+t[1] == i}; r[s.pt(i)] -= F(1, s.K); return r, 0

INT = r"(?:0|[1-9][0-9]*)"; LIST = lambda k: ":("+",".join([INT]*k)+")"
GRAMMAR = [("E1", 0, "E1()", None), ("E2", 0, "E2()", None), ("L", 0, "L"+LIST(1), "L"), ("P", 1, "P"+LIST(5), "P"),
           ("Q", 1, "Q"+LIST(8), "Q"), ("U", 1, "U"+LIST(4), "U"), ("Cub", 1, "C"+LIST(8), "C"),
           ("I", 1, "I("+INT+")"+LIST(8), "I"), ("D", 1, "D([1-9][0-9]*)"+LIST(8), "D")]
def parse(tag):
    """-> (method name, multiplier must be >= 0, integer arguments)"""
    for name, sign, rx, _ in GRAMMAR:
        m = re.fullmatch(rx, tag, re.ASCII)
        if m: return name, sign, tuple(int(x) for g in m.groups() if g for x in g.split(","))
    raise Bad("unknown tag "+repr(tag))
def nodup(pairs):
    d = {}
    for k, x in pairs: need(k not in d, "duplicate key "+repr(k)); d[k] = x
    return d
def verify(d):
    """returns (constant, upper bound of the combination); the certificate is valid iff the bound is < 0"""
    need(set(d) <= {"n", "v", "K", "claim", "mult"}, "unknown key"); n, v, K = d["n"], d["v"], d["K"]
    need(all(type(x) is int for x in (n, v, K)) and n >= 1 and v >= n and 1 <= K <= comb(v, n), "n, v, K")
    if "claim" in d: need(d["claim"] == f"m({n},{v}) > {K}", "claim differs from n, v, K")
    R = Rows(n, v, K); lin = {}; const = F(0); have = set(R.types)
    for tag, m in d["mult"].items():
        need(type(m) is str and re.fullmatch(r"-?[0-9]+(/[1-9][0-9]*)?", m, re.ASCII), "multiplier "+repr(m))
        m = F(m); name, sign, arg = parse(tag); need(m >= 0 or not sign, "negative multiplier on inequality "+tag)
        row, c = getattr(R, name)(*arg); const += m*c
        for t, x in row.items():
            need(t in have, "internal: type"); u = (t[0],)+tuple(sorted(t[1:])); lin[u] = lin.get(u, 0)+m*x
    # number of triples of a given (unordered) type is at most K^3
    return const, const+K**3*sum(x for x in lin.values() if x > 0)
def main(paths):
    ok = bool(paths)
    for p in paths:
        try:
            with open(p) as fh: d = json.load(fh, object_pairs_hook=nodup)
            c, w = verify(d); good = w < 0; msg = f"n={d['n']} v={d['v']} K={d['K']} constant {float(c):.6e} bound {float(w):.6e}"
        except (Bad, KeyError, TypeError, ValueError) as e: good, msg = False, f"{type(e).__name__}: {e}"
        print(("VERIFIED " if good else "REFUSED  ")+p.split("/")[-1]+"  "+msg, flush=True); ok &= good
    return 0 if ok else 1
if __name__ == "__main__": sys.exit(main(sys.argv[1:]))
