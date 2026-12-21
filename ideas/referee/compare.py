#!/usr/bin/env python3
"""(1) check2.py rows == check_cert.py rows, exactly, for every row of every certificate given.
(2) rows of check2.py == definition, by enumerating ALL cuts with the prescribed cells on small random hypergraphs.
(3) every inequality row used in the n=5 certificates is >= 0, every equality = 0, on the real 51-edge
    non-2-colourable hypergraph (v=17, and v=18 with an isolated vertex).
Usage: compare.py rows cert... | brute [seed] | real"""
import sys, os, json, random, inspect
from fractions import Fraction as F
from itertools import product, combinations
H = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [H, H+"/../triples_lp"]
import check2 as c2
can = lambda t: (t[0],)+tuple(sorted(t[1:]))
def fold(r):
    d = {}
    for t, x in r.items(): d[can(t)] = d.get(can(t), 0)+x
    return {t: x for t, x in d.items() if x}
def row(R, tag): name, sign, a = c2.parse(tag); r, c = getattr(R, name)(*a); return fold(r), F(c), sign
def T(E):                                              # count of each EXACT ordered type (not summed over the orbit)
    d = {}
    for a, b, c in product(E, repeat=3):
        z = len(a & b & c); t = (z, len(a & b)-z, len(a & c)-z, len(b & c)-z); d[t] = d.get(t, 0)+1
    return d
def compare(paths):
    import check_cert as cc
    src = inspect.getsource(cc.check).replace("json.load(open(path))", "path").replace("        m=Fr(m); name", "        tot={}; const=Fr(0); m=Fr(m); name")
    a, b = src.split("            add(m,r,k)\n"); src = a+"            add(m,r,k)\n        out[tag]=(tot,const)\n    return out\n"
    src = src.replace("    for tag,m in d", "    out={}\n    for tag,m in d", 1); ns = dict(vars(cc)); exec(src, ns); cnt = 0
    for p in paths:
        d = json.load(open(p)); d["mult"] = {t: "1" for t in d["mult"]}; old = ns["check"](d); R = c2.Rows(d["n"], d["v"], d["K"])
        for tag, (r, c) in old.items():
            q, e, _ = row(R, tag)
            if ({t: x for t, x in r.items() if x}, c) != (q, e): sys.exit(f"MISMATCH {p} {tag}")
            cnt += 1
        print(p.split("/")[-1], "rows equal:", len(old), flush=True)
    print("total rows compared, all equal:", cnt)
def arrangements(cells, n):                            # all words with cells[j] letters j
    if n == 0: yield (); return
    for j, x in enumerate(cells):
        if x:
            cells[j] -= 1
            for w in arrangements(cells, n-1): yield (j,)+w
            cells[j] += 1
def brute(seed):
    rnd = random.Random(seed); cnt = 0
    for n, v in ((2, 5), (3, 6), (3, 7), (4, 7)):
        al = [frozenset(e) for e in combinations(range(v), n)]
        for _ in range(2):
            K = rnd.randint(3, 8); E = rnd.sample(al, K); t = T(E); R = c2.Rows(n, v, K); val = lambda q: sum(x*t.get(u, 0) for u, x in q[0].items())+q[1]
            f = lambda w, bit: sum(len({w[x] >> bit & 1 for x in e}) == 1 for e in E)
            for k in (0, 1, 2, 3):                    # C (k=0) and D
                cell = [0]*8
                for _ in range(v): cell[rnd.choice(range(8) if not k else (0, 1, 6, 7))] += 1
                s = m = 0
                for w in arrangements(cell, v):
                    a, b, c = f(w, 2), f(w, 1), f(w, 0); m += 1; s += (a-1)*(b-1)*(c-1) if not k else (a-k)*(a-k-1)*(c-1)
                tag = ("C:" if not k else f"D{k}:")+",".join(map(str, cell)); assert val(row(R, tag)) == F(s, m), tag; cnt += 1
            for k in (None, 0, 1, 3):                 # Q and I
                word = [rnd.choice((0, 1, 2, 3) if k is None else (0, 3)) for _ in range(v)]; q = [word.count(j) for j in range(4)]; p = [word[:n].count(j) for j in range(4)]; s = F(0)
                ins = list(arrangements(list(p), n)); outs = list(arrangements([y-x for x, y in zip(p, q)], v-n))
                for e in E:
                    o = sorted(e)+[x for x in range(v) if x not in e]; tt = 0
                    for x in ins:
                        for y in outs:
                            w = [0]*v
                            for i, j in zip(o, x+y): w[i] = j
                            a, b = f(w, 1), f(w, 0); tt += (a-1)*(b-1) if k is None else (a-k)*(a-k-1)
                    s += F(tt, len(ins)*len(outs))
                tag = ("Q:" if k is None else f"I{k}:")+",".join(map(str, p+q)); assert val(row(R, tag)) == s, tag; cnt += 1
            for i in R.pairs:                         # P, L, U
                for _ in range(2):
                    whole = (i, n-i, n-i, v-2*n+i); ins = [rnd.randint(0, x) for x in whole]; s = F(0)
                    for e, g in product(E, repeat=2):
                        if len(e & g) != i: continue
                        reg = [sorted(e & g), sorted(e-g), sorted(g-e), sorted(set(range(v))-e-g)]; tt = m = 0
                        for S in product(*[list(combinations(r, x)) for r, x in zip(reg, ins)]):
                            S = set(sum(S, ())); w = [x in S for x in range(v)]; tt += f(w, 0)-1; m += 1
                        s += F(tt, m)
                    tag = "P:"+",".join(map(str, (i, sum(ins), *ins[:3]))); assert val(row(R, tag)) == s, tag; cnt += 1
                assert val(row(R, f"L:{i}")) == 0; cnt += 1
            for u in R.types: assert val(row(R, "U:"+",".join(map(str, u)))) >= 0; cnt += 1
            assert val(row(R, "E1")) == 0 == val(row(R, "E2")); cnt += 2
    print("rows equal to their definition by enumeration:", cnt)
def real():
    lines = [l.split() for l in open(H+"/../../constructions/aht51.txt") if l.strip() and l[0] != "#"]
    E = [frozenset(map(int, l)) for l in lines if len(l) == 5]; E = list(set(E)); assert len(E) == 51
    t = T(E); cnt = 0; low = None
    for v, fn in ((17, "cert_5_17_38"), (17, "cert_5_17_39"), (18, "cert_5_18_37"), (18, "cert_5_18_39")):
        d = json.load(open(f"{H}/../triples_lp/certs/{fn}.json")); R = c2.Rows(5, v, 51)
        for tag in d["mult"]:
            r, c, sign = row(R, tag); x = sum(y*t.get(u, 0) for u, y in r.items())+c; cnt += 1
            if (x < 0 if sign else x != 0): sys.exit(f"ROW VIOLATED ON A REAL EXAMPLE {fn} {tag} {x}")
    print("rows satisfied by the real 51-edge example:", cnt)
if __name__ == "__main__":
    if sys.argv[1] == "rows": compare(sys.argv[2:])
    elif sys.argv[1] == "brute": brute(int(sys.argv[2]) if len(sys.argv) > 2 else 1)
    else: real()
