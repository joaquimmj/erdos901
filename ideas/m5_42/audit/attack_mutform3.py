"""One wrong character in each formula of check41.py: does the comparison with the definitions see it?  A reduced certificate at v=25 with real rows and blocks of every family."""
import sys, os, json, types, random, time; import direct as dd; from direct import F, ck, num, here
from collections import defaultdict
src=open(ck.__file__).read(); L=lambda v: json.load(open(os.path.join(here,"../certs/c_%d_41.json"%v)))
c25,c23,c26=L(25),L(23),L(26); v=25; C={k:c25[k] for k in("format","v","K","covering")}; C["eq"]=c25["eq"][:96]
by=lambda c,k,f: [x for x in c[k] if x["f"]==f]; up=lambda r: dict(r,a=[r["a"][0]+2]+r["a"][1:])
C["rows"]=by(c25,"rows","P")[:60]+by(c25,"rows","C")[:60]+[up(r) for r in by(c23,"rows","D")]+by(c25,"rows","path")+by(c25,"rows","dist")+by(c25,"rows","ord")[:1]+by(c25,"rows","cov")[:2]+[dict(r,s=11) for r in by(c23,"rows","cov")[:1]]
lo=by(c25,"blocks","loc"); G=by(c25,"blocks","G1"); A=by(c25,"blocks","A")
C["blocks"]=[b for b in A if len(b["R"])>=2][:8]+[b for b in A if len(b["R"])<2][:4]+[b for b in lo if b["mode"]==0 and len(b["R"])==2][:6]+[b for b in lo if b["mode"]==0 and len(b["R"])<2][:3]+[b for b in lo if b["mode"]==1 and b["s"]==1]+[b for b in lo if b["mode"]==1 and b["s"]==2][:6]+by(c25,"blocks","B0")+by(c25,"blocks","B1")+[g for n in {tuple(g["n"]) for g in G} for g in [q for q in G if tuple(q["n"])==n][:2]]+by(c25,"blocks","panel")
for b in C["blocks"]: b["Y"]=b["Y"][:4]
X=ck.Ctx(v,41); D=dd.Direct(C); mem=dd.orbit_members(X)
def cvec(mod,fams,Xm):
    save=mod.cov_test; mod.cov_test=lambda *a: None; res={}
    for f in fams:
        c=[F(0)]*Xm.n
        if f=="eq": mod.fold_rows(Xm,[(num(t[1]),mod.eq(Xm,tuple(t[0]))) for t in C["eq"]],c)
        elif by(C,"rows",f): mod.fold_rows(Xm,[mod.read_row(Xm,o,True,"") for o in by(C,"rows",f)],c)
        else: mod.fold_blocks(Xm,[mod.read_block(Xm,o,True,"") for o in by(C,"blocks",f)],c)
        res[f]=c
    return res
fam=["eq","P","C","D","dist","path","cov","ord","A","G1","B0","B1","loc","panel"]; t0=time.time(); good=cvec(ck,fam,X)
# orbits: for every family three where its coefficient is nonzero, plus one of each number of distinct edges
rng=random.Random(5); os_={X.one}|{next(o for o in rng.sample(range(X.n),X.n) if X.d[o]==k) for k in(2,3)}
for f in fam: os_|=set(rng.sample([o for o in range(X.n) if good[f][o]],3))
if len(sys.argv)>1:                              # only the constants, on every orbit that holds the 3-type of a P, D or C row
    os_={X.index[tuple(r['a'])] for r in C['rows'] if r['f'] in ('P','D','C')}|{o for o in range(X.n) if X.d[o]<=2}
print(len(os_),"orbits, checker %.0fs"%(time.time()-t0),flush=True); ref={o:dd.direct_c(D,X,mem,o) for o in os_}
diff=lambda res: [(f,o) for f in res for o in os_ if res[f][o]!=ref[o].get(f,0)]
assert not diff(good); print("unmutated: equal on all; nonzero per family",{f:sum(1 for o in os_ if good[f][o]) for f in fam},"%.0fs"%(time.time()-t0),flush=True)
M=[("eq","yield s, -X.K","yield s, -X.K+1"),
("P","comb(x, y)\n    for m","comb(x, x-y)*(1+y//9)+0*y\n    for m") if False else ("P","inside *= C(a[q] - h, c[q] - h)","inside *= C(a[q] - h, c[q])"),("P","outside *= C(a[q] - h, c[q])","outside *= C(a[q] - h, c[q] - h)"),("P","    yield a, -1\n    den = 1","    yield a, -2\n    den = 1"),
("D","yield a, -X.dmin","yield a, -X.dmin - 1"),("D","F(m[r + 8], a[r])","F(m[r + 8], a[r] + 1)"),("C","(m[t + 8] - e)","m[t + 8]"),("C","(a[t] - e))","a[t])"),
("dist","W *= comb(s[q], m[q + 8])","W *= comb(m[q], m[q + 8])"),("dist","    yield m, -1\n\n\ndef row_path","    yield m, -2\n\n\ndef row_path"),
("path","red *= perm(b[q], g)","red *= perm(z[q], g)"),("path","blue *= perm(D[q] - z[q], g)","blue *= perm(D[q] - b[q], g)"),("path","perm(D[q] - (q == c) - y[q], m[8 + q])","perm(D[q] - y[q], m[8 + q])"),("path","t *= perm(y[q], m[4 + q])","t *= perm(b[q], m[4 + q])"),("path","num, den = 0, D[c]","num, den = 0, 1"),("path","den *= perm(D[q] - (q == c), m[4 + q] + m[8 + q])","den *= perm(D[q], m[4 + q] + m[8 + q])"),("path","and sum(m[12:]) == 1:\n            c =","and sum(m[12:]) >= 1 and 1 in m[12:]:\n            c ="),
("cov","                m1[u] -= 1\n            if any","                m1[u] -= 0\n            if any"),("cov","if any(m1[u] for u in mixed)","if any(m1[u] for u in mixed[1:])"),("cov","w *= C(m1[0], s - sum","w *= C(m1[0], s + 1 - sum"),("cov","perm(v, h) * comb(v - h, s)\n    for k","perm(v, h) * comb(v, s)\n    for k"),("cov","if u & blue and u & ~blue]","if u & blue]"),
("ord","((5 - j) * (4 - j) if j <= 3 else 1)","((5 - j) * (5 - j) if j <= 3 else 1)"),("ord","(4 - j if j <= 3 else 1)","(5 - j if j <= 3 else 1)"),("ord","comb(5 - u - j, k - u)","comb(5 - u, k - u)"),("ord","(m[5] + m[13], m[9] + m[13], m[12])","(m[5], m[9], m[12])"),("ord","m[7] == m[11] == m[14] == m[15] == 0:\n            yield","m[7] == m[11] == m[15] == 0:\n            yield"),
("A","n *= t[q] * d[q] - x[q] * y[q]\n        if n:\n            yield m, n, x, y","n *= t[q] * d[q] + x[q] * y[q]\n        if n:\n            yield m, n, x, y"),("A","r *= d[q]","r *= d[q] + 1"),
("G1","(-1) ** (n - a)","(-1) ** a"),("G1","perm(d - x - y + t, a)","perm(d - x - y, a)"),("G1","r *= perm(d[q], 2 * n[q])","r *= perm(d[q], n[q]) ** 2"),
("B0","m[3] + m[7] + m[11] + m[15], m[12] + m[13] + m[14] + m[15]\n\n\ndef den_B1","m[3] + m[7] + m[11] + m[15], m[12] + m[13] + m[14]\n\n\ndef den_B1"),("B1","(1, 1, 5 - i)","(1, 2, 5 - i)"),("B1","* X.v - eI * eJ","* X.v + eI * eJ"),
("loc","cases = [(rest, G), (rest, [])]","cases = [(rest, G)]"),("loc","cases = [(G, [])]","cases = [(G + rest, [])]"),("loc","-kap * n","-n"),("loc","n *= t[q] * size[q] - x[q] * y[q]","n *= t[q] * size[q] - x[q] * x[q]"),("loc","return (v - 5 - s + e, 5 - e, s - e, e)","return (v - 5 - s + e, 5 - e, s - e + 1, e)"),("loc","t = (to - t2, te - t3, t2, t3)","t = (to - t2, te, t2, t3)"),("loc","comb(5, e) * comb(X.v - 5, s - e)","comb(X.v, s)"),
("panel","[(3,) if k < j else (2,)","[(2,) if k < j else (3,)"),("panel","if sum(m[12:]) == 1:\n            for j","if sum(m[12:]) >= 1:\n            for j"),("panel","for j in range(h):\n                yield","for j in range(h - 1):\n                yield"),("panel","[()] * h, None, (), (), -1)","[()] * h, None, (), (), -2)"),("panel","[(2,)] * h, None, (), (2,), 1)","[()] * h, None, (), (2,), 1)"),("panel","for k in range(h)], j, (2,), (3,), 1)","for k in range(h)], j, (2,), (), 1)"),("panel","new.get(key, 0) + w * mm[u]","new.get(key, 0) + w"),
("eq","top = 1 << (r - 1)","top = 1"),("eq","self.orb[x] = o","self.orb.setdefault(x, o if len(img) < 24 else 0)")]
M+=[('C','F(m[r + 8] * (m[t + 8] - e), a[r] * (a[t] - e))','F(m[r + 8] * (m[t + 8] - e), a[r] * (a[t] - e)) if X.d[X.orb[m]]==4 else 0')]
M+=[('C','    yield a, -1\n    e = int','    yield a, -2\n    e = int'),('cov','c[X.one] += y * coef / X.K','c[X.one] += y * coef'),('ord','yield X.types[1][0], -1','yield X.types[1][0], -2')]
if len(sys.argv)>1: M=M[-3:]+[m for m in M if m[0]=='ord' and '(5 - j) * (5 - j)' in m[2]]
miss=0
for f,a,b in M:
    if src.count(a)!=1: print("  !! pattern found",src.count(a),"times:",f,a[:50]); miss+=1; continue
    mod=types.ModuleType("mut"); mod.__file__=ck.__file__; exec(compile(src.replace(a,b),"mut","exec"),mod.__dict__)
    try: res=cvec(mod,[f],mod.Ctx(v,41)); k=len(diff(res)); s="seen on %d orbits"%k if k else "NOT SEEN"
    except Exception as e: s="seen (%s: %s)"%(type(e).__name__,str(e)[:40])
    miss+= s=="NOT SEEN"; print("  %-6s %-9s %s"%(f,s,(a.strip()[:45]+" -> "+b.strip()[:45]).replace("\n"," ")),flush=True)
print("mutations",len(M),"not seen or not applied",miss,"%.0fs"%(time.time()-t0))
