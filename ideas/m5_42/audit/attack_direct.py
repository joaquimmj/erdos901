"""c[o] of a REAL certificate at its real v, recomputed from the DEFINITIONS (explicit vertices, explicit colourings/points),
compared exactly with check41.py.   direct.py v norbits seed [min_d]
No formula of SPEC sections 3-4 is used: every coefficient is an average over explicitly enumerated random objects."""
import sys, os, json, math, random, itertools, time
from fractions import Fraction as F
from functools import lru_cache
from collections import defaultdict
import numpy as np
here=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.join(here,"../check"))
import check41 as ck
pc=lambda a: np.bitwise_count(a).astype(np.int64) if hasattr(np,"bitwise_count") else _pc(a)
_t=np.array([bin(i).count("1") for i in range(1<<16)],np.int64)
def _pc(a): a=a.astype(np.int64); return _t[a&65535]+_t[a>>16&65535]
def realize(m):                                   # explicit edges, vertices 0..v-1, region by region
    E=[set() for _ in range(max(1,len(m).bit_length()-1))]; x=0
    for u,k in enumerate(m):
        for _ in range(k):
            for i in range(len(E)):
                if u>>i&1: E[i].add(x)
            x+=1
    return [frozenset(e) for e in E]
def typ(E,v):
    r=len(E); t=[0]*(1<<r)
    for x in range(v): t[sum(1<<i for i in range(r) if x in E[i])]+=1
    return tuple(t)
def cells(e0,e1,v): return [[x for x in range(v) if (x in e0,x in e1)==c] for c in ((0,0),(1,0),(0,1),(1,1))]
def num(x): return F(x)
@lru_cache(None)
def p_sub(n,c,h,inside):                          # random c-subset of n points: P(contains the first h) / P(misses the first h)
    tot=good=0
    for S in itertools.combinations(range(n),c):
        tot+=1; good+= set(range(h))<=set(S) if inside else all(z>=h for z in S)
    return F(good,tot)
@lru_cache(None)
def p_ord(D,lo,A,G,skip):                         # D-list position experiment: A given points at positions <lo, G others at >=lo, position skip (or None) taken
    pos=[p for p in range(D) if p!=skip]; n=len(pos)
    if A+G>n: return F(0)
    if math.perm(n,A+G)<=400000:
        tot=good=0
        for q in itertools.permutations(pos,A+G): tot+=1; good+= all(p<lo for p in q[:A]) and all(p>=lo for p in q[A:])
        return F(good,tot)
    a=[p for p in pos if p<lo]; g=[p for p in pos if p>=lo]     # too many to list: place the points one by one
    r=F(1)
    for i in range(A): r*=F(max(len(a)-i,0),n-i)
    for i in range(G): r*=F(max(len(g)-i,0),n-A-i)
    return r
@lru_cache(None)
def g1_mean(n,d,x,y,t):                           # E prod (1_J(u)-1_J(w)) (1_L(u)-1_L(w)) / 2^n over ordered distinct points
    J=[i<x for i in range(d)]; L=[i<t or x<=i<x+y-t for i in range(d)]; s=k=0
    if n==0: return F(1)
    if math.perm(d,2*n)>60000:                    # same average, the points grouped by their class (common, J only, L only, neither)
        N=[t,x-t,y-t,d-x-y+t]; s=0
        for q in itertools.product(range(4),repeat=2*n):
            w=1; left=list(N)
            for a in q: w*=left[a]; left[a]-=1
            if w<=0 or min(left)<0: continue
            for i in range(n): w*=((q[2*i] in(0,1))-(q[2*i+1] in(0,1)))*((q[2*i] in(0,2))-(q[2*i+1] in(0,2)))
            s+=w
        return F(s,math.perm(d,2*n)*2**n)
    for q in itertools.permutations(range(d),2*n):
        k+=1; z=1
        for i in range(n): z*=(J[q[2*i]]-J[q[2*i+1]])*(L[q[2*i]]-L[q[2*i+1]])
        s+=z
    return F(s,k*2**n)
class Direct:
    def __init__(self,C):
        self.C=C; self.v=v=C["v"]; self.K=C["K"]; self.dmin=-(-(v-1)//4); self.eq={tuple(a):num(x) for a,x in C["eq"]}
        self.by=defaultdict(list)
        for i,r in enumerate(C["rows"]): self.by[r["f"]].append(r)
        self.P3=defaultdict(list)
        for f in "PCD":
            for r in self.by[f]: self.P3[f,tuple(r["a"])].append(r)
        self.Y=[]
        fz=lambda k: tuple(k) if isinstance(k,list) else k
        for b in C["blocks"]: self.Y.append((b,[(num(w),{fz(k):x for k,x in z}) for w,z in b["Y"]],{}))
        self.ord=[(num(r["y"]),r["k"],ck.ord_coeffs(r["G"],*[[[num(z) for z in l] for l in r[n]] for n in ("L1","L2")],r["kind"])) for r in self.by["ord"]]
        self.cov=[(num(r["y"]),r["h"],r["s"],[(tuple(k),num(x)) for k,x in r["p"]]) for r in self.by["cov"]]
        self.loc=[b for b in self.Y if b[0]["f"]=="loc"]
    def Z(self,B,p,q):
        b,Y,memo=B
        if (p,q) not in memo: memo[p,q]=sum((w*z[p]*z[q] for w,z in Y if p in z and q in z),F(0))
        return memo[p,q]
    def rows(self,E,parts):
        v,K=self.v,self.K; r=len(E); t=typ(E,v); out=defaultdict(F)
        if r==4:
            a=typ(E[:3],v); reg=[[x for x in range(v) if typ_at(E[:3],x)==u] for u in range(8)]; e3=E[3]; h=[sum(x in e3 for x in q) for q in reg]
            out["eq"]+=self.eq.get(a,0)
            for R in self.P3["P",a]:
                i=o=F(1)
                for q in range(8): i*=p_sub(a[q],R["c"][q],h[q],True); o*=p_sub(a[q],R["c"][q],h[q],False)
                out["P"]+=num(R["y"])*(i+o)
            for R in self.P3["D",a]: q=reg[R["r"][0]]; out["D"]+=num(R["y"])*F(sum(x in e3 for x in q),len(q))
            for R in self.P3["C",a]:
                q=[(x,y) for x in reg[R["r"][0]] for y in reg[R["r"][1]] if x!=y]; out["C"]+=num(R["y"])*F(sum(x in e3 and y in e3 for x,y in q),len(q))
            for R in self.by["dist"]:
                if tuple(R["m"])==t: out["dist"]-=num(R["y"])
        if r==3:
            out["eq"]-=K*self.eq.get(t,0)
            for f,k in (("P",1),("D",self.dmin),("C",1)):
                for R in self.P3[f,t]: out[f]-=k*num(R["y"])
            for R in self.by["dist"]:
                m=R["m"]
                if tuple(m[u]+m[u+8] for u in range(8))==t:
                    W=1
                    for u in range(8): W*=len(list(itertools.combinations(range(t[u]),m[u+8])))
                    out["dist"]+=W*num(R["y"])
        if r>=2:
            cs=cells(E[0],E[1],v); D=[len(c) for c in cs]
            for R in self.by["path"]:
                if D[3]!=R["i"]: continue
                b,w=R["b"],R["w"]; z=[b[q]+w.count(q) for q in range(4)]; y=num(R["y"])
                if r==2: out["path"]-=y
                if r==3:
                    g=[sum(x in E[2] for x in c) for c in cs]; red=blue=F(1)
                    for q in range(4): red*=p_ord(D[q],b[q],g[q],0,None); blue*=p_ord(D[q],z[q],0,g[q],None)
                    out["path"]+=y*(red+blue)
                if r==4 and len(E[2]&E[3])==1:
                    x,=E[2]&E[3]; c=[x in q for q in cs].index(True)
                    A=[sum(z in E[2]-{x} for z in q) for q in cs]; G=[sum(z in E[3]-{x} for z in q) for q in cs]; tot=F(0)
                    for j,l in enumerate(w):                                  # w_j is x: x at one given position of its cell
                        if l!=c: continue
                        yy=[b[q]+w[:j].count(q) for q in range(4)]; pr=F(1,D[c])
                        for q in range(4): pr*=p_ord(D[q],yy[q],A[q],G[q],yy[q] if q==c else None)
                        tot+=pr
                    out["path"]+=y*tot
        for y,h,s,p in self.cov:
            out["cov"]+=y*self.covval(E,h,s,p)
        for y,k,(c0,c1,c2) in self.ord:
            out["ord"]+=y*self.ordval(E,k,c0,c1,c2)
        return out
    def covval(self,E,h,s,p):
        r=len(E); v=self.v; full=(1<<v)-1; e=[sum(1<<x for x in q) for q in E]; H=1<<h; d={}
        fr=np.array(list(itertools.permutations(range(v),h)),np.int64); fm=(1<<fr).sum(1); U=[sum(((q>>fr[:,t]&1)<<t) for t in range(h)) for q in e]
        coef=defaultdict(F)
        for k,x in p:
            if len(k)==r: coef[k]+=x
        tot=F(0); n=len(fr); cb=np.array([[math.comb(a,c) if 0<=c<=a else 0 for c in range(-26,v+1)] for a in range(v+1)],np.int64)
        for cp in itertools.product((0,1),repeat=r):
            R=np.zeros(n,np.int64); B=R.copy()
            for i in range(r):
                if cp[i]: B|=e[i]&~fm
                else: R|=e[i]&~fm
            okk=(R&B)==0; w=np.where(okk,cb[(v-h-pc(R|B)).astype(np.int64),(s-pc(R)).astype(np.int64)+26],0)
            code=sum((U[i]+H*cp[i])<<(4*i) for i in range(r))
            u,inv=np.unique(code,return_inverse=True); ws=np.zeros(len(u),np.int64); np.add.at(ws,inv.ravel(),w)
            for a,b in zip(u.tolist(),ws.tolist()):
                k=tuple(a>>4*i&15 for i in range(r)); x=coef.get(k)
                if x and b: tot+=x*b
        return tot/(n*math.comb(v-h,s))
    def ordval(self,E,k,c0,c1,c2):
        r=len(E); e0=E[0]
        if r==1: return F(-1)
        f=E[1]
        if f==e0: return F(0)
        j=len(f&e0); fr=sorted(f-e0); T=F(0); Ps=[frozenset(P) for P in itertools.combinations(sorted(e0),k)]
        n1=lambda e,y,P: e&f=={y} and e&e0<=P
        for P in Ps:
            if f&P: continue
            pairs=[(a,b) for a in fr for b in fr if a!=b] if j<=3 else [(fr[0],None)]
            for y1,y2 in pairs:
                if r==2: T+=c0[j]
                if r==3:
                    # c1 is stored summed over the two roles: a forcing edge at y1 or at y2 for the ordered pair; count only the role y1
                    if n1(E[2],y1,P): T+=c1[j][len(E[2]&e0)]
                if r==4 and j<=3 and n1(E[2],y1,P) and n1(E[3],y2,P):
                    T+=c2[j].get((len(E[2]&e0),len(E[3]&e0),len((E[2]&E[3])-e0)),0)
        return T/len(Ps)
    def blocks(self,E):
        v=self.v; r=len(E); out=defaultdict(F)
        if r==4:
            cs=cells(E[0],E[1],v); d=[len(c) for c in cs]; J,L=E[2],E[3]; x=tuple(sum(z in J for z in c) for c in cs); y=tuple(sum(z in L for z in c) for c in cs); t=[sum(z in J&L for z in c) for c in cs]
            cen=[sum((F(z in J)-F(x[q],d[q]))*(F(z in L)-F(y[q],d[q])) for z in cs[q]) if d[q] else 0 for q in range(4)]
            def cv(A):  # centred indicator in V
                return [F(z in A)-F(len(A),v) for z in range(v)]
        for B in self.Y:
            b=B[0]; f=b["f"]
            if f=="panel": out["panel"]+=self.panel(E,B)
            if r<4 or f in("loc","panel"): continue
            if f in("A","G1"):
                if b["d"]!=d: continue
                w=F(1)
                for q in (b["R"] if f=="A" else range(4)): w*=cen[q] if f=="A" else g1_mean(b["n"][q],d[q],x[q],y[q],t[q])
                if w: out[f]+=w*self.Z(B,x,y)
            if f=="B0": out[f]+=self.Z(B,len(E[0]&E[1]),len(J&L))
            if f=="B1":
                i,j=len(E[0]&E[1]),len(J&L)
                for p,I in ((0,E[0]&E[1]),(1,E[0]-E[1])):
                    for q,Q in ((0,J&L),(1,J-L)): out[f]+=sum(a*c for a,c in zip(cv(I),cv(Q)))*self.Z(B,(i,p),(j,q))
        if r>=3: out["loc"]+=self.locval(E)
        return out
    def locval(self,E):
        """S runs over all subsets; vertices outside all edges only matter through their number"""
        v=self.v; r=len(E); tv=sorted(set().union(*E)); n0=v-len(tv); n=len(tv); S=np.arange(1<<n,dtype=np.int64); bm=lambda A: sum(1<<i for i,x in enumerate(tv) if x in A)
        E0,J,L=map(bm,E[:3]); JL=J&L; g=lambda A,comp: pc((S if comp else ~S)&A).astype(np.int64)
        cols=[pc(S)]; 
        for A in (E0,J&E0,L&E0,JL&E0,J&~E0,L&~E0,JL&~E0): cols.append(pc(S&A))
        if r==4:
            G=bm(E[3]); full=((S&G)==G).astype(np.int64); none=((S&G)==0).astype(np.int64); cols+=[full,none,np.array(0)+0*S]
        code=np.zeros(len(S),np.int64)
        for i,c in enumerate(cols): code+=c.astype(np.int64)<<(5*i)
        # mode 1 : S subset of G, S has at most 2 points, listed one by one below
        u,k=np.unique(code,return_counts=True); tot=F(0); nj,nl,nt=len(E[1]),len(E[2]),len(E[1]&E[2])
        je,le,te=len(E[1]&E[0]),len(E[2]&E[0]),len(E[1]&E[2]&E[0]); acc=defaultdict(F)
        def entry(jobs,key,w):                                        # one cell structure (S), w = weight (number of S times condition)
            s,e,j3,l3,t3,j2,l2,t2=key; x=(nj-je-j2,je-j3,j2,j3); y=(nl-le-l2,le-l3,l2,l3); t=(nt-te-t2,te-t3,t2,t3); size=(v-5-s+e,5-e,s-e,e); res=F(0)
            for B in jobs:
                b=B[0]
                z=self.Z(B,x,y)
                if not z: continue
                q=z
                for R in b["R"]: q=q*(t[R]-F(x[R]*y[R],size[R]))
                res+=q*F(w[b["mode"],b["s"]] if isinstance(w,dict) else w,math.comb(5,e)*math.comb(v-5,s-e))
            return res
        by=defaultdict(list)
        for B in self.loc: by[B[0]["mode"],B[0]["s"],B[0]["e"]].append(B)
        for a,c in zip(u.tolist(),k.tolist()):
            f=[a>>5*i&31 for i in range(8)]; fg=(a>>40&31)+(a>>45&31) if r==4 else -1
            if r==4 and fg==0: continue
            for s in self.s0:
                free=s-f[0]
                if 0<=free<=n0:
                    jobs=by.get((0,s,f[1]))
                    if jobs: 
                        # r=4: number of the events {G inside S}, {G misses S}
                        tot+=entry(jobs,(s,f[1],*f[2:]),c*math.comb(n0,free)*fg)
        for s in (1,2):
            for T in itertools.combinations(range(v),s):
                T=set(T)
                if r==4: w=1 if T<=E[3] else 0
                else: w=-(self.dmin if s==1 else 1)
                if not w: continue
                e=len(T&E[0]); jobs=by.get((1,s,e))
                if jobs: tot+=entry(jobs,(s,e,len(T&E[1]&E[0]),len(T&E[2]&E[0]),len(T&E[1]&E[2]&E[0]),len(T&E[1]-E[0]),len(T&E[2]-E[0]),len((T&E[1]&E[2])-E[0])),w)
        return tot
    @property
    def s0(self): return {b[0]["s"] for b in self.loc if b[0]["mode"]==0}
    def panel(self,E,B):
        """explicit ordered free vertices; the red set is enumerated on the vertices of J u L not yet coloured"""
        b=B[0]; h,s=b["h"],b["s"]; v=self.v; r=len(E)
        if r==1: return F(0)
        if r==4 and len(E[2]&E[3])!=1: return F(0)
        tv=sorted(set().union(*E)); n0=v-len(tv); tot=F(0)
        # untouched vertices are interchangeable: a free vertex outside all edges is written None, with the number of choices
        for word in itertools.product(tv+[None],repeat=h):
            tw=[x for x in word if x is not None]
            if len(set(tw))<len(tw): continue
            nn=h-len(tw); mult=math.perm(n0,nn)
            if not mult: continue
            fs=set(tw); conds=[]
            if r==2: conds=[(-1,set(),set())]
            if r==3 and not(E[2]&fs): conds=[(1,set(E[2]),set()),(1,set(),set(E[2]))]
            if r==4:
                x,=E[2]&E[3]
                if x in fs:
                    j=word.index(x)
                    before=set(word[:j]); after=set(word[j+1:])
                    if (E[2]&fs)-{x}<=before and (E[3]&fs)-{x}<=after: conds=[(1,E[2]-fs,E[3]-fs)]
            for sg,red,blue in conds:
                rest=[x for x in sorted((E[0]|E[1])-fs) if x not in red and x not in blue]
                other=v-h-len(red)-len(blue)-len(rest); cnt=defaultdict(int)
                for bits in range(1<<len(rest)):
                    RR=red|{x for i,x in enumerate(rest) if bits>>i&1}; need=s-len(RR)
                    if 0<=need<=other: cnt[len(E[0]&RR),len(E[1]&RR)]+=math.comb(other,need)
                mj=sum(1<<i for i,x in enumerate(word) if x in E[0]); ml=sum(1<<i for i,x in enumerate(word) if x in E[1])
                for (p,q),c in cnt.items(): tot+=sg*mult*c*self.Z(B,(p,mj),(q,ml))
        return tot/(math.perm(v,h)*math.comb(v-h,s))
def typ_at(E,x): return sum(1<<i for i in range(len(E)) if x in E[i])
def orbit_members(X):
    """for every orbit: all ordered r-types (r=1..4) that land in it; T_r[m] = number of 4-tuples with the last edge repeated"""
    mem=defaultdict(list)
    for r in range(1,5):
        for m in X.types[r]:
            E=realize(m); assert typ(E,X.v)==m; E4=E+[E[-1]]*(4-r); mem[X.orb[typ(E4,X.v)]].append((r,m))
    return mem
def checker_c(X,C):
    """the vector c of the checker, split by family; the positivity test of cov is switched off here (it is not what is tested)"""
    save=ck.cov_test; ck.cov_test=lambda *a: None; res={}
    try:
        g=defaultdict(list)
        for t in C["eq"]: g["eq"].append((num(t[1]),ck.eq(X,tuple(t[0]))))
        for o in C["rows"]: g[o["f"]].append(ck.read_row(X,o,C["covering"],"row"))
        for f,rows in g.items(): c=[F(0)]*X.n; ck.fold_rows(X,rows,c); res[f]=c
        g=defaultdict(list)
        for o in C["blocks"]: g[o["f"]].append(ck.read_block(X,o,C["covering"],"block"))
        for f,bl in g.items(): c=[F(0)]*X.n; ck.fold_blocks(X,bl,c); res[f]=c
    finally: ck.cov_test=save
    return res
def direct_c(D,X,mem,o):
    tot=defaultdict(F)
    for r,m in mem[o]:
        E=realize(m); 
        for part in (D.rows(E,None),D.blocks(E)):
            for f,x in part.items(): tot[f]+=x
        if r==1: 
            for y,h,s,p in D.cov: tot["cov"]+= (y*sum(x for k,x in p if k==())/D.K if o==X.one else 0)
    return tot
def main():
    v,n,seed=map(int,sys.argv[1:4]); C=json.load(open(os.path.join(here,"../certs/c_%d_41.json"%v))); X=ck.Ctx(v,41); D=Direct(C); mem=orbit_members(X)
    t0=time.time(); res=checker_c(X,C); print("v",v,"checker c by family: %.0fs"%(time.time()-t0),{f:sum(1 for x in c if x) for f,c in res.items()},flush=True)
    tot=[sum((c[o] for c in res.values()),F(0)) for o in range(X.n)]; print("  VALUE from the parts %.6e"%float(X.value(tot)),flush=True)
    rng=random.Random(seed); os_=[X.one]+rng.sample([o for o in range(X.n) if o!=X.one],n) if n>=0 else [o for o in range(X.n) if X.d[o]<=3];   # n<0: all orbits with a repeated edge
    hit=defaultdict(int); bad=0
    for o in os_:
        d=direct_c(D,X,mem,o)
        for f in set(res)|set(d):
            a=res[f][o] if f in res else F(0)
            if a!=d.get(f,0): bad+=1; print("  MISMATCH v",v,"orbit",o,"family",f,float(a),float(d.get(f,0)),flush=True)
            elif a: hit[f]+=1
    print("v %d: %d orbits (%d ordered types), mismatches %d, equal nonzero comparisons %s  %.0fs"%(v,len(os_),sum(len(mem[o]) for o in os_),bad,dict(hit),time.time()-t0),flush=True)
    return bad
if __name__=="__main__": sys.exit(1 if main() else 0)
