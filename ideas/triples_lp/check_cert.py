#!/usr/bin/env python3
"""Exact check (integers/fractions only) of a certificate that every n-uniform hypergraph with
exactly K edges on v labelled vertices is 2-colourable.  Standard library only; the rows are
recomputed here from their definition (README.md), by a method different from gen.cpp.

T[t] = number of ordered triples (e1,e2,e3) of edges (repetitions allowed) whose Venn sizes are t =
exactly
(|123|, |12 only|, |13 only|, |23 only|); T[t] is invariant under permutations of the last three.  Every row below is >= 0 for a
non-2-colourable H; a nonnegative combination that is < 0 for all T in [0, K^3] is a contradiction.
Usage: check_cert.py cert.json ..."""
import sys, json
from fractions import Fraction as Fr
from math import comb, factorial
from itertools import product
from functools import lru_cache
can=lambda t:(t[0],)+tuple(sorted(t[1:]))
def regions(n,v,t):
    a,b,c,d=t; r=dict(o123=a,o12=b,o13=c,o23=d,o1=n-a-b-c,o2=n-a-b-d,o3=n-a-c-d); r["o0"]=v-sum(r.values())
    return r if min(r.values())>=0 else None
def types(n,v): return [t for t in product(range(n+1),repeat=4) if regions(n,v,t)]
def coef(groups, target):
    """number of ways to colour the vertices with classes so that class k gets target[k] vertices;
    groups = [(size, allowed classes)]; generating function by dynamic programming, exact."""
    st={tuple([0]*len(target)):1}
    for size,al in groups:
        al=list(al)
        for idx,k in enumerate(al):                       # distribute `size` among allowed classes
            pass
        new={}
        def rec(j,left,ways,cnt):
            if j==len(al)-1: cnt=cnt+[(al[j],left)]; yield ways,cnt; return
            for x in range(left+1): yield from rec(j+1,left-x,ways*comb(left,x),cnt+[(al[j],x)])
        opts=list(rec(0,size,1,[]))
        for s,w in st.items():
            for ways,cnt in opts:
                z=list(s); good=True
                for k,x in cnt:
                    z[k]+=x
                    if z[k]>target[k]: good=False; break
                if good: z=tuple(z); new[z]=new.get(z,0)+w*ways
        st=new
    return st.get(tuple(target),0)
def placements(v,R):            # labelled placements of a triple with region sizes R
    x=factorial(v)
    for q in R.values(): x//=factorial(q)
    return x
def embed(n,c):
    """{ordered type: number of ordered triples (e1,e2,e3) with e1 in cells with bit 4, e2 bit 2, e3 bit 1}.
    Generating function: each vertex of cell k picks a set of edges among the bits of k."""
    pop=lambda j:[(j>>2)&1,(j>>1)&1,j&1]
    st={(0,)*7:1}                                     # counts of vertices whose membership pattern is 1..7
    for k in (7,6,5,3):
        subs=[j for j in range(1,8) if j&~k==0]
        for idx,j in enumerate(subs):                 # choose x of the vertices of cell k still free for pattern j
            new={}
            for key,w in st.items():
                s,free=(key,c[k]) if idx==0 else key
                room=n-max(sum(s[q-1] for q in range(1,8) if q>>b&1) for b in range(3) if j>>b&1)
                for x in range(min(room,free)+1):
                    z=list(s); z[j-1]+=x; z=(tuple(z),free-x); new[z]=new.get(z,0)+w*comb(free,x)
            st=new
        new={}
        for (s,_),w in st.items(): new[s]=new.get(s,0)+w
        st=new
    out={}
    for s,w in st.items():                            # cells 4,2,1 complete e1,e2,e3
        for k,b in ((4,2),(2,1),(1,0)):
            w*=comb(c[k],n-sum(s[q-1] for q in range(1,8) if q>>b&1))
        if w: t=(s[6],s[5],s[4],s[2]); out[t]=out.get(t,0)+w
    return out
def need(c,msg="malformed certificate"):         # not an assert: must survive python -O
    if not c: raise ValueError(msg)
def nodup(kv):
    need(len({k for k,_ in kv})==len(kv),"duplicate key"); return dict(kv)
ARITY=dict(E1=0,E2=0,L=1,P=5,U=4,Q=8,I=8,C=8,D=8)
def check(path):
    d=json.load(open(path),object_pairs_hook=nodup); n,v,K=d["n"],d["v"],d["K"]; need(all(type(x) is int for x in (n,v,K)) and 1<=n<=v and 1<=K<=comb(v,n)); TY=types(n,v); tot={}; const=Fr(0)
    pair=lambda i:(i,0,0,n-i)
    def add(mult,row,k):
        nonlocal const
        const+=mult*k
        for t,x in row.items(): t=can(t); tot[t]=tot.get(t,0)+mult*x
    I=range(max(0,2*n-v),n+1)
    def row_P(i,s,a,b,g):       # sum over (e1,e2), |e1&e2|=i, of E_S[f(S)-1]; S: a in e1&e2, b in e1 only, g in e2 only
        o=v-2*n+i; u=s-a-b-g; T=comb(i,a)*comb(n-i,b)*comb(n-i,g)*comb(o,u); assert T>0 and n<=s<=v-n or T>0
        r={}
        for t in TY:
            if t[0]+t[1]!=i: continue
            R=regions(n,v,t); w=0
            for side in (0,1):  # e3 inside S (1) or inside the complement (0)
                need=(a,b,g,u) if side else (i-a,n-i-b,n-i-g,o-u)
                in3=(R["o123"],R["o13"],R["o23"],R["o3"]); size=(i,n-i,n-i,o); x=1
                for q,z,m in zip(need,in3,size): x*=comb(m-z,q-z) if q>=z else 0
                w+=x
            r[t]=Fr(w,T)
        r[pair(i)]=r.get(pair(i),0)-1; return r,0
    def pairlin(p,q,cls):       # E over the placement of e2 given e1 of [e2 inside the union of classes cls]
        r={}
        ps=sum(p[k] for k in cls); qs=sum(q[k]-p[k] for k in cls)
        for i in I: r[pair(i)]=Fr(comb(ps,i)*comb(qs,n-i),comb(n,i)*comb(v-n,n-i))
        return r
    def row_Q(p,q,k=None):      # classes (S,T) = 00,01,10,11 with q vertices, p of them in e1
        den=1; l=n
        for x in p: den*=comb(l,x); l-=x
        l=v-n
        for x,y in zip(p,q): den*=comb(l,y-x); l-=y-x
        assert l==0 and den>0; r={}; rest=[y-x for x,y in zip(p,q)]
        for t in TY:
            R=regions(n,v,t); w=0
            for s in (0,1):
                for u in (0,1):
                    al2={2*s,2*s+1}; al3={u,2+u}; al=[{0,1,2,3},al2,al3,al2&al3]
                    x=coef([(R["o1"],al[0]),(R["o12"],al[1]),(R["o13"],al[2]),(R["o123"],al[3])],p)
                    if x: w+=x*coef([(R["o0"],al[0]),(R["o2"],al[1]),(R["o3"],al[2]),(R["o23"],al[3])],rest)
            if w: r[t]=Fr(w,den)
        if k is None:           # x_e1 (f(S)-1)(f(T)-1)
            for cls in ((0,1),(2,3),(0,2),(1,3)):
                for t,x in pairlin(p,q,cls).items(): r[t]=r.get(t,0)-x
            return r,K
        assert q[1]==q[2]==0    # S = T: x_e1 (f-k)(f-k-1)
        for cls in ((0,1),(2,3)):
            for t,x in pairlin(p,q,cls).items(): r[t]=r.get(t,0)-(2*k+1)*x
        return r,K*k*(k+1)
    def mono3(c):               # {type: probability that e1 is mono for S, e2 for T, e3 for U}
        r={}
        for g in range(8):
            x=[c[k^g] for k in range(8)]              # want e1 in cells with bit 4, e2 bit 2, e3 bit 1
            for t,w in embed(n,x).items(): r[t]=r.get(t,0)+w
        return {t:Fr(w,placements(v,regions(n,v,t))) for t,w in r.items()}
    def row_cubic(c,k):         # (fS-1)(fT-1)(fU-1), or for k>0 (S=T) (fS-k)(fS-k-1)(fU-1)
        assert sum(c)==v and min(c)>=0
        size=lambda b:sum(c[j] for j in range(8) if j>>b&1)
        f1=lambda s:Fr(comb(s,n)+comb(v-s,n),comb(v,n))
        S,T_,U=size(2),size(1),size(0); r=dict(mono3(c))
        def sub(a,b,m):         # subtract m*f_a f_b : the pair (e1,e2) read as the triple (e1,e2,e2)
            q=[0]*8
            for j in range(8): x,y=j>>a&1,j>>b&1; q[4*x+2*y+y]+=c[j]
            M=mono3(q)
            for i in I: r[pair(i)]=r.get(pair(i),0)-m*M.get(pair(i),0)
        if not k:
            sub(2,1,1); sub(2,0,1); sub(1,0,1); return r,K*(f1(S)+f1(T_)+f1(U))-1
        assert c[2]==c[3]==c[4]==c[5]==0
        sub(2,1,1); sub(2,0,2*k+1); return r,K*((2*k+1)*f1(S)+k*(k+1)*f1(U))-k*(k+1)
    for tag,m in d["mult"].items():
        m=Fr(m); name,_,arg=tag.partition(":"); arg=tuple(map(int,arg.split(","))) if arg else ()
        fam=name if name in ("E1","E2") else name[:1]; need(len(arg)==ARITY.get(fam,-1),tag)
        need(m>=0 or fam in ("E1","E2","L"),"negative multiplier "+tag)
        if fam in "QI": need(all(0<=x<=y for x,y in zip(arg[:4],arg[4:])) and sum(arg[:4])==n and sum(arg[4:])==v,tag)
        if fam=="I": need(arg[5]==arg[6]==0,tag)
        if fam in "CD": need(min(arg)>=0 and sum(arg)==v,tag)
        if fam=="D": need(int(name[1:])>=1 and arg[2]==arg[3]==arg[4]==arg[5]==0,tag)
        if name=="E1": add(m,{pair(n):Fr(1)},-K)                               # K single edges
        elif name=="E2": add(m,{pair(i):Fr(1,K) for i in I},-K)               # K^2 ordered pairs
        elif name=="L":                                                       # K choices of e3 for every pair
            i,=arg; r={}
            for t in TY:
                if t[0]+t[1]==i: r[can(t)]=r.get(can(t),0)+Fr(1)
            c=can(pair(i)); r[c]=r.get(c,0)-K; add(m/K**2,r,0)
        else:
            assert m>=0
            if name=="P": r,k=row_P(*arg)
            elif name=="Q": r,k=row_Q(arg[:4],arg[4:])
            elif name[0]=="I": r,k=row_Q(arg[:4],arg[4:],int(name[1:]))
            elif name=="U":
                i=arg[0]+arg[1]; b=comb(i,arg[0])*comb(n-i,arg[2])*comb(n-i,arg[3])*comb(v-2*n+i,n-arg[0]-arg[2]-arg[3]); r={arg:Fr(-1)}; r[pair(i)]=r.get(pair(i),0)+b; k=0
            elif name=="C": r,k=row_cubic(arg,0)
            elif name[0]=="D": assert int(name[1:])>=1; r,k=row_cubic(arg,int(name[1:]))
            else: raise ValueError(tag)
            add(m,r,k)
    worst=const+sum(x for x in tot.values() if x>0)*K**3
    ok=worst<0
    print(f"{path}: {'VERIFIED' if ok else 'FAILED'}: no non-2-colourable {n}-uniform hypergraph with exactly {K} edges on {v} vertices; constant {float(const):.3e}, worst {float(worst):.3e}")
    return ok
if __name__=="__main__": sys.exit(not all([check(p) for p in sys.argv[1:]]))
