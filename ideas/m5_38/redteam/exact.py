"""Exact (rational) true values of the quantities V_a, F_a for small hypergraphs, against the checker's order rows."""
import sys, random, itertools as it, time
sys.path.insert(0,'../../ideas/m5_38')
import check_m5_38 as C
from hyper import *
from math import comb
import functools
@functools.lru_cache(None)
def I2(a,b,p,G,c):
    """int over t1 in cell c, t2 in (t1,1) of t1^a t2^b (1-t2)^p"""
    # inner antiderivative H(t)=sum_r (-1)^r C(p,r) t^(b+r+1)/(b+r+1); value H(1)-H(t1)
    x,y=Fr(c,G),Fr(c+1,G); s=Fr(0)
    for r in range(p+1):
        n=b+r+1; q=Fr((-1)**r*comb(p,r),n); s+=q*((y**(a+1)-x**(a+1))/(a+1)-(y**(a+n+1)-x**(a+n+1))/(a+n+1))
    return s
@functools.lru_cache(None)
def I1(a,b,G,c):
    """int over t in cell c of t^a (1-t)^b"""
    x,y=Fr(c,G),Fr(c+1,G); return sum(Fr((-1)**r*comb(b,r),a+r+1)*(y**(a+r+1)-x**(a+r+1)) for r in range(b+1))
def subsets(L): return [(U,s) for U,s in unions(L)]
def unions(L):
    """non-empty unions with inclusion-exclusion signs"""
    out={}
    for n in range(1,len(L)+1):
        for A in it.combinations(L,n): U=frozenset().union(*A); out[U]=out.get(U,0)+(-1)**(n+1)
    return [(U,s) for U,s in out.items() if s]
def truth(E,v,k,G):
    S=[frozenset(e) for e in E]; V=[Fr(0)]*G; F={'0':[Fr(0)]*G,'1':[Fr(0)]*G,'2':[Fr(0)]*G}
    cases=[(e0,frozenset(P)) for e0 in S for P in it.combinations(sorted(e0),k)] if k else [(frozenset(),frozenset())]
    for e0,P in cases:
        late=e0-P; bl=[e for e in S if not e&late]; rd=[f for f in S if not f&P and f!=e0]
        for x in range(v):
            if x in e0: continue
            X=unions([e-e0-{x} for e in bl if x in e]); Y=unions([f-e0-{x} for f in rd if x in f])
            for (A,s),(B,q) in it.product(X,Y):
                if not A&B:
                    for c in range(G): V[c]+=s*q*I1(len(A),len(B),G,c)
        for f in rd:
            fr=f-e0; m=len(fr); un={y:unions([e-e0-{y} for e in bl if e&f=={y}]) for y in fr}
            if m==1:
                y,=fr
                for c in range(G):
                    z=sum((s*I1(len(A),0,G,c) for A,s in un[y]),Fr(0)); F['0'][c]+=z; F['1'][c]+=z; F['2'][c]+=z   # j=4 always kind 1
                continue
            for y1,y2 in it.permutations(fr,2):
                for c in range(G):
                    F['0'][c]+=I2(0,0,m-2,G,c); F['1'][c]+=sum((s*I2(len(A),0,m-2,G,c) for A,s in un[y1]),Fr(0))
                    F['2'][c]+=sum((s*q*I2(len(A),len(B-A),m-2,G,c) for A,s in un[y1] for B,q in un[y2]),Fr(0))
    d=comb(5,k); return [x/d for x in V],{a:[x/d for x in b] for a,b in F.items()}
def bound(sp,T,k,G,L1,L2,LX,LY,useV,kind,K):
    o=dict(k=k,G=G,y='1',useV=useV,LX=LX,LY=LY,L1=[L1]*5,L2=[L2]*4,kind=[[kind*(G-a) for a in range(G)] for _ in range(4)])
    return Fr(sum(x*T[t] for t,x in sp.order_row(o).items()),C.UNIT)+(K if k else 1)
if __name__=='__main__':
    part,parts,lim=int(sys.argv[1]),int(sys.argv[2]),float(sys.argv[3]); t0=time.time(); v=16; sp=C.Space(v,4); cases={}
    for m in sp.ext((v-5,5),3):
        if m[6]==1==m[10] and m[7]==m[11]==m[14]==m[15]==0: cases.setdefault((m[3],m[5]+m[13],m[9]+m[13],m[12]),[]).append(m)
    cases=sorted(cases.items()); rng=random.Random(part); res={}; n=0; done=0
    for key,ms in cases[part::parts]:
        if time.time()-t0>lim: break
        m=rng.choice(ms); S=[set() for _ in range(4)]; x=0
        for s,c in enumerate(m):
            for _ in range(c):
                for q in range(4):
                    if s>>q&1: S[q].add(x)
                x+=1
        E=sorted({tuple(sorted(e)) for e in S}); K=len(E)
        if K<4: continue
        T=T_vec(E,sp.orbit,sp.size,v); done+=1
        for k in range(1,5):
            G=24; V,F=truth(E,v,k,G); u=[rng.randint(0,1) for _ in range(G)]; Z=['0']*G; R=['%.3f'%rng.uniform(0,.5) for _ in range(G)]
            for L in (Z,R):
                for kd in '012':
                    for uv in ([0]*G,[1]*G,u):
                        if uv[0]==uv[-1]==1 and all(uv) and kd!='0': continue
                        tr=sum(V[a] if uv[a] else F[kd][a] for a in range(G)); b=bound(sp,T,k,G,L,L,L,L,uv,kd,K); n+=1
                        assert tr<=b+Fr(1,10**60),(key,k,kd,uv,float(tr),float(b))
                        if tr and L is Z and not any(uv): res.setdefault(kd,[]).append((float(tr/b),key,k))
                        if tr and L is Z and all(uv): res.setdefault('V',[]).append((float(tr/b),key,k))
    print(part,'configs',done,'of',len(cases[part::parts]),'exact inequalities checked',n,{a:'min %.3f med %.3f max %.4f (n=%d)'%(min(r)[0],sorted(r)[len(r)//2][0],max(r)[0],len(r)) for a,r in res.items()},'%.0fs'%(time.time()-t0))
