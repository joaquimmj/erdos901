"""Exact checker (integers only, standard library) for certificates written by export.py.
usage: python3 -I check4.py cert.json [part parts]
certificate = {"n":n,"m":edges,"tests":[[key,weight],...]}, weights positive integers, square keys end with an integer vector z.
Each test is a score on ordered quadruples (E,F,G,H) of distinct edges, with nonnegative mean on every non-2-colourable 5-graph with
m edges (n >= 22: with all pairs covered).  Scores are integer multiples of the ones in four.py (denominators cleared, per key).
The sum over the 24 orders is < 0 for each of the types  =>  no such hypergraph.   Families: see NOTES.md."""
import json, sys, time
from math import comb, factorial, prod
from itertools import product, permutations
from functools import lru_cache
from collections import defaultdict
def C(a,b): return comb(a,b) if 0<=b<=a else 0
def fall(a,b): return factorial(b)*C(a,b) if a>=0 else 0
def W(c,b): return prod(map(C,c,b))
@lru_cache(None)
def occ(D,s):
    if len(D)==1: return [(s,)] if 0<=s<=D[0] else []
    return [(x,)+r for x in range(min(D[0],s)+1) for r in occ(D[1:],s-x)]
def ccells(n,t): i,j,k,h=t; return (n-15+i+j+k-h,5-i-j+h,5-i-k+h,i-h,5-j-k+h,j-h,k-h,h)
P16=[[sum(((i>>v)&1)<<j for j,v in enumerate(p)) for i in range(16)] for p in permutations(range(4))]
@lru_cache(None)
def knum(r,d,x,y,t): return sum((-1)**(r-a)*C(r,a)*fall(t,a)*fall(d-x-y+t,a)*fall(x-t,r-a)*fall(y-t,r-a) for a in range(r+1)) if r else 1
def ker(R,D,X,Y,T):
    p=1
    for r,d,x,y,t in zip(R,D,X,Y,T):
        if r: p*=knum(r,d,x,y,t)
    return p
class Checker:
    def __init__(s,n,m,tests):
        s.n,s.m,s.Lm=n,m,-((1-n)//4); s.T=[t for t in product(range(5),repeat=4) if t[0]<=t[1]<=t[2] and t[3]<=t[0] and min(ccells(n,t))>=0]; assert len(s.T)==44
        s.tri=defaultdict(list); s.sq=defaultdict(dict); s.pth=defaultdict(list); s.im=defaultdict(list); s.ES=defaultdict(dict); s.So=defaultdict(dict); s.pan={}
        def put(Q,X,z,w):
            assert len(X)==len(z)
            nz=[(x,v) for x,v in zip(X,z) if v]
            for x,u in nz:
                for y,v in nz: Q[x,y]=Q.get((x,y),0)+w*u*v          # sum of w z z^T : positive semidefinite by construction
        fits=lambda X,D,r: [x for x in X if all(min(a,d-a)>=u for a,d,u in zip(x,D,r))]
        for (g,*k),w in tests:
            assert type(w) is int and w>0 and all(type(x) is int for x in k)
            if g in('c','b','point','both'):
                t=s.T[k[0]]; c=ccells(n,t); b=tuple(k[1:]); assert min(b)>=0
                if g=='c': assert len(b)==8 and all(x<=y for x,y in zip(b,c)) and all(0<sum(b[r] for r in range(8) if r&v)<5 for v in(1,2,4))
                elif g=='b': assert len(b)==8 and sum(b)==5
                else: assert n>=22 and len(b)==(1 if g=='point' else 2) and max(b)<8 and (g=='point' or b[0]&b[1]==0)
                s.tri[c].append((g,b,w))
            elif g in('pair','higher'):
                i,*r=k[:5]; r=tuple(r); D=(i,5-i,5-i,n-10+i); assert 0<=i<=4 and min(r)>=0
                put(s.sq[i].setdefault(r,{}),fits([x for x in occ(D,5) if x not in((i,5-i,0,0),(i,0,5-i,0))],D,r),k[5:],w)
            elif g in('lr','gr'):
                q,e,*r=k[:6]; r=tuple(r); D=(e,5-e,q-e,n-5-q+e); assert 0<=e<=5 and min(D)>=0 and min(r)>=0 and (g=='lr' and q>=1 or n>=22 and q in(1,2))
                put(s.ES[g,q].setdefault((e,r),{}),fits([x for x in occ(D,5) if x!=(e,5-e,0,0)],D,r),k[6:],w)
            elif g in('or','os','oq','op'):
                q,l,*r=k[:4]; r=tuple(r); D=(q,n-q); assert min(r)>=0
                if g=='or': assert l==1
                if g=='os': assert n>=22 and (q,l) in((1,s.Lm),(2,1))
                put(s.So[g,q,l].setdefault(r,{}),fits(occ(D,5),D,r),k[4:],w)
            elif g in('im','ip'):
                i,l,*b=k; D=(n-10+i,5-i,5-i,i); assert 0<=i<=4 and len(b)==4 and all(0<=x<=y for x,y in zip(b,D)); s.im[i].append((g,l,tuple(b),w))
            elif g=='path':
                i,*q=k; D=(n-10+i,5-i,5-i,i); b,wd=tuple(q[:4]),tuple(q[4:]); assert 0<=i<=4 and min(b)>=0 and set(wd)<={0,1,2,3} and all(b[j]+wd.count(j)<=D[j] for j in range(4)); s.pth[i].append((b,wd,w))
            elif g=='panel':
                a,h=k[:2]; bl=n-a-h; assert min(a,bl,h)>=0; put(s.pan.setdefault((a,h),{}),[(x,y) for x in range(6) for y in range(1<<h) if 0<=5-x-bin(y).count('1')<=bl and x<=a],k[2:],w)
            else: raise ValueError(g)
        s.lin=lru_cache(None)(s._lin); s.table=lru_cache(None)(s._table); s.U=lru_cache(None)(s._U); s.P=lru_cache(None)(s._P)
    def _lin(s,c):
        n,m=s.n,s.m; const=0; hits=defaultdict(int); ins=defaultdict(int); ex=[]
        for g,b,w in s.tri.get(c,()):
            if g=='c': hits[b]+=w*(m-3); const-=w*W(c,b)
            elif g=='b': const+=w*W(c,b); ex.append((g,b,w))
            elif g=='point': const-=w*c[b[0]]*(s.Lm-bin(b[0]).count('1')); ex.append((g,b,w))
            else: i,j=b; const-=w*c[i]*(c[j]-(i==j)); ex.append((g,b,w))
        def cnt(b,v): return sum(b[r] for r in range(8) if r&v)
        cE,cF,cG=cnt(c,1),cnt(c,2),cnt(c,4); assert cE==cF==cG==5
        for (g,q),T in s.ES.items():
            roots=defaultdict(list); [roots[e].append((r,Q)) for (e,r),Q in T.items()]; l=1 if g=='lr' or q==2 else s.Lm
            for b in occ(c,q):
                e=cnt(b,1); R=roots.get(e)
                if not R: continue
                D=(e,5-e,q-e,n-5-q+e); X=(b[3]+b[7],c[3]+c[7]-b[3]-b[7],b[2]+b[6],c[2]+c[6]-b[2]-b[6]); Y=(b[5]+b[7],c[5]+c[7]-b[5]-b[7],b[4]+b[6],c[4]+c[6]-b[4]-b[6]); Z=(b[7],c[7]-b[7],b[6],c[6]-b[6]); p=0
                for r,Q in R:
                    u=Q.get((X,X))
                    if u: p+=u*ker(r,D,X,X,X)
                    u=Q.get((X,Y))
                    if u: p+=(m-2)*u*ker(r,D,X,Y,Z)
                if p:
                    v=(e,cnt(b,2),cnt(b,4))
                    if g=='lr': hits[b]+=p*(m-3); const+=p*W(c,b)*(sum(x in(0,5) for x in v)-l)
                    else: ins[b]+=p*(m-3); const+=p*W(c,b)*(sum(x==q for x in v)-l)
        for (g,q,l),T in s.So.items():
            for b in occ(c,q):
                e,f,h=cnt(b,1),cnt(b,2),cnt(b,4); X,Y,Z=(e,5-e),(f,5-f),(b[3]+b[7],c[3]+c[7]-b[3]-b[7]); p=0
                for r,Q in T.items():
                    u=Q.get((X,X))
                    if u: p+=u*ker(r,(q,n-q),X,X,X)
                    u=Q.get((X,Y))
                    if u: p+=(m-1)*u*ker(r,(q,n-q),X,Y,Z)
                if not p: continue
                I=[(x in(0,5)) if g in('or','oq') else x==q for x in(e,f,h)]; e0=I[0]+I[1]
                if g in('or','os'): const+=p*W(c,b)*((m-2)*I[2]+e0-l)
                else:
                    const+=p*W(c,b)*((m-2)*2*(e0-l)*I[2]+(e0-l)*(e0-l-1))
                    if I[2]: (hits if g=='oq' else ins)[b]+=p*(m-2)*(m-3)
        return const,[x for x in hits.items() if x[1]],[x for x in ins.items() if x[1]],ex
    def linear(s,c,a):
        const,hits,ins,ex=s.lin(c); rest=tuple(x-y for x,y in zip(c,a)); out=const
        for b,w in hits: out+=w*(W(rest,b)+W(rest,tuple(x-y for x,y in zip(c,b))))
        for b,w in ins: out+=w*W(a,b)
        for g,b,w in ex:
            if g=='b': out-=w*(s.m-3)*(a==b)
            elif g=='point': out+=w*(s.m-3)*a[b[0]]
            else: out+=w*(s.m-3)*a[b[0]]*(a[b[1]]-(b[0]==b[1]))
        return out
    def squares(s,i,X,Y,Z):
        D=(i,5-i,5-i,s.n-10+i); out=0
        for r,Q in s.sq.get(i,{}).items():
            u=Q.get((X,X))
            if u: out+=u*ker(r,D,X,X,X)
            u=Q.get((X,Y))
            if u: out+=(s.m-3)*u*ker(r,D,X,Y,Z)
        return out
    def integral(s,i,G,H,Z):
        D=(s.n-10+i,5-i,5-i,i); m=s.m; out=0; z=sum(Z); un=tuple(x+y-t for x,y,t in zip(G,H,Z)); sub=lambda x,y: tuple(a-b for a,b in zip(x,y))
        for g,k,b,w in s.im.get(i,()):
            q=sum(b); e,f=b[1]+b[3],b[2]+b[3]; B=sub(D,b)
            if g=='im': e0=(e in(0,5))+(f in(0,5)); R=sub(D,G); x=W(R,b)+W(R,B); R=sub(D,un); xx=W(R,b)+W(R,B)+(0 if z else W(R,sub(b,G))+W(R,sub(b,H)))
            else: e0=(e==q)+(f==q); x=W(G,b); xx=W(Z,b)
            out+=w*((m-2)*(m-3)*xx+(m-2)*2*(e0-k)*x+(e0-k)*(e0-k-1)*W(D,b))
        return out
    def _table(s,i):
        D=(s.n-10+i,5-i,5-i,i); mix=list(s.pth.get(i,()))
        for (a,h),Q in s.pan.items():
            for wd in product(range(4),repeat=h):
                room=tuple(D[j]-wd.count(j) for j in range(4))
                if min(room)<0: continue
                me=sum(1<<k for k,q in enumerate(wd) if q in(1,3)); mf=sum(1<<k for k,q in enumerate(wd) if q in(2,3))
                for b in occ(room,a):
                    x,y=(b[1]+b[3],me),(b[2]+b[3],mf); p=Q.get((x,x),0)+(s.m-1)*Q.get((x,y),0)
                    if p: end=[u-v for u,v in zip(room,b)]; mix.append((b,wd,p*(factorial(a)//prod(map(factorial,b)))*(factorial(s.n-a-h)//prod(map(factorial,end)))))
        tot=0; bk=defaultdict(int); st=[defaultdict(int) for _ in range(4)]
        for b,wd,w in mix:
            tot+=w; bk[b]+=w; cur=list(b)
            for q in wd: st[q][tuple(cur)]+=w; cur[q]+=1
            bk[tuple(x-y for x,y in zip(D,cur))]+=w
        return D,tot,dict(bk),[dict(x) for x in st]
    def _U(s,i,r): D,_,bk,_=s.table(i); return prod(factorial(d-k) for d,k in zip(D,r))*sum(w*prod(map(fall,b,r)) for b,w in bk.items())
    def _P(s,i,q,A,B):
        D,_,_,st=s.table(i); dl=[int(j==q) for j in range(4)]; u=[x-y for x,y in zip(A,dl)]; v=[x-y for x,y in zip(B,dl)]; e=[x-y for x,y in zip(D,dl)]; out=0
        for y,w in st[q].items():
            for j in range(4):
                w*=fall(y[j],u[j])*fall(e[j]-y[j],v[j])
                if not w: break
            out+=w
        return out*prod(factorial(d-x-y) for d,x,y in zip(e,u,v))
    def greedy(s,i,G,H,Z):
        if not(s.pan or s.pth.get(i)): return 0
        m=s.m; D,tot,_,_=s.table(i); E=(0,5-i,0,i); F=(0,0,5-i,i)
        def one(A,B,T): return s.P(i,T.index(1),A,B) if sum(T)==1 else 0
        t1,t2,t3=(0,G[1],0,G[3]),(0,0,G[2],G[3]),(0,0,0,i)
        return s.U(i,E)+s.U(i,F)+(m-2)*s.U(i,G)-tot*prod(map(factorial,D))+one(E,F,t3)+one(F,E,t3)+(m-2)*(one(E,G,t1)+one(G,E,t1)+one(F,G,t2)+one(G,F,t2))+(m-2)*(m-3)*one(G,H,Z)
    def score(s,c,a):
        i=c[3]+c[7]; G=c[4:]; H=tuple(a[r]+a[r+4] for r in range(4)); Z=tuple(a[4:]); rv=lambda v:(v[3],v[1],v[2],v[0])
        return s.linear(c,a)+s.squares(i,rv(G),rv(H),rv(Z))+s.integral(i,G,H,Z)+s.greedy(i,G,H,Z)
def patterns(n):
    for t in product(range(5),repeat=4):
        c=ccells(n,t)
        if min(c)<0: continue
        for a in occ(c,5):
            if not any(sum(a[r] for r in range(8) if r&v)==5 for v in(1,2,4)): yield c,a
def main():
    d=json.load(open(sys.argv[1])); n,m=d['n'],d['m']; part,parts=map(int,sys.argv[2:4]) if len(sys.argv)>3 else (0,1); t0=time.time(); ck=Checker(n,m,d['tests']); T=defaultdict(list); mass=0
    for c,a in patterns(n):
        u=tuple(x-y for x,y in zip(c,a))+a; T[min(tuple(u[p] for p in q) for q in P16)].append((c,a)); mass+=factorial(n)//prod(map(factorial,u))
    assert mass==prod(comb(n,5)-i for i in range(4))             # every ordered quadruple of distinct 5-sets is counted once
    top=None
    for x,k in enumerate(sorted(T)):
        if x%parts==part: v=T[k]; assert 24%len(v)==0; z=sum(ck.score(c,a) for c,a in v)*(24//len(v)); top=z if top is None or z>top else top
    print(f'n={n} m={m} tests={len(d["tests"])} types={len(T)} max={float(top):.6e} negative={top<0} {time.time()-t0:.0f}s',flush=True); sys.exit(top>=0)
if __name__=='__main__': main()
