"""random small hypergraphs: every row/block generator of check42 folded on orbits against a direct evaluation from the SPEC definitions (own code)"""
import sys,itertools,random; sys.dont_write_bytecode=True
from fractions import Fraction as F
from math import comb,perm
import numpy as np
import check42 as C
rng=random.Random(int(sys.argv[1])); it=itertools
def setup(v,K):
    E=[frozenset(e) for e in rng.sample(list(it.combinations(range(v),5)),K)]
    X=C.Ctx(v,K); T=[0]*X.n
    for t in it.product(E,repeat=4):
        m=[0]*16
        for x in range(v): m[sum(1<<i for i in range(4) if x in t[i])]+=1
        T[X.index[tuple(m)]]+=1
    T=[F(a,s) for a,s in zip(T,X.size)]; assert T[X.one]==K
    return X,E,T
def val(X,T,gen):
    c=[F(0)]*X.n; C.fold_rows(X,[(F(1),gen)],c); return sum(a*b for a,b in zip(c,T))
def typ(es,v):
    m=[0]*(1<<len(es))
    for x in range(v): m[sum(1<<i for i,e in enumerate(es) if x in e)]+=1
    return tuple(m)
def cells(es,v):
    R=[[] for _ in range(1<<len(es))]
    for x in range(v): R[sum(1<<i for i,e in enumerate(es) if x in e)].append(x)
    return R
def f(E,S): return sum(e<=S or not e&S for e in E)
def chain(E,R,B,fr):
    n=sum(e<=R for e in E)+sum(e<=B for e in E)
    for j,x in enumerate(fr):
        P=R|set(fr[:j]); Q=B|set(fr[j+1:]); n+=sum(x in A and A-{x}<=P for A in E)*sum(x in G and G-{x}<=Q for G in E)
    return n
def blockval(X,T,o,cov=True):
    c=[F(0)]*X.n; C.fold_blocks(X,[C.read_block(X,o,cov,'t')],c); return sum(a*b for a,b in zip(c,T))
def cent(J,L,cs,R):
    r=F(1)
    for q in R: S=set(cs[q]); r*=F(len(J&L&S))-F(len(J&S)*len(L&S),len(S))
    return r
cnt={}
nz={}
def ok(name,a,b):
    nz[name]=nz.get(name,0)+(b!=0)
    assert a==b,(name,a,b); cnt[name]=cnt.get(name,0)+1
for v,K in ((9,5),(10,5)):
    X,E,T=setup(v,K); V=set(range(v))
    trip=list(it.product(E,repeat=3))
    for _ in range(3):
        for h in (1,2,3):
            s=rng.randint(1,v-h-1); 
            if h==3 and v==10: s=rng.choice([1,2,6-0])
            p=[(tuple(rng.randrange(2<<h) for _ in range(rng.randint(0,4))),F(rng.randint(-9,9),rng.randint(1,5))) for _ in range(6)]
            # bias to classes that occur
            tot=F(0); n=0
            for fr in it.permutations(range(v),h):
                rest=[x for x in range(v) if x not in fr]
                for S in it.combinations(rest,s):
                    S=set(S); B=set(rest)-S; Xc=[0]*(2<<h)
                    for e in E:
                        U=sum(1<<i for i in range(h) if fr[i] in e); o=e-set(fr)
                        if o<=S: Xc[U]+=1
                        elif o<=B: Xc[(1<<h)+U]+=1
                    n+=1
                    for k,co in p:
                        t=co
                        for x in k: t*=Xc[x]
                        if t: tot+=t
            ok('cov',val(X,T,C.row_cov(X,h,s,p)),tot/n)
    a=typ(rng.choice(trip),v); c=tuple(rng.randint(0,x) for x in a)
    for _ in range(6):
        a=typ(rng.choice(trip),v); c=tuple(rng.randint(0,x) for x in a); w=wd=wc=F(0)
        r=rng.choice([q for q in range(8) if a[q]]); tt=rng.choice([q for q in range(8) if a[q]-(q==r)>0])
        for t in trip:
            if typ(t,v)!=a: continue
            R=cells(t,v); n=0;s=0
            for ch in it.product(*(it.combinations(R[q],c[q]) for q in range(8))): n+=1; s+=f(E,set(sum(ch,())))-1
            w+=F(s,n); wd+=F(sum(sum(x in e for e in E)-X.dmin for x in R[r]),len(R[r]))
            pr=[(x,y) for x in R[r] for y in R[tt] if x!=y]; wc+=F(sum(sum(x in e and y in e for e in E)-1 for x,y in pr),len(pr))
        ok('P',val(X,T,C.row_P(X,a,c)),w); ok('D',val(X,T,C.row_D(X,a,r)),wd); ok('C',val(X,T,C.row_C(X,a,r,tt)),wc)
    m=typ([rng.choice(E) for _ in range(4)],v); sg=tuple(m[q]+m[q+8] for q in range(8)); W=1
    for q in range(8): W*=comb(sg[q],m[q+8])
    ok('dist',val(X,T,C.row_dist(X,m)),W*sum(typ(t,v)==sg for t in trip)-sum(typ(t+(e,),v)==m for t in trip for e in E)); ok('eq',val(X,T,C.eq(X,sg)),0)
    # path: exact average over positions, small numbers of positions
    for _ in range(4):
        A,B=rng.choice(E),rng.choice(E); i=len(A&B); D=(v-10+i,5-i,5-i,i); b=[rng.randint(0,d) for d in D]; wd=[]
        for _ in range(rng.randint(0,3)):
            q=rng.choice([q for q in range(4)]); 
            if b[q]+wd.count(q)<D[q]: wd.append(q)
        tot=F(0)
        for A,B in it.product(E,repeat=2):
            if len(A&B)!=i: continue
            R=cells((A,B),v); n=s=0
            # assign: red b_q-subset, ordered letters, rest blue
            ch=[]
            for q in range(4):
                nq=wd.count(q); ch.append([(set(r),o) for r in it.combinations(R[q],b[q]) for o in it.permutations([x for x in R[q] if x not in r],nq)])
            size=np.prod([len(x) for x in ch])
            for z in it.product(*ch):
                Rd=set().union(*(x[0] for x in z)); its=[iter(x[1]) for x in z]; fr=[next(its[q]) for q in wd]
                n+=1; s+=chain(E,Rd,V-Rd-set(fr),fr)-1
            tot+=F(s,n)
        ok('path',val(X,T,C.row_path(X,i,tuple(b),tuple(wd))),tot)
    # blocks: one random sparse z, z^T X z
    def zz(keys): 
        ks=rng.sample(sorted(keys),min(4,len(keys))); return {k:rng.randint(-3,3) for k in ks}
    def Y(z): return [["2/3",[[list(k) if isinstance(k,tuple) else k,x] for k,x in z.items()]]]
    for _ in range(4):
        d=typ((rng.choice(E),rng.choice(E)),v); R=[q for q in range(4) if d[q] and rng.random()<.6]; nn=[rng.randint(0,min(2,x//2)) for x in d]
        pairs=[t for t in it.product(E,repeat=2) if typ(t,v)==d]
        ky={tuple(len(J&set(c)) for c in cells(t,v)) for t in pairs for J in E}; z=zz(ky); s=g=F(0)
        for t in pairs:
            cs=cells(t,v); oc={J:z.get(tuple(len(J&set(c)) for c in cs),0) for J in E}
            for J in E:
                for L in E:
                    zw=oc[J]*oc[L]
                    if zw:
                        s+=zw*cent(J,L,cs,R); kk=F(1)
                        for q in range(4):          # direct average of g_J g_L / 2^n
                            u=0;c0=0
                            for tup in it.permutations(cs[q],2*nn[q]):
                                x=1
                                for i in range(nn[q]): x*=((tup[2*i] in J)-(tup[2*i+1] in J))*((tup[2*i] in L)-(tup[2*i+1] in L))
                                u+=x;c0+=1
                            kk*=F(u,c0*2**nn[q])
                        g+=zw*kk
        ok('A',blockval(X,T,{"f":"A","d":list(d),"R":R,"Y":Y(z)}),F(2,3)*s); ok('G1',blockval(X,T,{"f":"G1","d":list(d),"n":nn,"Y":Y(z)}),F(2,3)*g)
    z={i:rng.randint(-3,3) for i in range(6)}; ok('B0',blockval(X,T,{"f":"B0","Y":Y(z)}),F(2,3)*sum(z[len(a&b)] for a in E for b in E)**2)
    z={(i,p):rng.randint(-3,3) for i in range(6) for p in (0,1)}; u=[F(0)]*v
    for a in E:
        for b in E:
            for p,S in ((0,a&b),(1,a-b)):
                for x in range(v): u[x]+=z[len(a&b),p]*((x in S)-F(len(S),v))
    ok('B1',blockval(X,T,{"f":"B1","Y":Y(z)}),F(2,3)*sum(x*x for x in u))
    for _ in range(8):
        mode=rng.randint(0,1); s=rng.randint(1,2) if mode else rng.randint(0,v); e=rng.choice([e for e in range(6) if e<=s and s-e<=v-5]); sz=C.loc_sizes(v,s,e); R=[q for q in range(4) if sz[q] and rng.random()<.6]
        al=[(A,set(p)|set(q)) for A in E for p in it.combinations(sorted(A),e) for q in it.combinations(sorted(V-A),s-e)]
        cs=lambda A,S:[V-A-S,A-S,S-A,A&S]
        ky={tuple(len(J&c) for c in cs(A,S)) for A,S in rng.sample(al,min(9,len(al))) for J in E}; z=zz(ky); tot=F(0)
        for A,S in al:
            c4=cs(A,S); w=(f(E,S)-1) if mode==0 else sum(S<=G for G in E)-(X.dmin if s==1 else 1)
            for J in E:
                a=z.get(tuple(len(J&c) for c in c4),0)
                if a and w:
                    for L in E:
                        b=z.get(tuple(len(L&c) for c in c4),0)
                        if b: tot+=w*a*b*cent(J,L,c4,R)
        ok('loc%d'%mode,blockval(X,T,{"f":"loc","s":s,"e":e,"R":R,"mode":mode,"Y":Y(z)}),F(2,3)*tot/(comb(5,e)*comb(v-5,s-e)))
    for h in (1,2):
        s=rng.randint(0,v-h); z={(a,m):rng.randint(-2,2) for a in range(6) for m in range(1<<h)}; tot=n=0
        for fr in it.permutations(range(v),h):
            rest=V-set(fr)
            for S in it.combinations(sorted(rest),s):
                S=set(S); n+=1; q=sum(z[len(G&S),sum(1<<j for j in range(h) if fr[j] in G)] for G in E); tot+=(chain(E,S,rest-S,list(fr))-1)*q*q
        ok('panel',blockval(X,T,{"f":"panel","h":h,"s":s,"Y":Y(z)}),F(2,3)*F(tot,n))
    # br
    L=sum(comb(len(a&b),2) for a in E for b in E); Nj=[sum(len(a&b)==j for a in E for b in E) for j in range(6)]
    for t in (0,1,2):
        for j in range(-1,6 if t else 0):
            a=rng.randint(0,2*L);b=rng.randint(a,3*L+5); ok('br',val(X,T,C.row_br(X,t,j,a,b)),(L-a)*(b-L) if t==0 else (L-a if t==1 else b-L)*(1 if j<0 else Nj[j]))
print(cnt); print("nonzero",nz)
