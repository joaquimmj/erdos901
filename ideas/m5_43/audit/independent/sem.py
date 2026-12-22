"""Semantic test: each form evaluated on a random small hypergraph = the definition computed naively. v=10, 11 edges (K is a module constant, patched)."""
import ev,random,sys,itertools,collections
from fractions import Fraction as F
from math import comb
seed=int(sys.argv[1]); random.seed(seed); v=random.choice([9,10]); ev.K=K=11
from ev import *
ev.K=K
c=Ctx(v); c.dmin=2
E=random.sample([frozenset(x) for x in itertools.combinations(range(v),5)],K)
def typ(es): 
    m=[0]*(1<<len(es))
    for x in range(v): m[sum((x in e)<<i for i,e in enumerate(es))]+=1
    return tuple(m)
Tn=collections.Counter(c.can[typ(q)] for q in itertools.product(E,repeat=4)); S4={o:sum(1 for m in c.can if c.can[m]==o) for o in ()}
cnt=collections.Counter(c.can.values()); T={o:F(Tn[o],cnt[o]) for o in cnt}
assert T[c.ONE]==K
val=lambda f:sum(x*T[i] for i,x in enumerate(f.c) if x)
def ck(n,got,exp): print(n,'OK' if got==exp else 'MISMATCH %s %s'%(got,exp),float(exp),flush=True); assert got==exp
f_=lambda S:sum(1 for e in E if e<=S or not(e&S))
V=frozenset(range(v))
# EQ
for s in random.sample(sorted(c.t3),6):
    f=Form(c)
    for m in c.ext[s]: f.a(4,m,F(1))
    f.a(3,s,F(-K)); assert val(f)==0
trip=random.choice(list(itertools.product(E,repeat=3))); a=typ(trip); trs=[t for t in itertools.product(E,repeat=3) if typ(t)==a][:10**9]
reg=lambda es:[[x for x in range(v) if sum((x in e)<<i for i,e in enumerate(es))==q] for q in range(1<<len(es))]
def subs(R,k): 
    for ch in itertools.product(*[itertools.combinations(r,n) for r,n in zip(R,k)]): yield frozenset(x for z in ch for x in z)
k=[random.randint(0,q) for q in a]; f=Form(c); rP(c,f,dict(f='P',a=list(a),c=k,y=1),F(1)); e=F(0)
for t in trs:
    L=[f_(S)-1 for S in subs(reg(t),k)]; e+=F(sum(L),len(L))
ck('P',val(f),e)
deg=lambda S:sum(1 for x in E if S<=x)
r=random.choice([q for q in range(8) if a[q]]); f=Form(c); rD(c,f,dict(f='D',a=list(a),r=[r],y=1),F(1)); ck('D',val(f),sum(F(sum(deg({x})-2 for x in reg(t)[r]),a[r]) for t in trs))
r,q=random.choice([(r,q) for r in range(8) for q in range(8) if a[r]*(a[q]-(r==q))>0]); f=Form(c); rC(c,f,dict(f='C',a=list(a),r=[r,q],y=1),F(1)); ck('C',val(f),sum(F(sum(deg({x,z})-1 for x in reg(t)[r] for z in reg(t)[q] if x!=z),a[r]*(a[q]-(r==q))) for t in trs))
# br, B0
ab=(3,40); ci=lambda i:i*(i-1)//2; L=sum(ci(len(x&z)) for x in E for z in E); N=[sum(1 for x in E for z in E if len(x&z)==j) for j in range(6)]
assert L==sum(deg({x,y})**2 for x,y in itertools.combinations(range(v),2))
for t in(0,1,2):
    for j in ([-1] if t==0 else range(-1,6)):
        f=Form(c); rbr(c,f,dict(f='br',t=t,j=j,y=1),F(1),ab); n=N[j] if j>=0 else 1; ck('br%d,%d'%(t,j),val(f),[(L-ab[0])*(ab[1]-L),(L-ab[0])*n,(ab[1]-L)*n][t])
z=[random.randint(-3,3) for _ in range(6)]; f=Form(c); bB0(c,f,dict(f='B0',Y=[[1,[[i,z[i]] for i in range(6)]]])); ck('B0',val(f),sum(p*q for p,q in zip(z,N))**2)
z={(i,p):random.randint(-3,3) for i in range(6) for p in(0,1)}; f=Form(c); bB1(c,f,dict(f='B1',Y=[[1,[[list(k),x] for k,x in z.items()]]])); u=[F(0)]*v
for x in E:
    for y in E:
        i=len(x&y)
        for p,I in((0,x&y),(1,x-y)):
            for w in range(v): u[w]+=z[i,p]*((w in I)-F(len(I),v))
ck('B1',val(f),sum(x*x for x in u))
# A, G1, loc: Gram of tensor products
occs=[k for k in itertools.product(range(6),repeat=4) if sum(k)==5]
def tens(cells,R,z):   # |sum_J z[occ J] tensor|^2
    tot=collections.defaultdict(F)
    for J in E:
        w=z[tuple(len(J&frozenset(x)) for x in cells)]
        if w:
            for pt in itertools.product(*[cells[q] for q in R]):
                p=F(w)
                for q,x in zip(R,pt): p*=(x in J)-F(len(J&frozenset(cells[q])),len(cells[q]))
                tot[pt]+=p
    return sum(x*x for x in tot.values())
z={k:random.randint(-2,3) for k in occs}; YY=[[2,[[list(k),x] for k,x in z.items()]]]
d=typ(random.choice([p for p in itertools.product(E,repeat=2) if p[0]!=p[1]])); prs=[p for p in itertools.product(E,repeat=2) if typ(p)==d]
R=sorted(random.sample([q for q in range(4) if d[q]],2)); f=Form(c); bA(c,f,dict(f='A',d=list(d),R=R,Y=YY)); ck('A%s'%R,val(f),2*sum(tens(reg(p),R,z) for p in prs))
n=[random.randint(0,min(1,d[q]//2)) for q in range(4)]; 
if d[1]>=4 and random.random()<.5: n[1]=2; n[2]=0
f=Form(c); bG1(c,f,dict(f='G1',d=list(d),n=n,Y=YY)); e=F(0)
for p in prs[:]:
    rg=reg(p); tot=0; num_=0
    for ch in itertools.product(*[itertools.permutations(rg[q],2*n[q]) for q in range(4)]):
        g=0
        for J in E:
            x=z[tuple(len(J&frozenset(r)) for r in rg)]
            for t in ch:
                for i in range(0,len(t),2): x*=(t[i] in J)-(t[i+1] in J)
            g+=x
        tot+=g*g; num_+=1
    e+=F(tot,num_*2**sum(n))
ck('G1%s'%n,val(f),2*e)
for mode in(0,1):
    s=random.choice([1,2]) if mode else 4; ee=random.randint(max(0,s-(v-5)),min(s,5)); sz=(v-5-s+ee,5-ee,s-ee,ee); R=sorted(random.sample([q for q in range(4) if sz[q]],random.choice([0,1,2]) if sum(map(bool,sz))>1 else 1))
    f=Form(c); cblocks(c,f,[dict(f='loc',s=s,e=ee,R=R,mode=mode,Y=YY)]); e=F(0)
    for x in E:
        l=[]
        for A in itertools.combinations(sorted(x),ee):
            for B in itertools.combinations(sorted(V-x),s-ee):
                S=frozenset(A+B); w=f_(S)-1 if mode==0 else deg(S)-(2 if s==1 else 1)
                l.append(w*tens([sorted(V-x-S),sorted(x-S),sorted(S-x),sorted(S&x)],R,z) if w else 0)
        e+=F(sum(l))/len(l)
    ck('loc mode%d s%d e%d R%s'%(mode,s,ee,R),val(f),2*e)
def chainB(Rd,Bl,fr):
    n=len(fr); t=sum(1 for g in E if g<=Rd)+sum(1 for g in E if g<=Bl)
    for j,x in enumerate(fr):
        r=Rd|set(fr[:j]); b=Bl|set(fr[j+1:]); t+=sum(1 for g in E if x in g and g-{x}<=r)*sum(1 for g in E if x in g and g-{x}<=b)
    return t   # A∩G={x} automatic: r,b disjoint
for h in(1,2,3):
    s=random.randint(2,v-h-2); z2={(a,m):random.randint(-2,2) for a in range(6) for m in range(1<<h)}; f=Form(c); cblocks(c,f,[dict(f='panel',h=h,s=s,Y=[[1,[[list(k),x] for k,x in z2.items()]]])]); e=0;n=0
    for fr in itertools.permutations(range(v),h):
        for Rd in itertools.combinations(sorted(V-set(fr)),s):
            Rd=frozenset(Rd); n+=1; w=chainB(Rd,V-Rd-set(fr),fr)-1
            e+=w*sum(z2[len(J&Rd),sum((x in J)<<i for i,x in enumerate(fr))] for J in E)**2
    ck('panel h%d s%d'%(h,s),val(f),F(e,n))
    b=v-h-s; H=1<<h; p=[[[random.randrange(2*H) for _ in range(r)],random.randint(-5,9)] for r in (0,1,2,2,3,3,3,4,4,4,4,4)]
    _,_,_,q=covpoly(c,dict(f='cov',h=h,s=s,p=p,y=1)); f=Form(c); covexp(c,f,h,s,q); e=0
    for fr in itertools.permutations(range(v),h):
        for Rd in itertools.combinations(sorted(V-set(fr)),s):
            Rd=frozenset(Rd); X=[0]*(2*H)
            for J in E:
                o=J-set(fr); U=sum((x in J)<<i for i,x in enumerate(fr))
                if o<=Rd: X[U]+=1
                elif not(o&Rd): X[H+U]+=1
            for kk,x in p:
                for y in kk: x*=X[y]
                e+=x
    ck('cov h%d s%d b%d'%(h,s,b),val(f),F(e,n))
# path
i=random.choice([j for j in range(1,5) if any(len(x&y)==j for x in E for y in E) and v-10+j>=0]); D=(v-10+i,5-i,5-i,i); b=[random.randint(0,x) for x in D]; w=[q for q in range(4) for _ in range(random.randint(0,D[q]-b[q]))]; random.shuffle(w); w=w[:4]
f=Form(c); rpath(c,f,dict(f='path',i=i,b=b,w=w,y=1),F(1)); e=F(0)
for x in E:
    for y in E:
        if len(x&y)!=i: continue
        cl=reg((x,y)); t=n=0
        for od in itertools.product(*[itertools.permutations(r) for r in cl]):
            Rd=frozenset(x for q in range(4) for x in od[q][:b[q]]); pos=list(b); fr=[]
            for l in w: fr.append(od[l][pos[l]]); pos[l]+=1
            t+=chainB(Rd,V-Rd-set(fr),fr)-1; n+=1
        e+=F(t,n)
ck('path i%d b%s w%s'%(i,b,w),val(f),e)
