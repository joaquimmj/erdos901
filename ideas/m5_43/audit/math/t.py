# Direct-counting test of the identities of SPEC42 (own code from the text); the checker's generators are tested against the same direct counts.
import sys, random
from fractions import Fraction as F
from itertools import combinations, permutations, product, combinations_with_replacement
from math import comb, factorial
from collections import defaultdict, Counter
sys.dont_write_bytecode=True
sys.path.insert(0,'SCRATCH/m38lp/exact42/check')
import check42 as ck
rnd=random.Random(int(sys.argv[1]) if len(sys.argv)>1 else 1)
def C(n,k): return comb(n,k) if 0<=k<=n else 0
def ff(u,n):
    r=1
    for i in range(n): r*=u-i
    return r
def typ(es,v):
    m=[0]*(1<<len(es))
    for x in range(v): m[sum(1<<i for i,e in enumerate(es) if x in e)]+=1
    return tuple(m)
def tables(H,v):
    T=[None]
    for r in range(1,5):
        cnt=Counter(); 
        for es in product(range(len(H)),repeat=r): cnt[typ([H[i] for i in es],v)]+=1
        T.append(cnt)
    return T
def val(form,T):      # form: list of (type, coef), () constant
    s=F(0)
    for m,c in form:
        if m==(): s+=c
        else: s+=c*T[{2:1,4:2,8:3,16:4}[len(m)]].get(m,0)
    return s
# ---- my forms, returning generators over types occurring in T (others contribute 0)
def bits(u,i): return u>>i&1
def f_P(T,a,c):
    yield a,-1
    for m in T[4]:
        if tuple(m[q]+m[q+8] for q in range(8))!=a: continue
        x=y=F(1)
        for q in range(8):
            h=m[q+8]; x*=F(C(a[q]-h,c[q]-h),C(a[q],c[q])); y*=F(C(a[q]-h,c[q]),C(a[q],c[q]))
        yield m,x+y
def f_D(T,a,r,dm):
    yield a,-dm
    for m in T[4]:
        if tuple(m[q]+m[q+8] for q in range(8))==a: yield m,F(m[8+r],a[r])
def f_C(T,a,r,t):
    yield a,-1
    e=int(r==t)
    for m in T[4]:
        if tuple(m[q]+m[q+8] for q in range(8))==a: yield m,F(m[8+r]*(m[8+t]-e),a[r]*(a[t]-e))
def f_path(T,v,i,b,w):
    D=(v-10+i,5-i,5-i,i); z=[b[q]+w.count(q) for q in range(4)]
    for m in T[2]:
        if m[3]==i: yield m,-1
    for m in T[3]:
        if m[3]+m[7]==i:
            x=y=F(1)
            for q in range(4):
                g=m[4+q]; x*=F(ff(b[q],g),ff(D[q],g)); y*=F(ff(D[q]-z[q],g),ff(D[q],g))
            yield m,x+y
    for m in T[4]:
        if m[3]+m[7]+m[11]+m[15]==i and sum(m[12:])==1:
            c=[q for q in range(4) if m[12+q]][0]; s=F(0)
            for j,l in enumerate(w):
                if l!=c: continue
                t=F(1,D[c])
                for q in range(4):
                    yq=b[q]+w[:j].count(q); Dq=D[q]-(q==c); A=m[4+q]; G=m[8+q]
                    t*=F(ff(yq,A)*ff(Dq-yq,G),ff(Dq,A+G))
                s+=t
            yield m,s
def f_br(T,t,j,a,b):
    c=lambda i:i*(i-1)//2
    I=lambda m: m[3] if len(m)==4 else m[3]+m[7]+m[11]+m[15]
    k=lambda m: sum(m[12:])
    if t==0:
        yield (),-a*b
        for m in T[2]: yield m,(a+b)*c(I(m))
        for m in T[4]: yield m,-c(I(m))*c(k(m))
    elif j<0:
        yield (), -a if t==1 else b
        for m in T[2]: yield m,(1 if t==1 else -1)*c(I(m))
    else:
        for m in T[2]: yield m,(-a if t==1 else b)*(I(m)==j)
        for m in T[4]: yield m,(1 if t==1 else -1)*c(I(m))*(k(m)==j)
def f_mono(T,v,h,s,k):       # E[X^k]
    r=len(k)
    if r==0: yield (),1; return
    us=[sum(1<<i for i in range(r) if k[i]>>t&1) for t in range(h)]
    bl=sum(1<<i for i in range(r) if k[i]>>h)
    for m in T[r]:
        m1=list(m); w=1
        for u in us:
            w*=m1[u]; m1[u]-=1
            if w==0: break
        if not w: continue
        red=0
        for u in range(1,1<<r):
            if m1[u]:
                if u&bl and u&~bl: w=0
                elif not u&bl: red+=m1[u]
        if w: yield m,F(w*C(m1[0],s-red),ff(v,h)*C(v-h,s))
# blocks: my entries  dict[(key,key)] -> value
def acc(M,k,x):
    if x: M[k]+=x
def b_A(T,d,R=None,n=None):
    M=defaultdict(F)
    for m,N in T[4].items():
        if tuple(m[q]+m[q+4]+m[q+8]+m[q+12] for q in range(4))!=d: continue
        x=tuple(m[4+q]+m[12+q] for q in range(4)); y=tuple(m[8+q]+m[12+q] for q in range(4)); t=m[12:]
        p=F(1)
        if n is None:
            for q in R: p*=t[q]-F(x[q]*y[q],d[q])
        else:
            for q in range(4):
                p*=F(sum((-1)**(n[q]-a)*C(n[q],a)*ff(t[q],a)*ff(d[q]-x[q]-y[q]+t[q],a)*ff(x[q]-t[q],n[q]-a)*ff(y[q]-t[q],n[q]-a) for a in range(n[q]+1)),ff(d[q],2*n[q]))
        acc(M,(x,y),p*N)
    return M
def b_B1(T,v):
    M=defaultdict(F)
    for m,N in T[4].items():
        i=m[3]+m[7]+m[11]+m[15]; j=sum(m[12:])
        S=lambda f:sum(m[u] for u in range(16) if f(u))
        e=lambda u,k:u>>k&1
        Ip=[lambda u:e(u,0)and e(u,1),lambda u:e(u,0)and not e(u,1)]; Jq=[lambda u:e(u,2)and e(u,3),lambda u:e(u,2)and not e(u,3)]
        for p in (0,1):
            for q in (0,1):
                acc(M,((i,p),(j,q)),N*(S(lambda u:Ip[p](u) and Jq[q](u))-F(S(Ip[p])*S(Jq[q]),v)))
    return M
def b_loc(T,v,s,e,R,mode,kap):
    M=defaultdict(F); size=(v-5-s+e,5-e,s-e,e); den=C(5,e)*C(v-5,s-e)
    for r in (3,4):
        for m,N in T[r].items():
            for k in product(*(range(min(x,s)+1) for x in m)):
                if sum(k)!=s or sum(k[u] for u in range(1<<r) if u&1)!=e: continue
                f=0
                if r==3: f=-kap
                elif mode==0:
                    f+=all(k[u]==m[u] for u in range(16) if u&8); f+=all(k[u]==0 for u in range(16) if u&8)
                else: f+=all(k[u]==0 for u in range(16) if not u&8)
                if not f: continue
                w=F(1,den)
                for u in range(1<<r): w*=C(m[u],k[u])
                x=[0]*4;y=[0]*4;t=[0]*4
                for u in range(1<<r):
                    for cell,c in ((u&1)+2,k[u]),((u&1),m[u]-k[u]):
                        if u&2: x[cell]+=c
                        if u&4: y[cell]+=c
                        if u&2 and u&4: t[cell]+=c
                for q in R: w*=t[q]-F(x[q]*y[q],size[q])
                acc(M,(tuple(x),tuple(y)),w*f*N)
    return M
def b_panel(T,v,h,s):
    M=defaultdict(F)
    ev=[(2,[()]*h,None,(),(),-1),(3,[(2,)]*h,None,(2,),(),1),(3,[(2,)]*h,None,(),(2,),1)]
    ev+=[(4,[(3,) if k<j else (2,) for k in range(h)],j,(2,),(3,),1) for j in range(h)]
    for r,forb,piv,Red,Blue,sg in ev:
        for m,N in T[r].items():
            if r==4 and sum(m[12:])!=1: continue
            for us in product(range(1<<r),repeat=h):
                m1=list(m); w=F(sg*N)
                for k,u in enumerate(us):
                    ok = (bits(u,2) and bits(u,3)) if k==piv else not any(bits(u,f) for f in forb[k])
                    if not ok: w=0;break
                    w*=F(m1[u],v-k); m1[u]-=1
                    if not w: break
                if not w: continue
                lo=[mm if any(bits(u,f) for f in Red) else 0 for u,mm in enumerate(m1)]
                hi=[0 if any(bits(u,f) for f in Blue) else mm for u,mm in enumerate(m1)]
                if any(a>b for a,b in zip(lo,hi)): continue
                for a in product(*(range(l,min(g,s)+1) for l,g in zip(lo,hi))):
                    if sum(a)!=s: continue
                    w2=w/C(v-h,s)
                    for x,y in zip(m1,a): w2*=C(x,y)
                    aj=sum(x for u,x in enumerate(a) if u&1); al=sum(x for u,x in enumerate(a) if u&2)
                    mj=sum(1<<k for k,u in enumerate(us) if u&1); ml=sum(1<<k for k,u in enumerate(us) if u&2)
                    acc(M,((aj,mj),(al,ml)),w2)
    return M
def ckblock(X,T,f,par):
    M=defaultdict(F)
    G={"A":(ck.block_A,ck.den_A),"G1":(ck.block_G1,ck.den_G1),"B0":(ck.block_B0,ck.den_B0),"B1":(ck.block_B1,ck.den_B1),"panel":(ck.block_panel,ck.den_panel)}[f]
    d=G[1](X,*par)
    for m,n,p,q in G[0](X,*par): acc(M,(p,q),F(n*T[4 if len(m)==16 else 3 if len(m)==8 else 2].get(m,0),d))
    return M
def clean(M): return {k:x for k,x in M.items() if x}
# ---- direct counts
def nfix(H,S): return sum(e<=S or not e&S for e in H)
def chainB(H,R,B,xs):
    n=sum(e<=R for e in H)+sum(e<=B for e in H)
    for A in H:
        for G in H:
            I=A&G
            if len(I)==1:
                x,=I
                if x in xs:
                    j=xs.index(x)
                    if A-I<=R|set(xs[:j]) and G-I<=B|set(xs[j+1:]): n+=1
    return n
def gram_add(M,vecs,w):
    # vecs: key -> dict coordinate->value
    ks=list(vecs)
    for p in ks:
        for q in ks:
            a,b=vecs[p],vecs[q]
            if len(b)<len(a): a,b=b,a
            s=sum((x*b[c] for c,x in a.items() if c in b),F(0))
            acc(M,(p,q),w*s)
def tensor(J,cells,R):
    v={():F(1)}
    for q in R:
        cel=sorted(cells[q]); mu=F(len(J&cells[q]),len(cel))
        v={c+(x,):val*((x in J)-mu) for c,val in v.items() for x in cel if (x in J)-mu}
    return v
def addto(d,key,vec):
    t=d.setdefault(key,defaultdict(F))
    for c,x in vec.items(): t[c]+=x
def cellsof(es,V):
    c=[set() for _ in range(1<<len(es))]
    for x in V: c[sum(1<<i for i,e in enumerate(es) if x in e)].add(x)
    return c
stat=Counter()
def eq(name,a,b,info=''):
    stat[name]+=1
    if a!=b: print('MISMATCH',name,info,a if not isinstance(a,dict) else 'dict',b if not isinstance(b,dict) else 'dict'); stat['BAD '+name]+=1
def randH(v,K,kind):
    V=range(v); allE=[frozenset(c) for c in combinations(V,5)]
    if kind=='rand': return rnd.sample(allE,K)
    core=frozenset(range(6))          # structured: edges concentrated on a small core
    allE.sort(key=lambda e:(-len(e&core),rnd.random())); return allE[:K//2]+rnd.sample(allE[K//2:],K-K//2)
def run(v,K,kind):
    H=randH(v,K,kind); V=frozenset(range(v)); T=tables(H,v)
    X=ck.Ctx(v,K)
    trip=[tuple(H[rnd.randrange(K)] for _ in range(3)) for _ in range(3)]; trip[1]=(trip[1][0],trip[1][1],trip[1][1])
    byt=defaultdict(list)
    for es in product(H,repeat=3): byt[typ(es,v)].append(es)
    for es in trip:
        a=typ(es,v)
        c=tuple(rnd.randint(0,x) for x in a); tot=F(0); totD=F(0); totC=F(0)
        r=rnd.choice([q for q in range(8) if a[q]]); t=rnd.choice([q for q in range(8) if a[q]-(q==r)>0]); dm=rnd.randint(0,5)
        for es2 in byt[a]:
            cl=cellsof(es2,V); n=0;s=0
            for pick in product(*(list(combinations(sorted(cl[q]),c[q])) for q in range(8))):
                S=frozenset(x for p in pick for x in p); n+=1; s+=nfix(H,S)-1
            tot+=F(s,n)
            totD+=F(sum(sum(x in e for e in H)-dm for x in cl[r]),a[r])
            pr=[(x,y) for x in cl[r] for y in cl[t] if x!=y]
            totC+=F(sum(sum(x in e and y in e for e in H)-1 for x,y in pr),len(pr))
            if len(byt[a])>40: pass
        eq('P',tot,val(f_P(T,a,c),T)); eq('P ck',tot,val(ck.row_P(X,a,c),T))
        eq('D',totD,val(f_D(T,a,r,dm),T)); dd=X.dmin; X.dmin=dm; eq('D ck',totD,val(ck.row_D(X,a,r),T)); X.dmin=dd
        eq('C',totC,val(f_C(T,a,r,t),T)); eq('C ck',totC,val(ck.row_C(X,a,r,t),T))
        # EQ
        eq('EQ ck',F(0),val(ck.eq(X,a),T))
        # dist: number of 5-sets of the given shape that are NOT edges
        e3=rnd.choice(H); m=typ(es+(e3,),v); miss=0; Hs=set(H)
        for es2 in byt[a]:
            for c5 in combinations(range(v),5):
                g=frozenset(c5)
                if g not in Hs and typ(es2+(g,),v)==m: miss+=1
        W=1
        for q in range(8): W*=C(a[q],m[q+8])
        eq('dist',F(miss),F(W*T[3][a]-T[4][m])); eq('dist ck',F(miss),val(ck.row_dist(X,m),T))
    # lift, 2.2 / 2.5
    for r in (1,2,3):
        for m,n in T[r].items(): eq('lift',n,T[4][ck.Ctx.lift(m,r)])
    for es in rnd.sample(list(product(range(K),repeat=4)),200):
        m=typ([H[i] for i in es],v); eq('distinct',X.d[X.orb[m]],len(set(es)))
    # path
    for i in set(len(e&f) for e in H for f in H):
        D=(v-10+i,5-i,5-i,i)
        nper=1
        for d in D: nper*=factorial(d)
        prs=[(e,f) for e in H for f in H if len(e&f)==i]
        if nper*len(prs)>40000: continue
        z=[rnd.randint(0,d) for d in D]; b=[rnd.randint(0,x) for x in z]; w=[q for q in range(4) for _ in range(z[q]-b[q])]; rnd.shuffle(w)
        tot=0
        for e,f in prs:
            cl=cellsof((e,f),V)
            for od in product(*(permutations(sorted(c)) for c in cl)):
                R={x for q in range(4) for x in od[q][:b[q]]}; B={x for q in range(4) for x in od[q][z[q]:]}
                y=list(b); xs=[]
                for l in w: xs.append(od[l][y[l]]); y[l]+=1
                tot+=chainB(H,R,B,xs)-1
        tot=F(tot,nper)
        eq('path',tot,val(f_path(T,v,i,b,w),T),(i,b,w)); eq('path ck',tot,val(ck.row_path(X,i,tuple(b),tuple(w)),T))
    # br
    c2=lambda i:i*(i-1)//2
    L=sum(c2(len(e&f)) for e in H for f in H)
    eq('L=codeg^2',L,sum(sum(x in e and y in e for e in H)**2 for x,y in combinations(range(v),2)))
    a,b=rnd.randint(0,L+20),rnd.randint(0,2*L)
    for t,j in [(0,-1)]+[(t,j) for t in (1,2) for j in range(-1,6)]:
        Nj=1 if j<0 else sum(len(e&f)==j for e in H for f in H)
        d=(L-a)*(b-L) if t==0 else (L-a)*Nj if t==1 else (b-L)*Nj
        eq('br',d,val(f_br(T,t,j,a,b),T),(t,j)); eq('br ck',d,val(ck.row_br(X,t,j,a,b),T),(t,j))
    # cov moments, class law
    for h in (1,2,3):
        s=rnd.randint(1,v-h-1)
        if v>=10 and h==3 : s=rnd.choice([1,v-h-1,2])
        ks=[tuple(rnd.randrange(2<<h) for _ in range(rnd.randint(0,4))) for _ in range(12)]
        ks+= [tuple(rnd.choice([0,1,1<<h]) for _ in range(rnd.randint(1,3))) for _ in range(4)]
        S=[0]*len(ks); n=0
        for fr in permutations(range(v),h):
            rest=[x for x in range(v) if x not in fr]; pos={x:t for t,x in enumerate(fr)}; fs=set(fr)
            info=[(sum(1<<pos[x] for x in e if x in fs), e-fs) for e in H]
            for rd in combinations(rest,s):
                rd=set(rd); Xc=[0]*(2<<h); n+=1
                for U,o in info:
                    k=len(o&rd)
                    if k==len(o): Xc[U]+=1
                    elif k==0: Xc[(1<<h)+U]+=1
                for q,k in enumerate(ks):
                    p=1
                    for c in k: p*=Xc[c]
                    S[q]+=p
        for q,k in enumerate(ks):
            eq('cov',F(S[q],n),val(f_mono(T,v,h,s,k),T),(h,s,k)); eq('cov ck',F(S[q],n),val(ck.row_cov(X,h,s,[(k,F(1))]),T),(h,s,k))
    # blocks A, G1
    byp=defaultdict(list)
    for e in H:
        for f in H: byp[typ((e,f),v)].append((e,f))
    for d in list(byp):
        ok=[q for q in range(4) if d[q]]
        for R in {tuple(sorted(rnd.sample(ok,rnd.randint(0,min(3,len(ok)))))) for _ in range(2)}:
            M=defaultdict(F)
            for e,f in byp[d]:
                cl=cellsof((e,f),V); vec={}
                for J in H: addto(vec,tuple(len(J&c) for c in cl),tensor(J,cl,R))
                gram_add(M,vec,1)
            eq('A',clean(M),clean(b_A(T,d,R=R)),(d,R)); eq('A ck',clean(M),clean(ckblock(X,T,'A',(d,R))))
        n=tuple(rnd.randint(0,min(d[q]//2,2)) for q in range(4))
        cost=1
        for q in range(4): cost*=ff(d[q],2*n[q])
        if cost*len(byp[d])<20000:
            M=defaultdict(F)
            for e,f in byp[d]:
                cl=cellsof((e,f),V); keys=[tuple(len(J&c) for c in cl) for J in H]
                for od in product(*(permutations(sorted(cl[q]),2*n[q]) for q in range(4))):
                    g=Counter()
                    for J,k in zip(H,keys):
                        p=1
                        for o in od:
                            for i in range(0,len(o),2): p*=(o[i] in J)-(o[i+1] in J)
                        if p: g[k]+=p
                    for p in g:
                        for q in g: M[p,q]+=g[p]*g[q]
            M={k:F(x,cost*2**sum(n)) for k,x in M.items()}
            eq('G1',clean(M),clean(b_A(T,d,n=n)),(d,n)); eq('G1 ck',clean(M),clean(ckblock(X,T,'G1',(d,n))))
    # B0, B1
    N=Counter(len(e&f) for e in H for f in H)
    eq('B0 ck',{(i,j):N[i]*N[j] for i in N for j in N},clean(ckblock(X,T,'B0',())))
    vec={}
    for e in H:
        for f in H:
            for p,I in ((0,e&f),(1,e-f)):
                addto(vec,(len(e&f),p),{(x,):(x in I)-F(len(I),v) for x in range(v)})
    M=defaultdict(F); gram_add(M,vec,1)
    eq('B1',clean(M),clean(b_B1(T,v))); eq('B1 ck',clean(M),clean(ckblock(X,T,'B1',())))
    # loc
    for _ in range(4):
        mode=rnd.randint(0,1); s=rnd.randint(1,2) if mode else rnd.randint(0,v)
        e=rnd.choice([e for e in range(6) if min(v-5-s+e,5-e,s-e,e)>=0] or [-1])
        if e<0: continue
        size=(v-5-s+e,5-e,s-e,e); ok=[q for q in range(4) if size[q]]; R=tuple(sorted(rnd.sample(ok,rnd.randint(0,min(2,len(ok))))))
        kap=(X.dmin if s==1 else 1) if mode else 1; M=defaultdict(F); den=C(5,e)*C(v-5,s-e)
        for E in H:
            for p in combinations(sorted(E),e):
                for q in combinations(sorted(V-E),s-e):
                    S=frozenset(p+q); w=(sum(S<=g for g in H) if mode else nfix(H,S))-kap
                    if not w: continue
                    cl=[V-E-S,E-S,S-E,E&S]; vec={}
                    for J in H: addto(vec,tuple(len(J&c) for c in cl),tensor(J,cl,R))
                    gram_add(M,vec,F(w,den))
        par=(s,e,R,mode)
        eq('loc',clean(M),clean(b_loc(T,v,s,e,R,mode,kap)),par)
        # checker's loc: sum over entries weighted with random Z
        ks=sorted({k[0] for k in M}); Z={(p,q):rnd.randint(1,9) for p in ks for q in ks}; ac=[0]*X.n
        # orbit values
        To=[0]*X.n
        for m,n in T[4].items(): To[X.orb[m]]=n
        ck.loc_run(X,mode,[(s,e,R,kap,Z,ac)])
        eq('loc ck',sum(M[k]*Z[k] for k in list(M)),F(sum(a*t for a,t in zip(ac,To)),ck.den_loc(X,s,e,R)),par)
    # panel
    for h in (1,2):
        s=rnd.randint(0,v-h); M=defaultdict(F); n=0
        if ff(v,h)*C(v-h,s)>6000: s=rnd.choice([1,v-h-1])
        for fr in permutations(range(v),h):
            rest=[x for x in range(v) if x not in fr]
            for rd in combinations(rest,s):
                n+=1; rs=frozenset(rd); B=chainB(H,rs,set(rest)-rs,list(fr))-1
                if B:
                    Np=Counter((len(J&rs),sum(1<<t for t,x in enumerate(fr) if x in J)) for J in H)
                    for p in Np:
                        for q in Np: M[p,q]+=B*Np[p]*Np[q]
        M={k:x/n for k,x in M.items()}
        eq('panel',clean(M),clean(b_panel(T,v,h,s)),(h,s)); eq('panel ck',clean(M),clean(ckblock(X,T,'panel',(h,s))),(h,s))
if __name__=='__main__':
    for v,K,kind in [(9,6,'rand'),(10,6,'rand'),(10,7,'core'),(11,6,'core')]:
        run(v,K,kind); print(v,K,kind,dict(stat),flush=True)
