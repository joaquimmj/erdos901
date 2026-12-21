# path_test.py : tests of path.py.  a = exact enumeration and Monte Carlo, b = real non-2-colourable examples, c = brute force over all words, m = violation at saved LP optima
import sys,time,pickle,itertools,random,os; from math import factorial; from types import SimpleNamespace
import numpy as np; from path import Path
def stub(E,v):
    """model object with only the types that occur in E, computed directly from the edges (independent of gen4), and T(E)"""
    E=[frozenset(e) for e in E]; perms=[(p,[sum(1<<p[j] for j in range(4) if k>>j&1) for k in range(16)]) for p in itertools.permutations(range(4))]; cnt={}; ot={}
    def ty(t):
        m=[0]*16
        for x in range(v): m[sum(1<<j for j,e in enumerate(t) if x in e)]+=1
        return tuple(m)
    for t in itertools.product(E,repeat=4): m=ty(t); cnt[m]=cnt.get(m,0)+1
    can=lambda m: min(tuple(m[q[k]] for k in range(16)) for _,q in perms); ids={}; I=lambda m: ids.setdefault(can(m),len(ids)); T={}
    for m,c in cnt.items(): assert T.setdefault(I(m),c)==c       # the count is the same for the 24 orders of a type
    ot[4]=(np.array(list(cnt)),np.array([I(m) for m in cnt]))
    for r in (1,2,3): S={ty(t):I(ty(t+(t[-1],)*(4-r))) for t in itertools.product(E,repeat=r)}; ot[r]=(np.array(list(S)),np.array(list(S.values())))
    return SimpleNamespace(v=v,K=len(E),N=len(ids),ot=ot,col=np.ones(len(ids)),one=int(ot[1][1][0])),np.array([T[i] for i in range(len(ids))],float)
def count(E,order,nr,nf):
    """direct count of the definition for one order: red ends + blue ends + pivots"""
    p={x:k for k,x in enumerate(order)}; P=[[p[x] for x in e] for e in E]; c=sum(max(q)<nr for q in P)+sum(min(q)>=nr+nf for q in P)
    last=[sorted(q) for q in P]; return c+sum(a[4]==b[0] and nr<=a[4]<nr+nf for a in last for b in last)
def cells(e,f,v): c=[[],[],[],[]]; [c[(x in e)+2*(x in f)].append(x) for x in range(v)]; return c
def order(c,b,w):                                        # c = the four cells, already permuted
    u=list(b); o=[x for r in range(4) for x in c[r][:b[r]]]; k=len(o)
    for q in w: o.append(c[q][u[q]]); u[q]+=1
    return o+[x for r in range(4) for x in c[r][u[r]:]],k,len(w)
def rpath(D,rng):                                        # random start and random word
    b=tuple(rng.randint(0,d) for d in D); w=[q for q in range(4) for _ in range(rng.randint(0,D[q]-b[q]))]; rng.shuffle(w); return b,tuple(w)
def rand_edges(v,K,rng): S=set(); [S.add(tuple(sorted(rng.sample(range(v),5)))) for _ in iter(lambda: len(S)<K,False)]; return sorted(S)
def pairs(E,i): return [(e,f) for e in E for f in E if len(set(e)&set(f))==i]
def test_exact():
    rng=random.Random(1); n=0; worst=0; cov={}
    for v,K in ((8,7),(9,8),(9,10),(10,7)):
        E=rand_edges(v,K,rng); M,T=stub(E,v); P=Path(M)
        for i in P.blk:
            D=[int(d) for d in P.blk[i]["D"]]; N=int(np.prod([factorial(d) for d in D])); pr=pairs(E,i)
            if N*len(pr)>60000: continue
            for _ in range(2):
                b,w=rpath(D,rng); tot=0
                for e,f in pr:
                    for c in itertools.product(*[list(itertools.permutations(x)) for x in cells(e,f,v)]): tot+=count(E,*order(c,b,w))-1
                worst=max(worst,abs(tot/N-P.row(i,b,w)@T)); n+=1; cov.setdefault(i,[]).append(round(tot/N/len(pr)+1,3))
    print(f"(a) exact enumeration of all permutations: {n} random paths, largest gap {worst:.1e}; average counts by i: {cov}"); assert worst<1e-9 and n>20
def test_mc(M,E,T,R=6000):
    rng=random.Random(2); P=Path(M); z=[]; assert T[M.one]==len(E)
    for i in P.blk:
        pr=pairs(E,i)
        if not pr: continue
        assert T[P.blk[i]["pair"]]==len(pr); D=[int(d) for d in P.blk[i]["D"]]; b=tuple(d//3 for d in D); w=[q for q in range(4) for _ in range(D[q]//2)]; rng.shuffle(w); s=[]
        for _ in range(R//4):
            c=cells(*rng.choice(pr),M.v); [rng.shuffle(x) for x in c]; s.append(count(E,*order(c,b,w))-1)
        s=np.array(s); mean=P.row(i,b,w)@T/len(pr); z.append((s.mean()-mean)/(s.std()/len(s)**.5)); print(f"    i={i}: row {mean:.4f}  simulation {s.mean():.4f}  ({z[-1]:+.1f} standard errors)")
    assert max(map(abs,z))<4.5
def test_brute():
    rng=random.Random(5); E=rand_edges(8,9,rng); M,T=stub(E,8); P=Path(M); n=0
    for U in (T,T*np.random.default_rng(0).random(len(T))):
        for i in P.blk:
            D=[int(d) for d in P.blk[i]["D"]]; full=[q for q in range(4) for _ in range(D[q])]
            if factorial(8)//np.prod([factorial(d) for d in D])>900: continue
            red,blue,C=P.costs(i,U); st=P.blk[i]["st"]; best=np.inf; paths={(p[:k],p[k:l]) for p in set(itertools.permutations(full)) for k in range(9) for l in range(k,9)}
            for a,w in {(tuple(a.count(q) for q in range(4)),w) for a,w in paths}:
                y=np.array(a); c=red[y@st]
                for q in w: c+=C[q,y@st]; y[q]+=1
                n+=1; best=min(best,c+blue[y@st])
            val,b,w=P.best(i,U)[0]; assert abs(val-best)<1e-9*max(1,best) and abs(P.row(i,b,w)@U+U[P.blk[i]["pair"]]-best)<1e-9*max(1,best)
    print(f"(c) shortest path = brute force over {n} (start, word) choices"); assert n>1000
def examples():
    """real non-2-colourable examples whose (v,K) model files already exist (no new file is generated)"""
    import gold; E,v=gold.toft(); E=[tuple(sorted(e)) for e in E]; out=[(E,v)]; seen={(v,len(E))}
    for seed in range(1,60):
        F,w=gold.split(E,v,seed); k=(w,len(F))
        if k not in seen and os.path.exists(f"g4/b{w}_{len(F)}_0.ok"): seen.add(k); out.append((F,w))
    for F,w in out: assert gold.noncol(F,w); M=gold.LP4(w,len(F)); yield M,[tuple(e) for e in F],gold.Tvec(M,F)
def test_real():
    g=np.random.default_rng(3)
    for M,E,T in examples():
        P=Path(M); lo={i:P.best(i,T)[0][0]/T[P.blk[i]["pair"]] for i in P.blk if T[P.blk[i]["pair"]]}; print(f"(b) non-2-colourable v={M.v} K={M.K}: least average count over ALL paths, by i:",{i:round(float(x),3) for i,x in lo.items()})
        assert min(lo.values())>=1-1e-9 and not P.cuts(T); worst=np.inf; n=0
        for k in range(30):                              # rows separated against wrong points: random T, and T(H) scaled at random
            U=T**g.random()*g.random(M.N) if k%2 else g.random(M.N)*M.col*10.**-g.integers(0,6)
            U[[P.blk[i]["pair"] for i in P.blk]]*=50     # many pairs, so that cuts exist
            for r,_,p in P.cuts(U): assert r@U<0; worst=min(worst,r@T); n+=1; assert np.allclose(r,P.row(*p))
        print(f"    {n} rows separated against 30 random points: smallest row.T(H) = {worst:.4g}"); assert n>50 and worst>=-1e-9
        test_mc(M,E,T)
def measure():
    import ipm; from lp4 import LP4
    def show(M,T,name):
        t=time.time(); P=Path(M); t1=time.time(); c=P.cuts(T); t2=time.time(); x=T/M.col; nz=[i for i in P.blk if T[P.blk[i]["pair"]]>1e-6]
        print(f"v={M.v} K={M.K} {name}: set-up {t1-t:.2f}s, cuts() {t2-t1:.2f}s, {len(c)} rows; least average count (must be >= 1):",{i:round(float(P.best(i,T)[0][0]/T[P.blk[i]['pair']]),3) for i in nz}); 
        for i in nz:
            q=[(r@T/np.abs(r*M.col).max(),r@T/T[P.blk[i]["pair"]],p) for r,_,p in c if p[0]==i]
            if q: print(f"    i={i}: pairs {T[P.blk[i]['pair']]:.0f}, scaled violation {q[0][0]:.2e}, b={q[0][2][1]} word={''.join(map(str,q[0][2][2]))}")
    for a in sys.argv[2:]:
        v,K=map(int,a.split(",")); M=LP4(v,K)
        if K==38: show(M,np.array([t[1] for t in pickle.load(open(f"g4/pe_{v}_38.pkl","rb"))["tags"] if t[0]=="chain"][-1]),"last chain tag")
        else:
            D=pickle.load(open(f"g4/p6_{v}_{K}.pkl","rb")); t=time.time(); nn=np.vstack([M.R[np.abs(M.R).max(1)>0],np.eye(M.N)]); A=np.vstack([nn[D["act"]],np.array(D["cuts"])]) if len(nn)==len(D["act"]) else None
            if A is None: print("row count mismatch",len(nn),len(D["act"])); continue
            z,x,y,it=ipm.solve(A,M.E,M.rhs,tol=1e-7,maxit=45); print(f"  LP optimum from p6 file: z={z:.2e}, {len(A)} rows [{time.time()-t:.0f}s]"); show(M,np.maximum(x,0)*M.col,"LP optimum with squares, order and separated rows")
if __name__=="__main__":
    k=sys.argv[1] if len(sys.argv)>1 else "acb"
    if "a" in k: test_exact()
    if "c" in k: test_brute()
    if "b" in k: test_real()
    if "m" in k: measure()
